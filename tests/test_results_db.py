"""results_db: AN by ploidy on chrX and chrY, and the cohort filters of a frequency database."""

import gzip
import json
import os
import sqlite3
from contextlib import closing
from fractions import Fraction
from math import factorial

import pytest

import results_db

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.fixture(scope="module")
def report():
    with open(os.path.join(ROOT, "docs", "results", "reference", "HG002.report.json"), encoding="utf-8") as fh:
        return json.load(fh)


def add_sample(db, tmp_path, report, sample, calls, blocks, sex=None):
    """Ingest a sample: calls are (chrom, pos, gt, ad_ref, ad_alt), blocks are (chrom, start, end) with GQ 40."""
    run = tmp_path / sample
    run.mkdir()
    (run / ("%s.report.json" % sample)).write_text(json.dumps(dict(report, sample=sample)))
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n" % sample
    with gzip.open(run / ("%s.vcf.gz" % sample), "wt") as fh:
        fh.write(head)
        for chrom, pos, gt, ad_ref, ad_alt in calls:
            fh.write("%s\t%d\t.\tT\tC\t50\tPASS\t.\tGT:DP:AD\t%s:30:%d,%d\n" % (chrom, pos, gt, ad_ref, ad_alt))
    with gzip.open(run / ("%s.g.vcf.gz" % sample), "wt") as fh:
        fh.write(head)
        for chrom, start, end in blocks:
            fh.write("%s\t%d\t.\tA\t<*>\t0\t.\tEND=%d\tGT:GQ\t0/0:40\n" % (chrom, start, end))
    args = ["--db", db, "ingest", str(run), "--gvcf", str(run / ("%s.g.vcf.gz" % sample))]
    assert results_db.main(args + (["--sex", sex] if sex else [])) == 0


NON_PAR_X, PAR1_X, NON_PAR_Y = 50_000_000, 2_000_000, 5_000_000


def test_alleles_on_chrx_and_chry_are_counted_by_ploidy(tmp_path, report):
    """M1 and M2 are XY, F1 is XX, U has no recorded sex; all are covered on chrX, F1 and U not on chrY.

    Outside PAR an XY sample has one X: M1's 1/1 is one allele, M2's 0/1 cannot be right and is unknown.
    In PAR1 both copies count. On chrY F1 has no copy, so she is neither in AN nor unknown."""
    db = str(tmp_path / "r.sqlite")
    x_blocks = [("chrX", 1, 156_030_895)]
    add_sample(
        db,
        tmp_path,
        report,
        "M1",
        [("chrX", NON_PAR_X, "1/1", 0, 20), ("chrX", PAR1_X, "0/1", 15, 15), ("chrY", NON_PAR_Y, "1/1", 0, 12)],
        x_blocks + [("chrY", 2_781_480, 56_887_902)],
        "XY",
    )
    add_sample(db, tmp_path, report, "M2", [("chrX", NON_PAR_X, "0/1", 10, 10)], x_blocks, "XY")
    add_sample(db, tmp_path, report, "F1", [("chrX", NON_PAR_X, "0/1", 14, 16)], x_blocks, "XX")
    add_sample(db, tmp_path, report, "U", [], x_blocks)
    sql = (
        "SELECT ac, an, af, n_unknown, n_het, n_hemi_alt, n_het_haploid FROM v_allele_frequency_callable "
        "WHERE grch38_chrom = ? AND grch38_pos = ?"
    )
    with closing(sqlite3.connect(db)) as con:
        # M1 one allele of one, F1 one of two; M2 (het at a haploid site) and U (no sex) are unknown
        assert con.execute(sql, ("chrX", NON_PAR_X)).fetchone() == (2, 3, 0.6667, 2, 1, 1, 1)
        # PAR1: two copies in everyone with a known sex; U is still unknown
        assert con.execute(sql, ("chrX", PAR1_X)).fetchone() == (1, 6, 0.1667, 1, 1, 0, 0)
        # chrY: M1 is the only carrier with data; M2 (no data) and U (sex unknown) are unknown, F1 has no chrY
        assert con.execute(sql, ("chrY", NON_PAR_Y)).fetchone() == (1, 1, 1.0, 2, 0, 1, 0)


def hwe_by_enumeration(n_het, n_hom1, n_hom2):
    """The exact HWE p-value by enumerating every heterozygote count, in exact fractions."""
    n = n_het + n_hom1 + n_hom2
    n_a = 2 * n_hom1 + n_het
    n_b = 2 * n - n_a

    def prob(h):
        if (n_a - h) % 2 or h > min(n_a, n_b):
            return Fraction(0)
        aa, bb = (n_a - h) // 2, (n_b - h) // 2
        return (
            Fraction(factorial(n), factorial(aa) * factorial(h) * factorial(bb))
            * 2**h
            * Fraction(factorial(n_a) * factorial(n_b), factorial(2 * n))
        )

    observed = prob(n_het)
    return float(sum(p for p in (prob(h) for h in range(min(n_a, n_b) + 1)) if p <= observed))


@pytest.mark.parametrize(
    "counts", [(0, 10, 10), (10, 5, 5), (3, 10, 7), (57, 14, 50), (1, 0, 30), (0, 0, 40), (10, 0, 0), (21, 9, 70)]
)
def test_hwe_exact_matches_enumeration(counts):
    assert results_db.hwe_exact(*counts) == pytest.approx(hwe_by_enumeration(*counts), rel=1e-9, abs=1e-12)


def test_cohort_filters_flag_excess_heterozygotes_and_skewed_allele_balance(tmp_path, report):
    """Ten XX samples, three sites on chr20:
    100 — everyone heterozygous (F = -1): excess heterozygotes;
    200 — three heterozygotes with 2 ALT reads of 30: allele balance 0.067;
    300 — 5 hom ref, 4 het, 1 hom alt, balanced reads: no flags."""
    db = str(tmp_path / "r.sqlite")
    for i in range(10):
        calls = [("chr20", 100, "0/1", 15, 15)]
        if i < 3:
            calls.append(("chr20", 200, "0/1", 28, 2))
        if i < 4:
            calls.append(("chr20", 300, "0/1", 16, 14))
        elif i == 4:
            calls.append(("chr20", 300, "1/1", 0, 30))
        add_sample(db, tmp_path, report, "S%d" % i, calls, [("chr20", 1, 1000)], "XX")
    with closing(sqlite3.connect(db)) as con:
        qc = {r["grch38_pos"]: r for r in results_db.variant_qc(con)}
    assert qc[100]["inbreeding_coeff"] == -1.0 and "excess_het" in qc[100]["flags"]
    assert qc[200]["ab_mean"] == pytest.approx(0.067) and qc[200]["flags"] == ["allele_balance"]
    assert qc[300]["flags"] == [] and (qc[300]["n_het"], qc[300]["n_hom_alt"], qc[300]["n_hom_ref"]) == (4, 1, 5)
    assert qc[300]["hwe_p"] == pytest.approx(hwe_by_enumeration(4, 5, 1))
