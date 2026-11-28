"""trio_check: Mendelian rule, KING-robust kinship on a simulated pedigree, VCF handling and swapped files."""

import itertools
import json
import random

import pytest
import trio_check as tc


def test_mendel_rule_matches_enumeration_of_transmitted_alleles():
    """A child genotype is consistent when one allele can come from each parent."""
    alleles = {0: (0, 0), 1: (0, 1), 2: (1, 1)}
    for c, f, m in itertools.product((0, 1, 2), repeat=3):
        possible = {x + y for x in alleles[f] for y in alleles[m]}
        assert tc.mendel(c, f, m) == (c in possible), (c, f, m)


def simulate(n_loci=20000, seed=20261128):
    """Founders F, M, U in Hardy-Weinberg equilibrium; children C1, C2 of F and M; unlinked loci."""
    rng = random.Random(seed)
    g = {name: {} for name in ("F", "M", "U", "C1", "C2")}
    for i in range(n_loci):
        p = rng.uniform(0.05, 0.95)
        hap = {name: [rng.random() < p, rng.random() < p] for name in ("F", "M", "U")}
        for child in ("C1", "C2"):
            hap[child] = [rng.choice(hap["F"]), rng.choice(hap["M"])]
        key = ("chr1", i + 1, "A", "G")
        for name, h in hap.items():
            if sum(h):
                g[name][key] = sum(h)
    return {name: (d, set()) for name, d in g.items()}


def test_kinship_separates_duplicates_parents_siblings_and_unrelated():
    s = simulate()
    s["C1_copy"] = (dict(s["C1"][0]), set())
    k = {frozenset((a, b)): tc.kinship(s, a, b) for a, b in itertools.combinations(sorted(s), 2)}

    def pair(a, b):
        return k[frozenset((a, b))]

    assert pair("C1", "C1_copy")["kinship"] == 0.5 and pair("C1", "C1_copy")["relation"] == "duplicate"
    for parent in ("F", "M"):
        po = pair("C1", parent)
        assert po["kinship"] == pytest.approx(0.25, abs=0.02)
        assert po["ibs0"] == 0 and po["relation"] == "parent-offspring"
    sibs = pair("C1", "C2")
    assert sibs["kinship"] == pytest.approx(0.25, abs=0.03)
    assert sibs["ibs0_share"] > tc.IBS0_PARENT_MAX and sibs["relation"] == "first-degree"
    for a, b in (("F", "M"), ("C1", "U"), ("F", "U")):
        assert pair(a, b)["kinship"] == pytest.approx(0.0, abs=0.02)
        assert pair(a, b)["relation"] == "distant"
    assert tc.as_expected("parent-offspring", "first-degree")
    assert not tc.as_expected("first-degree", "parent-offspring")


def test_intersection_of_bed_files():
    a = {"c1": ([0, 50], [30, 100]), "c2": ([0], [10])}
    b = {"c1": ([20, 60], [55, 70])}
    region = tc.intersect([a, b])
    assert region == {"c1": ([20, 50, 60], [30, 55, 70])}
    assert tc.bed_length(region) == 10 + 5 + 10
    assert tc.intersect([]) is None


VCF_HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def write_vcf(path, records):
    """records: (pos, ref, alt, filter, gt)."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(VCF_HEADER)
        for pos, ref, alt, filt, gt in records:
            fh.write("c1\t%d\t.\t%s\t%s\t50\t%s\t.\tGT\t%s\n" % (pos, ref, alt, filt, gt))
    return str(path)


@pytest.fixture
def trio_files(tmp_path):
    seq = "ACGTACGTAC" * 10  # 100 bp; pos 10 is C, pos 20 is C, pos 30 is C, pos 41 is A, pos 90 is C
    (tmp_path / "ref.fa").write_text(">c1\n%s\n" % seq)
    (tmp_path / "bed.bed").write_text("c1\t0\t80\n")
    files = {
        # 10: child-only allele, the call of the child is wrong; 20: inherited; 30: LowQual in the father;
        # 41: multi-allelic father A>C,G 1/2, child receives G; 90: outside the BED
        "child": write_vcf(
            tmp_path / "child.vcf",
            [
                (10, "C", "T", "PASS", "0/1"),
                (20, "C", "G", "PASS", "0/1"),
                (30, "C", "A", "PASS", "0/1"),
                (41, "A", "G", "PASS", "0/1"),
                (90, "C", "T", "PASS", "1/1"),
            ],
        ),
        "father": write_vcf(
            tmp_path / "father.vcf",
            [(20, "C", "G", "PASS", "1/1"), (30, "C", "A", "LowQual", "0/1"), (41, "A", "C,G", "PASS", "1/2")],
        ),
        "mother": write_vcf(tmp_path / "mother.vcf", [(20, "C", "G", "PASS", "0/1")]),
        "child_truth": write_vcf(
            tmp_path / "child_truth.vcf",
            [(20, "C", "G", "PASS", "0|1"), (30, "C", "A", "PASS", "0|1"), (41, "A", "G", "PASS", "1|0")],
        ),
    }
    return tmp_path, files


def test_trio_check_counts_errors_skips_unknown_and_attributes_errors_to_calls(trio_files):
    tmp, f = trio_files
    out_json = tmp / "trio.json"
    argv = ["--ref", str(tmp / "ref.fa"), "--bed", str(tmp / "bed.bed")]
    argv += ["--vcf", "C=" + f["child"], "--vcf", "F=" + f["father"], "--vcf", "M=" + f["mother"]]
    argv += ["--vcf", "C_truth=" + f["child_truth"], "--truth", "C=C_truth"]
    argv += ["--trio", "C,F,M", "--json", str(out_json), "--md", str(tmp / "trio.md")]
    assert tc.main(argv) == 0
    res = json.loads(out_json.read_text())
    assert res["region_bp"] == 80
    tr = res["trios"][0]
    # informative: 10 (error), 20, 41 G and 41 C; 30 is skipped (LowQual in the father); 90 is outside the BED
    assert tr["skipped_unknown"] == 1
    assert tr["informative"] == 4 and tr["errors"] == 1
    err = tr["error_sites"][0]
    assert (err["pos"], err["child"], err["father"], err["mother"], err["kind"]) == (10, 1, 0, 0, "extra")
    assert err["vs_truth"] == {"C": {"call": 1, "truth": 0}}
    # the truth covers only the child, so the split into "also in truth" and "from calls" is not made
    assert tr["errors_also_in_truth"] is None
    assert "менделевских ошибок" in (tmp / "trio.md").read_text()


def test_swapped_file_fails_the_expected_relation(trio_files):
    tmp, f = trio_files
    base = ["--ref", str(tmp / "ref.fa"), "--vcf", "C_truth=" + f["child_truth"]]
    assert tc.main(base + ["--vcf", "C=" + f["child_truth"], "--expect", "C,C_truth=duplicate"]) == 0
    assert tc.main(base + ["--vcf", "C=" + f["mother"], "--expect", "C,C_truth=duplicate"]) == 1
    with pytest.raises(SystemExit):
        tc.main(base + ["--vcf", "C=" + f["child"], "--expect", "C,C_truth=cousins"])
    with pytest.raises(SystemExit):
        tc.main(base + ["--trio", "C,F,M"])


def test_pileup_bases_skip_read_starts_ends_and_indels():
    assert tc.pileup_bases("..,^I.$,+2AC,-1t,Tt*a") == (7, {"T": 2, "A": 1})
    assert tc.pileup_bases("^]A+10ACGTACGTAC.") == (1, {"A": 1})
    assert tc.pileup_bases("") == (0, {})
