#!/usr/bin/env python3
"""Results database (SQLite): runs, per-step resources, benchmark and variants.

    scripts/results_db.py ingest results/repro_t4 --label t4      # one run directory
    scripts/results_db.py summary                                 # runs side by side
    scripts/results_db.py query "SELECT * FROM v_benchmark_pass"  # any SQL

Why a database and not a folder of CSVs: questions across runs ("did the new
caller profile change INDEL precision beyond noise?", "which step needs the most
memory?", "are all VCFs of this sample identical?") become one SQL query, and the
same schema scales to many samples. The `v_allele_frequency` view shows the
population-database idea on a small scale: AF = sum of ALT alleles / (2 x number
of samples) over distinct samples, on GRCh38 coordinates. With `ingest --gvcf`,
`v_allele_frequency_callable` counts in AC and AN only the samples whose genotype is
known at the site (gVCF GQ >= 20), as a frequency database should. With `ingest --sex`
it also counts alleles by the copies a sample has: one X and one Y outside the
pseudoautosomal regions in XY samples, no Y in XX samples.

    scripts/results_db.py ingest RUN --gvcf S.g.vcf.gz --sex XY   # sample with gVCF and sex
    scripts/results_db.py qc                                      # cohort filters per site

`qc` adds the cohort-level checks of a frequency database: heterozygote allele
balance, inbreeding coefficient (excess heterozygosity) and the exact
Hardy-Weinberg test, with a flag for every site that fails one of them.

Ingestion is idempotent: re-ingesting a run replaces its rows (one transaction).
Stdlib only (sqlite3, gzip, json).
"""

import argparse
import gzip
import hashlib
import json
import os
import re
import sqlite3
import sys
import time

SCHEMA = """
PRAGMA foreign_keys = ON;
CREATE TABLE IF NOT EXISTS runs (
    run_id          TEXT PRIMARY KEY,           -- label, unique per ingested directory
    sample          TEXT NOT NULL,
    source_dir      TEXT NOT NULL,
    ingested_utc    TEXT NOT NULL,
    threads         INTEGER,
    mpileup_profile TEXT,
    vcf_sha256      TEXT NOT NULL,              -- byte identity of the final VCF
    qc_pass         INTEGER                     -- 1/0/NULL
);
CREATE TABLE IF NOT EXISTS step_metrics (
    run_id      TEXT NOT NULL REFERENCES runs(run_id) ON DELETE CASCADE,
    step        TEXT NOT NULL,
    wall_s      REAL, cpu_s REAL, cpu_pct REAL, threads INTEGER,
    peak_rss_mb REAL, max_rss_mb REAL, suggested_mem_mb INTEGER,
    PRIMARY KEY (run_id, step)
);
CREATE TABLE IF NOT EXISTS benchmark (
    run_id   TEXT NOT NULL REFERENCES runs(run_id) ON DELETE CASCADE,
    truth    TEXT NOT NULL,                     -- giab_v5.0q, giab_v4.2.1
    type     TEXT NOT NULL,                     -- SNP / INDEL
    filter   TEXT NOT NULL,                     -- ALL / PASS
    subset   TEXT NOT NULL,                     -- '*' = whole benchmark region, else stratum
    truth_total INTEGER, tp INTEGER, fn INTEGER, fp INTEGER,
    recall REAL, recall_lo REAL, recall_hi REAL,
    precision REAL, precision_lo REAL, precision_hi REAL,
    f1 REAL, f1_lo REAL, f1_hi REAL,
    PRIMARY KEY (run_id, truth, type, filter, subset)
);
CREATE TABLE IF NOT EXISTS variants (
    run_id       TEXT NOT NULL REFERENCES runs(run_id) ON DELETE CASCADE,
    sample       TEXT NOT NULL,
    grch38_chrom TEXT NOT NULL,
    grch38_pos   INTEGER NOT NULL,
    ref TEXT NOT NULL, alt TEXT NOT NULL,
    qual REAL, filter TEXT, gt TEXT,
    alt_count INTEGER,                          -- ALT alleles in GT (0, 1, 2)
    dp INTEGER, ad_ref INTEGER, ad_alt INTEGER,
    PRIMARY KEY (run_id, grch38_chrom, grch38_pos, ref, alt)
);
CREATE INDEX IF NOT EXISTS variants_locus ON variants (grch38_chrom, grch38_pos);
-- Where the genotype of the sample is known: gVCF blocks and calls with GQ >= gq_min,
-- merged, on GRCh38 coordinates (1-based, inclusive). Filled by `ingest --gvcf`.
CREATE TABLE IF NOT EXISTS callable (
    run_id       TEXT NOT NULL REFERENCES runs(run_id) ON DELETE CASCADE,
    grch38_chrom TEXT NOT NULL,
    start        INTEGER NOT NULL,
    end          INTEGER NOT NULL,
    gq_min       INTEGER NOT NULL,
    PRIMARY KEY (run_id, grch38_chrom, start)
);
CREATE INDEX IF NOT EXISTS callable_locus ON callable (grch38_chrom, start, end);
-- Karyotypic sex of a sample, for the ploidy of chrX and chrY. Filled by `ingest --sex`.
CREATE TABLE IF NOT EXISTS samples (
    sample TEXT PRIMARY KEY,
    sex    TEXT NOT NULL CHECK (sex IN ('XX', 'XY'))
);

CREATE VIEW IF NOT EXISTS v_benchmark_pass AS
    SELECT run_id, truth, type, truth_total, tp, fn, fp,
           ROUND(recall, 4) AS recall, ROUND(precision, 4) AS precision,
           ROUND(f1, 4) AS f1, ROUND(f1_lo, 4) AS f1_lo, ROUND(f1_hi, 4) AS f1_hi
    FROM benchmark WHERE filter = 'PASS' AND subset = '*';

-- One genotype per (sample, locus): the latest run of each sample wins.
CREATE VIEW IF NOT EXISTS v_allele_frequency AS
    WITH latest AS (
        SELECT sample, MAX(ingested_utc) AS t FROM runs GROUP BY sample),
    calls AS (
        SELECT v.* FROM variants v JOIN runs r USING (run_id)
        JOIN latest l ON l.sample = r.sample AND l.t = r.ingested_utc
        WHERE v.filter = 'PASS')
    SELECT grch38_chrom, grch38_pos, ref, alt,
           SUM(alt_count) AS ac,
           2 * (SELECT COUNT(*) FROM latest) AS an,
           ROUND(1.0 * SUM(alt_count) / (2 * (SELECT COUNT(*) FROM latest)), 4) AS af,
           SUM(alt_count = 2) AS n_hom_alt, SUM(alt_count = 1) AS n_het
    FROM calls GROUP BY grch38_chrom, grch38_pos, ref, alt;

-- The same, with an honest AN, as gnomAD does with its adj filter: the genotype of a sample
-- is known at a site when its callable intervals cover it (gVCF block or call with
-- GQ >= gq_min). A call outside them is left out of AC, and a sample without data is left
-- out of AN instead of being counted as homozygous reference. Only samples ingested with a
-- gVCF take part.
-- Alleles are counted by ploidy. An XY sample has one copy of chrX and chrY outside the
-- pseudoautosomal regions (GRCh38 PAR1 and PAR2; the PARs of chrY are masked in the
-- analysis set, so PAR variants live on chrX); an XX sample has no chrY; chrM is counted
-- as haploid. A homozygous ALT call at a haploid site is one allele. A heterozygous call
-- there cannot be right: that genotype is unknown (n_het_haploid counts such calls).
-- On chrX and chrY a sample without a known sex is unknown too.
DROP VIEW IF EXISTS v_allele_frequency_callable;
CREATE VIEW v_allele_frequency_callable AS
    WITH latest AS (
        SELECT sample, MAX(ingested_utc) AS t FROM runs GROUP BY sample),
    cohort AS (
        SELECT r.run_id, r.sample, s.sex FROM runs r JOIN latest l ON l.sample = r.sample AND l.t = r.ingested_utc
        LEFT JOIN samples s ON s.sample = r.sample
        WHERE EXISTS (SELECT 1 FROM callable c WHERE c.run_id = r.run_id)),
    loci AS (
        SELECT DISTINCT v.grch38_chrom, v.grch38_pos, v.ref, v.alt
        FROM variants v JOIN cohort USING (run_id) WHERE v.filter = 'PASS'),
    site_sample AS (
        SELECT l.grch38_chrom, l.grch38_pos, l.ref, l.alt, co.run_id,
               CASE
                 WHEN l.grch38_chrom = 'chrX' THEN CASE co.sex WHEN 'XX' THEN 2 WHEN 'XY' THEN
                      CASE WHEN l.grch38_pos BETWEEN 10001 AND 2781479
                             OR l.grch38_pos BETWEEN 155701383 AND 156030895 THEN 2 ELSE 1 END END
                 WHEN l.grch38_chrom = 'chrY' THEN CASE co.sex WHEN 'XX' THEN 0 WHEN 'XY' THEN
                      CASE WHEN l.grch38_pos BETWEEN 10001 AND 2781479
                             OR l.grch38_pos BETWEEN 56887903 AND 57217415 THEN 0 ELSE 1 END END
                 WHEN l.grch38_chrom = 'chrM' THEN 1
                 ELSE 2
               END AS ploidy,
               EXISTS (SELECT 1 FROM callable cb WHERE cb.run_id = co.run_id AND cb.grch38_chrom = l.grch38_chrom
                         AND l.grch38_pos BETWEEN cb.start AND cb.end) AS covered
        FROM loci l CROSS JOIN cohort co),
    gt AS (
        SELECT ss.*, v.gt, v.alt_count, v.ad_ref, v.ad_alt,
               CASE
                 WHEN NOT ss.covered OR ss.ploidy IS NULL THEN NULL
                 WHEN ss.ploidy = 0 THEN 0
                 WHEN v.alt_count IS NULL THEN 0
                 WHEN ss.ploidy = 1 AND v.alt_count = 1 AND v.gt GLOB '*[/|]*' THEN NULL
                 WHEN ss.ploidy = 1 THEN MIN(v.alt_count, 1)
                 ELSE v.alt_count
               END AS alleles
        FROM site_sample ss LEFT JOIN variants v
          ON v.run_id = ss.run_id AND v.grch38_chrom = ss.grch38_chrom AND v.grch38_pos = ss.grch38_pos
         AND v.ref = ss.ref AND v.alt = ss.alt AND v.filter = 'PASS')
    SELECT grch38_chrom, grch38_pos, ref, alt,
           SUM(alleles) AS ac,
           SUM(CASE WHEN alleles IS NOT NULL THEN ploidy END) AS an,
           ROUND(1.0 * SUM(alleles) / SUM(CASE WHEN alleles IS NOT NULL THEN ploidy END), 4) AS af,
           SUM(alleles IS NULL AND COALESCE(ploidy, 1) != 0) AS n_unknown,
           SUM(ploidy = 2 AND alleles = 2) AS n_hom_alt,
           SUM(ploidy = 2 AND alleles = 1) AS n_het,
           SUM(ploidy = 1 AND alleles = 1) AS n_hemi_alt,
           SUM(ploidy = 1 AND covered AND alt_count = 1 AND gt GLOB '*[/|]*') AS n_het_haploid,
           ROUND(AVG(CASE WHEN ploidy = 2 AND alleles = 1 AND ad_ref + ad_alt > 0
                          THEN 1.0 * ad_alt / (ad_ref + ad_alt) END), 3) AS ab_mean
    FROM gt
    GROUP BY grch38_chrom, grch38_pos, ref, alt
    HAVING SUM(alleles) > 0;
"""

CONTIG_RE = re.compile(r"^(?P<chrom>[^_]+)_(?P<start>\d+)_(?P<end>\d+)$")


def to_grch38(contig, pos):
    """Mini-contig 'chr20_10000001_12000000' position -> (chr20, GRCh38 position)."""
    m = CONTIG_RE.match(contig)
    if not m:
        return contig, pos
    return m.group("chrom"), pos + int(m.group("start")) - 1


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_vcf(path):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            gt = fmt.get("GT", ".")
            ad = [int(x) if x.isdigit() else None for x in fmt.get("AD", "").split(",")] if fmt.get("AD") else []
            dp = fmt.get("DP")
            for i, alt in enumerate(f[4].split(",")):
                allele = str(i + 1)
                yield {
                    "contig": f[0],
                    "pos": int(f[1]),
                    "ref": f[3],
                    "alt": alt,
                    "qual": float(f[5]) if f[5] != "." else None,
                    "filter": f[6],
                    "gt": gt,
                    "alt_count": sum(1 for a in re.split(r"[/|]", gt) if a == allele),
                    "dp": int(dp) if dp and dp.isdigit() else None,
                    "ad_ref": ad[0] if ad else None,
                    "ad_alt": ad[i + 1] if len(ad) > i + 1 else None,
                }


def callable_intervals(path, gq_min=20):
    """Confident intervals of a gVCF on GRCh38: [(chrom, start, end)], merged, 1-based inclusive.

    A block or a call counts when its genotype is complete and GQ >= gq_min."""
    raw = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            gq, gt = fmt.get("GQ", "."), fmt.get("GT", ".")
            if not gq.isdigit() or int(gq) < gq_min or "." in gt:
                continue
            m = re.search(r"(?:^|;)END=(\d+)", f[7])
            start = int(f[1])
            end = int(m.group(1)) if m else start + len(f[3]) - 1
            raw.append((f[0], start, end))
    raw.sort()
    merged = []
    for contig, start, end in raw:
        if merged and merged[-1][0] == contig and start <= merged[-1][2] + 1:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([contig, start, end])
    out = []
    for contig, start, end in merged:
        chrom, s = to_grch38(contig, start)
        out.append((chrom, s, s + (end - start)))
    return out


def _ci(row, key):
    """(lo, hi) of an interval field; (None, None) when it is missing."""
    value = row.get(key) or (None, None)
    return value[0], value[1]


# Placeholder lists are generated from fixed column counts, never from input.
INSERT_BENCHMARK = "INSERT OR REPLACE INTO benchmark VALUES (" + ",".join("?" * 18) + ")"  # noqa: S608 - fixed placeholders
INSERT_VARIANT = "INSERT OR REPLACE INTO variants VALUES (" + ",".join("?" * 13) + ")"  # noqa: S608 - fixed placeholders


def connect(path):
    con = sqlite3.connect(path)
    con.executescript(SCHEMA)
    return con


def ingest(con, run_dir, label=None, gvcf=None, gq_min=20, sex=None):
    report_path = next(
        (os.path.join(run_dir, f) for f in sorted(os.listdir(run_dir)) if f.endswith(".report.json")), None
    )
    if not report_path:
        raise SystemExit("no *.report.json in %s" % run_dir)
    with open(report_path, encoding="utf-8") as fh:
        rep = json.load(fh)
    sample = rep["sample"]
    vcf = os.path.join(run_dir, "%s.vcf.gz" % sample)
    run_id = label or os.path.basename(os.path.normpath(run_dir))
    with con:  # one transaction: a run is either fully in the database or not at all
        con.execute("DELETE FROM runs WHERE run_id = ?", (run_id,))
        con.execute(
            "INSERT INTO runs VALUES (?,?,?,?,?,?,?,?)",
            (
                run_id,
                sample,
                os.path.abspath(run_dir),
                time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                rep.get("threads"),
                rep.get("mpileup_profile"),
                sha256(vcf),
                None if rep.get("qc_pass") is None else int(rep["qc_pass"]),
            ),
        )
        con.executemany(
            "INSERT INTO step_metrics VALUES (?,?,?,?,?,?,?,?,?)",
            [
                (
                    run_id,
                    s["step"],
                    s["wall_s"],
                    s["user_s"] + s["sys_s"],
                    s.get("cpu_pct"),
                    s.get("threads"),
                    s["peak_rss_mb"],
                    s["max_rss_mb"],
                    s.get("suggested_mem_mb"),
                )
                for s in rep.get("steps", [])
            ],
        )
        rows = []
        for truth, b in rep.get("benchmark", {}).items():
            for r in b["summary"] + b["strata"]:
                rows.append(
                    (
                        run_id,
                        truth,
                        r["type"],
                        r["filter"],
                        r["subset"],
                        r["truth_total"],
                        r["tp"],
                        r["fn"],
                        r["fp"],
                        r["recall"],
                        *_ci(r, "recall_ci"),
                        r["precision"],
                        *_ci(r, "precision_ci"),
                        r["f1"],
                        *_ci(r, "f1_ci"),
                    )
                )
        con.executemany(INSERT_BENCHMARK, rows)
        variants = []
        for v in iter_vcf(vcf):
            chrom, pos = to_grch38(v["contig"], v["pos"])
            variants.append(
                (
                    run_id,
                    sample,
                    chrom,
                    pos,
                    v["ref"],
                    v["alt"],
                    v["qual"],
                    v["filter"],
                    v["gt"],
                    v["alt_count"],
                    v["dp"],
                    v["ad_ref"],
                    v["ad_alt"],
                )
            )
        con.executemany(INSERT_VARIANT, variants)
        if gvcf:
            con.executemany(
                "INSERT INTO callable VALUES (?,?,?,?,?)",
                [(run_id, c, s_, e, gq_min) for c, s_, e in callable_intervals(gvcf, gq_min)],
            )
        if sex:
            con.execute("INSERT OR REPLACE INTO samples VALUES (?,?)", (sample, sex))
    return run_id, len(variants)


def hwe_exact(n_het, n_hom1, n_hom2):
    """Exact test of Hardy-Weinberg equilibrium for one biallelic site (Wigginton et al., 2005).

    Probabilities of every heterozygote count with the same allele counts are built by the
    recurrence from the most likely count; the p-value sums those no more likely than observed."""
    n = n_het + n_hom1 + n_hom2
    rare = 2 * min(n_hom1, n_hom2) + n_het
    if n == 0 or rare == 0:
        return 1.0
    probs = [0.0] * (rare + 1)
    mid = rare * (2 * n - rare) // (2 * n)
    if (mid % 2) != (rare % 2):
        mid += 1
    probs[mid] = 1.0
    hets, hom_r = mid, (rare - mid) // 2
    hom_c = n - hets - hom_r
    while hets >= 2:
        probs[hets - 2] = probs[hets] * hets * (hets - 1) / (4.0 * (hom_r + 1) * (hom_c + 1))
        hets, hom_r, hom_c = hets - 2, hom_r + 1, hom_c + 1
    hets, hom_r = mid, (rare - mid) // 2
    hom_c = n - hets - hom_r
    while hets <= rare - 2:
        probs[hets + 2] = probs[hets] * 4.0 * hom_r * hom_c / ((hets + 2.0) * (hets + 1.0))
        hets, hom_r, hom_c = hets + 2, hom_r - 1, hom_c - 1
    target = probs[n_het]
    p = sum(x for x in probs if x <= target * (1 + 1e-9)) / sum(probs)
    return min(1.0, p)


QC_SQL = """
SELECT grch38_chrom, grch38_pos, ref, alt, ac, an, af, n_het, n_hom_alt, ab_mean
FROM v_allele_frequency_callable
WHERE grch38_chrom NOT IN ('chrX', 'chrY', 'chrM') AND an > 0
ORDER BY grch38_chrom, grch38_pos, ref, alt
"""


def variant_qc(con, min_inbreeding=-0.3, min_hwe_p=1e-6, ab_range=(0.2, 0.8)):
    """Cohort filters of a frequency database for every autosomal site of v_allele_frequency_callable.

    Inbreeding coefficient F = 1 - observed / expected heterozygosity (gnomAD drops sites with
    F < -0.3: excess heterozygotes point to a collapsed duplication or a systematic artefact),
    the exact Hardy-Weinberg test, and the mean ALT fraction of reads in heterozygotes.
    Returns one dict per site with a `flags` list."""
    out = []
    for chrom, pos, ref, alt, ac, an, af, n_het, n_hom_alt, ab in con.execute(QC_SQL):
        n = an // 2
        n_hom_ref = n - n_het - n_hom_alt
        p = ac / an
        het_exp = 2 * p * (1 - p)
        f = 1 - (n_het / n) / het_exp if het_exp > 0 else None
        hwe_p = hwe_exact(n_het, n_hom_ref, n_hom_alt)
        flags = []
        if f is not None and f < min_inbreeding:
            flags.append("excess_het")
        if hwe_p < min_hwe_p:
            flags.append("hwe")
        if ab is not None and not ab_range[0] <= ab <= ab_range[1]:
            flags.append("allele_balance")
        out.append(
            {
                "grch38_chrom": chrom,
                "grch38_pos": pos,
                "ref": ref,
                "alt": alt,
                "ac": ac,
                "an": an,
                "af": af,
                "n_het": n_het,
                "n_hom_alt": n_hom_alt,
                "n_hom_ref": n_hom_ref,
                "inbreeding_coeff": None if f is None else round(f, 3),
                "hwe_p": hwe_p,
                "ab_mean": ab,
                "flags": flags,
            }
        )
    return out


def print_rows(cur):
    cols = [d[0] for d in cur.description]
    rows = cur.fetchall()
    widths = [
        max(len(str(c)), *(len("" if r[i] is None else str(r[i])) for r in rows)) if rows else len(str(c))
        for i, c in enumerate(cols)
    ]
    print("  ".join(str(c).ljust(w) for c, w in zip(cols, widths)))
    print("  ".join("-" * w for w in widths))
    for r in rows:
        print("  ".join(("" if v is None else str(v)).ljust(w) for v, w in zip(r, widths)))


SUMMARY_SQL = """
SELECT r.run_id, r.threads, COALESCE(NULLIF(r.mpileup_profile, ''), 'default') AS profile,
       substr(r.vcf_sha256, 1, 12) AS vcf_sha256,
       b.truth, b.type, b.f1, b.f1_lo, b.f1_hi, b.fp, b.fn
FROM runs r JOIN v_benchmark_pass b USING (run_id)
ORDER BY b.truth, b.type, r.run_id
"""


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--db", default=os.environ.get("RESULTS_DB", "results/results.sqlite"))
    sub = p.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("ingest", help="add or replace a run directory")
    i.add_argument("run_dir", nargs="+")
    i.add_argument("--label", help="run id (default: directory name); only with one run_dir")
    i.add_argument("--gvcf", help="gVCF of the sample: confident intervals for v_allele_frequency_callable")
    i.add_argument("--gq-min", type=int, default=20, help="GQ that makes a gVCF position confident")
    i.add_argument("--sex", choices=("XX", "XY"), help="karyotypic sex: ploidy of chrX and chrY in the frequencies")
    sub.add_parser("summary", help="benchmark of all runs side by side")
    c = sub.add_parser("qc", help="cohort filters per site: allele balance, inbreeding coefficient, HWE")
    c.add_argument("--min-inbreeding", type=float, default=-0.3, help="flag sites with F below this")
    c.add_argument("--min-hwe-p", type=float, default=1e-6, help="flag sites with an HWE p-value below this")
    c.add_argument("--flagged", action="store_true", help="print only flagged sites")
    q = sub.add_parser("query", help="run SQL and print the result")
    q.add_argument("sql")
    a = p.parse_args(argv)

    os.makedirs(os.path.dirname(os.path.abspath(a.db)), exist_ok=True)
    con = connect(a.db)
    if a.cmd == "ingest":
        if (a.label or a.gvcf or a.sex) and len(a.run_dir) > 1:
            p.error("--label, --gvcf and --sex need exactly one run_dir")
        for d in a.run_dir:
            run_id, n = ingest(con, d, a.label, a.gvcf, a.gq_min, a.sex)
            print("ingested %s: %d variant alleles -> %s" % (run_id, n, a.db))
    elif a.cmd == "summary":
        print_rows(con.execute(SUMMARY_SQL))
    elif a.cmd == "qc":
        rows = variant_qc(con, a.min_inbreeding, a.min_hwe_p)
        cols = ("grch38_chrom", "grch38_pos", "ref", "alt", "af", "n_het", "n_hom_alt", "n_hom_ref")
        print("\t".join(cols + ("inbreeding_coeff", "hwe_p", "ab_mean", "flags")))
        for r in rows:
            if a.flagged and not r["flags"]:
                continue
            values = [r[k] for k in cols] + [r["inbreeding_coeff"], "%.3g" % r["hwe_p"], r["ab_mean"]]
            print("\t".join("" if v is None else str(v) for v in values) + "\t" + ",".join(r["flags"]))
        print("sites: %d, flagged: %d" % (len(rows), sum(1 for r in rows if r["flags"])), file=sys.stderr)
    else:
        print_rows(con.execute(a.sql))
    con.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
