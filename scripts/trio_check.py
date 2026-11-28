#!/usr/bin/env python3
"""Проверка трио и родства по однообразцовым VCF: менделевские ошибки и родство KING.

    python3 scripts/trio_check.py --ref data/ref/ref.fa \\
        --vcf HG002=results/run/HG002.vcf.gz --vcf HG003=results/hg003/HG003.vcf.gz \\
        --vcf HG004=results/hg004/HG004.vcf.gz \\
        --bed data/truth/giab_v4.2.1.bed --bed data/hg003/truth/giab_v4.2.1.bed \\
        --bed data/hg004/truth/giab_v4.2.1.bed --trio HG002,HG003,HG004 \\
        --expect HG002,HG003=parent-offspring --expect HG003,HG004=distant \\
        [--truth HG002=HG002_giab ...] [--md OUT.md] [--json OUT.json]

Что считается:
  * участок — пересечение всех --bed; вариант относится к участку по первому основанию REF,
    как в scripts/concordance.py;
  * записи разбиваются на двуаллельные и нормализуются по референсу (как bcftools norm -m -any);
    у каждого образца для каждого аллеля известно число копий: 0, 1 или 2;
  * отсутствие записи внутри участка — гомозигота по референсу. Поэтому --bed должен описывать
    участки, где отсутствие вызова и значит референс, например доверенные участки эталона GIAB;
  * запись с FILTER не PASS или с неполным GT делает генотип образца в этой позиции неизвестным,
    и позиция пропускается во всех парах и трио с этим образцом;
  * менделевская ошибка: число копий у ребёнка невозможно при генотипах родителей (родитель
    с 0 копий передаёт 0, с 1 — 0 или 1, с 2 — 1). Доля считается среди информативных позиций,
    где аллель есть хотя бы у одного из трёх, с интервалом Уилсона;
  * родство — оценка KING-robust (Manichaikul et al., Bioinformatics 2010):
        phi = (N_het,het - 2 * N_IBS0) / (N_het(i) + N_het(j)),
    N_IBS0 — позиции, где один образец гомозиготен по референсу, а другой по альтернативному аллелю.
    Ожидание: 0,5 у двух файлов одного человека, 0,25 у родителя и ребёнка и у сибсов, около 0
    у неродственных. Вывод о паре: phi > 0,354 — один человек; 0,177 < phi <= 0,354 — первая
    степень (границы KING), из неё родитель и ребёнок, если IBS0 не больше 1 % позиций пары:
    родитель и ребёнок всегда делят аллель, и IBS0 у них возникает только из-за ошибок генотипа;
    phi <= 0,177 — дальние родственники или неродственные;
  * --expect A,B=duplicate|parent-offspring|first-degree|distant: если вывод о паре другой,
    код выхода 1 (first-degree принимает и родителя с ребёнком). Так ловятся перепутанные
    образцы и файлы;
  * --truth CALLS=TRUTH: у каждой менделевской ошибки отмечается, чей вызов расходится со своим
    эталоном (оба — метки из --vcf). Ошибка без расхождений есть и в эталонах трио;
  * --bam NAME=BAM: для каждой менделевской ошибки-SNV считаются риды с альтернативным
    аллелем и глубина у каждого члена трио (samtools mpileup -B -q 20 -Q 20), чтобы ошибку
    можно было проверить по ридам, а не только по вызовам.

На участке в несколько мегабаз доля общего по происхождению генома у дальних родственников
сильно зависит от участка, а у неродственных из одной популяции бывает больше нуля, поэтому
вторая и третья степень здесь не выделяются: для них нужен весь геном.
"""

import argparse
import json
import math
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from concordance import gt_alleles, in_bed, read_bed, read_fasta, read_vcf, split_records  # noqa: E402

Z95 = 1.959963984540054
TRANSMIT = {0: (0,), 1: (0, 1), 2: (1,)}
PHI_DUPLICATE, PHI_FIRST = 0.354, 0.177
IBS0_PARENT_MAX = 0.01
RELATION_RU = {
    "duplicate": "один человек",
    "parent-offspring": "родитель и ребёнок",
    "first-degree": "первая степень, не родитель и ребёнок",
    "distant": "дальние или неродственные",
}


def wilson(k, n, z=Z95):
    """Интервал Уилсона для доли k/n."""
    if n == 0:
        return (None, None)
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


# ----------------------------------------------------------------- участки


def intersect(beds):
    """Пересечение BED в форме read_bed: {chrom: (starts, ends)}, интервалы полуоткрытые."""
    out = None
    for bed in beds:
        if out is None:
            out = {c: list(zip(*v)) for c, v in bed.items()}
            continue
        nxt = {}
        for chrom, a in out.items():
            if chrom not in bed:
                continue
            b = list(zip(*bed[chrom]))
            i = j = 0
            res = []
            while i < len(a) and j < len(b):
                s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
                if s < e:
                    res.append((s, e))
                if a[i][1] < b[j][1]:
                    i += 1
                else:
                    j += 1
            if res:
                nxt[chrom] = res
        out = nxt
    if out is None:
        return None
    return {c: ([s for s, _ in iv], [e for _, e in iv]) for c, iv in out.items()}


def bed_length(bed):
    return 0 if bed is None else sum(e - s for starts, ends in bed.values() for s, e in zip(starts, ends))


# ----------------------------------------------------------------- генотипы


def variant_type(ref, alt):
    if len(ref) == len(alt) == 1:
        return "SNV"
    return "indel" if len(ref) != len(alt) else "other"


def load_sample(path, seqs, region):
    """(dosage, unknown): {(chrom, pos, ref, alt): копии аллеля} для PASS-вызовов с полным GT
    и множество позиций (chrom, pos) с вызовами не PASS или с неполным GT."""
    dosage, unknown = {}, set()
    for rec in read_vcf(path):
        known = rec["filter"] in ("PASS", ".") and gt_alleles(rec["gt"]) is not None
        for pos, ref, alt, gt in split_records(rec, seqs):
            if not in_bed(region, rec["chrom"], pos):
                continue
            if not known:
                unknown.add((rec["chrom"], pos))
                continue
            copies = sum(gt)
            if copies:
                key = (rec["chrom"], pos, ref, alt)
                dosage[key] = max(copies, dosage.get(key, 0))
    return dosage, unknown


def genotype(sample, key):
    """Число копий аллеля или None, если генотип в этой позиции неизвестен."""
    dosage, unknown = sample
    if key[:2] in unknown:
        return None
    return dosage.get(key, 0)


def mendel(child, father, mother):
    """True, если число копий у ребёнка возможно при генотипах родителей."""
    return child in {a + b for a in TRANSMIT[father] for b in TRANSMIT[mother]}


def relation(phi, ibs0, sites):
    """Вывод о паре по phi и доле IBS0 (см. описание модуля)."""
    if phi is None:
        return None
    if phi > PHI_DUPLICATE:
        return "duplicate"
    if phi > PHI_FIRST:
        return "parent-offspring" if ibs0 <= IBS0_PARENT_MAX * sites else "first-degree"
    return "distant"


def as_expected(found, expected):
    return found == expected or (expected == "first-degree" and found == "parent-offspring")


# ----------------------------------------------------------------- расчёт


def check_trio(samples, child, father, mother, truth=None, max_sites=50):
    keys = set(samples[child][0]) | set(samples[father][0]) | set(samples[mother][0])
    by_type, errors, skipped = {}, [], 0
    for key in sorted(keys, key=lambda k: (k[0], k[1], k[2], k[3])):
        g = [genotype(samples[s], key) for s in (child, father, mother)]
        if None in g:
            skipped += 1
            continue
        t = by_type.setdefault(variant_type(key[2], key[3]), {"informative": 0, "errors": 0})
        t["informative"] += 1
        if mendel(*g):
            continue
        t["errors"] += 1
        allowed = {a + b for a in TRANSMIT[g[1]] for b in TRANSMIT[g[2]]}
        site = {
            "chrom": key[0],
            "pos": key[1],
            "ref": key[2],
            "alt": key[3],
            "type": variant_type(key[2], key[3]),
            "child": g[0],
            "father": g[1],
            "mother": g[2],
            "kind": "extra" if g[0] > max(allowed) else "missing",
        }
        if truth:
            off = {}
            for label, d in zip((child, father, mother), g):
                if label in truth:
                    t_d = genotype(samples[truth[label]], key)
                    if t_d is not None and t_d != d:
                        off[label] = {"call": d, "truth": t_d}
            site["vs_truth"] = off
        errors.append(site)
    n = sum(t["informative"] for t in by_type.values())
    k = sum(t["errors"] for t in by_type.values())
    checked = bool(truth) and all(x in truth for x in (child, father, mother))
    for t in by_type.values():
        t["rate"] = t["errors"] / t["informative"] if t["informative"] else None
        t["rate_ci"] = list(wilson(t["errors"], t["informative"]))
    return {
        "child": child,
        "father": father,
        "mother": mother,
        "informative": n,
        "errors": k,
        "rate": k / n if n else None,
        "rate_ci": list(wilson(k, n)),
        "skipped_unknown": skipped,
        "by_type": by_type,
        "error_sites": errors[:max_sites],
        "error_sites_total": len(errors),
        # с эталонами всех троих: ошибки, где каждый вызов совпал со своим эталоном, есть и в эталонах трио
        "errors_also_in_truth": sum(1 for e in errors if not e["vs_truth"]) if checked else None,
        "errors_from_calls": sum(1 for e in errors if e["vs_truth"]) if checked else None,
    }


def kinship(samples, a, b):
    keys = set(samples[a][0]) | set(samples[b][0])
    n = het_a = het_b = het_het = ibs0 = 0
    for key in keys:
        da, db = genotype(samples[a], key), genotype(samples[b], key)
        if da is None or db is None:
            continue
        n += 1
        het_a += da == 1
        het_b += db == 1
        het_het += da == 1 and db == 1
        ibs0 += {da, db} == {0, 2}
    phi = (het_het - 2 * ibs0) / (het_a + het_b) if het_a + het_b else None
    return {
        "a": a,
        "b": b,
        "sites": n,
        "het_a": het_a,
        "het_b": het_b,
        "het_het": het_het,
        "ibs0": ibs0,
        "kinship": phi,
        "ibs0_share": ibs0 / n if n else None,
        "relation": relation(phi, ibs0, n),
    }


# ----------------------------------------------------------------- риды


def pileup_bases(bases):
    """Строка оснований samtools mpileup -> (риды с референсом, {основание: риды})."""
    bases = re.sub(r"\^.", "", bases).replace("$", "")
    ref, alt, i = 0, {}, 0
    while i < len(bases):
        c = bases[i]
        if c in "+-":
            m = re.match(r"\d+", bases[i + 1 :])
            i += 1 + len(m.group(0)) + int(m.group(0))
            continue
        if c in ".,":
            ref += 1
        elif c.upper() in "ACGT":
            alt[c.upper()] = alt.get(c.upper(), 0) + 1
        i += 1
    return ref, alt


def read_counts(bam, ref_fa, sites):
    """{(chrom, pos): (риды с референсом, {основание: риды})} в позициях sites по samtools mpileup."""
    if not sites:
        return {}
    with tempfile.NamedTemporaryFile("w", suffix=".pos", delete=False) as fh:
        for chrom, pos in sorted(sites):
            fh.write("%s\t%d\n" % (chrom, pos))
        positions = fh.name
    try:
        cmd = ["samtools", "mpileup", "-B", "-q", "20", "-Q", "20", "-f", ref_fa, "-l", positions, bam]
        out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    finally:
        os.unlink(positions)
    counts = {}
    for line in out.splitlines():
        f = line.split("\t")
        if (f[0], int(f[1])) in sites:
            counts[(f[0], int(f[1]))] = pileup_bases(f[4])
    return counts


def add_read_counts(trio, bams, ref_fa):
    """Дописывает к SNV-ошибкам трио риды с ALT и глубину у членов трио, у которых есть BAM."""
    snv = {(e["chrom"], e["pos"]) for e in trio["error_sites"] if e["type"] == "SNV"}
    for label in (trio["child"], trio["father"], trio["mother"]):
        if label not in bams:
            continue
        counts = read_counts(bams[label], ref_fa, snv)
        for e in trio["error_sites"]:
            if e["type"] != "SNV":
                continue
            ref, alt = counts.get((e["chrom"], e["pos"]), (0, {}))
            e.setdefault("reads", {})[label] = {"alt": alt.get(e["alt"], 0), "depth": ref + sum(alt.values())}


# ----------------------------------------------------------------- вывод


def fnum(x, d=4):
    return "—" if x is None else ("%." + str(d) + "f") % x


def render_md(res):
    out = ["# Проверка трио и родства", ""]
    out.append(
        "Участок: пересечение доверенных участков, %d п.н.; образцы: %s. Варианты разбиты на двуаллельные "
        "и нормализованы по референсу; отсутствие вызова в участке считается референсом."
        % (res["region_bp"], ", ".join("`%s`" % s for s in res["samples"]))
    )
    for tr in res["trios"]:
        out += ["", "## Трио: ребёнок %s, отец %s, мать %s" % (tr["child"], tr["father"], tr["mother"]), ""]
        out.append("| тип | информативных позиций | менделевских ошибок | доля [95 % ДИ] |")
        out.append("|---|---|---|---|")
        for vtype in sorted(tr["by_type"]):
            t = tr["by_type"][vtype]
            lo, hi = t["rate_ci"]
            out.append(
                "| %s | %d | %d | %s [%s; %s] |"
                % (vtype, t["informative"], t["errors"], fnum(t["rate"]), fnum(lo), fnum(hi))
            )
        lo, hi = tr["rate_ci"]
        out.append(
            "| всего | %d | %d | %s [%s; %s] |"
            % (tr["informative"], tr["errors"], fnum(tr["rate"]), fnum(lo), fnum(hi))
        )
        out.append("")
        out.append(
            "Пропущено позиций с неизвестным генотипом (FILTER не PASS или неполный GT): %d." % tr["skipped_unknown"]
        )
        if tr["errors_also_in_truth"] is not None:
            out.append(
                "Менделевских ошибок: %d. Есть и в эталонах трио (каждый вызов совпал со своим эталоном): %d; "
                "объясняются расхождением вызова с эталоном: %d."
                % (tr["errors"], tr["errors_also_in_truth"], tr["errors_from_calls"])
            )
        if tr["error_sites"]:
            out += [
                "",
                "| позиция | REF>ALT | тип | ребёнок / отец / мать | у ребёнка | расхождение с эталоном "
                "| риды с ALT / глубина: ребёнок, отец, мать |",
            ]
            out.append("|---|---|---|---|---|---|---|")
            for s in tr["error_sites"]:
                vs = s.get("vs_truth")
                note = (
                    "; ".join("%s: вызов %d, эталон %d" % (k, v["call"], v["truth"]) for k, v in sorted(vs.items()))
                    if vs
                    else ("нет" if vs is not None else "не проверялось")
                )
                ref = s["ref"] if len(s["ref"]) <= 12 else s["ref"][:10] + "…"
                alt = s["alt"] if len(s["alt"]) <= 12 else s["alt"][:10] + "…"
                reads = s.get("reads")
                members = (tr["child"], tr["father"], tr["mother"])
                rc = (
                    ", ".join("%d/%d" % (reads[m]["alt"], reads[m]["depth"]) if m in reads else "—" for m in members)
                    if reads
                    else "—"
                )
                out.append(
                    "| %s:%d | %s>%s | %s | %d / %d / %d | %s | %s | %s |"
                    % (
                        s["chrom"],
                        s["pos"],
                        ref,
                        alt,
                        s["type"],
                        s["child"],
                        s["father"],
                        s["mother"],
                        "лишний аллель" if s["kind"] == "extra" else "не хватает аллеля",
                        note,
                        rc,
                    )
                )
            if tr["error_sites_total"] > len(tr["error_sites"]):
                out.append("")
                out.append("Показаны первые %d ошибок из %d." % (len(tr["error_sites"]), tr["error_sites_total"]))
    out += ["", "## Родство (KING-robust)", ""]
    out.append("| пара | позиций | het A / het B | het–het | IBS0 | доля IBS0 | φ | вывод | ожидалось | итог |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for p in res["pairs"]:
        exp = p.get("expected")
        out.append(
            "| %s — %s | %d | %d / %d | %d | %d | %s | %s | %s | %s | %s |"
            % (
                p["a"],
                p["b"],
                p["sites"],
                p["het_a"],
                p["het_b"],
                p["het_het"],
                p["ibs0"],
                "—" if p["ibs0_share"] is None else "%.2f %%" % (100 * p["ibs0_share"]),
                fnum(p["kinship"], 3),
                RELATION_RU.get(p["relation"], "—"),
                RELATION_RU[exp] if exp else "—",
                ("да" if p["ok"] else "**нет**") if exp else "—",
            )
        )
    out += [
        "",
        "φ ожидается 0,5 у двух файлов одного человека, 0,25 у родителя и ребёнка, около 0 у неродственных. "
        "Вывод: φ > 0,354 — один человек; 0,177 < φ ≤ 0,354 — первая степень, из неё родитель и ребёнок при "
        "доле IBS0 не больше 1 %; φ ≤ 0,177 — дальние родственники или неродственные.",
    ]
    if res["failed"]:
        out += ["", "**Не совпало с ожиданием:** %s." % ", ".join(res["failed"])]
    return "\n".join(out) + "\n"


# ----------------------------------------------------------------- CLI


def label_pairs(values, what):
    out = {}
    for v in values or []:
        if "=" not in v:
            raise SystemExit("%s: expected NAME=VALUE, got %r" % (what, v))
        name, value = v.split("=", 1)
        out[name] = value
    return out


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--ref", required=True, help="FASTA референса для разбиения и нормализации вариантов")
    p.add_argument("--vcf", action="append", required=True, metavar="NAME=VCF", help="образец; можно несколько")
    p.add_argument("--bed", action="append", metavar="BED", help="доверенные участки; берётся пересечение всех")
    p.add_argument("--trio", action="append", default=[], metavar="CHILD,FATHER,MOTHER")
    p.add_argument("--truth", action="append", metavar="CALLS=TRUTH", help="эталон образца, обе метки из --vcf")
    p.add_argument("--expect", action="append", metavar="A,B=RELATION", help="ожидаемое родство пары")
    p.add_argument(
        "--bam", action="append", metavar="NAME=BAM", help="BAM образца для подсчёта ридов в позициях ошибок"
    )
    p.add_argument("--max-sites", type=int, default=50, help="сколько менделевских ошибок перечислить")
    p.add_argument("--md")
    p.add_argument("--json")
    return p.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    vcfs = label_pairs(a.vcf, "--vcf")
    truth = label_pairs(a.truth, "--truth")
    bams = label_pairs(a.bam, "--bam")
    expect = {}
    for pair, rel in label_pairs(a.expect, "--expect").items():
        x, y = pair.split(",")
        if rel not in RELATION_RU:
            raise SystemExit("--expect: unknown relation %r (one of %s)" % (rel, ", ".join(RELATION_RU)))
        expect[frozenset((x, y))] = rel
    trios = [t.split(",") for t in a.trio]
    named = set(vcfs)
    wanted = {s for t in trios for s in t} | set(truth) | set(truth.values()) | {s for p in expect for s in p}
    wanted |= set(bams)
    if wanted - named:
        raise SystemExit("labels without --vcf: %s" % ", ".join(sorted(wanted - named)))
    if any(len(t) != 3 for t in trios):
        raise SystemExit("--trio takes CHILD,FATHER,MOTHER")

    seqs = read_fasta(a.ref)
    region = intersect([read_bed(b) for b in a.bed]) if a.bed else None
    samples = {name: load_sample(path, seqs, region) for name, path in vcfs.items()}

    names = list(vcfs)
    pairs, failed = [], []
    for i, x in enumerate(names):
        for y in names[i + 1 :]:
            k = kinship(samples, x, y)
            exp = expect.get(frozenset((x, y)))
            if exp:
                k["expected"] = exp
                k["ok"] = as_expected(k["relation"], exp)
                if not k["ok"]:
                    failed.append("%s — %s" % (x, y))
            pairs.append(k)
    res = {
        "region_bp": bed_length(region),
        "samples": {
            n: {"vcf": vcfs[n], "alleles": len(samples[n][0]), "unknown_positions": len(samples[n][1])} for n in names
        },
        "trios": [check_trio(samples, *t, truth=truth, max_sites=a.max_sites) for t in trios],
        "pairs": pairs,
        "failed": failed,
    }
    for tr in res["trios"]:
        add_read_counts(tr, bams, a.ref)
    md = render_md(res)
    for path, text in ((a.md, md), (a.json, json.dumps(res, indent=1, ensure_ascii=False) + "\n")):
        if path:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(text)
    sys.stdout.write(md)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
