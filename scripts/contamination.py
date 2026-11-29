#!/usr/bin/env python3
"""Доля чужой ДНК в образце по генотипам возможных источников примеси (соседей по партии).

    python3 scripts/contamination.py --ref data/ref/ref.fa --bed A.bed [--bed B.bed ...] \\
        --sample HG003+HG004=results/mix/0.02/HG003.vcf.gz,results/mix/0.02/HG003.bam \\
        --candidate HG004=results/hg004/HG004.vcf.gz --candidate HG002=results/run/HG002.vcf.gz \\
        [--expect HG003+HG004=HG004:0.02] [--md OUT.md] [--json OUT.json]

Модель. В позиции SNV, где у образца гомозигота (s = 0 или 2 копии аллеля), а у кандидата
другой генотип (k копий), доля ридов с аллелем при примеси c равна
    f = (1 - c) * s / 2 + c * k / 2,   p = f * (1 - e) + (1 - f) * e,
где e — доля ридов с ошибочным основанием. e оценивается по позициям, где у обоих гомозигота
по аллелю: риды с референсом там — ошибки (или примесь из третьего источника). Доля c ищется
максимумом биномиального правдоподобия на [0; 0,5], 95 % интервал — по профилю правдоподобия
(2 * dlnL = 3,84). Прирост правдоподобия против c = 0 (LR) показывает, какой кандидат вероятнее
всего источник: при истинном источнике LR больше, чем при любом другом.

Генотипы образца берутся из его же вызовов, кандидатов — из их вызовов; учитываются SNV внутри
пересечения --bed, где отсутствие вызова означает референс. Позиции с несколькими аллелями и
позиции ближе 10 п.н. к инделу любого из двоих не учитываются. Риды считает samtools mpileup
(-B -q 20 -Q 20). Кандидат с тем же именем, что у образца до знака «+», не проверяется: это сам
человек. Генотипы кандидата не обязаны быть независимы от образца: формула условна по генотипам,
поэтому родственник-источник оценивается так же, только информативных позиций у него меньше.

--expect NAME=SOURCE:FRACTION[:BASE] задаёт известную добавленную примесь (калибровка на смесях
ридов): источник должен дать наибольший LR, а прирост оценки по нему относительно исходного
образца BASE (у него бывает свой фон) — отличаться от доли не больше чем на четверть доли или на
0,2 п.п. Если ожидание не выполнено, код выхода 1. --threshold (по умолчанию 3 %, как у All of Us
и Genomics England для FREEMIX) только отмечается в отчёте: проходит ли образец порог приёмки.
--report NAME=REPORT.json добавляет к образцу точность его вызовов из отчёта прогона (hap.py).

Контроль ошибок прибора (--control N, по умолчанию 4000): N случайных позиций референса внутри
участка, дальше 10 п.н. от любого варианта любого образца; в каждой считается доля ридов с
транзицией относительно референса (A<->G, C<->T) — с той же заменой, что у большинства SNV.
Если доля ридов с аллелем источника в позициях кандидата много выше этой, это не ошибки прибора.
"""

import argparse
import json
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trio_check import genotype, intersect, load_sample, read_counts  # noqa: E402

from concordance import in_bed, read_bed, read_fasta  # noqa: E402

LR_CRIT = 3.841458820694124  # хи-квадрат с 1 степенью свободы, 95 %
INDEL_GAP = 10
E_DEFAULT = 1e-3
E_MIN = 1e-5
C_MAX = 0.5
THRESHOLD = 0.03
REL_TOL, ABS_TOL = 0.25, 0.002


def snv(key):
    return len(key[2]) == len(key[3]) == 1


def masked_positions(*samples):
    """Позиции с несколькими аллелями и окрестности инделов: {(chrom, pos)}."""
    alleles, masked = {}, set()
    for dosage, _ in samples:
        for key in dosage:
            if snv(key):
                alleles.setdefault(key[:2], set()).add(key[3])
            else:
                for d in range(-INDEL_GAP, len(key[2]) + INDEL_GAP + 1):
                    masked.add((key[0], key[1] + d))
    masked |= {pos for pos, alts in alleles.items() if len(alts) > 1}
    return masked


def site_classes(sample, cand):
    """Информативные позиции [(key, s, k)] и позиции для оценки ошибки [key] по паре образец-кандидат."""
    masked = masked_positions(sample, cand)
    informative, error = [], []
    for key in sorted(set(sample[0]) | set(cand[0])):
        if not snv(key) or key[:2] in masked:
            continue
        s, k = genotype(sample, key), genotype(cand, key)
        if s is None or k is None:
            continue
        if s in (0, 2) and k != s:
            informative.append((key, s, k))
        elif s == k == 2:
            error.append(key)
    return informative, error


def allele_reads(counts, key):
    """(риды с аллелем, риды с референсом) в позиции key."""
    ref, alt = counts.get(key[:2], (0, {}))
    return alt.get(key[3], 0), ref


def loglik(c, data, e):
    """data: [(s, k, риды с аллелем, риды с референсом)]."""
    ll = 0.0
    for s, k, a, r in data:
        f = (1.0 - c) * s / 2.0 + c * k / 2.0
        p = f * (1.0 - e) + (1.0 - f) * e
        ll += a * math.log(p) + r * math.log(1.0 - p)
    return ll


def maximize(fun, lo, hi, tol=1e-7):
    """Максимум вогнутой функции на [lo; hi] золотым сечением."""
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    x1, x2 = b - g * (b - a), a + g * (b - a)
    f1, f2 = fun(x1), fun(x2)
    while b - a > tol:
        if f1 < f2:
            a, x1, f1 = x1, x2, f2
            x2 = a + g * (b - a)
            f2 = fun(x2)
        else:
            b, x2, f2 = x2, x1, f1
            x1 = b - g * (b - a)
            f1 = fun(x1)
    best = (a + b) / 2
    for edge in (lo, hi):  # максимум может лежать на границе
        if fun(edge) >= fun(best):
            best = edge
    return best


def bisect_level(fun, lo, hi, level, tol=1e-7):
    """Точка на [lo; hi], где fun пересекает level (fun монотонна на отрезке)."""
    f_lo = fun(lo) - level
    while hi - lo > tol:
        mid = (lo + hi) / 2
        f_mid = fun(mid) - level
        if (f_mid > 0) == (f_lo > 0):
            lo, f_lo = mid, f_mid
        else:
            hi = mid
    return (lo + hi) / 2


def estimate(data, e):
    """Оценка c, 95 % интервал по профилю правдоподобия и LR против c = 0."""
    if not data:
        return {"estimate": None, "ci": [None, None], "lr": 0.0}

    def fun(c):
        return loglik(c, data, e)

    c = maximize(fun, 0.0, C_MAX)
    top = fun(c)
    level = top - LR_CRIT / 2
    lo = 0.0 if fun(0.0) >= level else bisect_level(fun, 0.0, c, level)
    hi = C_MAX if fun(C_MAX) >= level else bisect_level(fun, c, C_MAX, level)
    return {"estimate": c, "ci": [lo, hi], "lr": 2 * (top - fun(0.0))}


def accuracy(report_path):
    """{эталон: {SNP|INDEL: строка PASS}} из отчёта прогона (make_report.py)."""
    with open(report_path, encoding="utf-8") as fh:
        rep = json.load(fh)
    out = {}
    for truth, bench in rep["benchmark"].items():
        out[truth] = {
            r["type"]: {k: r[k] for k in ("f1", "f1_ci", "recall", "precision", "fn", "fp")}
            for r in bench["summary"]
            if r["filter"] == "PASS"
        }
    return out


TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def control_positions(seqs, region, samples, n, seed=20261129):
    """n случайных позиций внутри region, дальше INDEL_GAP от любого варианта любого из samples."""
    near = set()
    for dosage, unknown in samples:
        for key in dosage:
            near.update((key[0], key[1] + d) for d in range(-INDEL_GAP, len(key[2]) + INDEL_GAP + 1))
        near.update((c, p + d) for c, p in unknown for d in range(-INDEL_GAP, INDEL_GAP + 1))
    chroms = sorted(region) if region else sorted(seqs)
    rng, out, tries = random.Random(seed), set(), 0
    while len(out) < n and tries < 50 * n:
        tries += 1
        chrom = rng.choice(chroms)
        pos = rng.randint(1, len(seqs[chrom]))
        if seqs[chrom][pos - 1] in TRANSITION and (chrom, pos) not in near and in_bed(region, chrom, pos):
            out.add((chrom, pos))
    return out


def control_error(bam, ref_fa, seqs, positions):
    """Доля ридов с транзицией относительно референса в контрольных позициях."""
    counts = read_counts(bam, ref_fa, positions)
    wrong = depth = 0
    for (chrom, pos), (ref, alt) in counts.items():
        wrong += alt.get(TRANSITION[seqs[chrom][pos - 1]], 0)
        depth += ref + sum(alt.values())
    return {
        "positions": len(counts),
        "reads": depth,
        "transition_reads": wrong,
        "rate": wrong / depth if depth else None,
    }


def person(label):
    return label.split("+", 1)[0]


def check_sample(name, vcf_bam, candidates, seqs_path, region, cache):
    sample = load_sample(vcf_bam[0], cache["seqs"], region)
    per_cand, all_sites = {}, set()
    for cname, cand in candidates.items():
        if cname == person(name):
            continue
        informative, error = site_classes(sample, cand)
        per_cand[cname] = (informative, error)
        all_sites |= {k[:2] for k, _, _ in informative} | {k[:2] for k in error}
    counts = read_counts(vcf_bam[1], seqs_path, all_sites)
    out = {"sample": name, "vcf": vcf_bam[0], "bam": vcf_bam[1], "candidates": []}
    for cname, (informative, error) in per_cand.items():
        wrong = total = 0
        for key in error:
            a, r = allele_reads(counts, key)
            wrong += r  # у обоих гомозигота по аллелю: риды с референсом — ошибки
            total += a + r
        e = max(wrong / total, E_MIN) if total else E_DEFAULT
        data = []
        for key, s, k in informative:
            a, r = allele_reads(counts, key)
            if a + r:
                data.append((s, k, a, r))
        res = estimate(data, e)
        res.update(
            {
                "candidate": cname,
                "error_rate": e,
                "error_sites": len(error),
                "sites": len(data),
                "sites_by_genotype": {
                    "%d/%d" % (s, k): sum(1 for x in data if x[0] == s and x[1] == k)
                    for s, k in ((0, 1), (0, 2), (2, 1), (2, 0))
                },
                "reads": sum(x[2] + x[3] for x in data),
            }
        )
        out["candidates"].append(res)
    ranked = sorted(out["candidates"], key=lambda r: -r["lr"])
    out["best"] = ranked[0]["candidate"] if ranked and ranked[0]["lr"] > LR_CRIT else None
    return out


def estimate_for(res, candidate):
    r = next((r for r in res["candidates"] if r["candidate"] == candidate), None)
    return None if r is None else r["estimate"]


def judge(res, expect, base=None):
    """Проверка известной добавленной примеси: (итог, прирост оценки, пояснение)."""
    source, fraction = expect
    est = estimate_for(res, source)
    if est is None:
        return False, None, "кандидат %s не проверялся" % source
    background = estimate_for(base, source) if base else 0.0
    added = est - (background or 0.0)
    tol = max(REL_TOL * fraction, ABS_TOL)
    ok = abs(added - fraction) <= tol and res["best"] == source
    note = (
        "прирост оценки %.3f п.п. (оценка %.3f %%, фон %.3f %%) при добавленной доле %.3f %%, "
        "допуск ±%.3f п.п.; наибольший LR у %s"
        % (
            100 * added,
            100 * est,
            100 * (background or 0.0),
            100 * fraction,
            100 * tol,
            res["best"] or "никого",
        )
    )
    return ok, added, note


def pct(x, d=3):
    return "—" if x is None else ("%." + str(d) + "f") % (100 * x)


def render_md(results):
    out = ["# Оценка примеси чужой ДНК", ""]
    out.append(
        "Доля ридов источника c, 95 % интервал по профилю правдоподобия и прирост правдоподобия против c = 0 (LR) "
        "для каждого образца и каждого кандидата. Позиции: SNV, где у образца гомозигота, а у кандидата другой генотип."
    )
    out += [
        "",
        "| образец | кандидат | позиций | ридов | e, % | c, % [95 % ДИ] | LR | добавлено | прирост оценки | итог |",
    ]
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for res in results:
        for r in sorted(res["candidates"], key=lambda r: r["candidate"]):
            exp = res.get("expected")
            mine = bool(exp) and r["candidate"] == exp["source"]
            out.append(
                "| %s | %s | %d | %d | %s | %s [%s; %s] | %.1f | %s | %s | %s |"
                % (
                    res["sample"],
                    r["candidate"] + (" (наибольший LR)" if r["candidate"] == res["best"] else ""),
                    r["sites"],
                    r["reads"],
                    pct(r["error_rate"], 3),
                    pct(r["estimate"]),
                    pct(r["ci"][0]),
                    pct(r["ci"][1]),
                    r["lr"],
                    "%s %%" % pct(exp["fraction"]) if mine else "—",
                    "%s п.п." % pct(exp["added"]) if mine and exp["added"] is not None else "—",
                    ("да" if exp["ok"] else "**нет**") if mine else "—",
                )
            )
    if results:
        out += [
            "",
            "| образец | наибольшая оценка, %% | порог приёмки %s %% | ошибка прибора в контрольных позициях, %% |"
            % pct(results[0]["threshold"], 0),
        ]
        out.append("|---|---|---|---|")
        for res in results:
            top = max((r["estimate"] or 0.0 for r in res["candidates"]), default=0.0)
            ctl = res.get("control")
            out.append(
                "| %s | %s | %s | %s |"
                % (
                    res["sample"],
                    pct(top),
                    "проходит" if top < res["threshold"] else "**не проходит**",
                    "%s (%d из %d ридов)" % (pct(ctl["rate"], 4), ctl["transition_reads"], ctl["reads"])
                    if ctl
                    else "—",
                )
            )
    acc = [res for res in results if res.get("accuracy")]
    if acc:
        out += [
            "",
            "Точность вызовов (hap.py, PASS):",
            "",
            "| образец | эталон | SNV F1 [95 % ДИ] | инделы F1 [95 % ДИ] |",
        ]
        out.append("|---|---|---|---|")
        for res in acc:
            for truth, rows in sorted(res["accuracy"].items()):
                snp, indel = rows.get("SNP", {}), rows.get("INDEL", {})
                out.append(
                    "| %s | %s | %.4f [%.4f; %.4f] | %.4f [%.4f; %.4f] |"
                    % (res["sample"], truth, snp["f1"], *snp["f1_ci"], indel["f1"], *indel["f1_ci"])
                )
    notes = [(res["sample"], res["expected"]["note"]) for res in results if res.get("expected")]
    if notes:
        out += ["", "Проверка ожиданий:", ""]
        out += ["- %s: %s." % n for n in notes]
    failed = [res["sample"] for res in results if res.get("expected") and not res["expected"]["ok"]]
    if failed:
        out += ["", "**Не совпало с ожиданием:** %s." % ", ".join(failed)]
    return "\n".join(out) + "\n"


def label_pairs(values, what):
    out = {}
    for v in values or []:
        if "=" not in v:
            raise SystemExit("%s: expected NAME=VALUE, got %r" % (what, v))
        name, value = v.split("=", 1)
        out[name] = value
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--ref", required=True)
    p.add_argument("--bed", action="append", help="доверенные участки; берётся пересечение")
    p.add_argument("--sample", action="append", required=True, metavar="NAME=VCF,BAM")
    p.add_argument("--candidate", action="append", required=True, metavar="NAME=VCF")
    p.add_argument("--expect", action="append", metavar="NAME=SOURCE:FRACTION[:BASE]")
    p.add_argument("--threshold", type=float, default=THRESHOLD, help="порог приёмки для отчёта (доля)")
    p.add_argument("--report", action="append", metavar="NAME=REPORT.json", help="отчёт прогона образца")
    p.add_argument("--control", type=int, default=4000, help="контрольных позиций для ошибки прибора (0 — не считать)")
    p.add_argument("--md")
    p.add_argument("--json")
    a = p.parse_args(argv)
    samples = {}
    for name, value in label_pairs(a.sample, "--sample").items():
        parts = value.split(",")
        if len(parts) != 2:
            raise SystemExit("--sample: expected NAME=VCF,BAM, got %r" % value)
        samples[name] = parts
    expect = {}
    for name, value in label_pairs(a.expect, "--expect").items():
        parts = value.split(":")
        if name not in samples or len(parts) not in (2, 3) or (len(parts) == 3 and parts[2] not in samples):
            raise SystemExit("--expect: expected a sample NAME=SOURCE:FRACTION[:BASE], got %s=%s" % (name, value))
        expect[name] = (parts[0], float(parts[1]), parts[2] if len(parts) == 3 else None)
    reports = label_pairs(a.report, "--report")
    seqs = read_fasta(a.ref)
    region = intersect([read_bed(b) for b in a.bed]) if a.bed else None
    candidates = {n: load_sample(v, seqs, region) for n, v in label_pairs(a.candidate, "--candidate").items()}
    cache = {"seqs": seqs}
    controls = control_positions(seqs, region, list(candidates.values()), a.control) if a.control else set()
    results, by_name = [], {}
    for name, vcf_bam in samples.items():
        res = check_sample(name, vcf_bam, candidates, a.ref, region, cache)
        res["threshold"] = a.threshold
        if controls:
            res["control"] = control_error(vcf_bam[1], a.ref, seqs, controls)
        if name in reports:
            res["accuracy"] = accuracy(reports[name])
        results.append(res)
        by_name[name] = res
    for name, (source, fraction, base) in expect.items():
        res = by_name[name]
        ok, added, note = judge(res, (source, fraction), by_name.get(base))
        res["expected"] = {"source": source, "fraction": fraction, "base": base, "ok": ok, "added": added, "note": note}
    md = render_md(results)
    doc = {
        "results": results,
        "failed": [r["sample"] for r in results if r.get("expected") and not r["expected"]["ok"]],
    }
    for path, text in ((a.md, md), (a.json, json.dumps(doc, indent=1, ensure_ascii=False) + "\n")):
        if path:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(text)
    sys.stdout.write(md)
    return 1 if doc["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
