#!/usr/bin/env python3
"""Вызов по одному образцу против совместного генотипирования трио: точность и менделевские ошибки.

    python3 scripts/joint_compare.py --trio results/joint/trio.json \\
        --happy HG002=results/dv/hg002/giab_v4.2.1.summary.csv,results/joint/happy_hg002/giab_v4.2.1.summary.csv \\
        [--happy HG003=...] [--md OUT.md] [--json OUT.json]

--trio — выход scripts/trio_check.py с двумя трио: первое — совместный вызов, второе — вызов
по одному образцу. --happy NAME=SINGLE,JOINT — итоги hap.py (summary.csv) для двух вызовов
одного образца. В таблицу идут строки PASS: SNV и инделы.
"""

import argparse
import csv
import json
import os
import sys


def happy_rows(path):
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for r in rows:
        if r["Filter"] == "PASS" and r["Type"] in ("SNP", "INDEL"):
            out[r["Type"]] = {
                "recall": float(r["METRIC.Recall"]),
                "precision": float(r["METRIC.Precision"]),
                "f1": float(r["METRIC.F1_Score"]),
                "fn": int(r["TRUTH.FN"]),
                "fp": int(r["QUERY.FP"]),
            }
    return out


def trio_summary(tr):
    return {
        "informative": tr["informative"],
        "errors": tr["errors"],
        "rate": tr["rate"],
        "rate_ci": tr["rate_ci"],
        "errors_also_in_truth": tr.get("errors_also_in_truth"),
        "errors_from_calls": tr.get("errors_from_calls"),
    }


def compare(trio, happy):
    joint, single = trio["trios"][:2]
    return {
        "mendel": {"joint": trio_summary(joint), "single": trio_summary(single)},
        "accuracy": {
            name: {"single": happy_rows(paths[0]), "joint": happy_rows(paths[1])} for name, paths in happy.items()
        },
    }


def render_md(res):
    out = ["# Вызов по одному образцу против совместного генотипирования трио", ""]
    out += [
        "| вызов | информативных позиций | менделевских ошибок | доля, % [95 % ДИ] "
        "| из них вызовы расходятся с эталоном |"
    ]
    out.append("|---|---|---|---|---|")
    for label, key in (("по одному образцу (DeepVariant)", "single"), ("совместный (DeepVariant + GLnexus)", "joint")):
        m = res["mendel"][key]
        out.append(
            "| %s | %d | %d | %.3f [%.3f; %.3f] | %s |"
            % (
                label,
                m["informative"],
                m["errors"],
                100 * m["rate"],
                100 * m["rate_ci"][0],
                100 * m["rate_ci"][1],
                "—" if m["errors_from_calls"] is None else m["errors_from_calls"],
            )
        )
    out += ["", "| образец | тип | F1 по одному | F1 совместно | FN по одному / совместно | FP по одному / совместно |"]
    out.append("|---|---|---|---|---|---|")
    for name, acc in sorted(res["accuracy"].items()):
        for vtype in ("SNP", "INDEL"):
            s, j = acc["single"][vtype], acc["joint"][vtype]
            out.append(
                "| %s | %s | %.4f | %.4f | %d / %d | %d / %d |"
                % (name, vtype, s["f1"], j["f1"], s["fn"], j["fn"], s["fp"], j["fp"])
            )
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--trio", required=True)
    p.add_argument("--happy", action="append", default=[], metavar="NAME=SINGLE,JOINT")
    p.add_argument("--md")
    p.add_argument("--json")
    a = p.parse_args(argv)
    with open(a.trio, encoding="utf-8") as fh:
        trio = json.load(fh)
    happy = {}
    for item in a.happy:
        name, _, paths = item.partition("=")
        happy[name] = paths.split(",")
    res = compare(trio, happy)
    md = render_md(res)
    for path, text in ((a.md, md), (a.json, json.dumps(res, indent=1, ensure_ascii=False) + "\n")):
        if path:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(text)
    sys.stdout.write(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
