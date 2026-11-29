#!/usr/bin/env python3
"""Проверка пакета происхождения прогона (CWLProv, cwltool --provenance DIR).

    python3 scripts/check_provenance.py results/prov/hg003 \\
        --expect data/hg003/reads/HG003_R1.fastq.gz --expect results/hg003/HG003.vcf.gz [--md OUT.md]

Пакет — BagIt: каждый файл данных лежит под своим SHA-1, а manifest-sha1.txt и
tagmanifest-sha256.txt перечисляют контрольные суммы всех файлов. Проверяется, что:
  * все суммы из обоих манифестов совпадают с файлами;
  * в пакете есть описание прогона: packed.cwl, primary-job.json, primary-output.json и PROV;
  * каждый файл из --expect (входы и выходы прогона) лежит в пакете байт в байт.
Код выхода 1, если хоть что-то не так.
"""

import argparse
import hashlib
import json
import os
import sys

REQUIRED = (
    "bagit.txt",
    "workflow/packed.cwl",
    "workflow/primary-job.json",
    "workflow/primary-output.json",
    "metadata/provenance/primary.cwlprov.json",
)


def digest(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def manifest(ro, name, algo):
    """[(путь, совпала ли сумма)] по манифесту BagIt."""
    out = []
    path = os.path.join(ro, name)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                value, rel = line.rstrip("\n").split(None, 1)
                full = os.path.join(ro, rel)
                out.append((rel, os.path.exists(full) and digest(full, algo) == value))
    return out


def check(ro, expect=()):
    problems = []
    data = manifest(ro, "manifest-sha1.txt", "sha1")
    tags = manifest(ro, "tagmanifest-sha256.txt", "sha256")
    for name, rows in (("manifest-sha1.txt", data), ("tagmanifest-sha256.txt", tags)):
        if rows is None:
            problems.append("нет %s" % name)
        else:
            problems += ["сумма не совпала: %s" % rel for rel, ok in rows if not ok]
    problems += ["нет %s" % rel for rel in REQUIRED if not os.path.exists(os.path.join(ro, rel))]
    stored = {os.path.basename(rel) for rel, _ in data or []}
    found = {}
    for path in expect:
        sha1 = digest(path, "sha1")
        found[path] = sha1 in stored
        if not found[path]:
            problems.append("нет в пакете: %s (sha1 %s)" % (path, sha1))
    steps = 0
    prov = os.path.join(ro, "metadata/provenance/primary.cwlprov.json")
    if os.path.exists(prov):
        with open(prov, encoding="utf-8") as fh:
            steps = len(json.load(fh).get("activity", {}))
    size = sum(os.path.getsize(os.path.join(ro, rel)) for rel, _ in data or [])
    return {
        "ro": ro,
        "data_files": len(data or []),
        "data_bytes": size,
        "tag_files": len(tags or []),
        "activities": steps,
        "expected": found,
        "problems": problems,
    }


def render_md(res):
    out = ["# Пакет происхождения прогона (CWLProv)", ""]
    out.append(
        "Пакет `%s`: %d файлов данных (%.1f МБ) и %d служебных, контрольные суммы проверены; "
        "в описании PROV %d действий (прогон и его шаги)."
        % (res["ro"], res["data_files"], res["data_bytes"] / 1e6, res["tag_files"], res["activities"])
    )
    if res["expected"]:
        out += ["", "| файл прогона | лежит в пакете байт в байт |", "|---|---|"]
        out += ["| `%s` | %s |" % (p, "да" if ok else "**нет**") for p, ok in res["expected"].items()]
    out += ["", "Итог: %s." % ("пакет цел" if not res["problems"] else "**%s**" % "; ".join(res["problems"]))]
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("ro")
    p.add_argument("--expect", action="append", default=[], help="файл, который должен лежать в пакете")
    p.add_argument("--md")
    a = p.parse_args(argv)
    res = check(a.ro, a.expect)
    md = render_md(res)
    if a.md:
        with open(a.md, "w", encoding="utf-8") as fh:
            fh.write(md)
    sys.stdout.write(md)
    return 1 if res["problems"] else 0


if __name__ == "__main__":
    sys.exit(main())
