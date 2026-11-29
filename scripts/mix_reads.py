#!/usr/bin/env python3
"""Смесь пар ридов двух образцов в заданной доле: модель примеси чужой ДНК (контаминации).

    python3 scripts/mix_reads.py \\
        --main data/hg003/reads/HG003_R1.fastq.gz data/hg003/reads/HG003_R2.fastq.gz \\
        --other data/hg004/reads/HG004_R1.fastq.gz data/hg004/reads/HG004_R2.fastq.gz \\
        --fraction 0.02 --out data/mix/HG003_HG004_0.02 [--prefix HG003] [--seed 20261129]

Пара берётся, если хеш её имени вместе с зерном меньше порога: из основного образца — с
долей 1 - f, из второго — с долей f * N_осн / N_втор, так что общее число пар близко к числу
пар основного образца, а доля пар второго образца близка к f. Генератора случайных чисел нет:
одно и то же зерно даёт одну и ту же смесь, а gzip пишется с mtime = 0, поэтому файлы
совпадают побайтно. В mix.json записаны числа пар и фактическая доля второго образца.
"""

import argparse
import gzip
import hashlib
import json
import os
import sys


def pairs(r1, r2):
    """(имя, запись R1, запись R2) по двум FASTQ; имена пар должны совпадать."""
    with gzip.open(r1, "rt") as f1, gzip.open(r2, "rt") as f2:
        while True:
            a = [f1.readline() for _ in range(4)]
            b = [f2.readline() for _ in range(4)]
            if not a[0] and not b[0]:
                return
            if not a[3] or not b[3]:
                raise SystemExit("mix_reads: truncated FASTQ record in %s / %s" % (r1, r2))
            name = a[0].split()[0][1:]
            if name.endswith("/1"):
                name = name[:-2]
            other = b[0].split()[0][1:]
            if other.endswith("/2"):
                other = other[:-2]
            if name != other:
                raise SystemExit("mix_reads: R1 and R2 out of sync: %s vs %s" % (name, other))
            yield name, "".join(a), "".join(b)


def count_pairs(r1):
    with gzip.open(r1, "rt") as fh:
        return sum(1 for _ in fh) // 4


def uniform(seed, name):
    """Число в [0; 1) из хеша имени пары и зерна."""
    h = hashlib.blake2b(("%d:%s" % (seed, name)).encode(), digest_size=8).digest()
    return int.from_bytes(h, "big") / 2.0**64


def writer(path):
    return gzip.GzipFile(filename="", mode="wb", fileobj=open(path, "wb"), mtime=0, compresslevel=6)


def mix(main, other, fraction, out, prefix="mix", seed=20261129):
    if not 0.0 <= fraction < 1.0:
        raise SystemExit("mix_reads: --fraction must be in [0; 1)")
    n_main, n_other = count_pairs(main[0]), count_pairs(other[0])
    keep_main = 1.0 - fraction
    keep_other = fraction * n_main / n_other
    if keep_other > 1.0:
        raise SystemExit("mix_reads: the second sample has too few pairs for this fraction")
    os.makedirs(out, exist_ok=True)
    paths = [os.path.join(out, "%s_R%d.fastq.gz" % (prefix, i)) for i in (1, 2)]
    w1, w2 = writer(paths[0]), writer(paths[1])
    taken = {}
    try:
        for label, (r1, r2), keep in (("main", main, keep_main), ("other", other, keep_other)):
            n = 0
            for name, a, b in pairs(r1, r2):
                if uniform(seed, name) < keep:
                    w1.write(a.encode())
                    w2.write(b.encode())
                    n += 1
            taken[label] = n
    finally:
        w1.close()
        w2.close()
    total = taken["main"] + taken["other"]
    info = {
        "main": main,
        "other": other,
        "fraction_requested": fraction,
        "seed": seed,
        "pairs_main_input": n_main,
        "pairs_other_input": n_other,
        "pairs_main": taken["main"],
        "pairs_other": taken["other"],
        "fraction": taken["other"] / total if total else 0.0,
        "reads": [os.path.basename(p) for p in paths],
    }
    with open(os.path.join(out, "mix.json"), "w", encoding="utf-8") as fh:
        json.dump(info, fh, indent=1)
        fh.write("\n")
    return info


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--main", nargs=2, required=True, metavar=("R1", "R2"), help="основной образец")
    p.add_argument("--other", nargs=2, required=True, metavar=("R1", "R2"), help="источник примеси")
    p.add_argument("--fraction", type=float, required=True, help="доля пар второго образца")
    p.add_argument("--out", required=True)
    p.add_argument("--prefix", default="mix", help="начало имён файлов: PREFIX_R1.fastq.gz")
    p.add_argument("--seed", type=int, default=20261129)
    a = p.parse_args(argv)
    info = mix(a.main, a.other, a.fraction, a.out, a.prefix, a.seed)
    print(
        "mix_reads: %d + %d pairs, fraction of the second sample %.4f -> %s"
        % (info["pairs_main"], info["pairs_other"], info["fraction"], a.out)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
