"""mix_reads and contamination: deterministic mixtures, the likelihood estimate and its checks."""

import gzip
import json
import random

import contamination as ct
import mix_reads as mr
import pytest


def write_fastq_pair(path_prefix, prefix, n):
    paths = ["%s_R%d.fastq.gz" % (path_prefix, i) for i in (1, 2)]
    for i, path in enumerate(paths, start=1):
        with gzip.open(path, "wt") as fh:
            for j in range(n):
                fh.write("@%s:%d/%d\nACGTACGTAC\n+\nIIIIIIIIII\n" % (prefix, j, i))
    return paths


def test_mixture_is_byte_identical_on_rerun_and_has_the_requested_fraction(tmp_path):
    main = write_fastq_pair(str(tmp_path / "a"), "A", 4000)
    other = write_fastq_pair(str(tmp_path / "b"), "B", 3000)
    one = mr.mix(main, other, 0.1, str(tmp_path / "m1"), prefix="S")
    two = mr.mix(main, other, 0.1, str(tmp_path / "m2"), prefix="S")
    for name in ("S_R1.fastq.gz", "S_R2.fastq.gz"):
        assert (tmp_path / "m1" / name).read_bytes() == (tmp_path / "m2" / name).read_bytes()
    assert one == {**two, "main": one["main"], "other": one["other"]}
    assert one["fraction"] == pytest.approx(0.1, abs=0.02)
    assert one["pairs_main"] + one["pairs_other"] == pytest.approx(4000, abs=150)
    info = json.loads((tmp_path / "m1" / "mix.json").read_text())
    assert info["pairs_other"] == one["pairs_other"]
    # R1 and R2 stay paired: the same names in the same order
    with (
        gzip.open(tmp_path / "m1" / "S_R1.fastq.gz", "rt") as f1,
        gzip.open(tmp_path / "m1" / "S_R2.fastq.gz", "rt") as f2,
    ):
        n1 = [line.split("/")[0] for k, line in enumerate(f1) if k % 4 == 0]
        n2 = [line.split("/")[0] for k, line in enumerate(f2) if k % 4 == 0]
    assert n1 == n2 and len(n1) == one["pairs_main"] + one["pairs_other"]
    # another seed gives another subset
    three = mr.mix(main, other, 0.1, str(tmp_path / "m3"), prefix="S", seed=7)
    assert (tmp_path / "m3" / "S_R1.fastq.gz").read_bytes() != (tmp_path / "m1" / "S_R1.fastq.gz").read_bytes()
    assert three["fraction"] == pytest.approx(0.1, abs=0.02)


def simulate_sites(c, n_sites=3000, depth=35, e=0.002, seed=20261129):
    """Sites where the sample is homozygous and the source differs; reads drawn from the model."""
    rng = random.Random(seed)
    data = []
    for _ in range(n_sites):
        s, k = rng.choice([(0, 1), (0, 2), (2, 1), (2, 0)])
        f = (1 - c) * s / 2 + c * k / 2
        p = f * (1 - e) + (1 - f) * e
        a = sum(rng.random() < p for _ in range(depth))
        data.append((s, k, a, depth - a))
    return data


@pytest.mark.parametrize("c", [0.005, 0.01, 0.02, 0.05])
def test_estimate_recovers_the_fraction_of_simulated_reads(c):
    res = ct.estimate(simulate_sites(c), e=0.002)
    lo, hi = res["ci"]
    assert lo <= res["estimate"] <= hi
    assert lo <= c <= hi
    assert res["estimate"] == pytest.approx(c, rel=0.25)
    assert res["lr"] > ct.LR_CRIT


def test_estimate_of_a_clean_sample_is_near_zero_and_its_interval_starts_at_zero():
    res = ct.estimate(simulate_sites(0.0), e=0.002)
    assert res["ci"][0] == 0.0 and res["estimate"] < 0.002
    assert res["lr"] < ct.LR_CRIT
    assert ct.estimate([], e=0.002) == {"estimate": None, "ci": [None, None], "lr": 0.0}


def test_true_source_has_a_larger_likelihood_ratio_than_another_candidate():
    """Reads are contaminated by A; the genotypes of B agree with A at half of the sites."""
    rng = random.Random(5)
    c, e, depth = 0.02, 0.002, 35
    data_a, data_b = [], []
    for _ in range(3000):
        s = rng.choice((0, 2))
        k_a = rng.choice([k for k in (0, 1, 2) if k != s])
        k_b = k_a if rng.random() < 0.5 else s
        f = (1 - c) * s / 2 + c * k_a / 2
        p = f * (1 - e) + (1 - f) * e
        a = sum(rng.random() < p for _ in range(depth))
        data_a.append((s, k_a, a, depth - a))
        if k_b != s:
            data_b.append((s, k_b, a, depth - a))
    ra, rb = ct.estimate(data_a, e), ct.estimate(data_b, e)
    assert ra["lr"] > rb["lr"]
    assert ra["estimate"] == pytest.approx(c, rel=0.25)


def test_multiallelic_and_near_indel_positions_are_not_used():
    key = ("c", 100, "A", "G")
    sample = ({("c", 200, "C", "T"): 2, ("c", 300, "AT", "A"): 1}, set())
    cand = (
        {
            key: 1,  # informative: sample hom-ref, candidate het
            ("c", 200, "C", "T"): 2,  # both hom-alt: error-rate site
            ("c", 305, "G", "A"): 1,  # within 10 bp of the indel at 300
            ("c", 400, "C", "T"): 1,  # multi-allelic position together with the next one
            ("c", 400, "C", "G"): 1,
        },
        set(),
    )
    informative, error = ct.site_classes(sample, cand)
    assert informative == [(key, 0, 1)]
    assert error == [("c", 200, "C", "T")]
    # a position with an unknown genotype in the sample is skipped
    informative, _ = ct.site_classes(({}, {("c", 100)}), cand)
    assert ("c", 100) not in {k[:2] for k, _, _ in informative}


def test_expectations_check_the_source_and_the_increase_over_the_base_sample():
    def res(best, est, name="S"):
        return {"best": best, "candidates": [{"candidate": name, "estimate": est}, {"candidate": "X", "estimate": 0.0}]}

    assert ct.judge(res("S", 0.021), ("S", 0.02))[0]
    assert not ct.judge(res("S", 0.03), ("S", 0.02))[0]  # outside a quarter of the fraction
    assert not ct.judge(res("X", 0.02), ("S", 0.02))[0]  # another candidate explains the reads better
    assert ct.judge(res("S", 0.0035), ("S", 0.002))[0]  # small fractions: 0.2 p.p. absolute tolerance
    assert not ct.judge(res("S", 0.02), ("Y", 0.02))[0]  # the source was not tested
    # the base sample has its own background: the increase over it is what was added
    base = res("S", 0.006)
    ok, added, _ = ct.judge(res("S", 0.026), ("S", 0.02), base)
    assert ok and added == pytest.approx(0.02)
    assert not ct.judge(res("S", 0.026), ("S", 0.02))[0]  # without the base the background counts as added
    assert ct.person("HG003+HG004_2") == "HG003" and ct.person("HG003") == "HG003"


def test_control_positions_are_reproducible_inside_the_region_and_away_from_variants():
    seqs = {"c": "ACGT" * 500}
    region = {"c": ([100], [1900])}
    sample = ({("c", 1000, "A", "G"): 1, ("c", 1500, "ACG", "A"): 1}, {("c", 700)})
    one = ct.control_positions(seqs, region, [sample], 200, seed=3)
    assert one == ct.control_positions(seqs, region, [sample], 200, seed=3)
    assert len(one) == 200
    for chrom, pos in one:
        assert 100 < pos <= 1900
        assert abs(pos - 1000) > ct.INDEL_GAP and abs(pos - 700) > ct.INDEL_GAP
        assert not (1500 - ct.INDEL_GAP <= pos <= 1503 + ct.INDEL_GAP)
        assert seqs[chrom][pos - 1] in ct.TRANSITION
