"""check_provenance on a real cwltool research object; joint_compare on small inputs."""

import json
import os
import shutil
import subprocess
import sys

import check_provenance as cp
import joint_compare as jc
import pytest

TOOL = """cwlVersion: v1.2
class: CommandLineTool
baseCommand: [cat]
inputs:
  f: {type: File, inputBinding: {position: 1}}
stdout: out.txt
outputs:
  o: {type: stdout}
"""


@pytest.fixture(scope="module")
def research_object(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("prov")
    (tmp / "t.cwl").write_text(TOOL)
    (tmp / "in.txt").write_text("hello\n")
    (tmp / "job.yml").write_text("f:\n  class: File\n  location: in.txt\n")
    cwltool = shutil.which("cwltool") or os.path.join(os.path.dirname(sys.executable), "cwltool")
    subprocess.run(
        [
            cwltool,
            "--quiet",
            "--no-container",
            "--outdir",
            str(tmp / "out"),
            "--provenance",
            str(tmp / "ro"),
            "t.cwl",
            "job.yml",
        ],
        cwd=tmp,
        check=True,
        capture_output=True,
    )
    return tmp


def test_intact_research_object_holds_the_input_and_the_output(research_object):
    tmp = research_object
    res = cp.check(str(tmp / "ro"), [str(tmp / "in.txt"), str(tmp / "out" / "out.txt")])
    assert res["problems"] == [] and all(res["expected"].values())
    assert res["data_files"] >= 1 and res["activities"] >= 1
    assert "пакет цел" in cp.render_md(res)


def test_changed_data_and_a_foreign_file_are_reported(research_object, tmp_path):
    ro = tmp_path / "ro"
    shutil.copytree(research_object / "ro", ro)
    data = next(p for p in (ro / "data").rglob("*") if p.is_file())
    data.write_text("changed\n")
    other = tmp_path / "other.txt"
    other.write_text("not in the run\n")
    res = cp.check(str(ro), [str(other)])
    assert any(p.startswith("сумма не совпала") for p in res["problems"])
    assert any(p.startswith("нет в пакете") for p in res["problems"])
    assert cp.main([str(ro)]) == 1


HAPPY_HEADER = (
    "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,"
    "METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score\n"
)


def write_happy(path, snp_f1, indel_f1):
    rows = [
        "SNP,ALL,100,99,1,100,1,0,0,0,0.99,0.99,0,0.5\n",
        "SNP,PASS,100,99,1,100,1,0,0,0,0.99,0.99,0,%s\n" % snp_f1,
        "INDEL,PASS,10,9,1,10,1,0,0,0,0.9,0.9,0,%s\n" % indel_f1,
    ]
    path.write_text(HAPPY_HEADER + "".join(rows))
    return str(path)


def test_joint_compare_reads_both_trios_and_both_hap_py_tables(tmp_path):
    def trio(n, k):
        return {
            "informative": n,
            "errors": k,
            "rate": k / n,
            "rate_ci": [0.0, 0.1],
            "errors_also_in_truth": 1,
            "errors_from_calls": k - 1,
        }

    (tmp_path / "trio.json").write_text(json.dumps({"trios": [trio(1000, 5), trio(1000, 20)]}))
    single = write_happy(tmp_path / "s.csv", 0.99, 0.95)
    joint = write_happy(tmp_path / "j.csv", 0.995, 0.96)
    out = tmp_path / "joint.json"
    assert (
        jc.main(["--trio", str(tmp_path / "trio.json"), "--happy", "S=%s,%s" % (single, joint), "--json", str(out)])
        == 0
    )
    res = json.loads(out.read_text())
    assert res["mendel"]["joint"]["errors"] == 5 and res["mendel"]["single"]["errors"] == 20
    assert res["accuracy"]["S"]["joint"]["SNP"]["f1"] == 0.995 and res["accuracy"]["S"]["single"]["INDEL"]["f1"] == 0.95
