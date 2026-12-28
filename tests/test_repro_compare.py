"""Two verified hosts still need scientific comparison before combined reporting."""
import hashlib
from pathlib import Path

import pytest

from liverbio_suite.repro import comparison, replay, submission
from liverbio_suite.repro.files import digest, encode


def test_numerical_check_preserves_direction_identifiers_and_decisions(tmp_path):
    left = tmp_path / "left.csv"
    right = tmp_path / "right.csv"
    header = "gene,logFC,P.Value,adj.P.Val,group2\n"
    left.write_text(header + "001,1,0.01,0.04999999999,D\nA,-1e-14,1e-20,2e-20,D\n")
    right.write_text(header + "A,-1e-14,1e-20,2e-20,D\n001,1.00000000001,0.01,0.04999999999,D\n")
    result = comparison.compare_table("differential.csv", left, right)
    assert result["matched"] and result["rows"] == 2
    assert 0 < result["max_abs"] < 1e-9
    for old, value in [("001,", "1,"), ("2e-20", "3e-20"), ("-1e-14", "1e-14"),
                       ("0.04999999999", "0.05000000001"), (",D\n", ",X\n"), ("0.01,", "nan,")]:
        right.write_text(left.read_text().replace(old, value))
        assert not comparison.compare_table("differential.csv", left, right)["matched"]


@pytest.mark.parametrize("bad", ["sample_order", "group", "missing", "duplicate"])
def test_sample_order_and_design_are_exact(tmp_path, bad):
    left, right = tmp_path / "a.csv", tmp_path / "b.csv"
    header = "sample_id,group,groupreference,groupcase\n"
    rows = ["001,H,1,0\n", "002,D,0,1\n"]
    left.write_text(header + "".join(rows))
    variants = {"sample_order": rows[::-1], "group": [rows[0], "002,H,0,1\n"],
                "missing": rows[:1], "duplicate": [rows[0]] * 2}
    right.write_text(header + "".join(variants[bad]))
    assert not comparison.compare_table("differential.csv.design.csv", left, right)["matched"]


def test_coordinate_comparison_does_not_accept_disappearing_samples():
    xyz = {"pca": {"scores": [[-1., 1.5], [3., 2.5]]}, "genes": ["abc", "abcd"]}
    a = {"pca": {"scores": [[-1., 1.5], [3.00000000002, 2.5]]}, "genes": ["abc", "abcd"]}
    assert comparison.match_json(xyz, a)
    assert not comparison.match_json(xyz, {**a, "genes": ["abcd", "abc"]})
    assert not comparison.match_json(xyz, {**a, "pca": {"scores": [[-1., 1.5]]}})
    assert not comparison.match_json({"hits": 1}, {"hits": True})
    assert not comparison.match_json({"n": None}, {"n": 0})


def fake_run(path: Path, *, code=b"reviewed\n", key="e"*64):
    path.mkdir()
    hashes = {}
    for r in ["run-1", "run-2"]:
        folder = path / r / "results"
        folder.mkdir(parents=True)
        (folder / "differential.csv").write_text("gene,logFC,P.Value,adj.P.Val,group2\nA,1,0.1,0.1,D\n")
        hashes["differential.csv"] = digest(folder / "differential.csv")
    (path / "source_hashes.json").write_bytes(encode({"script.py": hashlib.sha256(code).hexdigest()}))
    pack = submission.write_package(folder, path / "review.zip", {}, {"methods.md": b"Methods"})
    report = {"state": "verified", "matched": True, "environment": {"matched": True, "platform": "test", "python_lock": "a"*64, "renv_lock": "b"*64},
              "seed": 1, "profile": "bulk", "snapshot_sha256": key, "sha256": hashes,
              "code_sha256": digest(path / "source_hashes.json"), "review_sha256": pack,
              "artifacts": 1, "missing": [], "changed": []}
    (path / "replay.json").write_bytes(encode(report))
    return path, digest(path / "replay.json")


def test_run_check_requires_authenticated_reports_and_all_results(tmp_path, monkeypatch):
    monkeypatch.setattr(replay, "required", lambda profile: ["differential.csv"])
    left = fake_run(tmp_path / "one")
    right = fake_run(tmp_path / "two")
    assert comparison.check_run(*left)["matched"]
    assert comparison.compare_runs(*left, *right)["byte_identical"]
    with pytest.raises(ValueError):
        comparison.compare_runs(*left, *left)
    with pytest.raises(ValueError, match="report"):
        comparison.check_run(right[0], "a"*64)
    for name, args in (("code", {"code": b"other"}), ("snapshot", {"key": "a"*64})):
        with pytest.raises(ValueError):
            comparison.compare_runs(*left, *fake_run(tmp_path / name, **args))
    for i, name in enumerate(["source_hashes.json", "review.zip", "run-1/results/differential.csv",
                              "run-2/results/differential.csv"]):
        case = fake_run(tmp_path / f"case_{i}")
        (case[0] / name).write_text("replaced")
        with pytest.raises(ValueError):
            comparison.check_run(*case)


@pytest.mark.parametrize("changed", ["image", "r", "python", "numeric_match"])
def test_visual_review_and_environment_mismatch_do_not_pass(monkeypatch, tmp_path, changed):
    from copy import deepcopy

    left, right = tmp_path / "one", tmp_path / "two"
    left.mkdir()
    right.mkdir()
    r = {"profile": "bulk", "code_sha256": "c"*64, "snapshot_sha256": "d"*64, "artifacts": 1,
         "seed": 42, "environment": {"platform": "linux-x86_64", "python_lock": "1"*64, "renv_lock": "2"*64},
         "sha256": {"figures/A_pca.png": "3"*64}}
    s = deepcopy(r)
    if changed == "image":
        s["sha256"]["figures/A_pca.png"] = "4"*64
    elif changed == "r":
        s["environment"]["renv_lock"] = "5"*64
    elif changed == "python":
        s["environment"]["python_lock"] = "5"*64
    else:
        s["environment"].update(platform="windows-amd64", python_lock="5"*64)
    monkeypatch.setattr(comparison, "check_run", lambda path, key: r if path == left else s)
    result = comparison.compare_runs(left, "a"*64, right, "b"*64)
    assert result["matched"] == (changed == "numeric_match")
    assert result["numeric_match"]
    assert result["environment_compatible"] == (changed not in ("python", "r"))
    assert result["visual_review_required"] == (changed == "image")
