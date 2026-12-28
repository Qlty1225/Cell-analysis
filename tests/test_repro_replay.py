"""Resilience of the replay boundary and local-only review bundle."""
import json
import zipfile

import pytest

from liverbio_suite.repro import demo, replay, submission
from liverbio_suite.repro.files import digest


def test_required_outputs_missing_in_both_trees_must_fail(tmp_path):
    left, right = tmp_path / "one", tmp_path / "two"
    left.mkdir()
    right.mkdir()
    for folder in (left, right):
        (folder / "de.csv").write_text("gene,score\nA,0.5\n")
    assert not replay.compare(left, right, ["de.csv", "main.pdf"])["matched"]
    assert replay.compare(left, right, ["de.csv"])["matched"]
    (right / "de.csv").write_text("gene,score\nA,0.6\n")
    result = replay.compare(left, right, ["de.csv"])
    assert not result["matched"] and result["changed"] == ["de.csv"]
    (left / "de.csv").write_bytes(b"")
    (right / "de.csv").write_bytes(b"")
    assert not replay.compare(left, right, ["de.csv"])["matched"]
    with pytest.raises(ValueError):
        replay.compare(left, right, [])
    with pytest.raises(ValueError):
        replay.compare(left, right, ["../de.csv"])


def test_bulk_code_inventory_covers_python_and_r():
    inventory = replay.code_inventory("bulk")
    for name in ("native.py", "limma_contrasts.R", "bulk.py", "worker.py"):
        assert len(inventory[f"src/liverbio_suite/repro/{name}"]) == 64
    assert "scripts/run_repro.py" in inventory
    assert "reproducibility/renv.lock" in inventory
    assert "src/common/study_design.py" in inventory
    with pytest.raises(ValueError, match="profile"):
        replay.code_inventory("unsupported")


def test_failed_input_verification_does_not_start_workers(tmp_path, monkeypatch):
    source = tmp_path / "inputs"
    source.mkdir()
    monkeypatch.setattr(replay, "_worker", lambda *args: pytest.fail("invalid input ran"))
    with pytest.raises(ValueError):
        replay.run_twice("bulk", source, "0" * 64, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_package_checksums_and_explicit_whitelist(tmp_path):
    outputs = tmp_path / "results"
    outputs.mkdir()
    (outputs / "model.joblib").write_bytes(b"private")
    (outputs / "metadata.csv").write_text("sample_id,condition\nSENSITIVE_SUBJECT,D")
    (outputs / "nested_oof_predictions.csv").write_text("private predictions")
    (outputs / "public.csv").write_text("gene,fdr\nA,0.4\n")
    files = {"supplement/results.csv": "public.csv"}
    text = {"methods.md": b"analysis methods\n", "legends.md": b"legends"}
    target = tmp_path / "package.zip"
    key = submission.write_package(outputs, target, files, text)
    assert submission.verify_package(target, key)["verified_files"] == 3
    other = tmp_path / "other.zip"
    assert submission.write_package(outputs, other, files, text) == key
    with zipfile.ZipFile(target) as bundle:
        assert set(bundle.namelist()) == {*text, *files, "checksums.json"}
        assert b"SENSITIVE" not in b"".join(bundle.read(n) for n in bundle.namelist())
    with zipfile.ZipFile(other, "a") as bundle:
        bundle.writestr("extra.txt", "unverified")
    with pytest.raises(ValueError, match="checksum"):
        submission.verify_package(other, key)
    with pytest.raises(ValueError):
        submission.verify_package(other, digest(other))
    with pytest.raises(ValueError):
        submission.write_package(outputs, tmp_path / "bad.zip", {"ok": "../outside"}, text)


def test_release_does_not_accept_missing_or_modified_evidence(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    with pytest.raises(ValueError):
        submission.write_package(out, tmp_path / "incomplete.zip", {"supplement/results.csv": "a.csv"}, {})
    assert not (tmp_path / "incomplete.zip").exists()
    path = tmp_path / "wrong.zip"
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("checksums.json", json.dumps({"methods.md": "a"*64}))
        z.writestr("methods.md", b"wrong")
    with pytest.raises(ValueError):
        submission.verify_package(path, digest(path))


def test_env_drift_prevents_release(tmp_path, monkeypatch):
    source = tmp_path / "input"
    key = demo.create(source)
    monkeypatch.setattr(replay.environment, "inspect_environment", lambda *args: {"matched": False})
    with pytest.raises(ValueError, match="environment"):
        replay.run_twice("bulk", source, key, tmp_path / "run")
    assert not (tmp_path / "run" / "review.zip").exists()


def test_profiles_do_not_allow_placeholder_outputs():
    bulk = replay.required("bulk")
    assert len([p for p in bulk if p.endswith(".png")]) == 4
    assert {"summary.json", "differential.csv", "pathways.csv", "differential.csv.design.csv"} <= set(bulk)
    assert len(bulk) == len(set(bulk)) == 15
    with pytest.raises(ValueError, match="profile"):
        replay.required("unsupported")
