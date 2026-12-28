"""Executable contracts for documented local use, including on a second host."""
import csv
import json
import os
import subprocess
import sys

import pytest

from liverbio_suite.repro import cli, replay, snapshot
from liverbio_suite.repro.files import ROOT, encode, load


def test_repro_demo_is_stable_and_portable(tmp_path):
    pins = []
    for i, label in enumerate(["one", "two with spaces"]):
        destination = tmp_path / label
        command = [sys.executable, "-B", str(ROOT / "scripts" / "run_repro.py"),
                   "demo", "--output", str(destination)]
        result = subprocess.run(command, cwd=tmp_path, capture_output=True, check=True,
                                env={**os.environ, "PYTHONHASHSEED": str(871 + i)})
        result = json.loads(result.stdout)
        assert result["synthetic"] is True
        key = result["snapshot_sha256"]
        pins.append(key)
        manifest = snapshot.verify(destination, key)
        assert {r["path"] for r in manifest["files"]} == {"protocol.json", "sets.gmt",
                                                           "expression.csv", "metadata.csv"}
        assert all(r["access"] == "redistributable" for r in manifest["files"])
    assert pins[0] == pins[1]
    assert cli.main(["demo", "--output", str(destination)]) == 2
    assert cli.main(["verify", "--snapshot", str(destination), "--sha256", key]) == 0
    restored = tmp_path / "restored"
    assert cli.main(["restore", "--snapshot", str(destination), "--sha256", key,
                     "--output", str(restored)]) == 0
    protocol = load(restored / "protocol.json")
    assert protocol["mode"] == "exploratory" and protocol["input_type"] == "counts"
    from liverbio_suite.repro.bulk import read_inputs
    x, _, _, _, audit = read_inputs(restored, protocol)
    assert x.shape == (64, 24)
    assert audit["status"] == "estimable" and audit["sample_size"]["status"] == "shortfall"
    assert audit["design_columns"] == 4
    plan = tmp_path / "plan.json"
    plan.write_bytes(encode(protocol["study"]))
    assert cli.main(["design", "--study", str(plan)]) == 0
    report = tmp_path / "report.json"
    cmd = ["design", "--study", str(plan), "--metadata", str(restored / "metadata.csv"),
           "--report", str(report)]
    assert cli.main(cmd) == 1
    assert load(report)["independent_units"] == 24
    assert cli.main(cmd) == 2


def test_replay_malformed_protocol_reports_error_without_running(tmp_path, monkeypatch, capsys):
    path = tmp_path / "junk"
    path.write_text("{}", encoding="utf-8")
    recipe = tmp_path / "source.json"
    item = {"path": "expression.csv", "role": "raw", "file": str(path), "release": None,
            "source": "synthetic", "retrieved": None, "access": "local_only"}
    monkeypatch.setattr(replay.environment, "inspect_environment", lambda *args: {"matched": True})
    monkeypatch.setattr(replay, "_worker", lambda *args: pytest.fail("an unvalidated protocol ran"))
    for i, changes in enumerate([{}, {"path": "protocol.json", "role": "raw"},
                                 {"path": "protocol.json", "role": "protocol"}]):
        recipe.write_bytes(encode({"schema": 1, "files": [{**item, **changes}]}))
        folder = tmp_path / f"frozen{i}"
        key = snapshot.freeze(recipe, folder)
        destination = tmp_path / "output"
        assert cli.main(["replay", "--profile", "bulk", "--snapshot", str(folder),
                         "--sha256", key, "--output", str(destination)]) == 2
        assert "protocol" in capsys.readouterr().err and not destination.exists()


def test_design_rejects_duplicate_column_headers(tmp_path):
    rows = tmp_path / "metadata.csv"
    with rows.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["donor_id", "condition", "condition", "site", "unit_source"])
        for i in range(4):
            writer.writerow([i, "case" if i < 2 else "control", "other", "one", "annotated"])
    assert cli.main(["design", "--study", str(ROOT / "reproducibility/example-study.json"),
                     "--metadata", str(rows)]) == 2


def test_unsupported_profile_is_rejected(tmp_path):
    with pytest.raises(SystemExit) as error:
        cli.main(["replay", "--profile", "unknown", "--snapshot", str(tmp_path),
                  "--sha256", "f" * 64, "--output", str(tmp_path / "out")])
    assert error.value.code == 2
    assert not (tmp_path / "out").exists()
