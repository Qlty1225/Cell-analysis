import json

import pytest

from liverbio_suite.repro import snapshot
from liverbio_suite.repro.files import ROOT, digest, load


def source(tmp_path):
    folder = tmp_path / "original"
    folder.mkdir()
    rows = []
    for name, role in (("counts.csv", "raw"), ("genes.db", "annotation"),
                       ("sets.gmt", "database"), ("analysis.json", "protocol")):
        path = folder / name
        path.write_bytes(role.encode())
        rows.append({"file": name, "path": f"inputs/{name}", "source": "study-1", "role": role,
                     "release": "1.2" if role != "raw" else None, "retrieved": "2026-01-01",
                     "access": "local_only", "sha256": digest(path)})
    recipe = folder / "sources.json"
    recipe.write_text(json.dumps({"schema": 1, "files": rows}), encoding="utf8")
    return recipe


def test_round_trip_is_portable_and_content_addressed(tmp_path):
    recipe = source(tmp_path)
    a, b = tmp_path / "A", tmp_path / "B"
    key = snapshot.freeze(recipe, a)
    assert key == snapshot.freeze(recipe, b)
    assert len(list((a / "objects").iterdir())) == 4
    assert str(tmp_path).encode() not in (a / "manifest.json").read_bytes()
    assert snapshot.verify(a, key)["schema"] == 1
    (recipe.parent / "counts.csv").write_bytes(b"new source")
    with pytest.raises(ValueError, match="checksum"):
        snapshot.freeze(recipe, tmp_path / "invalid")
    assert not (tmp_path / "invalid").exists()
    result = tmp_path / "output"
    snapshot.materialize(a, result, key)
    assert (result / "inputs/counts.csv").read_bytes() == b"raw"
    with pytest.raises(FileExistsError):
        snapshot.materialize(a, result, key)
    with pytest.raises(ValueError):
        snapshot.materialize(a, a / "child", key)
    with pytest.raises(ValueError):
        snapshot.freeze(recipe, ROOT / "forbidden-test-output")


@pytest.mark.parametrize("err", ["object", "meta", "add", "pin", "traversal", "missing"])
def test_evidence_drift_blocks_restore(tmp_path, err):
    recipe = source(tmp_path)
    a = tmp_path / "frozen"
    key = snapshot.freeze(recipe, a)
    first = next((a / "objects").iterdir())
    if err == "object":
        first.write_bytes(b"altered")
    elif err == "meta":
        (a / "manifest.json").write_text("{}")
    elif err == "add":
        (a / "extra").touch()
    elif err == "missing":
        first.unlink()
    elif err == "pin":
        key = "0" * 64
    elif err == "traversal":
        manifest = a / "manifest.json"
        data = load(manifest)
        data["files"][0]["path"] = "../leak"
        manifest.write_text(json.dumps(data), encoding="utf8")
        key = digest(manifest)
    with pytest.raises(ValueError):
        snapshot.materialize(a, tmp_path / "output", key)
    assert not (tmp_path / "output").exists() and not (tmp_path / "leak").exists()


@pytest.mark.parametrize("change", [
    {"path": "a/../b"}, {"path": "C:/bad"}, {"path": "a\\b"}, {"path": "CON.x"},
    {"path": "/bad"}, {"path": "INPUTS/genes.db"}, {"path": "inputs"},
    {"access": "ask"}, {"retrieved": "2025-02-29"}, {"source": "https://x/?key=secret"},
    {"license_key": "not to be archived"}, {"role": "result"}, {"query_file": "absent"}
])
def test_refuse_unsafe_manifest(tmp_path, change):
    recipe = source(tmp_path)
    data = load(recipe)
    data["files"][0].update(change)
    recipe.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        snapshot.freeze(recipe, tmp_path / "invalid")


def test_database_requires_release_and_protocol_reference_must_be_frozen(tmp_path):
    recipe = source(tmp_path)
    data = load(recipe)
    data["files"][2].update(query_file="inputs/analysis.json", release=None)
    recipe.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="release"):
        snapshot.freeze(recipe, tmp_path / "invalid")
    data["files"][2]["release"] = "release-1"
    recipe.write_text(json.dumps(data))
    assert snapshot.freeze(recipe, tmp_path / "ok")
