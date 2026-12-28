"""Offline Windows package transfers. Fixtures have no external R dependencies."""
import json
import os
import stat
from zipfile import ZipFile, ZipInfo

import pytest

from liverbio_suite.repro.files import ROOT, digest, encode
from reproducibility import portable_r as rt


@pytest.fixture
def library(tmp_path, monkeypatch):
    folder = tmp_path / "donor"
    package = folder / "Demo"
    package.mkdir(parents=True)
    (folder / ".renv").mkdir()
    (folder / ".renv" / "cache").write_text("ignored")
    (folder / "Other").mkdir()
    (folder / "Other" / "extra").touch()
    (package / "DESCRIPTION").write_text(
        "Package: Demo\nVersion: 1.3-3\nRemoteSha: " + "a"*40
        + "\nBuilt: R 4.5.3; x86_64-w64-mingw32; 2026-11-03 12:00 UTC; windows\n"
    )
    (package / "R").mkdir()
    (package / "R" / "Demo.rdb").write_bytes(b"binary payload")
    (package / "empty").touch()
    (tmp_path / "renv.lock").write_bytes(encode({
        "R": {"Version": "4.5.1"}, "Packages": {
            "Demo": {"Package": "Demo", "Version": "1.3-3", "RemoteSha": "a"*40}
        },
    }))
    (tmp_path / "r-roots.txt").write_bytes(b"Demo\n")
    monkeypatch.setattr(rt, "LOCKS", tmp_path)
    monkeypatch.setattr(rt, "_runtime", lambda script: None)
    return folder


def test_round_trip_all_files_are_hashed_and_cache_is_excluded(library, tmp_path):
    archive = tmp_path / "output.zip"
    results = rt.export(library, archive)
    key = results["sha256"]
    assert key == digest(archive)
    assert results["packages"] == 1 and results["files"] == 3
    assert rt.export(library, tmp_path / "second.zip")["sha256"] == key
    with ZipFile(archive) as data:
        assert set(data.namelist()) == {"manifest.json", "Demo/DESCRIPTION", "Demo/R/Demo.rdb", "Demo/empty"}
        assert str(tmp_path).encode() not in data.read("manifest.json")
    restored = tmp_path / "test path" / "new-library"
    result = rt.restore(archive, key, restored)
    assert result["sha256"] == key
    assert (restored / "Demo/R/Demo.rdb").read_bytes() == b"binary payload"
    assert not (restored / ".renv").exists()
    with pytest.raises(FileExistsError):
        rt.export(library, archive)
    with pytest.raises(FileExistsError):
        rt.restore(archive, key, restored)
    with pytest.raises(ValueError):
        rt.restore(archive, key, ROOT / "forbidden")
    with pytest.raises(ValueError):
        rt.export(library, library / "archive.zip")


@pytest.mark.parametrize("old,new", [
    ("Demo", "Faux"), ("1.3-3", "1.3.3"), ("a"*40, "b"*40),
    ("4.5.3", "4.4.2"), ("x86_64-w64-mingw32", "aarch64-linux"), ("windows", "unix"),
])
def test_reject_wrong_installed_package(library, tmp_path, old, new):
    desc = library / "Demo/DESCRIPTION"
    desc.write_text(desc.read_text().replace(old, new))
    with pytest.raises(ValueError):
        rt.export(library, tmp_path / "test.zip")
    assert not (tmp_path / "test.zip").exists()


def test_independent_hash_and_current_lock_are_both_required(library, tmp_path):
    archive = tmp_path / "test.zip"
    key = rt.export(library, archive)["sha256"]
    target = tmp_path / "new"
    with pytest.raises(ValueError, match="archive"):
        rt.restore(archive, "0"*64, target)
    (tmp_path / "r-roots.txt").write_bytes(b"Demo\n\n")
    with pytest.raises(ValueError):
        rt.restore(archive, key, target)
    assert not target.exists()


@pytest.mark.parametrize("change", ["hash", "link", "missing", "extra", "size", "duplicate_case",
                                    "../outside", "Demo/../../outside", "Demo/a:b", "Demo/CON", "Demo/dir\\x"])
def test_no_unsafe_entries_or_partial_publication(library, tmp_path, change):
    archive = tmp_path / "ref.zip"
    rt.export(library, archive)
    with ZipFile(archive) as original:
        data = {k: original.read(k) for k in original.namelist()}
    manifest = json.loads(data["manifest.json"])
    key = "Demo/R/Demo.rdb"
    if change == "hash":
        data[key] = b"x" * len(data[key])
    elif change == "size":
        data[key] += b"x"
    elif change == "missing":
        del data[key]
    elif change == "extra":
        data["Demo/extra"] = b"unexpected"
    elif change != "link":
        name = key.lower().replace("demo/", "Demo/") if change == "duplicate_case" else change
        manifest["files"][name] = manifest["files"][key]
        data[name] = data[key]
        data["manifest.json"] = encode(manifest)
    other = tmp_path / "untrusted.zip"
    with ZipFile(other, "w") as bundle:
        for name, content in data.items():
            info = ZipInfo(name)
            info.external_attr = (stat.S_IFLNK if change == "link" and name == key else stat.S_IFREG) << 16
            bundle.writestr(info, content)
    with pytest.raises(ValueError):
        rt.restore(other, digest(other), tmp_path / "new")
    assert not (tmp_path / "outside").exists() and not (tmp_path / "new").exists()


def test_linked_file_is_rejected_on_export(library, tmp_path):
    try:
        os.link(library / "Demo/empty", library / "Demo/hardlink")
    except OSError:
        pytest.skip("cannot create test hardlink on this filesystem")
    with pytest.raises(ValueError):
        rt.export(library, tmp_path / "link.zip")
