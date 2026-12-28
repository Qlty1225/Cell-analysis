"""The lock must be reinstallable without re-solving the environment."""
import json
import re
from pathlib import Path

import pytest

from liverbio_suite.repro import environment as env

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "reproducibility"


def test_locks_cover_direct_requirements_and_transitive_dependencies():
    for platform in ("linux-x86_64", "windows-amd64"):
        build = env.read_pins(BASE / "python" / "bootstrap.lock")
        assert {"pip", "wheel", "setuptools", "packaging"} <= build.keys()
        analysis = env.read_pins(BASE / "python" / f"{platform}.lock")
        direct = {}
        for file in ("requirements.txt", "requirements_dock.txt"):
            for package, version in re.findall(r"^([\w.-]+)==(\S+)", (ROOT / file).read_text("utf8"), re.MULTILINE):
                direct[env.normalized(package)] = version
        # PLIP 3.0.1 requires the official distribution. Both provide the same Python namespace.
        direct.pop("openbabel-wheel")
        assert direct.items() <= analysis.items()
        assert analysis["openbabel"] == "3.2.1" and "openbabel-wheel" not in analysis
        assert {"numba", "shap", "xgboost-cpu", "lightgbm", "requests", "pyyaml", "scipy",
                "pdbfixer", "posebusters", "mdtraj", "openmm", "threadpoolctl", "six"} <= analysis.keys()
        assert build.items() <= analysis.items()
    desktop = env.read_pins(BASE / "python" / "desktop-windows-amd64.lock")
    assert {"shiboken6", "pyinstaller", "pyside6-essentials"} <= desktop.keys()


@pytest.mark.parametrize("line", [
    "numpy==1", "numpy>=1 --hash=sha256:" + "a"*64, "--index-url https://example.org",
    "pkg==1 --hash=sha256:deadbeef", "-r extra.in", "pip==1; python_version > '3.0'",
    "p-k==1 --hash=sha256:"+"0"*64+"\np_k==1 --hash=sha256:"+"1"*64
])
def test_lock_refuses_ambiguous_or_unhashed_records(tmp_path, line):
    path = tmp_path / "lock"
    path.write_text(line, encoding="utf8")
    with pytest.raises(ValueError):
        env.read_pins(path)


def test_drift_is_not_silently_ignored():
    assert env.differences({"a": "1", "b": "2"}, {"b": "3", "c": "4"}) == {
        "missing": ["a"], "changed": {"b": {"expected": "2", "actual": "3"}}, "extra": ["c"]
    }


def test_renv_records_and_container_are_pinned():
    lock = json.loads((BASE / "renv.lock").read_text(encoding="utf8"))
    assert lock["R"]["Version"] == "4.5.1" and lock["Bioconductor"]["Version"] == "3.22"
    packages = lock["Packages"]
    assert {"GO.db", "org.Hs.eg.db", "org.Mm.eg.db", "AnnotationDbi", "hgu133plus2.db", "illuminaHumanv4.db", "limma", "edgeR", "DESeq2", "clusterProfiler", "WGCNA", "Seurat", "renv", "scDblFinder"} <= packages.keys()
    for name, rec in packages.items():
        assert rec["Package"] == name and rec["Version"]
        assert rec["Source"] in {"Repository", "Bioconductor", "GitHub"}
        if rec["Source"] == "GitHub":
            assert re.fullmatch("[0-9a-f]{40}", rec["RemoteSha"])
        if name.endswith(".db"):
            assert rec["Source"] == "Bioconductor"
    dockerfile = (BASE / "Dockerfile").read_text(encoding="utf8")
    bases = re.findall("^FROM (\\S+)", dockerfile, re.MULTILINE)
    assert bases and all(re.search(r"@sha256:[0-9a-f]{64}$", image) for image in bases)
    assert "linux-x86_64.lock" in dockerfile and "--require-hashes" in dockerfile
    assert "renv.lock" in dockerfile and "USER " in dockerfile


def test_versions_alone_do_not_prove_the_worker_loads(monkeypatch):
    from types import SimpleNamespace

    monkeypatch.setattr(env, "target", lambda: "windows-amd64")
    monkeypatch.setattr(env.platform, "python_version", lambda: env.PYTHON)
    pins = env.read_pins(env.python_lock("python"))
    monkeypatch.setattr(env.metadata, "distributions", lambda: [
        SimpleNamespace(metadata={"Name": name}, version=v) for name, v in pins.items()])
    monkeypatch.setattr(env.subprocess, "run", lambda *a, **kw: SimpleNamespace(returncode=0))
    monkeypatch.setattr(env, "import_failures", lambda profile: ["posebusters"])
    report = env.inspect_environment("python")
    assert not report["matched"] and report["import_failures"] == ["posebusters"]


def test_invalid_cached_archive_stops_before_running_r(tmp_path, monkeypatch):
    monkeypatch.setattr(env, "target", lambda: "windows-amd64")
    rec = env.load(BASE / "r-archives.json")["windows-amd64"][0]
    cache = tmp_path / "archives"
    cache.mkdir()
    (cache / rec["file"]).write_bytes(b"altered")
    with pytest.raises(ValueError, match="checksum"):
        env.restore_r(tmp_path / "library", cache, "replay", True)
    assert not (tmp_path / "library").exists()


def test_apptainer_archive_must_be_checked_before_conversion(tmp_path):
    import os
    import shutil
    import subprocess

    script = BASE / "build_apptainer.sh"
    content = script.read_text("utf8")
    assert content.index("sha256sum") < content.index("apptainer build")
    assert "docker-archive:" in content and "--disable-cache" in content
    if os.name == "nt" or not shutil.which("sh"):
        return
    archive = tmp_path / "image with spaces.tar"
    archive.write_bytes(b"this archive has changed")
    destination = tmp_path / "new output"
    proc = subprocess.run(["sh", str(script), str(archive), "0"*64, str(destination)], capture_output=True, check=False)
    assert proc.returncode != 0 and b"digest" in proc.stderr and not destination.exists()
