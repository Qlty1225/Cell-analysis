"""Rebuild pinned workers, or compare an active interpreter with the locks."""
from __future__ import annotations

import os
import platform
import re
import subprocess
import sys
import tempfile
from importlib import metadata
from pathlib import Path

from . import r_install
from .files import LOCKS, digest, external, load

PYTHON = "3.11.9"
PLATFORMS = {("Windows", "amd64"): "windows-amd64", ("Linux", "x86_64"): "linux-x86_64"}


def normalized(package: str) -> str:
    return re.sub(r"[-_.]+", "-", package).lower()


def read_pins(path: Path) -> dict[str, str]:
    """Only accept fixed versions with SHA-256, including each transitive dependency."""
    data = {}
    for line in path.read_text("utf-8").replace("\\\n", " ").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        match = re.fullmatch(r"([\w.-]+)==([\w.+-]+)(?:\s+--hash=sha256:[0-9a-f]{64})+", line)
        if not match or normalized(match[1]) in data:
            raise ValueError(f"ambiguous or unpinned dependency in {path.name}")
        data[normalized(match[1])] = match[2]
    if not data:
        raise ValueError(f"empty lock {path.name}")
    return data


def differences(expected, actual):
    return {
        "missing": sorted(expected.keys() - actual.keys()),
        "changed": {k: {"expected": expected[k], "actual": actual[k]}
                    for k in sorted(expected.keys() & actual.keys()) if expected[k] != actual[k]},
        "extra": sorted(actual.keys() - expected.keys()),
    }


def target():
    name = PLATFORMS.get((platform.system(), platform.machine().lower()))
    if not name or sys.maxsize <= 2**32 or platform.python_implementation() != "CPython":
        raise ValueError("locked platforms are CPython x64 on Linux or Windows")
    return name


def python_lock(profile):
    name = target()
    if profile == "desktop":
        if name != "windows-amd64":
            raise ValueError("the desktop lock is for Windows x64")
        name = "desktop-" + name
    return LOCKS / "python" / (name + ".lock")


def r_pins(profile):
    lock = load(LOCKS / "renv.lock")
    packages = {key: value["Version"] for key, value in lock["Packages"].items()}
    if profile == "replay":
        selected = load(LOCKS / "r-archives.json")[target()]
        packages = {rec["package"]: packages[rec["package"]] for rec in selected}
    return {"R": lock["R"]["Version"], **packages}


def r_inventory(profile):
    # Compare DESCRIPTION values literally. packageVersion() normalizes "1.7-5".
    code = """
cat("PIN R",as.character(getRversion()),"\\n")
pkgs <- installed.packages(noCache=TRUE)
pkgs <- pkgs[!duplicated(pkgs[,"Package"]),,drop=FALSE]
for(i in seq_len(nrow(pkgs))) {
    if (!identical(unname(pkgs[i, "Priority"]), "base"))
        cat("PIN",pkgs[i,"Package"],pkgs[i,"Version"],"\\n")
}
for (p in commandArgs(trailingOnly=TRUE)) {
    if (!requireNamespace(p, quietly=TRUE)) cat("FAILED",p,"\\n")
}
"""
    modules = ["renv", "jsonlite", "limma", "edgeR"]
    if profile == "analysis":
        modules.extend(["AnnotationDbi", "org.Hs.eg.db", "GO.db", "clusterProfiler"])
    proc = subprocess.run(["Rscript", "--vanilla", "-", *modules], input=code, capture_output=True,
                          encoding="utf8", errors="replace", timeout=900, check=True)
    versions = dict(line.split()[1:] for line in proc.stdout.splitlines() if line.startswith("PIN "))
    failures = [line.split()[1] for line in proc.stdout.splitlines() if line.startswith("FAILED ")]
    return versions, failures


def import_failures(profile):
    """Catch binary/data-file load failures even if every distribution version matches."""
    modules = ["numpy", "pandas", "scipy.stats", "matplotlib.pyplot", "PIL.Image",
               "sklearn", "pypdf", "sqlite3"]
    if profile == "desktop":
        modules = ["PySide6.QtWidgets", "PyInstaller"]
    elif profile != "replay":
        modules.extend(["shap", "h5py", "scanpy", "scTenifold", "lightgbm", "xgboost", "py4cytoscape",
                        "openbabel.openbabel", "openmm", "pdbfixer", "meeko",
                        "plip.structure.preparation", "posebusters", "rdkit.Chem", "mdtraj"])
    code = """
import importlib, sys
for name in sys.argv[1:]:
    try:
        importlib.import_module(name)
    except Exception:
        print("FAILED_MODULE", name, flush=True)
print("PROBE_COMPLETE", flush=True)
"""
    with tempfile.TemporaryDirectory(prefix="repro-env-") as scratch:
        env = {**os.environ, "MPLBACKEND": "Agg", "MPLCONFIGDIR": scratch,
               "NUMBA_CACHE_DIR": scratch, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        try:
            proc = subprocess.run([sys.executable, "-I", "-B", "-c", code, *modules], env=env, cwd=scratch,
                                  text=True, encoding="utf-8", errors="replace", capture_output=True, timeout=1800, check=False)
        except subprocess.TimeoutExpired:
            return ["probe_timeout"]
    if proc.returncode or "PROBE_COMPLETE" not in proc.stdout:
        return ["probe_failed"]
    return [m for m in modules if f"FAILED_MODULE {m}" in proc.stdout.splitlines()]


def inspect_environment(profile):
    lock = python_lock(profile)
    required = {"python": PYTHON, **read_pins(lock)}
    installed = {"python": platform.python_version()}
    duplicates = set()
    for dist in metadata.distributions():
        name = normalized(dist.metadata["Name"])
        if name in installed:
            duplicates.add(name)
        installed[name] = dist.version
    changes = differences(required, installed)
    check = subprocess.run([sys.executable, "-I", "-B", "-m", "pip", "check"], capture_output=True,
                           timeout=480, check=False)
    failures = import_failures(profile)
    report = {
        "profile": profile, "platform": target(), "python_lock": digest(lock),
        "python": changes, "duplicates": sorted(duplicates), "pip_check": check.returncode == 0,
        "import_failures": failures,
        "matched": not any(changes.values()) and not duplicates and not failures and check.returncode == 0,
    }
    if profile not in {"desktop", "python"}:
        expected = r_pins(profile)
        report["renv_lock"] = digest(LOCKS / "renv.lock")
        try:
            actual, report["r_import_failures"] = r_inventory(profile)
        except (OSError, subprocess.SubprocessError, ValueError):
            actual, report["r_import_failures"] = {}, ["Rscript"]
        report["r"] = differences(expected, actual)
        # R ships other recommended packages. They are listed separately from the pinned closure.
        if report["r"]["changed"] or report["r"]["missing"] or report["r_import_failures"]:
            report["matched"] = False
    return report


def restore_python(destination: Path, profile: str, wheelhouse: Path | None):
    if platform.python_version() != PYTHON:
        raise ValueError(f"create the isolated environment with CPython {PYTHON}")
    if os.path.lexists(destination):
        raise FileExistsError(destination)
    destination = external(destination)
    if os.name == "nt" and profile != "desktop" and not str(destination).isascii():
        raise ValueError("choose an ASCII Windows environment path so RDKit can load its feature definitions")
    bootstrap = LOCKS / "python/bootstrap.lock"
    lock = python_lock(profile)
    if not read_pins(bootstrap).items() <= read_pins(lock).items():
        raise ValueError("inconsistent build dependency pins")
    subprocess.run([sys.executable, "-I", "-m", "venv", str(destination)], check=True)
    python = destination / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    options = ["--no-index", "--find-links", str(wheelhouse.resolve())] if wheelhouse else [
        "--index-url", "https://pypi.org/simple"]
    for path in (bootstrap, lock):
        subprocess.run([str(python), "-I", "-m", "pip", "--isolated", "--no-cache-dir", "--disable-pip-version-check",
                        "install", "--require-hashes", "--no-build-isolation", "--only-binary=:all:",
                        "--no-binary=pdbfixer", *options, "-r", str(path)], check=True)
    subprocess.run([str(python), "-I", "-m", "pip", "check"], check=True)
    return {"python": str(python), "lock": lock.name, "lock_sha256": digest(lock)}


def restore_r(library: Path, cache: Path, profile: str, offline: bool):
    return r_install.restore_r(library, cache, profile, offline, target())
