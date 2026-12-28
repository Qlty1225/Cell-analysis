"""Two fresh workers, independently checked inputs and explicit required outputs."""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from . import environment, snapshot
from .files import LOCKS, ROOT, digest, encode, external, load


def required(profile):
    if profile != "bulk":
        raise ValueError("unknown replay profile")
    from .plots import PANELS

    return [
        "summary.json", "plot_data.json", "expression.csv.gz", "metadata.csv", "differential.csv",
        "differential.csv.design.csv", "pathways.csv",
        *(f"figures/{name}.{ext}" for name in PANELS for ext in ("png", "pdf")),
    ]


def code_inventory(profile):
    """Pin the running implementation, including the R model and all environment locks."""
    if profile != "bulk":
        raise ValueError("unknown replay profile")
    package = Path(__file__).resolve().parent
    paths = set(package.glob("*.py"))
    paths.update((LOCKS / "python").glob("*.lock"))
    paths.update([
        package / "bulk.py", package / "native.py", package / "limma_contrasts.R",
        ROOT / "scripts/run_repro.py", ROOT / "src/common/study_design.py",
        ROOT / "src/analysis/figure_export.py", LOCKS / "example-study.json",
        LOCKS / "renv.lock", LOCKS / "r-archives.json",
    ])
    return {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for p in sorted(paths)}


def _artifact_hash(folder, name):
    path = folder / snapshot.portable_path(name)
    if not path.is_file() or not path.stat().st_size:
        return None
    if not path.resolve().is_relative_to(folder.resolve()) or path.is_symlink():
        raise ValueError("artifact outside the worker")
    if path.suffix == ".png":
        from PIL import Image

        with Image.open(path) as image:
            if image.format != "PNG" or min(image.size) < 64:
                raise ValueError(f"invalid figure {name}")
            image.verify()
        with Image.open(path) as image:
            image.thumbnail((96, 96))
            low, high = image.convert("L").getextrema()
            if high - low < 4:
                raise ValueError(f"empty figure {name}")
    elif path.suffix == ".pdf":
        from pypdf import PdfReader

        if not path.read_bytes().startswith(b"%PDF") or not PdfReader(path).pages:
            raise ValueError(f"invalid PDF {name}")
    return digest(path)


def compare(first, second, filenames):
    if not filenames or len(set(filenames)) != len(filenames):
        raise ValueError("a nonempty set of unique required outputs is mandatory")
    left = {name: _artifact_hash(first, name) for name in filenames}
    right = {name: _artifact_hash(second, name) for name in filenames}
    missing = [name for name in filenames if not left[name] or not right[name]]
    changed = [name for name in filenames if name not in missing and left[name] != right[name]]
    return {"matched": not (changed or missing), "changed": changed, "missing": missing,
            "artifacts": len(filenames), "sha256": left,
            "second_run_differences": {k: right[k] for k in changed + missing}}


def _worker(profile, source, key, work, seed):
    work.mkdir()
    # R on Windows needs a temporary directory whose name contains no space.
    with tempfile.TemporaryDirectory(prefix="repro-") as scratch:
        env = {**os.environ, "LIVER_DATA_ROOT": str(work / "data"), "MPLCONFIGDIR": scratch,
               "MPLBACKEND": "Agg", "NUMBA_CACHE_DIR": scratch, "XDG_CACHE_HOME": scratch,
               "R_PROFILE_USER": os.devnull, "R_ENVIRON_USER": os.devnull, "PYTHONNOUSERSITE": "1",
               "PYTHONHASHSEED": str(seed), "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
               "OPENBLAS_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1", "TZ": "UTC",
               "TMP": scratch, "TEMP": scratch, "TMPDIR": scratch}
        for name in ("LIVER_PATH_MAP", "PYTHONPATH", "PYTHONHOME"):
            env.pop(name, None)
        cmd = [sys.executable, "-X", "utf8", "-B", "-s", "-P", str(Path(__file__).with_name("worker.py")),
               profile, str(source), key, str(work), str(seed)]
        with (work / "worker.log").open("wb") as log:
            proc = subprocess.run(cmd, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT, check=False, timeout=10_800)
    if proc.returncode:
        raise RuntimeError(f"independent replay failed, see {work / 'worker.log'}")
    return work / "results"


def run_twice(profile: str, source: Path, key: str, destination: Path):
    if source.is_symlink() or os.path.lexists(destination):
        raise ValueError("use a real snapshot directory and a new destination")
    destination = external(destination)
    source = source.resolve()
    if destination.is_relative_to(source):
        raise ValueError("do not write inside the snapshot")
    if profile != "bulk":
        raise ValueError("unknown replay profile")
    manifest = snapshot.verify(source, key)
    row = next((x for x in manifest["files"] if x["path"] == "protocol.json"), None)
    if not row or row["role"] != "protocol":
        raise ValueError("a frozen protocol.json with role protocol is required")
    params = load(source / "objects" / row["sha256"])
    if not isinstance(params, dict) or "seed" not in params:
        raise ValueError("missing protocol seed")
    seed = params["seed"]
    if type(seed) is not int or not 0 <= seed < 2**32:
        raise ValueError("invalid run seed")
    env = environment.inspect_environment("replay")
    if not env["matched"]:
        raise ValueError("environment mismatch, inspect with 'repro env --profile replay'")
    paths = required(profile)
    code = code_inventory(profile)
    destination.mkdir(parents=True)
    report = {"profile": profile, "snapshot_sha256": key, "code_sha256": hashlib.sha256(encode(code)).hexdigest(),
              "seed": seed, "environment": env, "state": "running", "matched": False}
    status = destination / "replay.json"
    status.write_bytes(encode(report))
    (destination / "source_hashes.json").write_bytes(encode(code))
    try:
        left, right = [_worker(profile, source, key, destination / label, seed)
                       for label in ("run-1", "run-2")]
        snapshot.verify(source, key)
        if code != code_inventory(profile):
            raise ValueError("source changed during replay")
        results = compare(left, right, paths)
        report.update(results, state="different")
        if results["matched"]:
            from .submission import assemble

            report["review_sha256"] = assemble(profile, left, destination / "review.zip", report, manifest)
            report["state"] = "verified"
    except Exception:
        report.update(state="failed", matched=False)
        raise
    finally:
        status.write_bytes(encode(report))
    return report
