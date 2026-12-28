"""Install verified R archives. Shared by native and Docker builds."""
from __future__ import annotations

import hashlib
import os
import subprocess
import urllib.request
from pathlib import Path

from .files import LOCKS, digest, external, load


def r_environment(library: Path):
    return {**os.environ, "R_LIBS": str(library), "R_LIBS_USER": str(library),
            "R_LIBS_SITE": str(library), "RENV_CONFIG_AUTOLOADER_ENABLED": "FALSE",
            "RENV_CONFIG_PAK_ENABLED": "FALSE", "R_BIOC_VERSION": "3.22",
            "BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS": "FALSE"}


def restore_r(library: Path, cache: Path, profile: str, offline: bool, platform: str):
    """Bootstrap replay packages from checked archives, then optionally run full renv."""
    if offline and profile != "replay":
        raise ValueError("offline bootstrap covers the replay R packages only")
    if os.path.lexists(library):
        raise FileExistsError(library)
    library, cache = external(library), external(cache)
    cache.mkdir(exist_ok=True, parents=True)
    records = load(LOCKS / "r-archives.json")[platform]
    pins = {k: p["Version"] for k, p in load(LOCKS / "renv.lock")["Packages"].items()}
    paths = []
    for rec in records:
        name = rec["package"]
        filename = name + "_" + pins[name] + (".zip" if os.name == "nt" else ".tar.gz")
        path = cache / filename
        if filename != rec["file"] or not rec["url"].startswith("https://"):
            raise ValueError(f"invalid archive record for {name}")
        if not path.exists():
            if offline:
                raise FileNotFoundError(path)
            with urllib.request.urlopen(rec["url"], timeout=180) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != rec["sha256"]:
                raise ValueError(f"download checksum mismatch for {name}")
            with path.open("xb") as stream:
                stream.write(data)
        if path.is_symlink() or digest(path) != rec["sha256"]:
            raise ValueError(f"archive checksum mismatch for {name}")
        paths.append(str(path))
    library.mkdir(parents=True)
    subprocess.run(["Rscript", "--vanilla", str(LOCKS / "restore.R"), str(LOCKS / "renv.lock"),
                    str(library), profile, *paths], env=r_environment(library), check=True)
    return {"r_library": str(library), "profile": profile, "renv_lock": digest(LOCKS / "renv.lock")}
