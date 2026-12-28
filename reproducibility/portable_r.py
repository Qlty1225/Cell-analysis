"""Controlled offline transfer of a trusted Windows x64 R library, without installing packages."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZIP_DEFLATED, BadZipFile, ZipFile, ZipInfo

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from liverbio_suite.repro.files import (
    LOCKS,
    digest,
    encode,
    external,
    load,
    new_directory,
)
from liverbio_suite.repro.r_install import r_environment
from liverbio_suite.repro.snapshot import _plain, portable_path

_PLATFORM = "x86_64-w64-mingw32"
_VERSION = "4.5.1"
_MANIFEST = "manifest.json"


def _rscript(script, code, library=None):
    # R on Windows rejects spaces in TMPDIR. Run in a fresh external directory.
    temp = external(Path(tempfile.gettempdir()))
    with tempfile.TemporaryDirectory(dir=temp) as scratch:
        env = r_environment(library or Path(scratch))
        env.update(TMP=".", TMPDIR=".", TEMP=".", R_USER=scratch, R_MAX_NUM_DLLS="600")
        exe = str(Path(script).resolve()) if Path(script).exists() else script
        done = subprocess.run([exe, "--vanilla", "-"], cwd=scratch, env=env, input=code,
                              encoding="utf-8", errors="replace", capture_output=True,
                              timeout=900, check=False)
    if done.returncode:
        raise RuntimeError(f"Rscript failed ({done.returncode})\n{done.stderr[-2000:]}")
    return done


def _runtime(script):
    if os.name != "nt":
        raise ValueError("this binary transfer requires Windows")
    check = _rscript(script, 'cat(getRversion() |> as.character(), R.version$platform, R.version$crt)')
    if check.stdout.strip() != f"{_VERSION} {_PLATFORM} ucrt":
        raise ValueError(f"expected Windows x64 UCRT R {_VERSION}")


def _policy():
    lock = load(LOCKS / "renv.lock")
    pins = lock["Packages"]
    roots = (LOCKS / "r-roots.txt").read_text("utf-8-sig").split()
    if (lock["R"]["Version"] != _VERSION or not pins or not roots or not set(roots) <= pins.keys()
            or len(roots) != len(set(roots))
            or any(name != p["Package"] or not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9.]*", name)
                   for name, p in pins.items())):
        raise ValueError("unsupported R lock or root list")
    header = {"schema": 1, "R": _VERSION, "platform": _PLATFORM, "crt": "ucrt",
              "lock_sha256": digest(LOCKS / "renv.lock"), "roots_sha256": digest(LOCKS / "r-roots.txt")}
    return pins, roots, header


def _check_description(folder, pin):
    path = folder / "DESCRIPTION"
    _plain(path)
    # Compare original DCF values literally. R's packageVersion normalizes '-' to '.'.
    fields = {}
    for line in path.read_bytes().decode("latin1").splitlines():
        key, _, value = line.partition(":")
        if key in {"Package", "Version", "RemoteSha", "Built"}:
            if key in fields:
                raise ValueError("duplicate DESCRIPTION field")
            fields[key] = value.strip()
    built = [part.strip() for part in fields.get("Built", "").split(";")]
    if (any(fields.get(k) != pin[k] for k in ("Package", "Version", "RemoteSha") if k in pin)
            or len(built) != 4 or built[1] not in ("", _PLATFORM) or built[3] != "windows"
            or not re.fullmatch(r"R 4\.5\.\d+", built[0])):
        raise ValueError(f"installed package version, build platform or commit mismatch: {folder.name}")
    return built[0]


def _destination(path):
    if os.path.lexists(path):
        raise FileExistsError(path)
    return external(path)


def _walk(folder):
    # Do not follow symlinks, junctions, reparse points or hard-linked package files.
    _plain(folder, directory=True)
    for child in sorted(folder.iterdir()):
        if child.is_dir():
            yield from _walk(child)
        else:
            _plain(child)
            if child.stat().st_nlink != 1:
                raise ValueError(f"hard link in package {child.name}")
            yield child


def _entry(name):
    info = ZipInfo(name)
    info.create_system = 3
    info.external_attr = (stat.S_IFREG | 0o644) << 16
    info.compress_type = ZIP_DEFLATED
    return info


def export(library, archive, script="Rscript"):
    """Select only the packages named in renv.lock. Refuse incomplete or changing inputs."""
    _runtime(script)
    pins, _, header = _policy()
    target = _destination(archive)
    _plain(library, directory=True)
    library = library.resolve()
    if target.is_relative_to(library):
        raise ValueError("archive must be separate from the library")
    target.parent.mkdir(parents=True, exist_ok=True)
    files, names = {}, set()
    with tempfile.TemporaryDirectory(dir=target.parent) as scratch:
        temp = Path(scratch) / "bundle.zip"
        with ZipFile(temp, "x") as bundle:
            for name, pin in sorted(pins.items()):
                folder = library / name
                _plain(folder, directory=True)
                _check_description(folder, pin)
                for path in _walk(folder):
                    key = portable_path(path.relative_to(library).as_posix())
                    if key.casefold() in names:
                        raise ValueError("duplicate Windows package path")
                    names.add(key.casefold())
                    before = path.stat()
                    hasher = hashlib.sha256()
                    with path.open("rb") as src, bundle.open(_entry(key), "w", force_zip64=True) as dest:
                        while block := src.read(1024 * 1024):
                            hasher.update(block)
                            dest.write(block)
                    after = path.stat()
                    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                        raise ValueError("source changed while archiving")
                    files[key] = {"sha256": hasher.hexdigest(), "bytes": before.st_size}
            bundle.writestr(_entry(_MANIFEST), encode({**header, "files": files}))
        key = digest(temp)
        if os.path.lexists(target):
            raise FileExistsError(target)
        temp.rename(target)
    return {**header, "sha256": key, "packages": len(pins), "files": len(files),
            "archive": str(target), "source_library": str(library)}


def _index(bundle, header, pins):
    entries = {}
    seen = set()
    for info in bundle.infolist():
        name = portable_path(info.filename)
        if (info.orig_filename != name or name.casefold() in seen
                or not stat.S_ISREG(info.external_attr >> 16)
                or info.external_attr & stat.FILE_ATTRIBUTE_REPARSE_POINT):
            raise ValueError("ambiguous path or non-regular package entry")
        seen.add(name.casefold())
        if name != _MANIFEST:
            if "/" not in name or name.split("/", 1)[0] not in pins:
                raise ValueError("entry outside a locked package")
            entries[name] = info
    if _MANIFEST not in bundle.namelist():
        raise ValueError("missing manifest")
    raw = bundle.read(_MANIFEST)
    manifest = json.loads(raw)
    if not isinstance(manifest, dict) or encode(manifest) != raw:
        raise ValueError("noncanonical package manifest")
    files = manifest.pop("files", None)
    if (manifest != header or not isinstance(files, dict) or entries.keys() != files.keys()
            or any(f"{pkg}/DESCRIPTION" not in entries for pkg in pins)):
        raise ValueError("package inventory or lock mismatch")
    for name, info in entries.items():
        row = files[name]
        if (not isinstance(row, dict) or set(row) != {"bytes", "sha256"}
                or type(row["bytes"]) is not int or row["bytes"] != info.file_size
                or not isinstance(row["sha256"], str) or not re.fullmatch("[0-9a-f]{64}", row["sha256"])):
            raise ValueError("invalid package file record")
    return files


def restore(archive, sha256, library, script="Rscript"):
    """Verify before writing, copy to a fresh staging directory, re-read, then publish."""
    target = _destination(library)
    _plain(archive)
    pins, _, header = _policy()
    if digest(archive) != sha256:
        raise ValueError("archive checksum mismatch")
    _runtime(script)
    with ZipFile(archive) as bundle:
        files = _index(bundle, header, pins)
        with new_directory(target) as staging:
            for name, record in files.items():
                path = staging / name
                path.parent.mkdir(parents=True, exist_ok=True)
                with bundle.open(name) as src, path.open("xb") as dest:
                    shutil.copyfileobj(src, dest, 1024 * 1024)
                if path.stat().st_size != record["bytes"] or digest(path) != record["sha256"]:
                    raise ValueError(f"file checksum mismatch: {name}")
            for name, pin in pins.items():
                _check_description(staging / name, pin)
            if digest(archive) != sha256:
                raise ValueError("archive changed during restore")
    return {**header, "sha256": sha256, "packages": len(pins), "files": len(files),
            "archive": str(archive.resolve()), "restored_library": str(target)}


def probe(library, script="Rscript"):
    """Check installed versions and load roots in a dedicated R process."""
    _runtime(script)
    pins, roots, header = _policy()
    _plain(library, directory=True)
    library = library.resolve()
    builds = {}
    for name, pin in pins.items():
        _plain(library / name, directory=True)
        ver = _check_description(library / name, pin)
        builds[ver] = builds.get(ver, 0) + 1
    code = """
lib <- normalizePath(Sys.getenv("R_LIBS"), winslash="/", mustWork=TRUE)
.libPaths(c(lib, .Library), include.site=FALSE)
options(warn=1)
roots <- c(ROOT_LIST)
pins <- c(PIN_LIST)
system <- installed.packages(lib.loc=.Library, noCache=TRUE)
cat("SYSTEM_EXTRAS", sum(!system[,"Priority"] %in% c("base", "recommended")), "\\n")
for (pkg in roots) {
  ns <- loadNamespace(pkg, lib.loc=lib)
  stopifnot(identical(normalizePath(getNamespaceInfo(ns, "path"), winslash="/"),
                      normalizePath(file.path(lib, pkg), winslash="/")))
  cat("ROOT_OK", pkg, "\\n")
}
for (pkg in setdiff(loadedNamespaces(), "base")) {
  path <- normalizePath(getNamespaceInfo(asNamespace(pkg), "path"), winslash="/")
  if (pkg %in% pins) {
    if (!identical(dirname(path), lib)) stop("foreign copy of locked package: ", pkg)
    cat("LOCKED_OK", pkg, "\\n")
  } else {
    priority <- read.dcf(file.path(path, "DESCRIPTION"), fields="Priority")[1,1]
    if (is.na(priority) || !priority %in% c("base", "recommended") ||
        !identical(dirname(path), normalizePath(.Library, winslash="/"))) stop("unlocked package: ", pkg)
  }
}
cat("AUDIT_OK\\n")
"""
    code = code.replace("ROOT_LIST", ",".join(json.dumps(p) for p in roots))
    code = code.replace("PIN_LIST", ",".join(json.dumps(p) for p in pins))
    done = _rscript(script, code, library)
    if done.stderr:
        print(done.stderr.rstrip(), file=sys.stderr)
    loaded = [s.split()[1] for s in done.stdout.splitlines() if s.startswith("ROOT_OK ")]
    namespaces = sorted(s.split()[1] for s in done.stdout.splitlines() if s.startswith("LOCKED_OK "))
    extras = [int(s.split()[1]) for s in done.stdout.splitlines() if s.startswith("SYSTEM_EXTRAS ")]
    if loaded != roots or len(extras) != 1 or not set(roots) <= set(namespaces) or "AUDIT_OK" not in done.stdout.splitlines():
        raise ValueError("incomplete R namespace probe")
    return {**header, "library": str(library), "packages": len(pins), "loaded_roots": loaded,
            "builds": builds, "loaded_locked_namespaces": namespaces, "system_extras": extras[0]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    for action in ("export", "restore", "probe"):
        cmd = subs.add_parser(action)
        cmd.add_argument("--library", type=Path, required=True)
        cmd.add_argument("--rscript", default="Rscript")
        if action != "probe":
            cmd.add_argument("--archive", type=Path, required=True)
        if action == "restore":
            cmd.add_argument("--sha256", required=True)
    options = vars(parser.parse_args())
    method = {"export": export, "restore": restore, "probe": probe}[options.pop("command")]
    options["script"] = options.pop("rscript")
    try:
        result = method(**options)
    except (ValueError, OSError, BadZipFile, RuntimeError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"portable R failed: {exc}\n")
    print(encode(result).decode("utf-8"), end="")


if __name__ == "__main__":
    main()
