"""Immutable file snapshots. Local source paths never enter the portable manifest."""
from __future__ import annotations

import hashlib
import re
import shutil
import stat
import unicodedata
from datetime import date
from pathlib import Path, PureWindowsPath

from .files import digest, encode, external, load, new_directory

_ROLES = {"raw", "database", "annotation", "protocol"}
_KEYS = {"path", "source", "role", "release", "retrieved", "access"}
_SHA = re.compile("[a-f0-9]{64}")


def portable_path(value: str) -> str:
    if (not isinstance(value, str) or value != unicodedata.normalize("NFC", value)
            or re.search(r'[\x00-\x1f\\:*?"<>|]', value)):
        raise ValueError("invalid portable path")
    for segment in value.split("/"):
        if (not segment or segment in {".", ".."} or segment.endswith((" ", "."))
                or PureWindowsPath(segment).is_reserved()):
            raise ValueError("invalid portable path segment")
    return value


def _check_id(value):
    if not isinstance(value, str) or not re.fullmatch(r"[\w .()+:-]{1,150}", value) or not value.strip():
        raise ValueError("expected a short public identifier, without paths, keys or URLs")


def _validate(data, *, recipe):
    if (not isinstance(data, dict) or set(data) != {"schema", "files"}
            or type(data["schema"]) is not int or data["schema"] != 1
            or not isinstance(data["files"], list) or not data["files"]):
        raise ValueError("expected a nonempty schema 1 source inventory")
    names, directories, protocols, queries = set(), set(), set(), set()
    required = _KEYS | ({"file"} if recipe else {"sha256", "bytes"})
    for record in data["files"]:
        if not isinstance(record, dict) or not required <= record.keys() <= required | {"sha256", "query_file"}:
            raise ValueError("unknown or missing source field")
        path = portable_path(record["path"])
        name = path.casefold()
        parents = {str(p).replace("\\", "/") for p in Path(name).parents}
        if name in names | directories or parents.intersection(names):
            raise ValueError("duplicate or conflicting file path")
        names.add(name)
        directories.update(parents)
        if (not isinstance(record["role"], str) or record["role"] not in _ROLES
                or record["access"] not in ("local_only", "redistributable")):
            raise ValueError("unknown source role or access")
        if record["role"] == "protocol":
            protocols.add(path)
        if "query_file" in record:
            queries.add(portable_path(record["query_file"]))
        _check_id(record["source"])
        if record["release"] is not None:
            _check_id(record["release"])
        elif record["role"] in {"database", "annotation"}:
            raise ValueError("database and annotation snapshots require a release identifier")
        day = record["retrieved"]
        if day is not None and (not isinstance(day, str) or date.fromisoformat(day).isoformat() != day):
            raise ValueError("invalid retrieval date")
        if "sha256" in record and (
                not isinstance(record["sha256"], str) or not _SHA.fullmatch(record["sha256"])):
            raise ValueError("invalid SHA-256")
        if recipe:
            if not isinstance(record["file"], str) or not record["file"].strip():
                raise ValueError("missing file path")
        elif type(record["bytes"]) is not int or record["bytes"] < 1:
            raise ValueError("invalid file length")
    if queries - protocols:
        raise ValueError("query_file must reference a frozen protocol")
    return data["files"]


def _plain(path, directory=False):
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"missing file or directory: {path.name}") from exc
    linked = getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    if linked or not (stat.S_ISDIR if directory else stat.S_ISREG)(info.st_mode):
        raise ValueError("refusing a link, junction, or unexpected file type")


def freeze(recipe: Path, destination: Path) -> str:
    """Stream once and hash the archived bytes. A supplied expected SHA is binding."""
    rows = _validate(load(recipe), recipe=True)
    records = []
    with new_directory(destination) as staging:
        objects = staging / "objects"
        objects.mkdir()
        for row in sorted(rows, key=lambda item: item["path"]):
            source = recipe.parent / Path(row["file"]).expanduser()
            _plain(source)
            before = source.stat()
            temp = staging / "incoming"
            sha = hashlib.sha256()
            with source.open("rb") as src, temp.open("xb") as dst:
                for block in iter(lambda: src.read(1024 * 1024), b""):
                    sha.update(block)
                    dst.write(block)
            after = source.stat()
            size = temp.stat().st_size
            key = sha.hexdigest()
            if not size or before.st_size != size or (before.st_mtime_ns, size) != (after.st_mtime_ns, after.st_size):
                raise ValueError("empty or changing input during snapshot")
            if "sha256" in row and key != row["sha256"]:
                raise ValueError(f"input checksum mismatch: {row['path']}")
            obj = objects / key
            if obj.exists():
                temp.unlink()
            else:
                temp.rename(obj)
            item = {k: v for k, v in row.items() if k != "file"}
            records.append({**item, "bytes": size, "sha256": key})
        manifest = staging / "manifest.json"
        manifest.write_bytes(encode({"schema": 1, "files": records}))
        key = digest(manifest)
        verify(staging, key)
    return key


def verify(folder: Path, sha256: str) -> dict:
    """Require an independent manifest digest, even if a modified directory is self-consistent."""
    _plain(folder, directory=True)
    objects, manifest = folder / "objects", folder / "manifest.json"
    _plain(objects, directory=True)
    _plain(manifest)
    if not _SHA.fullmatch(sha256) or digest(manifest) != sha256:
        raise ValueError("snapshot manifest checksum mismatch")
    data = load(manifest)
    rows = _validate(data, recipe=False)
    keys = {r["sha256"] for r in rows}
    if ({p.name for p in folder.iterdir()} != {"manifest.json", "objects"}
            or {p.name for p in objects.iterdir()} != keys):
        raise ValueError("snapshot file set changed")
    for row in rows:
        obj = objects / row["sha256"]
        _plain(obj)
        if obj.stat().st_size != row["bytes"] or digest(obj) != row["sha256"]:
            raise ValueError(f"content checksum mismatch: {row['path']}")
    return data


def materialize(folder: Path, destination: Path, sha256: str) -> dict:
    """Restore copies, never hard links into the protected input set."""
    if external(destination).is_relative_to(folder.resolve()):
        raise ValueError("output may not be inside the snapshot")
    data = verify(folder, sha256)
    with new_directory(destination) as staging:
        for row in data["files"]:
            target = staging / row["path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(folder / "objects" / row["sha256"], target)
            if digest(target) != row["sha256"]:
                raise ValueError("copy checksum mismatch")
    return data
