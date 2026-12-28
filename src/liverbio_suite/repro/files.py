"""Small I/O contracts shared by the offline research commands."""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
LOCKS = ROOT / "reproducibility"


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _invalid(value):
    raise ValueError(f"invalid JSON number: {value}")


def _unique(pairs):
    data = dict(pairs)
    if len(pairs) != len(data):
        raise ValueError("duplicate JSON key")
    return data


def load(path: Path):
    return json.loads(path.read_text("utf-8-sig"), object_pairs_hook=_unique, parse_constant=_invalid)


def encode(data) -> bytes:
    text = json.dumps(data, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False)
    return (text + "\n").encode("utf-8")


def external(path: Path) -> Path:
    path = path.expanduser().resolve()
    if path.is_relative_to(ROOT):
        raise ValueError("choose an output outside the source checkout")
    return path


@contextmanager
def new_directory(destination: Path):
    """Publish only a complete new tree. Never merge a replay with earlier results."""
    destination = external(destination)
    if os.path.lexists(destination):
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".repro-") as stage:
        path = Path(stage)
        yield path
        if os.path.lexists(destination):
            raise FileExistsError(destination)
        path.rename(destination)
