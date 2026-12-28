"""A small deterministic, synthetic two-site study to move between machines."""
from __future__ import annotations

import csv
import io
import random
import tempfile
from pathlib import Path

from . import snapshot
from .files import LOCKS, encode, load


def _table(path: Path, rows, delimiter=","):
    # Write bytes explicitly so Windows and Linux freeze identical source files.
    buffer = io.StringIO(newline="")
    csv.writer(buffer, delimiter=delimiter, lineterminator="\n").writerows(rows)
    path.write_bytes(buffer.getvalue().encode("utf-8"))


def create(destination: Path) -> str:
    """Return a trusted manifest digest. All subjects and gene sets are artificial."""
    with tempfile.TemporaryDirectory(prefix="repro-synthetic-") as work:
        folder = Path(work)
        rng = random.Random(1426)
        subjects = [f"S{i:03d}" for i in range(24)]
        genes = [f"DEMO{i:02d}" for i in range(64)]
        rows = [[s, f"U{i:03d}", "case" if i >= 12 else "control", "AB"[i % 2],
                 10 + int(rng.random() * 15), "annotated"] for i, s in enumerate(subjects)]
        header = ["sample_id", "donor_id", "condition", "site", "baseline", "unit_source"]
        _table(folder / "metadata.csv", [header, *reversed(rows)])
        counts = [["gene", *subjects]]
        for i, name in enumerate(genes):
            values = [100 + int(55 * rng.random()) + int(site == "B") * 13 + value
                      for _, _, _, site, value, _ in rows]
            counts.append([name, *(x * 3 if i < 12 and j >= 12 else x for j, x in enumerate(values))])
        _table(folder / "expression.csv", counts)
        _table(folder / "sets.gmt", [
            ["A", "Synthetic set A", *genes[:12]],
            ["B", "Synthetic set B", *genes[10:40]],
            ["C", "Synthetic set C", *genes[40:]],
        ], "\t")
        study = load(LOCKS / "example-study.json")
        study.update(covariates=["baseline"], continuous_covariates=["baseline"])
        params = {"input_type": "counts", "gene_sets": "gmt", "mode": "exploratory",
                  "seed": 1426, "study": study}
        (folder / "protocol.json").write_bytes(encode(params))
        files = [{"path": name, "file": name, "source": "LiverBio synthetic demo", "role": role,
                  "access": "redistributable", "release": "1", "retrieved": None}
                 for name, role in (("metadata.csv", "raw"), ("expression.csv", "raw"),
                                    ("protocol.json", "protocol"), ("sets.gmt", "database"))]
        recipe = folder / "source.json"
        recipe.write_bytes(encode({"schema": 1, "files": files}))
        return snapshot.freeze(recipe, destination)
