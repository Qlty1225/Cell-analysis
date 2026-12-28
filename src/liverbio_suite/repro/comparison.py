"""Verify transferred runs before comparing scientific results across systems."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from . import replay, snapshot, submission
from .files import digest, load

_RTOL = 1e-8
_ATOL = 1e-10
_PROBABILITIES = {"P.Value", "adj.P.Val", "pvalue", "p.adjust"}
_FDR = {"adj.P.Val", "p.adjust"}


def match_json(left, right):
    """Keep all labels, counts, order, missingness and boolean decisions exact."""
    if type(left) is not type(right):
        return False
    if isinstance(left, dict):
        return left.keys() == right.keys() and all(match_json(v, right[k]) for k, v in left.items())
    if isinstance(left, list):
        return len(left) == len(right) and all(match_json(a, b) for a, b in zip(left, right))
    if isinstance(left, float):
        return math.isclose(left, right, rel_tol=_RTOL, abs_tol=_ATOL)
    return left == right


def compare_table(name, first, second):
    """Compare numeric columns only where the file schema calls for them."""
    a, b = [pd.read_csv(p, encoding="utf-8-sig", dtype=str, keep_default_na=False)
            for p in (first, second)]
    result = {"matched": False, "rows": len(a), "max_abs": 0.0}
    if a.empty or a.shape != b.shape or not a.columns.equals(b.columns):
        return result
    if name in ("differential.csv", "pathways.csv"):
        key = "gene" if name == "differential.csv" else "term"
        if key not in a or a[key].duplicated().any() or b[key].duplicated().any():
            return result
        a, b = [df.sort_values(key, ignore_index=True) for df in (a, b)]
        numeric = ({"logFC", "CI.L", "CI.R", "AveExpr", "t", "B", "group1_mean", "group2_mean", "delta",
                    "P.Value", "adj.P.Val"} if key == "gene" else {"pvalue", "p.adjust"})
    elif name == "differential.csv.design.csv":
        numeric = set(a.columns[3:])
    elif name == "metadata.csv":
        numeric = {k for k in a if k.startswith("adjust_")}
    elif name == "expression.csv.gz":
        numeric = set(a.columns[1:])
    else:
        raise ValueError("unsupported table for cross-platform comparison")
    for column in a:
        if column not in numeric:
            if not a[column].equals(b[column]):
                return result
            continue
        if name == "pathways.csv" and a[column].eq("").all() and b[column].eq("").all():
            continue
        x, y = [pd.to_numeric(df[column], errors="coerce").to_numpy(dtype=float) for df in (a, b)]
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            return result
        result["max_abs"] = max(result["max_abs"], float(np.abs(x - y).max()))
        atol = 0 if column in _PROBABILITIES else _ATOL
        if not np.allclose(x, y, rtol=_RTOL, atol=atol):
            return result
        if column in _FDR and not np.array_equal(x < .05, y < .05):
            return result
        if column == "logFC" and not np.array_equal(np.sign(x), np.sign(y)):
            return result
    result["matched"] = True
    return result


def check_run(directory: Path, key: str):
    """Use the independently recorded replay.json hash as the trust anchor."""
    snapshot._plain(directory, directory=True)
    path = directory / "replay.json"
    snapshot._plain(path)
    if digest(path) != key:
        raise ValueError("replay report checksum mismatch")
    report = load(path)
    if (not isinstance(report, dict) or report.get("state") != "verified" or report.get("matched") is not True
            or not isinstance(report.get("environment"), dict) or report["environment"].get("matched") is not True
            or not all(isinstance(report["environment"].get(k), str) and report["environment"][k]
                       for k in ("platform", "python_lock", "renv_lock"))
            or not all(isinstance(report.get(k), str) and snapshot._SHA.fullmatch(report[k])
                       for k in ("snapshot_sha256", "code_sha256", "review_sha256"))
            or report.get("changed") != [] or report.get("missing") != []
            or not isinstance(report.get("sha256"), dict) or type(report.get("seed")) is not int):
        raise ValueError("expected a completed, matching replay report")
    names = replay.required(report.get("profile"))
    if set(names) != set(report["sha256"]) or report.get("artifacts") != len(names):
        raise ValueError("incorrect replay artifact list")
    for name in ("source_hashes.json", "review.zip"):
        snapshot._plain(directory / name)
    if digest(directory / "source_hashes.json") != report.get("code_sha256"):
        raise ValueError("source inventory checksum mismatch")
    submission.verify_package(directory / "review.zip", report.get("review_sha256"))
    runs = [directory / label / "results" for label in ("run-1", "run-2")]
    for run in runs:
        snapshot._plain(run.parent, directory=True)
        snapshot._plain(run, directory=True)
    verified = replay.compare(*runs, names)
    if not verified["matched"] or verified["sha256"] != report["sha256"]:
        raise ValueError("files changed after independent verification")
    return report


def compare_runs(first, left_key, second, right_key):
    if first.samefile(second):
        raise ValueError("select two different replay directories")
    left, right = check_run(first, left_key), check_run(second, right_key)
    for key in ("profile", "seed", "snapshot_sha256", "code_sha256"):
        if left[key] != right[key]:
            raise ValueError(f"incompatible replay inputs: {key}")
    changed = [n for n, sha in left["sha256"].items() if sha != right["sha256"][n]]
    figures, tables = [], {}
    for file in changed:
        a, b = [path / "run-1" / "results" / file for path in (first, second)]
        if file.endswith((".png", ".pdf")):
            figures.append(file)
        elif file.endswith(".json"):
            tables[file] = {"matched": match_json(load(a), load(b))}
        else:
            tables[file] = compare_table(file, a, b)
    one, two = left["environment"], right["environment"]
    same_os = one["platform"] == two["platform"]
    compatible = (one["renv_lock"] == two["renv_lock"]
                  and (not same_os or one["python_lock"] == two["python_lock"]))
    numeric_match = all(r["matched"] for r in tables.values())
    return {
        "profile": left["profile"], "snapshot_sha256": left["snapshot_sha256"],
        "code_sha256": left["code_sha256"], "report_sha256": [left_key, right_key],
        "platforms": [item["environment"]["platform"] for item in (left, right)],
        "numeric_match": numeric_match, "environment_compatible": compatible,
        "visual_review_required": bool(figures),
        "matched": numeric_match and compatible and not figures,
        "byte_identical": not changed, "artifacts": left["artifacts"],
        "changed_tables": tables, "figures_needing_visual_review": figures,
        "tolerance": {"bulk_relative": _RTOL, "bulk_absolute": _ATOL, "probability_absolute": 0},
    }
