"""Offline Series Matrix parsing and uncached limma execution for independent replays."""
from __future__ import annotations

import csv
import gzip
import io
import re
import shutil
import subprocess
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


def _slug(value: str) -> str:
    text = value.strip().lower()
    text = re.sub(r"[^a-z0-9]+", "_", text)
    return text.strip("_") or "field"


def parse_series_matrix(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Parse a GEO series matrix into genes x samples and sample metadata."""
    sample_fields: dict[str, list[list[str]]] = {}
    series_fields: dict[str, list[str]] = {}
    table_lines: list[str] = []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                in_table = True
                continue
            if line == "!series_matrix_table_end":
                in_table = False
                continue
            if in_table:
                table_lines.append(line)
                continue
            if not line.startswith("!"):
                continue
            cells = next(csv.reader([line], delimiter="\t", quotechar='"'))
            key = cells[0].lstrip("!")
            values = [cell.strip() for cell in cells[1:]]
            payload = [value for value in values if value != ""]
            if key.startswith("Sample_"):
                sample_fields.setdefault(key, []).append(values)
            else:
                series_fields.setdefault(key, []).extend(payload)

    if not table_lines:
        raise ValueError(f"series matrix table not found: {path}")
    columns = next(csv.reader([table_lines[0]], delimiter="\t"))[1:]
    columns = [v.strip() for v in columns]
    sample_ids = (sample_fields.get("Sample_geo_accession") or [columns])[0]
    if (not columns or "" in columns or len(set(columns)) != len(columns)
            or len(sample_ids) != len(columns) or set(sample_ids) != set(columns)):
        raise ValueError(f"duplicate or mismatched GEO sample identifiers: {path}")
    if any(len(line) != len(columns) for line in sample_fields.get("Sample_characteristics_ch1", [])):
        raise ValueError(f"misaligned GEO sample characteristics: {path}")
    matrix = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", low_memory=False, dtype={0: str})
    matrix = matrix.set_index(matrix.columns[0])
    if matrix.index.hasnans or matrix.index.has_duplicates or matrix.empty:
        raise ValueError("empty or duplicate GEO probe IDs")
    matrix.columns = columns
    matrix = matrix.loc[:, sample_ids]

    metadata_rows: list[dict[str, Any]] = []
    for index, sample_id in enumerate(sample_ids):
        row: dict[str, Any] = {"sample_id": sample_id}
        for key, occurrences in sample_fields.items():
            if key == "Sample_geo_accession":
                continue
            values = [
                occurrence[index]
                for occurrence in occurrences
                if index < len(occurrence) and occurrence[index] != ""
            ]
            row[key] = "; ".join(values)
            if key == "Sample_characteristics_ch1":
                for value in values:
                    if ":" in value:
                        feature, feature_value = value.split(":", 1)
                        normalized = _slug(feature)
                        row[normalized] = feature_value.strip()
        metadata_rows.append(row)
    metadata = pd.DataFrame(metadata_rows).set_index("sample_id")
    return matrix, metadata, {"series": series_fields}


def collapse_probes(
    matrix: pd.DataFrame,
    probe_to_symbol: dict[str, str],
) -> pd.DataFrame:
    """Median of mapped log intensities within each sample, independent of other patients."""
    numeric = matrix.apply(pd.to_numeric, errors="raise")
    if np.isinf(numeric.to_numpy(dtype=float)).any():
        raise ValueError("infinite probe intensities")
    names = [str(probe_to_symbol.get(str(p)) or "").strip().upper() for p in numeric.index]
    numeric.index = pd.Index(names, name="gene")
    mapped = numeric.loc[numeric.index != ""].dropna(how="all")
    if mapped.empty:
        raise ValueError("no probes could be mapped to gene symbols")
    return mapped.groupby(level=0, sort=False).median()


def save_expression(matrix: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() != ".gz":
        matrix.to_csv(path, index=True, lineterminator="\n")
        return
    # No path or timestamp in the gzip header. Equivalent inputs in a new
    # directory retain the same content hash in the output manifest.
    with path.open("wb") as handle, gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as stream:
        matrix.to_csv(stream, index=True, lineterminator="\n", compression=None)


def bh_fdr(values: Iterable[float]) -> np.ndarray:
    p = np.asarray(list(values), dtype=float)
    result = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    if not valid.any():
        return result
    order = np.argsort(p[valid])
    sorted_p = p[valid][order]
    n = len(sorted_p)
    adjusted = sorted_p * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    valid_indices = np.flatnonzero(valid)
    result[valid_indices[order]] = adjusted
    return result


def differential_expression_limma(
    expression_path: Path,
    metadata_path: Path,
    output_path: Path,
    *,
    condition_column: str,
    group1: list[str],
    group2: list[str],
    comparison: str,
    timeout: int = 1800,
    input_type: str = "log_expression",
    pair_column: str = "",
    adjustment_columns: tuple[str, ...] = (),
) -> None:
    """Run limma on a matrix where rows are genes and columns are samples."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if input_type not in {"counts", "estimated_counts", "log_expression"}:
        raise ValueError("input_type must be counts, estimated_counts or log_expression")
    if (len(set(adjustment_columns)) != len(adjustment_columns)
            or any(not re.fullmatch(r"adjust_[0-9]+", name) for name in adjustment_columns)):
        raise ValueError("adjusters must be uniquely encoded numeric columns")
    design_path = Path(str(output_path) + ".design.csv")
    rscript = shutil.which("Rscript") or shutil.which("Rscript.exe")
    if not rscript:
        raise RuntimeError("Rscript is required for limma differential expression")
    script = Path(__file__).with_name("limma_contrasts.R")
    proc = subprocess.run(
        [
            rscript,
            "--vanilla",
            str(script),
            str(expression_path),
            str(metadata_path),
            str(output_path),
            condition_column,
            ",".join(group1),
            ",".join(group2),
            comparison,
            input_type,
            pair_column,
            *([",".join(adjustment_columns)] if adjustment_columns else []),
        ],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"limma failed for {comparison}: {(proc.stderr or proc.stdout)[-3000:]}"
        )
    if not design_path.exists():
        raise RuntimeError("limma did not export its design matrix")
