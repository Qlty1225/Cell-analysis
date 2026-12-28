"""QC metric collection and gate evaluation for the integrated pipeline."""

from __future__ import annotations

import logging
import math
from pathlib import Path

import pandas as pd

from common.fingerprints import file_hash
from common.study_design import audit_study_design, read_metadata
from docking.utils import write_json

from .stage_paths import _integration_dir, _read_json

log = logging.getLogger("full_pipeline")


def _as_float(value) -> float | None:
    try:
        number = float(value)
        return number if math.isfinite(number) else None
    except (TypeError, ValueError) as exc:
        log.debug("non-numeric value %r: %s", value, exc)
        return None


def _min_affinity_text(values) -> str:
    """Return the numeric minimum of an affinity column as text."""
    numeric = pd.to_numeric(values, errors="coerce").dropna()
    return str(numeric.min()) if not numeric.empty else ""


def collect_qc_metrics(single_cell_root: Path, workdir: Path) -> dict:
    """Aggregate single-cell and downstream metrics for the QC gate."""
    data_dir = single_cell_root / "results" / "data"
    metrics: dict = {
        "single_cell": _read_json(single_cell_root / "results" / "summary.json"),
        "qc_thresholds": [],
        "doublet_rate": None,
        "doublet_rate_by_sample": [],
        "pseudobulk_used": None,
        "pseudobulk_warning": "",
        "knockout": {},
        "docking": {},
    }

    qc_threshold_csv = data_dir / "01_qc" / "fig_01_qc_thresholds.csv"
    if qc_threshold_csv.exists():
        try:
            threshold_frame = pd.read_csv(qc_threshold_csv)
            metrics["qc_thresholds"] = threshold_frame.to_dict(
                orient="records"
            )
        except (OSError, ValueError) as exc:
            log.warning(
                "could not read QC threshold CSV %s: %s",
                qc_threshold_csv,
                exc,
            )

    state_file = data_dir / "scDblFinder_status.txt"
    if state_file.is_file():
        lines = state_file.read_text(encoding="utf-8", errors="replace").splitlines()
        metrics["doublet_status"] = next(
            (s.partition(":")[2].strip() for s in lines if s.startswith("status:")), "unknown"
        )
    doublet_csv = (
        data_dir
        / "08_publication"
        / "fig_29_doublet_rate_by_sample.csv"
    )
    if not doublet_csv.exists():
        doublet_csv = (
            data_dir
            / "08_publication"
            / "fig_29_doublet_rate_sample.csv"
        )
    if metrics.get("doublet_status") in {"failed", "unknown", "not_applicable", "running"}:
        # An older report may still be present in a resumed directory.
        pass
    elif doublet_csv.exists():
        try:
            frame = pd.read_csv(doublet_csv)
            rates = pd.to_numeric(
                frame.get("doublet_rate", pd.Series(dtype=float)),
                errors="coerce",
            )
            metrics["doublet_rate_by_sample"] = frame.to_dict(
                orient="records"
            )
            if len(rates) and rates.between(0, 1).all():
                metrics["doublet_rate"] = float(rates.mean())
        except (OSError, ValueError) as exc:
            log.warning(
                "could not read doublet-rate CSV %s: %s",
                doublet_csv,
                exc,
            )
    else:
        doublet_tbl = (
            data_dir / "02_doublets" / "fig_02_doublet_results.csv"
        )
        if doublet_tbl.exists():
            try:
                frame = pd.read_csv(doublet_tbl)
                if (
                    "doublet_call" in frame.columns
                    and "sample" in frame.columns
                    and frame["sample"].notna().all()
                    and frame["doublet_call"].isin(["singlet", "doublet"]).all()
                ):
                    grouped = (
                        frame.groupby("sample")["doublet_call"]
                        .agg(
                            n_cells="count",
                            n_doublets=lambda series: int(
                                (
                                    series.astype(str).str.lower()
                                    == "doublet"
                                ).sum()
                            ),
                        )
                        .reset_index()
                    )
                    grouped["doublet_rate"] = (
                        grouped["n_doublets"] / grouped["n_cells"]
                    )
                    metrics["doublet_rate_by_sample"] = grouped.to_dict(
                        orient="records"
                    )
                    rates = pd.to_numeric(
                        grouped["doublet_rate"],
                        errors="coerce",
                    )
                    if rates.notna().any():
                        metrics["doublet_rate"] = float(rates.mean())
            except (OSError, ValueError) as exc:
                log.warning(
                    "could not read doublet results CSV %s: %s",
                    doublet_tbl,
                    exc,
                )

    inference = _read_json(data_dir / "de_inference_summary.json")
    if inference.get("status") == "completed":
        metrics["pseudobulk_used"] = inference.get("pseudobulk_used")
    warn_path = data_dir / "pseudobulk_warning.txt"
    if warn_path.exists():
        try:
            metrics["pseudobulk_warning"] = warn_path.read_text(
                encoding="utf-8",
                errors="replace",
            ).strip()
            metrics["pseudobulk_used"] = False
        except OSError as exc:
            log.warning(
                "could not read pseudobulk warning %s: %s",
                warn_path,
                exc,
            )

    integration = _integration_dir(workdir)
    ko_summary = _read_json(integration / "knockout_summary.json")
    metrics["knockout"] = ko_summary.get("knockout") or {}
    metrics["docking"] = _read_json(
        integration / "docking_summary.json"
    )
    return metrics


def evaluate_qc_gate(metrics: dict, config: dict) -> dict:
    """Turn collected metrics into an explicit pass/warn/fail gate."""
    formal = bool(config.get("formal"))
    if not config.get("enabled", True) and not formal:
        return {
            "status": "skipped",
            "checks": [],
            "summary": "QC gate disabled by configuration",
        }

    single_cell = metrics.get("single_cell") or {}
    checks: list[dict] = []
    fail_on_missing = formal or bool(config.get("fail_on_missing_metrics", False))
    design = metrics.get("study_design") or {}
    design_status = design.get("status")
    if design.get("pairing") == "paired" and design_status == "estimable":
        design_status = "requires_paired_model"
    if formal or design_status:
        ok = design_status == "estimable"
        checks.append({"name": "study_design", "ok": ok,
                       "level": "pass" if ok else ("fail" if formal else "warn"),
                       "message": str(design_status or "study design is missing")})
    if formal or config.get("require_sample_size") or "sample_size" in design:
        size_status = (design.get("sample_size") or {}).get("status")
        ok = size_status == "meets_target" and design_status == "estimable"
        checks.append({"name": "sample_size", "ok": ok,
                       "level": "pass" if ok else ("fail" if formal else "warn"),
                       "message": str(size_status or "sample-size plan is missing")})
    if metrics.get("doublet_status") in {"failed", "running", "unknown"}:
        checks.append({"name": "doublet_status", "ok": False, "level": "fail" if formal else "warn",
                       "message": "Doublet detection has no usable result"})
    for field in config.get("required_metrics", []):
        ok = _as_float(single_cell.get(field, metrics.get(field))) is not None
        checks.append({"name": field, "ok": ok, "level": "pass" if ok else "fail",
                       "message": f"{field} is " + ("available" if ok else "missing")})

    def check(
        name: str,
        value,
        threshold,
        message: str,
        missing_message: str,
        below_is_bad: bool = True,
    ) -> None:
        number = _as_float(threshold)
        if threshold is None or (below_is_bad and number == 0):
            return
        if number is None or number < 0 or (not below_is_bad and number > 1):
            checks.append({"name": name, "level": "fail", "ok": False,
                           "message": "invalid QC threshold"})
            return
        current = _as_float(value)
        if current is None:
            checks.append(
                {
                    "name": name,
                    "level": "fail" if fail_on_missing else "warn",
                    "ok": False,
                    "message": missing_message,
                }
            )
            return
        ok = current >= number if below_is_bad else current <= number
        checks.append(
            {
                "name": name,
                "level": "pass" if ok else "fail",
                "ok": ok,
                "message": message.format(
                    value=current,
                    threshold=number,
                ),
            }
        )

    check(
        "min_cells_after_qc",
        single_cell.get("n_cells_after_qc"),
        config.get("min_cells_after_qc"),
        "cells after QC = {value:.0f} (min {threshold:.0f})",
        "n_cells_after_qc metric is missing",
    )
    check(
        "min_genes",
        single_cell.get("n_genes"),
        config.get("min_genes"),
        "genes = {value:.0f} (min {threshold:.0f})",
        "n_genes metric is missing",
    )
    check(
        "min_deg_genes",
        single_cell.get("deg_total"),
        config.get("min_deg_genes"),
        "DEGs = {value:.0f} (min {threshold:.0f})",
        "deg_total metric is missing",
    )
    check(
        "max_doublet_rate",
        metrics.get("doublet_rate"),
        config.get("max_doublet_rate"),
        "doublet rate = {value:.3f} (max {threshold:.3f})",
        "doublet rate metric is missing",
        below_is_bad=False,
    )

    if config.get("require_pseudobulk"):
        ok = metrics.get("pseudobulk_used") is True
        checks.append({"name": "require_pseudobulk", "ok": ok,
                       "level": "pass" if ok else "fail",
                       "message": "Pseudobulk confirmed" if ok else
                       metrics.get("pseudobulk_warning") or "Pseudobulk not confirmed"})
    if formal and not any(c["name"] not in {"study_design", "sample_size"} for c in checks):
        checks.append({"name": "thresholds", "ok": False, "level": "fail",
                       "message": "Formal analysis requires explicit QC checks"})

    failed = [
        check_item
        for check_item in checks
        if check_item["level"] == "fail" and not check_item["ok"]
    ]
    warned = [
        check_item
        for check_item in checks
        if check_item["level"] == "warn" and not check_item["ok"]
    ]
    status = "fail" if failed else ("warn" if warned else "pass")
    return {
        "status": status,
        "checks": checks,
        "summary": (
            f"{len(failed)} failed, {len(warned)} warned"
            if checks
            else "no QC thresholds configured"
        ),
    }


def study_metadata_file(root: Path, study: dict) -> Path:
    if study.get("metadata_file"):
        return Path(study["metadata_file"]).expanduser()
    return root / "results" / "data" / "01_qc" / "sample_annotations.csv"


def _model_mismatch(data: Path, summary: dict, rows: pd.DataFrame, study: dict, audit: dict) -> str:
    """Check the actual primary DE fit, not the pre-QC sample annotation or cell counts."""
    if study["pairing"] != "independent":
        return "requires_paired_model"
    if audit["adjustment_columns"] or study["covariates"]:
        return "primary_model_missing_adjustment"
    if study["sample_size"]["method"] != "two_sample_t":
        return "endpoint_model_mismatch"
    state = _read_json(data / "de_inference_summary.json")
    mode = summary.get("dataset_mode")
    if (mode not in ("single_cell", "sample_level")
            or state.get("status") != "completed"
            or state.get("inference_level") != "sample_supported"
            or state.get("inference_unit") != "biological_sample"
            or state.get("pseudobulk_used") is not (mode == "single_cell")
            or (data / "pseudobulk_warning.txt").exists()):
        return "unverified_sample_inference"
    if (state.get("formula") != "~ condition" or state.get("case") != study["case"]
            or state.get("reference") != study["reference"]):
        return "fitted_contrast_mismatch"
    samples = data / "de_model_samples.csv"
    hashes = state.get("sha256")
    for path in (samples, data / "05_deg/fig_08_deg_all.csv", data / "05_deg/fig_09_deg_significant.csv"):
        if not isinstance(hashes, dict) or not path.is_file() or hashes.get(path.name) != file_hash(path):
            return "unverified_model_files"

    fitted = read_metadata(samples)
    key = study.get("sample_column")
    if key is None:
        keys = [c for c in ("sample_id", "sample") if c in rows]
        if len(keys) > 1:
            return "ambiguous_sample_column"
        key = keys[0] if keys else study["unit"]
    if (not isinstance(key, str) or key not in rows
            or list(fitted.columns) != ["sample_id", "condition"]):
        return "invalid_model_columns"
    registered = rows[key].str.strip()
    units = rows[study["unit"]].str.strip()
    for ids in (registered, units, fitted["sample_id"]):
        normalized = ids.str.casefold()
        if normalized.duplicated().any() or normalized.isin(
            {"", "na", "n/a", "nan", "null", "unknown", "missing"}
        ).any():
            return "invalid_or_repeated_unit"
    mapping = dict(zip(registered, rows[study["group"]].str.strip()))
    if (summary.get("n_samples") != len(fitted)
            or mapping != dict(zip(fitted["sample_id"], fitted["condition"]))):
        return "fitted_samples_mismatch"
    return ""


def _audit_registered_study(root: Path, study: dict, summary: dict, formal: bool) -> dict:
    if not isinstance(study, dict):
        return {"status": "invalid_plan"}
    try:
        metadata = study_metadata_file(root, study)
        if not metadata.is_file():
            return {"status": "missing_metadata"}
        digest = file_hash(metadata)
        rows = read_metadata(metadata)
        audit = audit_study_design(rows, study)
        audit["metadata_sha256"] = digest
        if formal and audit["status"] == "estimable" and "sample_size" in audit:
            reason = _model_mismatch(root / "results/data", summary, rows, study, audit)
            if reason:
                audit.update(status=reason, independent_units=None)
                audit["sample_size"].update(status="unverifiable", observed=None)
        if digest != file_hash(metadata):
            return {"status": "metadata_changed_during_qc"}
        return audit
    except (OSError, ValueError, TypeError) as exc:
        log.warning("Study metadata or fitted samples could not be verified (%s)", type(exc).__name__)
        return {"status": "invalid_metadata"}


def write_qc_metrics(
    workdir: Path,
    single_cell_root: Path,
    qc_config: dict,
) -> dict:
    """Collect and evaluate QC metrics, writing qc_metrics.json."""
    metrics = collect_qc_metrics(single_cell_root, workdir)
    study = qc_config.get("study_design")
    if study:
        metrics["study_design"] = _audit_registered_study(
            single_cell_root, study, metrics["single_cell"], bool(qc_config.get("formal"))
        )
    metrics["qc_gate"] = evaluate_qc_gate(metrics, qc_config)
    out_dir = _integration_dir(workdir)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_json(out_dir / "qc_metrics.json", metrics)
    return metrics
