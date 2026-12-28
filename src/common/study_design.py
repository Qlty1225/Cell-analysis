"""Prospective endpoint planning and unit-level design checks for cohort analyses."""
from __future__ import annotations

import csv
import math
from decimal import Decimal
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

# A guard against a near-zero effect or an incorrectly scaled protocol input.
_MAX_N = 10_000_000


def read_metadata(path: Path, *, index_header_optional=False) -> pd.DataFrame:
    """Read UTF-8 records as strings without implicit indexing or skipped rows."""
    path = Path(path)
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    try:
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle, delimiter=delimiter, strict=True)
            header = next(reader, [])
            if (len(header) < 2 or len({s.strip().casefold() for s in header}) != len(header)
                    or any(not s.strip() for s in header[int(index_header_optional):])):
                raise ValueError(f"missing or duplicate columns in {path.name}")
            rows = []
            for row in reader:
                if len(row) != len(header):
                    raise ValueError(f"unexpected field count in {path.name} at line {reader.line_num}")
                rows.append(row)
    except csv.Error as exc:
        raise ValueError(f"invalid delimited file: {path.name}") from exc
    if not rows:
        raise ValueError(f"no records in {path.name}")
    return pd.DataFrame(rows, columns=header, dtype=str)


def _number(config, name, *, minimum=0.0, maximum=math.inf, allow_zero=False):
    value = config.get(name)
    if (isinstance(value, bool) or not isinstance(value, (int, float)) or value > 1e300 or value < -1e300
            or not math.isfinite(value)
            or not (minimum < value < maximum or (allow_zero and value == 0))):
        raise ValueError(f"invalid sample-size assumption: {name}")
    return value


def _group_counts(n, ratio, paired):
    if paired:
        return {"pairs": n}
    return {"reference": n, "case": max(2, math.ceil(n * Decimal(str(ratio))))}


def plan_sample_size(config: dict[str, Any]) -> dict:
    """Two-sided power for a specified endpoint, or precision of a fixed binary rule.

    This never estimates an effect from the data being audited. Multiple primary
    comparisons divide the planning alpha. No genome-wide BH power is implied.
    """
    from scipy.stats import nct, norm, t

    if not isinstance(config, dict) or not config:
        raise ValueError("sample_size must be an object")
    method = config.get("method")
    specific = {
        "two_sample_t": {"difference", "sd", "power"},
        "paired_t": {"difference", "sd", "power"},
        "two_proportions": {"reference_rate", "case_rate", "power"},
        "sensitivity_specificity": {"half_width"},
    }
    common = {"alpha", "comparisons", "attrition", "method", "ratio", "justification"}
    if (not isinstance(method, str) or method not in specific
            or set(config) != common | specific[method]
            or not isinstance(config.get("justification"), str) or not config["justification"].strip()):
        raise ValueError("specify one supported method, its assumptions and their justification")
    comparisons = config["comparisons"]
    if type(comparisons) is not int or not 1 <= comparisons <= _MAX_N:
        raise ValueError("comparisons must be a positive integer")
    alpha = _number(config, "alpha", maximum=1) / comparisons
    attrition = _number(config, "attrition", maximum=1, allow_zero=True)
    ratio = _number(config, "ratio", maximum=_MAX_N)
    if not 0 < alpha / 2 < .5 or not math.isfinite(norm.isf(alpha / 2)):
        raise ValueError("alpha is outside numerical precision")
    if method != "two_sample_t" and ratio != 1:
        raise ValueError("unequal allocation is supported only for independent means")
    paired = method == "paired_t"
    result = {"assumptions": config.copy(), "alpha_per_test": alpha, "sides": 2}
    if method == "sensitivity_specificity":
        if comparisons < 2:
            raise ValueError("count both sensitivity and specificity in the error budget")
        # Wilson interval half-width is largest at proportion 0.5.
        half_width = _number(config, "half_width", maximum=.5)
        z = norm.isf(alpha / 2)
        if half_width < z / (2 * math.sqrt(_MAX_N + z*z)):
            raise ValueError("sample size exceeds search bound")
        n = max(2, math.ceil(z*z * (1 / (4*half_width**2) - 1)))
        result["maximum_half_width"] = float(z / (2 * math.sqrt(n + z*z)))
        result["model"] = "Wilson intervals for sensitivity and specificity at a fixed threshold"
    else:
        power = _number(config, "power", minimum=alpha, maximum=1)
        if method == "two_proportions":
            p = _number(config, "reference_rate", maximum=1)
            q = _number(config, "case_rate", maximum=1)
            if p == q:
                raise ValueError("the prespecified rates must differ")
            mean = (p + q) / 2
            bound = norm.isf(alpha / 2) * math.sqrt(2 * mean * (1 - mean))
            sigma = math.sqrt(p*(1-p) + q*(1-q))
            result["model"] = "two independent proportions, normal approximation without continuity correction"

            def probability(n):
                shift = abs(p - q) * math.sqrt(n)
                return float(norm.cdf((shift - bound)/sigma) + norm.cdf((-shift - bound)/sigma))
        else:
            effect = _number(config, "difference") / _number(config, "sd")
            if not math.isfinite(effect):
                raise ValueError("invalid standardized effect")
            result["standardized_difference"] = effect
            result["model"] = ("paired t, SD of within-subject differences" if paired
                               else "independent two-sample t, common within-group SD")

            def probability(n):
                other = _group_counts(n, ratio, paired).get("case")
                df = n - 1 if paired else n + other - 2
                scale = math.sqrt(n if paired else n * other / (n + other))
                critical = t.isf(alpha / 2, df)
                return float(nct.sf(critical, df, effect * scale) + nct.cdf(-critical, df, effect * scale))

        # Find the smallest integer reference arm (or complete-pair count).
        lo, hi = 1, 2
        while probability(hi) < power and hi < _MAX_N:
            lo, hi = hi, min(_MAX_N, 2 * hi)
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if probability(mid) >= power:
                hi = mid
            else:
                lo = mid
        n = hi
        result["planned_power"] = probability(n)
        if not power <= result["planned_power"] <= 1:
            raise ValueError("no finite target within the sample-size search bound")
    counts = _group_counts(n, ratio, paired)
    if max(counts.values()) > _MAX_N:
        raise ValueError("sample size exceeds search bound")
    result["analyzable"] = counts
    result["recruit"] = {key: math.ceil(Decimal(count) / (1 - Decimal(str(attrition))))
                         for key, count in counts.items()}
    if method == "two_proportions":
        result["minimum_expected_cell"] = n * min(p, q, 1-p, 1-q)
        if result["minimum_expected_cell"] < 5:
            result["warning"] = "sparse expected counts, check the design with an exact or simulated test"
    return result


def adjustment_matrix(metadata: pd.DataFrame, study: dict) -> pd.DataFrame:
    """Use the same numeric encodings in the rank audit and in the analysis.

    Site is categorical even when it has numerical labels. In a paired model
    subject effects already account for all time-invariant predictors.
    """
    columns = list(dict.fromkeys([study["center"], *study["covariates"]]))
    numeric = study.get("continuous_covariates", [])
    categorical = [col for col in columns if col not in numeric]
    rows = metadata[columns].apply(lambda col: col.astype(str).str.strip())
    design = pd.get_dummies(rows[categorical], columns=categorical, drop_first=True, dtype=float)
    if numeric:
        values = rows[numeric].apply(pd.to_numeric, errors="coerce")
        if not np.isfinite(values).all().all():
            raise ValueError("missing or non-finite numeric covariate")
        design = pd.concat([design, values.astype(float)], axis=1)
    if not design.columns.is_unique:
        raise ValueError("ambiguous covariate encoding")
    if study["pairing"] == "paired" and not design.empty:
        donors = metadata[study["unit"]].astype(str).str.strip()
        design = design.loc[:, design.groupby(donors).nunique().gt(1).any()]
    return design


def _audit_units(metadata, study, *, planning):
    required = ["species", "tissue", "unit", "group", "case_definition", "exclusions",
                "pairing", "precision", "center"]
    if planning:
        required.extend(["primary_endpoint", "unit_evidence", "reference", "case"])
    missing = [k for k in required if not isinstance(study.get(k), str) or not study[k].strip()]
    if not isinstance(study.get("covariates"), list):
        missing.append("covariates")
    if missing:
        return {"status": "incomplete", "missing_fields": missing}
    paired = study["pairing"] == "paired"
    if study["pairing"] != "independent" and not (paired and planning):
        return {"status": "requires_paired_model"}
    unit, group, center = (study[k] for k in ("unit", "group", "center"))
    if (any(not isinstance(k, str) or not k.strip() for k in study["covariates"])
            or len(set(study["covariates"])) != len(study["covariates"])):
        return {"status": "invalid_columns"}
    covariates = list(dict.fromkeys([center, *study["covariates"]]))
    fields = [unit, group, *covariates]
    if (not metadata.columns.is_unique or len(set(fields)) != len(fields)
            or not set(fields).issubset(metadata)):
        return {"status": "invalid_columns", "missing_columns": sorted(set(fields) - set(metadata))}
    if metadata.empty or metadata[fields].isna().any().any():
        return {"status": "missing_metadata"}
    numeric = study.get("continuous_covariates", [])
    if (not isinstance(numeric, list) or any(not isinstance(c, str) for c in numeric)
            or len(set(numeric)) != len(numeric)
            or not set(numeric).issubset(covariates) or center in numeric):
        return {"status": "invalid_continuous_covariate"}
    rows = metadata[fields].apply(lambda col: col.astype(str).str.strip())
    if rows.apply(lambda s: s.str.casefold().isin({"", "na", "n/a", "nan", "null", "unknown", "missing"})).any().any():
        return {"status": "missing_metadata"}
    rows = rows.drop_duplicates().reset_index(drop=True)
    if rows.duplicated([unit, group] if paired else [unit]).any():
        return {"status": "conflicting_units"}
    counts = rows[group].value_counts()
    if planning and ({study["reference"], study["case"]} != set(counts.index)
                     or study["reference"] == study["case"]):
        return {"status": "contrast_mismatch"}
    if paired and not rows.groupby(unit).size().eq(2).all():
        return {"status": "incomplete_pairs"}
    table = pd.crosstab(rows[center], rows[group])
    verified = (not planning and "unit_source" not in metadata) or (
        "unit_source" in metadata and
        metadata["unit_source"].fillna("").astype(str).str.strip().eq("annotated").all()
    )
    try:
        design = adjustment_matrix(rows, study)
    except ValueError:
        return {"status": "missing_metadata"}
    if paired:
        # Within-pair differences eliminate all donor-constant effects, including site.
        design.index = pd.MultiIndex.from_frame(rows[[unit, group]])
        design = design.xs(study["case"], level=1) - design.xs(study["reference"], level=1)
    else:
        arms = pd.get_dummies(rows[group], drop_first=True, dtype=float)
        design = pd.concat([arms, design], axis=1)
    matrix = np.column_stack([np.ones(len(design)), design.to_numpy(dtype=float)])
    rank = int(np.linalg.matrix_rank(matrix))
    if len(counts) != 2 or min(counts) < 2:
        status = "insufficient_units"
    elif rank != matrix.shape[1]:
        status = "confounded"
    elif rank >= len(design):
        status = "no_residual_df"
    elif not verified:
        status = "unverified_units"
    else:
        status = "estimable"
    return {"status": status, "pairing": study["pairing"], "observed_units": len(design),
            "independent_units": len(design) if verified else None, "rank": rank,
            "adjustment_columns": matrix.shape[1] - (1 if paired else len(counts)),
            "design_columns": matrix.shape[1], "residual_df": len(design) - rank,
            "groups": counts.to_dict(), "cross_table": table.to_dict(orient="index")}


def audit_study_design(metadata: pd.DataFrame, study: dict) -> dict:
    """Assess independent units and model rank separately from the planning target."""
    if not isinstance(study, dict):
        return {"status": "invalid_plan"}
    planning = "sample_size" in study
    result = _audit_units(metadata, study, planning=planning)
    if not planning:
        return result
    try:
        target = plan_sample_size(study["sample_size"])
        if (study["sample_size"]["method"] == "paired_t") != (study.get("pairing") == "paired"):
            raise ValueError("pairing and sample-size assumptions disagree")
    except (ValueError, OverflowError) as exc:
        return {"status": "invalid_plan", "reason": str(exc)}
    observed = None
    status = "unverifiable"
    if result["status"] == "estimable":
        if study["pairing"] == "paired":
            observed = {"pairs": result["independent_units"]}
        else:
            observed = {arm: result["groups"][study[arm]] for arm in ("reference", "case")}
        enough = all(observed[k] >= v for k, v in target["analyzable"].items())
        status = "meets_target" if enough else "shortfall"
        if target.get("warning"):
            status = "requires_review"
    result["sample_size"] = {**target, "observed": observed, "status": status}
    return result
