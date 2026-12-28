"""Independent checks against stats::power.t.test & power.prop.test (two-sided, strict)."""
import math

import pandas as pd
import pytest

from common.study_design import audit_study_design, plan_sample_size
from pipeline.qc import evaluate_qc_gate


def plan(**changes):
    return dict({"method": "two_sample_t", "difference": 1, "sd": 2, "alpha": .05,
                 "power": .8, "comparisons": 1, "attrition": .1, "ratio": 1,
                 "justification": "preset for a software example"}, **changes)


def study(**changes):
    return dict({"species": "human", "tissue": "liver", "unit": "donor", "group": "arm",
                 "case_definition": "prespecified", "exclusions": "prespecified",
                 "pairing": "independent", "reference": "H", "case": "D",
                 "primary_endpoint": "score", "unit_evidence": "cohort subject dictionary",
                 "covariates": [], "center": "hospital", "precision": "mean difference",
                 "sample_size": plan()}, **changes)


def rows(n):
    return pd.DataFrame({"donor": [f"U{i:03d}" for i in range(2*n)], "arm": ["H"]*n + ["D"]*n,
                         "hospital": ["A", "B"]*n, "unit_source": "annotated"})


def test_target_and_recruitment_are_separate():
    target = plan_sample_size(plan())
    assert target["analyzable"] == {"reference": 64, "case": 64}
    assert target["recruit"] == {"reference": 72, "case": 72}
    assert target["planned_power"] == pytest.approx(.8014596, abs=2e-6)
    more = plan_sample_size(plan(ratio=1.5, comparisons=4))
    assert more["alpha_per_test"] == .0125
    assert more["analyzable"]["case"] == math.ceil(1.5 * more["analyzable"]["reference"])
    assert more["planned_power"] >= .8


def test_paired_difference_and_binary_endpoint():
    target = plan_sample_size(plan(method="paired_t"))
    assert target["analyzable"] == {"pairs": 34}
    assert target["recruit"] == {"pairs": 38}
    prop = plan(method="two_proportions", reference_rate=.1, case_rate=.2)
    del prop["difference"], prop["sd"]
    assert plan_sample_size(prop)["analyzable"] == {"reference": 199, "case": 199}
    wilson = plan(method="sensitivity_specificity", comparisons=2, half_width=.05)
    del wilson["difference"], wilson["sd"], wilson["power"]
    precision = plan_sample_size(wilson)
    assert .049 < precision["maximum_half_width"] <= .05
    assert "planned_power" not in precision
    assert precision["analyzable"]["reference"] == precision["analyzable"]["case"] == 498


@pytest.mark.parametrize("changes", [
    {"alpha": 0}, {"ratio": 0}, {"alpha": True}, {"sd": float("inf")}, {"difference": 0},
    {"power": .02}, {"power": "0.8"}, {"attrition": 1}, {"comparisons": 1.5},
    {"method": "paired_t", "ratio": 2}, {"method": "unrecognized"},
    {"justification": "  "}, {"effect_size": .4}, {"difference": 1e-12},
])
def test_reject_ambiguous_assumptions(changes):
    with pytest.raises(ValueError):
        plan_sample_size(plan(**changes))


def test_audit_guards_independence_rank_and_sufficiency():
    frame = rows(64)
    sufficient = audit_study_design(pd.concat([frame]*10), study())
    assert sufficient["status"] == "estimable"
    assert sufficient["sample_size"]["status"] == "meets_target"
    assert sufficient["sample_size"]["observed"] == {"reference": 64, "case": 64}
    assert "observed_power" not in sufficient["sample_size"]
    short = audit_study_design(pd.concat([rows(6)]*100), study())
    policy = {"formal": True, "min_genes": 1}
    metrics = {"study_design": short, "single_cell": {"n_genes": 1500}}
    assert short["status"] == "estimable"
    assert short["sample_size"]["status"] == "shortfall"
    assert evaluate_qc_gate(metrics, policy)["status"] == "fail"
    assert evaluate_qc_gate(metrics, {"min_genes": 1})["status"] == "warn"
    assert evaluate_qc_gate({"study_design": sufficient}, {"formal": True})["status"] == "fail"
    for field, value, expected in (("hospital", frame["arm"], "confounded"),
                                   ("unit_source", "sample_proxy", "unverified_units")):
        result = audit_study_design(frame.assign(**{field: value}), study())
        assert result["status"] == expected
        assert result["sample_size"]["status"] == "unverifiable"
        assert result["sample_size"]["observed"] is None
    assert audit_study_design(frame, study(case="X"))["status"] == "contrast_mismatch"
    assert audit_study_design(frame, study(unit_evidence=""))["status"] == "incomplete"
    assert audit_study_design(frame, study(sample_size=plan(method="paired_t")))["status"] == "invalid_plan"


def test_paired_analysis_counts_complete_donors_only():
    a = rows(34).iloc[:34]
    frame = pd.concat([a, a.assign(arm="D")], ignore_index=True)
    spec = study(pairing="paired", sample_size=plan(method="paired_t"))
    result = audit_study_design(frame, spec)
    assert result["status"] == "estimable" and result["independent_units"] == 34
    assert result["sample_size"]["observed"] == {"pairs": 34}
    assert result["residual_df"] == 33
    assert audit_study_design(frame.iloc[:-1], spec)["status"] == "incomplete_pairs"
    assert audit_study_design(frame.assign(hospital=frame["arm"]), spec)["status"] == "confounded"
    # An independent-only downstream model must still refuse the paired design.
    gate = evaluate_qc_gate({"study_design": result, "single_cell": {"n_genes": 44}},
                            {"formal": True, "min_genes": 1})
    assert gate["status"] == "fail"


def test_endpoint_count_requires_an_explicit_unit_source_and_unique_columns():
    assert audit_study_design(rows(64).drop(columns="unit_source"), study())["status"] == "unverified_units"
    assert audit_study_design(rows(64), study(covariates=["hospital", "hospital"]))["status"] == "invalid_columns"
    metadata = rows(64)
    metadata.loc[22, "donor"] = "unknown"
    result = audit_study_design(metadata, study())
    assert result["status"] == "missing_metadata"
    assert result["sample_size"]["observed"] is None


def test_continuous_and_categorical_design_has_consistent_df():
    frame = rows(7).assign(age=[21 + (i * 11) % 13 for i in range(14)], sex=["M", "F", "F", "M", "M", "F", "M"] * 2)
    result = audit_study_design(frame, study(covariates=["age", "sex"], continuous_covariates=["age"]))
    assert result["status"] == "estimable" and result["residual_df"] == 9
    assert result["design_columns"] == 5
    result = audit_study_design(frame.assign(age=1), study(covariates=["age"], continuous_covariates=["age"]))
    assert result["status"] == "confounded"
