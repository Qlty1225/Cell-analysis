"""Formal integrated QC must describe the samples used for the primary contrast."""
import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from common.fingerprints import file_hash
from pipeline import integration, qc


@pytest.fixture
def cohort(tmp_path):
    registry = tmp_path / "registry.tsv"
    study = json.loads((Path(__file__).resolve().parents[1] / "reproducibility" /
                        "example-study.json").read_text(encoding="utf-8"))
    study["metadata_file"] = str(registry)
    config = {"formal": True, "study_design": study, "min_genes": 10}
    rows = pd.DataFrame({"sample_id": [f"{i:03d}" for i in range(128)],
                         "donor_id": [f"D{i}" for i in range(128)],
                         "condition": ["control"] * 64 + ["case"] * 64,
                         "unit_source": "annotated", "site": "A"})
    rows.to_csv(registry, index=False, sep="\t", encoding="utf-8-sig")
    results = tmp_path / "results"
    data = results / "data"
    (data / "05_deg").mkdir(parents=True)
    (results / "summary.json").write_text(json.dumps(
        {"n_genes": 100, "n_samples": 128, "dataset_mode": "single_cell"}))
    (results / "pipeline_complete.json").write_text("{}")
    samples = data / "de_model_samples.csv"
    rows.iloc[::-1][["sample_id", "condition"]].to_csv(samples, index=False)
    state = {"status": "completed", "inference_level": "sample_supported",
             "inference_unit": "biological_sample", "pseudobulk_used": True,
             "formula": "~ condition", "case": "case", "reference": "control",
             "sha256": {"de_model_samples.csv": file_hash(samples)}}
    for name in ("fig_08_deg_all.csv", "fig_09_deg_significant.csv"):
        path = data / "05_deg" / name
        path.write_text("gene,p_val_adj\nA,0.04\n")
        state["sha256"][name] = file_hash(path)
    (data / "de_inference_summary.json").write_text(json.dumps(state))
    return config, registry, rows, data


def test_formal_verifies_id_mapping_and_preserves_exploratory_use(tmp_path, cohort):
    config, registry, _, data = cohort
    report = qc.write_qc_metrics(tmp_path, tmp_path, config)
    assert report["qc_gate"]["status"] == "pass"
    assert report["study_design"]["independent_units"] == 128
    assert report["study_design"]["metadata_sha256"] == file_hash(registry)
    (data / "de_model_samples.csv").unlink()
    assert qc.write_qc_metrics(tmp_path, tmp_path, config)["qc_gate"]["status"] == "fail"
    assert qc.write_qc_metrics(tmp_path, tmp_path, {**config, "formal": False})["qc_gate"]["status"] == "pass"


@pytest.mark.parametrize("fault", [
    "unrelated", "swapped", "unchecked_center", "unchecked_covariate", "repeated_donor",
    "repeated_sample", "duplicate_header", "tampered", "wrong_direction", "descriptive",
    "stale_summary", "stale_results", "pseudobulk_fallback",
])
def test_formal_rejects_registry_or_model_mismatch(tmp_path, cohort, fault):
    config, registry, rows, data = cohort
    inference = data / "de_inference_summary.json"
    state = json.loads(inference.read_text())
    if fault == "unrelated":
        rows["sample_id"] = "other" + rows.sample_id
    elif fault == "swapped":
        rows["condition"] = rows.condition.iloc[::-1].values
    elif fault == "unchecked_center":
        rows["site"] = ["A", "B"] * 64
    elif fault == "unchecked_covariate":
        rows["batch"] = ["A", "B"] * 64
        config["study_design"]["covariates"] = ["batch"]
    elif fault == "repeated_donor":
        rows.loc[0, "donor_id"] = rows.loc[1, "donor_id"]
    elif fault == "repeated_sample":
        rows.loc[0, "sample_id"] = rows.loc[1, "sample_id"]
    elif fault == "duplicate_header":
        rows = pd.concat([rows, rows[["sample_id"]]], axis=1)
    elif fault == "tampered":
        (data / "de_model_samples.csv").write_text("sample_id,condition\n000,control\n")
    elif fault == "wrong_direction":
        state.update(case="control", reference="case")
    elif fault == "descriptive":
        state.update(inference_level="descriptive_only")
    elif fault == "stale_summary":
        (data.parent / "summary.json").write_text(json.dumps(
            {"n_genes": 100, "n_samples": 4, "dataset_mode": "single_cell"}))
    elif fault == "stale_results":
        (data / "05_deg" / "fig_09_deg_significant.csv").write_text("gene,p_val_adj\nB,0.01\n")
    elif fault == "pseudobulk_fallback":
        state.update(pseudobulk_used=False)
    rows.to_csv(registry, index=False, sep="\t")
    inference.write_text(json.dumps(state))
    report = qc.write_qc_metrics(tmp_path, tmp_path, config)
    assert report["qc_gate"]["status"] == "fail"
    assert report["study_design"].get("sample_size", {}).get("status") != "meets_target"


def test_stage_signature_tracks_registry_model_and_design_code(tmp_path, cohort, monkeypatch):
    config, registry, rows, data = cohort
    args = SimpleNamespace(qc_gate=config)
    ctx = {"single_cell_root": tmp_path}

    def signature():
        return integration._stage_signature("01", args, tmp_path, ctx)

    old = signature()
    rows.loc[0, "donor_id"] = "other"
    rows.to_csv(registry, index=False, sep="\t", encoding="utf-8-sig")
    changed = signature()
    assert old != changed
    (data / "de_model_samples.csv").unlink()
    missing = signature()
    assert changed != missing
    original = integration._sha256_file
    monkeypatch.setattr(integration, "_sha256_file", lambda path:
                        "changed" if path.name == "study_design.py" else original(path))
    assert missing != signature()


def test_formal_start_stage_does_not_certify_skipped_qc(tmp_path, cohort, monkeypatch):
    config, *_ = cohort
    monkeypatch.setattr(integration, "STAGES", [("01", "single_cell", "QC")])
    args = SimpleNamespace(workdir=tmp_path, output=tmp_path, docking_config=tmp_path / "d.json",
                           config=tmp_path / "c.json", force=False, dry_run=False, start_stage="02",
                           qc_gate=config, skip_scrna=True, differential_abundance={"enabled": False})
    with pytest.raises(integration.IntegrationError, match="01"):
        integration.run_full_pipeline(args)
    args.start_stage = None
    assert integration.run_full_pipeline(args) == 0
    args.start_stage = "02"
    assert integration.run_full_pipeline(args) == 0
    (tmp_path / "registry.tsv").unlink()
    with pytest.raises(integration.IntegrationError, match="01"):
        integration.run_full_pipeline(args)


def test_formal_cannot_disable_qc_or_omit_sample_size(tmp_path, cohort):
    config, *_ = cohort
    config["enabled"] = False
    config["study_design"].pop("sample_size")
    gate = qc.write_qc_metrics(tmp_path, tmp_path, config)["qc_gate"]
    assert gate["status"] == "fail"
    assert any(check["name"] == "sample_size" and not check["ok"] for check in gate["checks"])
