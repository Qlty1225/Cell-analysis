"""Real synthetic ML runs must be independent of ambient RNG state."""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


def test_seeded_model_and_plot_exports(tmp_path):
    pytest.importorskip("shap")
    source = Path(__file__).resolve().parents[1] / "src/analysis/ml_analysis.py"
    rng = np.random.default_rng(73)
    samples = np.repeat([f"U{i:02}" for i in range(20)], 10)
    group = np.repeat(["case", "reference"] * 10, 10)
    annotation = pd.DataFrame({"sample": samples, "condition": group,
                               "celltype_annot": np.where(rng.random(200) <
                                                          np.where(group == "case", .65, .35), "A", "B")})
    qc = pd.DataFrame(rng.normal(size=(200, 4)), columns=[
        "nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"])
    qc["sample"] = samples
    expected = []
    for seed in (27, 308):
        work = tmp_path / str(seed)
        data = work / "results/data"
        (data / "04_annotation").mkdir(parents=True)
        (data / "01_qc").mkdir()
        annotation.to_csv(data / "04_annotation/fig_05_16_17_cell_annotations.csv", index=False)
        qc.to_csv(data / "01_qc/fig_01_qc_metrics.csv", index=False)
        command = ("import numpy as np,runpy,sys; np.random.seed(" + str(seed) +
                   ");sys.path.insert(0,sys.argv[1]);sys.argv=sys.argv[2:];"
                   "runpy.run_path(sys.argv[0],run_name='__main__')")
        subprocess.run([sys.executable, "-B", "-c", command, str(source.parent), str(source), str(work)],
                       cwd=work, env={**os.environ, "LIVER_ML_MODEL": "gbm", "MPLBACKEND": "Agg",
                                     "PYTHONHASHSEED": str(seed)}, timeout=300, check=True)
        summary = json.loads((data / "07_ml/ml_model_summary.json").read_bytes())
        assert summary["status"] == "completed" and summary["random_seed"] == 42
        expected.append([summary, (data / "07_ml/fig_43_44_45_ml_classification_results.csv").read_bytes(),
                         (work / "results/figures/07_ml/fig_25_ml_shap.png").read_bytes()])
    assert expected[0] == expected[1]
