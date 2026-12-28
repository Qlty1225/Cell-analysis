"""Reproduce plot bytes despite unrelated random draws and time metadata."""

import matplotlib.pyplot as plt
import numpy as np
import pytest

from analysis.figure_export import save_stable, shap_summary


def test_pdf_and_svg_contain_no_clock_and_use_stable_ids(tmp_path):
    before = plt.rcParams["svg.hashsalt"]
    outputs = []
    for name in ("first", "second"):
        fig, ax = plt.subplots(figsize=(1.4, 1.4))
        ax.plot([0, 1])
        target = tmp_path / name / "plot.png"
        target.parent.mkdir()
        for extension in (".png", ".pdf", ".svg"):
            save_stable(fig, target.with_suffix(extension))
        plt.close(fig)
        files = [target.with_suffix(s).read_bytes() for s in (".png", ".pdf", ".svg")]
        assert b"/CreationDate" not in files[1]
        assert b"<dc:date>" not in files[2]
        outputs.append(files)
    assert outputs[0] == outputs[1] and before == plt.rcParams["svg.hashsalt"]


def test_shap_beeswarm_uses_local_seed_and_preserves_inputs(tmp_path, monkeypatch):
    pytest.importorskip("shap")
    generator = np.random.default_rng(12)
    inputs = generator.normal(size=(64, 3))
    values = generator.normal(size=(64, 3))
    original = values.copy()
    # Compare actual rendered point positions. Keep this fast at low resolution.
    plots = []

    def capture(fig, path, **kwargs):
        plots.append([col.get_offsets().copy() for ax in fig.axes for col in ax.collections
                      if len(col.get_offsets()) >= 2])
        plt.close(fig)

    initial = np.random.get_state()
    try:
        for ambient, seed in [(5, 17), (19, 17), (5, 23)]:
            np.random.seed(ambient)
            before = np.random.get_state()
            shap_summary(values, inputs, feature_names=["A", "B", "C"], seed=seed)
            capture(plt.gcf(), None)
            after = np.random.get_state()
            assert before[2:] == after[2:] and np.array_equal(before[1], after[1])
        assert len(plots) == 3 and len(plots[0]) >= 3
        np.testing.assert_array_equal(np.vstack(plots[0]), np.vstack(plots[1]))
        assert not np.array_equal(np.vstack(plots[0]), np.vstack(plots[2]))
        np.testing.assert_array_equal(values, original)
    finally:
        np.random.set_state(initial)


def test_shap_plot_failure_cannot_report_a_completed_figure(monkeypatch, tmp_path):
    shap = pytest.importorskip("shap")

    def bad_plot(*args, **kwargs):
        plt.figure()
        raise ValueError("cannot render")

    monkeypatch.setattr(shap, "summary_plot", bad_plot)
    old = set(plt.get_fignums())
    with pytest.raises(ValueError, match="cannot render"):
        shap_summary(np.zeros((3, 2)), np.zeros((3, 2)), seed=42)
    assert set(plt.get_fignums()) == old
