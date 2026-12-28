"""Shared deterministic figure export for analysis scripts and independent replay."""
from __future__ import annotations

import inspect
from contextlib import contextmanager
from pathlib import Path
from threading import RLock

import numpy as np


def save_stable(fig, path, **kwargs):
    """Suppress runtime timestamps and UUIDs without changing plot coordinates."""
    import matplotlib as mpl

    suffix = Path(path).suffix.lower()
    if suffix == ".pdf":
        kwargs["metadata"] = {"CreationDate": None, "ModDate": None, **kwargs.get("metadata", {})}
    elif suffix == ".svg":
        kwargs["metadata"] = {"Date": None, **kwargs.get("metadata", {})}
    with mpl.rc_context({"svg.hashsalt": "liverbio-figures"}):
        fig.savefig(path, **kwargs)


_LEGACY_LOCK = RLock()


@contextmanager
def legacy_random_state(seed):
    """Limit the effect of legacy SHAP calls that use the NumPy module RNG."""
    with _LEGACY_LOCK:
        state = np.random.get_state()
        try:
            np.random.seed(seed)
            yield
        finally:
            np.random.set_state(state)


def shap_summary(values, data, *, seed, **kwargs):
    """Give each beeswarm its own jitter sequence. Close partial plots on error."""
    import matplotlib.pyplot as plt
    import shap

    old = set(plt.get_fignums())
    try:
        # SHAP may sort or jitter inputs in-place. Do not change the exported data.
        values, data = values.copy(), data.copy()
        if "rng" in inspect.signature(shap.summary_plot).parameters:
            shap.summary_plot(values, data, rng=np.random.default_rng(seed), show=False, **kwargs)
        else:
            with legacy_random_state(seed):
                shap.summary_plot(values, data, show=False, **kwargs)
    except Exception:
        for number in set(plt.get_fignums()) - old:
            plt.close(number)
        raise
