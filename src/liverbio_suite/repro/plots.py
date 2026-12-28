"""Four prespecified panels. Only aggregate labels enter the export."""
from __future__ import annotations

import textwrap

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import leaves_list, linkage
from sklearn.decomposition import PCA

from analysis.figure_export import save_stable

from .files import encode

PANELS = ("A_pca", "B_differential", "C_expression", "D_pathways")
BLUE, ORANGE, INK = "#176D89", "#B54519", "#162E40"
NEUTRAL, GRID = "#90A6AF", "#DFE7EB"


def _title(ax, title, note):
    ax.set_title(title, loc="left", pad=23, fontsize=13, weight="bold", color=INK)
    ax.text(0, 1.02, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color="#436072")
    ax.set_axisbelow(True)


def _save(fig, output, name):
    try:
        for ext in ("png", "pdf"):
            save_stable(fig, output / f"{name}.{ext}", dpi=300, bbox_inches="tight",
                        pad_inches=.12, facecolor="white")
    finally:
        plt.close(fig)


def _scores(values, labels, summary, output):
    model = PCA(n_components=2, svd_solver="full")
    scores = model.fit_transform(values.T)
    if not np.isfinite(model.explained_variance_ratio_).all():
        raise ValueError("no variance for PCA")
    fig, ax = plt.subplots(figsize=(5.7, 4.1))
    ax.grid(color=GRID, lw=.6)
    for arm, color, symbol in zip(("reference", "case"), (BLUE, ORANGE), ("o", "^")):
        name = summary[arm]
        mask = labels == name
        ax.scatter(*scores[mask].T, marker=symbol, color=color, s=32, edgecolor="white", lw=.4,
                   alpha=.9, label=f"{name} (n={int(mask.sum())})")
    ax.legend(loc="best", fontsize=8, framealpha=.88)
    pc = 100 * model.explained_variance_ratio_
    ax.set(xlabel=f"PC1 ({pc[0]:.1f}%)", ylabel=f"PC2 ({pc[1]:.1f}%)")
    _title(ax, "Sample profile", f"Centered expression  /  {len(values):,} tested genes")
    _save(fig, output, PANELS[0])
    return {"scores": scores.tolist(), "variance_percent": pc.tolist()}


def _differential(result, summary, output):
    y = -np.log10(np.maximum(result["adj.P.Val"].to_numpy(), np.finfo(float).tiny))
    x = result["logFC"].to_numpy()
    hits = result["adj.P.Val"].to_numpy() < summary["fdr"]
    fig, ax = plt.subplots(figsize=(5.7, 4.1))
    for mask, color, label in [(~hits, NEUTRAL, "Other"), (hits & (x < 0), BLUE, "Lower"),
                               (hits & (x >= 0), ORANGE, "Higher")]:
        ax.scatter(x[mask], y[mask], color=color, s=6, alpha=.65, linewidths=0, rasterized=True,
                   label=f"{label} ({int(mask.sum()):,})")
    ax.axhline(-np.log10(summary["fdr"]), color=INK, ls="--", lw=.75)
    ax.legend(fontsize=8, markerscale=1.6, loc="upper left", bbox_to_anchor=(1.01, 1),
              frameon=False, borderaxespad=0)
    ax.set(xlabel="Expression contrast (log2 scale)", ylabel="−log10(BH-adjusted P)")
    _title(ax, "Differential expression", f"{summary['case']} minus {summary['reference']}  /  BH FDR < 0.05")
    _save(fig, output, PANELS[1])


def _heatmap(values, genes, labels, summary, output):
    sd = values.std(axis=1)
    top = [i for i in np.argsort(-sd, kind="stable") if sd[i] > 0][:20]
    if len(top) < 2:
        raise ValueError("too few variable genes to cluster")
    z = (values[top] - values[top].mean(axis=1, keepdims=True)) / sd[top, None]
    cols = leaves_list(linkage(z.T, method="average", metric="euclidean"))
    rows = leaves_list(linkage(z, method="average", metric="euclidean"))
    fig = plt.figure(figsize=(6.7, 5.4))
    ax = fig.add_axes([.18, .13, .71, .70])
    group = fig.add_axes([.18, .84, .71, .025])
    cb = fig.add_axes([.915, .31, .015, .37])
    im = ax.imshow(z[rows][:, cols], vmin=-2.5, vmax=2.5, cmap="RdBu_r", aspect="auto",
                   interpolation="nearest")
    ax.set_yticks(np.arange(len(top)), labels=np.asarray(genes)[top][rows], fontsize=7.4)
    ax.set_xticks([])
    ax.set_xlabel(f"Clustered samples (n={len(labels)})")
    group.imshow((labels[cols] == summary["case"])[None, :], cmap=ListedColormap([BLUE, ORANGE]),
                 interpolation="nearest", aspect="auto")
    group.axis("off")
    fig.colorbar(im, cax=cb, label="Gene z-score")
    fig.text(.18, .96, "Most variable genes", fontsize=13, weight="bold", color=INK)
    fig.text(.18, .915, "Average linkage  /  Euclidean distance", fontsize=8.4, color="#436072")
    legend = [Line2D([], [], marker="s", lw=0, color=col, label=summary[key])
              for col, key in [(BLUE, "reference"), (ORANGE, "case")]]
    group.legend(handles=legend, loc="lower right", bbox_to_anchor=(1, 1), ncol=2, fontsize=8,
                 frameon=False, columnspacing=.7, handletextpad=.15)
    _save(fig, output, PANELS[2])
    return {"genes": np.asarray(genes)[top][rows].tolist(), "column_order": cols.tolist()}


def _pathways(family, summary, output):
    significant = family[family["p.adjust"] < summary["fdr"]]
    if not significant.empty:
        rows = significant.head(10).iloc[::-1]
        names = ["\n".join(textwrap.wrap(x, 42)) for x in rows.description]
        height = max(3.2, .36*sum(1 + s.count("\n") for s in names) + 1.25)
        fig, ax = plt.subplots(figsize=(5.1, height))
        ax.barh(np.arange(len(rows)), -np.log10(np.maximum(rows["p.adjust"], np.finfo(float).tiny)),
                color=BLUE, height=.58)
        ax.set_yticks(np.arange(len(rows)), labels=names, fontsize=8)
        ax.set_xlabel("−log10(BH-adjusted P)")
        ax.grid(axis="x", color=GRID, lw=.65)
        _title(ax, "Enriched gene sets",
               f"{len(significant)} of {len(family)} pass BH FDR < 0.05  /  showing {len(rows)}")
    else:
        fig, ax = plt.subplots(figsize=(5.7, 4.1))
        if summary["pathway_status"] == "valid_negative":
            ax.hist(family["p.adjust"], bins=np.linspace(0, 1, 21), color=BLUE, edgecolor="white")
            ax.axvline(.05, color=ORANGE, ls="--")
            ax.set(xlabel="BH-adjusted P", ylabel="Gene sets")
            _title(ax, "Gene-set test results", f"No significant terms among {len(family)} tests at FDR < 0.05")
        else:
            ax.hist(family["measured_size"], bins=18, color=BLUE, edgecolor="white")
            ax.set(xlabel="Measured genes in each set", ylabel="Gene sets")
            _title(ax, "Gene-set coverage", "No genes passed BH correction. Enrichment was not tested.")
    _save(fig, output, PANELS[3])
    return {"displayed": significant.head(10).term.tolist(), "status": summary["pathway_status"]}


def draw_bulk(expression, conditions, result, family, summary, output):
    folder = output / "figures"
    folder.mkdir()
    values = expression.to_numpy(dtype=float)
    if summary["model_input"] != "log_expression":
        values = np.log2(1 + values * 1e6 / values.sum(axis=0))
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.labelcolor": INK,
                         "axes.edgecolor": NEUTRAL, "xtick.color": INK, "ytick.color": INK}):
        labels = conditions.to_numpy()
        scores = _scores(values, labels, summary, folder)
        _differential(result, summary, folder)
        cluster = _heatmap(values, expression.index, labels, summary, folder)
        pathways = _pathways(family, summary, folder)
    # Local comparison only. Per-sample coordinates do not enter the ZIP.
    (output / "plot_data.json").write_bytes(encode({
        "pca": scores, "heatmap": cluster, "pathways": pathways,
        "volcano": {"source": "differential.csv", "axes": ["logFC", "adj.P.Val"]},
    }))
