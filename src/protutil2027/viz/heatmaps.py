"""PST/AS clustermaps and per-gene pairwise event combination heatmaps."""

from __future__ import annotations

from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from ..models.events import BoundaryMode
from ..models.gene import Gene
from ..scoring.pst import compute_heatmap_category_matrix


def plot_gene_pairwise_heatmap(
    gene: Gene,
    ax: Axes,
    weight: bool = True,
    mode: BoundaryMode = BoundaryMode.CDS,
) -> Axes:
    """Render the NxN categorical (TSS/TTS/AS combination) heatmap for a single Gene."""
    transcripts = gene.transcripts
    n = len(transcripts)
    if n == 0:
        return ax

    transcript_ids = [t.transcript_id for t in transcripts][::-1]
    ax.set_yticks(list(range(n + 1)))
    ax.set_xticks([i + 0.5 for i in range(n)])
    ax.set_xticklabels(transcript_ids, rotation=45, ha="right")
    ax.get_yaxis().set_visible(False)

    color_list = ["white", "crimson", "limegreen", "cornflowerblue", "gold", "purple", "cyan", "black"]
    cmap = colors.ListedColormap(color_list)
    bounds = [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5]
    norm = colors.BoundaryNorm(bounds, cmap.N)

    event_matrix = compute_heatmap_category_matrix(gene, mode=mode)
    ax.pcolor(np.fliplr(event_matrix), cmap=cmap, norm=norm)

    events = ["Promoter", "TTS", "SJ", "Promoter + TTS", "Promoter + SJ", "TTS + SJ", "All"]
    patches = [mpatches.Patch(color=color_list[i + 1], label=events[i]) for i in range(len(events))]
    ax.legend(handles=patches, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)

    res = gene.analyze(mode)
    if weight:
        max_w = float(np.max(res.weight_mat)) if res.weight_mat.size else 0.0
        alphas = np.zeros_like(res.weight_mat) if max_w == 0 else np.fliplr(res.weight_mat / max_w)
    else:
        alphas = np.ones((n, n))

    for i in range(n):
        for j in range(n):
            ax.add_patch(Rectangle((n - 1 - i, n - 1 - j), 1, 1, alpha=1.0 - alphas[i, j], facecolor="white"))
    return ax


def _plot_clustermap_with_fallback(
    df: pd.DataFrame,
    save_path: str | Path | None,
    title: str,
    dpi: int = 300,
) -> Figure:
    """Use seaborn.clustermap when available, falling back to matplotlib imshow."""
    try:
        import seaborn as sns  # type: ignore[import-not-found]

        grid = sns.clustermap(df, cmap=sns.color_palette("YlOrBr", as_cmap=True), col_cluster=False)
        fig = grid.fig
        fig.suptitle(title, y=1.02)
    except ImportError:
        fig, ax = plt.subplots(figsize=(8, max(4, min(14, len(df) * 0.25))))
        im = ax.imshow(df.to_numpy(dtype=float), cmap="YlOrBr", aspect="auto", vmin=0.0, vmax=1.0)
        ax.set_xticks(range(len(df.columns)))
        ax.set_xticklabels(df.columns, rotation=30, ha="right")
        if len(df) <= 40:
            ax.set_yticks(range(len(df.index)))
            ax.set_yticklabels(df.index, fontsize=8)
        else:
            ax.set_ylabel(f"Genes (n={len(df)})")
        fig.colorbar(im, ax=ax, label="Score")
        ax.set_title(title)
        fig.tight_layout()

    if save_path is not None:
        out = Path(save_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
    return fig


def plot_pst_heatmap(df: pd.DataFrame, save_path: str | Path | None = None, dpi: int = 300) -> Figure:
    """Plot the gene x PST score heatmap."""
    return _plot_clustermap_with_fallback(df, save_path, "Alternative Promoter / Splicing / Termination Scores", dpi=dpi)


def plot_as_heatmap(df: pd.DataFrame, save_path: str | Path | None = None, dpi: int = 300) -> Figure:
    """Plot the gene x AS subtype heatmap."""
    return _plot_clustermap_with_fallback(df, save_path, "Alternative Splicing Subtype Breakdown", dpi=dpi)
