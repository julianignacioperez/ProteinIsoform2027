"""Transcript exon and CDS structure visualization."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from ..models.events import BoundaryMode
from ..models.gene import Gene

PROTEIN_COLORS = ["slateblue", "firebrick", "springgreen", "goldenrod", "palevioletred", "black"]


def draw_exon_track(y_pos: int, flat_coords: tuple[int, ...], alpha: float, ax: Axes) -> Axes:
    """Draw transcript exon rectangles on `ax` at vertical level `y_pos`."""
    half_h = 0.075
    for i in range(len(flat_coords) // 2):
        x1 = flat_coords[2 * i]
        x2 = flat_coords[2 * i + 1]
        ax.add_patch(Rectangle((x1 - half_h, y_pos - half_h), x2 - x1, 2 * half_h, alpha=1.0, edgecolor="grey", fill=None))
        ax.add_patch(Rectangle((x1 - half_h, y_pos - half_h), x2 - x1, 2 * half_h, alpha=alpha, facecolor="grey"))
    return ax


def draw_cds_track(y_pos: int, flat_coords: tuple[int, ...], color: str, alpha: float, ax: Axes) -> Axes:
    """Draw thicker CDS/protein rectangles on `ax` at vertical level `y_pos`."""
    half_h = 0.2
    for i in range(len(flat_coords) // 2):
        x1 = flat_coords[2 * i]
        x2 = flat_coords[2 * i + 1]
        ax.add_patch(Rectangle((x1 - half_h, y_pos - half_h), x2 - x1, 2 * half_h, alpha=1.0, edgecolor=color, facecolor="white"))
        ax.add_patch(Rectangle((x1 - half_h, y_pos - half_h), x2 - x1, 2 * half_h, alpha=alpha, facecolor=color))
    return ax


def plot_gene_transcripts(
    gene: Gene,
    ax: Axes,
    weight_alpha: bool = True,
    xrange: tuple[int, int] | None = None,
    stringent_cutoff: float = 0.0,
) -> Axes:
    """Plot exon and CDS isoforms for a Gene grouped by protein_id."""
    transcripts = gene.transcripts
    if not transcripts:
        ax.set_title("No transcripts")
        return ax

    ax.autoscale()
    color_ids: list[str] = []
    weights: list[float] = []
    for tx in transcripts:
        weights.append(float(tx.weight))
        if tx.protein_id not in color_ids:
            color_ids.append(tx.protein_id)

    max_w = max(weights) if weights else 1.0
    max_w = max_w if max_w > 0 else 1.0

    row = 1
    labels: list[str] = []
    x_low = np.inf
    x_high = 0.0

    for c_id in color_ids:
        p_idx = color_ids.index(c_id) % len(PROTEIN_COLORS)
        for tx in transcripts:
            if (float(tx.weight) / max_w) < stringent_cutoff:
                continue
            if tx.protein_id != c_id:
                continue
            alpha = float(tx.weight) / max_w if weight_alpha else 1.0
            draw_exon_track(row, tx.chrom_loc, alpha, ax)
            draw_cds_track(row, tx.cds_loc, PROTEIN_COLORS[p_idx], alpha, ax)
            labels.append(tx.transcript_id)
            abs_coords = np.abs(tx.chrom_loc)
            x_low = min(x_low, float(np.min(abs_coords)))
            x_high = max(x_high, float(np.max(abs_coords)))
            row += 1

    ax.set_ylim(0.5, max(1.5, row - 0.5))
    ax.set_yticks(list(range(1, row)))
    ax.set_yticklabels(labels)
    ax.tick_params(axis="x", labelrotation=45)

    if xrange is not None:
        ax.set_xlim(xrange[0], xrange[1])
    elif np.isfinite(x_low):
        if transcripts[0].chrom_loc[0] < 0:
            ax.set_xlim(-x_high - 200, -x_low + 200)
        else:
            ax.set_xlim(x_low - 200, x_high + 200)
    return ax


def plot_gene_overview(
    gene: Gene,
    save_path: str | Path | None = None,
    weight: bool = True,
    xrange: tuple[int, int] | None = None,
    stringent_cutoff: float = 0.0,
    mode: BoundaryMode = BoundaryMode.CDS,
    dpi: int = 300,
) -> Figure:
    """
    Create a two-panel figure showing isoform exon/CDS structures (left) and pairwise
    PST event combination heatmap (right).
    """
    from .heatmaps import plot_gene_pairwise_heatmap

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    plot_gene_transcripts(gene, ax1, weight_alpha=weight, xrange=xrange, stringent_cutoff=stringent_cutoff)
    plot_gene_pairwise_heatmap(gene, ax2, weight=weight, mode=mode)
    fig.suptitle(" / ".join(gene.gene_names), fontsize=16)

    if save_path is not None:
        out = Path(save_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
    return fig
