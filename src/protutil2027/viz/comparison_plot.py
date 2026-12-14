"""Pairwise AS event comparison plots and barycentric PST scatter plot."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from ..config import PipelineConfig
from ..models.events import BoundaryMode, SpliceEvent
from ..models.gene import Gene
from .transcript_plot import draw_cds_track, draw_exon_track


def plot_as_event_comparison(
    gene: Gene,
    event: SpliceEvent,
    save_path: str | Path | None = None,
    config: PipelineConfig | None = None,
    dpi: int = 300,
) -> Figure:
    """Plot two transcripts from a SpliceEvent with the alternative region highlighted."""
    cfg = config or PipelineConfig()
    if event.event_type in {"intron_retention", "twintron"}:
        c1, c2 = event.coords[0], event.coords[1]
        ranges = [(c1, c2)]
        title = f"{event.gene_name} {event.event_type}: {c1}-{c2}"
    else:
        shared, alt1, alt2 = event.coords[0], event.coords[1], event.coords[2]
        ranges = [(shared, alt1), (shared, alt2)]
        title = f"{event.gene_name} {event.event_type}: {shared} to {alt1}/{alt2}"

    tx_map = {tx.transcript_id: tx for tx in gene.transcripts}
    targets = [tx_map[event.t_gonia_id], tx_map[event.t_cyte_id]]

    fig, ax = plt.subplots(figsize=(10, 4))
    x_low = np.inf
    x_high = 0.0

    for i, tx in enumerate(targets):
        y_pos = i + 1
        if tx.di < -cfg.di_color_threshold:
            t_color = "slateblue"
        elif tx.di > cfg.di_color_threshold:
            t_color = "forestgreen"
        else:
            t_color = "grey"

        draw_exon_track(y_pos, tx.chrom_loc, 1.0, ax)
        draw_cds_track(y_pos, tx.cds_loc, t_color, 1.0, ax)
        abs_loc = np.abs(tx.chrom_loc)
        x_low = min(x_low, float(np.min(abs_loc)))
        x_high = max(x_high, float(np.max(abs_loc)))

    is_negative = targets[0].chrom_loc[0] < 0
    rect_colors = ["yellow", "orange", "cyan"]
    for idx, (h_start, h_end) in enumerate(ranges):
        rect_x = -max(h_start, h_end) if is_negative else min(h_start, h_end)
        rect_w = abs(h_start - h_end)
        col = rect_colors[idx % len(rect_colors)]
        ax.add_patch(Rectangle((rect_x, 0.5), rect_w, 2.0, lw=2, edgecolor=col, facecolor=col, alpha=0.3, zorder=0))

    ax.set_ylim(0.5, 2.5)
    ax.set_yticks([1, 2])
    ax.set_yticklabels([event.t_gonia_id, event.t_cyte_id])
    ax.set_title(title, fontsize=12)
    ax.tick_params(axis="x", labelrotation=45)

    all_h = [-(c) if is_negative else c for h0, h1 in ranges for c in (h0, h1)]
    ax.set_xlim(min(all_h) - 500, max(all_h) + 500)
    fig.tight_layout()

    if save_path is not None:
        out = Path(save_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=dpi)
        plt.close(fig)
    return fig


def _barycentric_project(triple: tuple[float, float, float]) -> tuple[float, float]:
    return (-0.5 * triple[0] + 0.5 * triple[1], float(np.sqrt(3.0) / 2.0) * triple[2])


def plot_pst_barycentric(
    genes: Mapping[str, Gene],
    highlighted_names: set[str] | None = None,
    mode: BoundaryMode = BoundaryMode.CDS,
    prob_req: float = 0.6,
    ax: Axes | None = None,
) -> Axes:
    """Plot gene-level normalized PST coordinates inside an equilateral triangle."""
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6))

    names = highlighted_names if highlighted_names is not None else set(genes.keys())
    points: list[tuple[float, float]] = []
    colors: list[tuple[float, float, float]] = []
    alphas: list[float] = []

    for name, gene in genes.items():
        res = gene.analyze(mode)
        if sum(res.raw_scores) <= 0:
            continue
        norm = res.norm_scores
        points.append(_barycentric_project(norm))
        colors.append(norm)
        alphas.append(0.6 if name in names else 0.15)

    p2 = (1.0 - prob_req) / 2.0
    b0 = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)]
    b1 = [
        (prob_req, 1.0 - prob_req, 0.0),
        (prob_req, 0.0, 1.0 - prob_req),
        (1.0 - prob_req, 0.0, prob_req),
        (0.0, 1.0 - prob_req, prob_req),
        (0.0, prob_req, 1.0 - prob_req),
        (1.0 - prob_req, prob_req, 0.0),
        (prob_req, 1.0 - prob_req, 0.0),
    ]
    b2 = [
        (prob_req, p2, p2),
        (p2, prob_req, p2),
        (p2, p2, prob_req),
        (prob_req, p2, p2),
    ]

    for ring, lw, alpha in ((b0, 3.0, 1.0), (b1, 1.5, 0.5), (b2, 1.5, 0.5)):
        proj = [_barycentric_project(pt) for pt in ring]
        ax.plot([p[0] for p in proj], [p[1] for p in proj], color="black", zorder=0, lw=lw, alpha=alpha)

    if points:
        ax.scatter([p[0] for p in points], [p[1] for p in points], c=colors, alpha=alphas, s=80)

    ax.set_aspect("equal", adjustable="box")
    ax.grid(False)
    patches = [
        mpatches.Patch(color="red", label="Promoter"),
        mpatches.Patch(color="green", label="TTS"),
        mpatches.Patch(color="blue", label="SJ"),
    ]
    ax.legend(handles=patches, loc="upper right", frameon=False)
    return ax
