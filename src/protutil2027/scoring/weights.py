"""Pairwise switching weight calculations using transcript change vectors (1, di)."""

from __future__ import annotations

from typing import Sequence

import numpy as np

from ..models.events import BoundaryMode
from ..models.transcript import Transcript


def compute_pair_angle(di_i: float, di_j: float) -> float:
    """
    Compute the angle theta_ij (in radians) between change vectors (1, di_i) and (1, di_j).

    Opposite-direction shifts approach pi; identical shifts give 0.
    """
    denom = np.sqrt(1.0 + di_i ** 2) * np.sqrt(1.0 + di_j ** 2)
    cos_theta = np.clip((1.0 + di_i * di_j) / denom, -1.0, 1.0)
    return float(np.arccos(cos_theta))


def compute_weight_matrix(
    transcripts: Sequence[Transcript],
    mode: BoundaryMode = BoundaryMode.CDS,
) -> np.ndarray:
    """
    Compute the symmetric NxN pairwise switching weight matrix.

    In CDS mode, pairs sharing the same protein_id are zeroed out.
    In TRANSCRIPT mode, only self-pairs (i == j) are excluded.
    """
    n = len(transcripts)
    weight_mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        t_i = transcripts[i]
        for j in range(i + 1, n):
            t_j = transcripts[j]
            if mode is BoundaryMode.CDS and t_i.protein_id == t_j.protein_id:
                continue
            theta = compute_pair_angle(t_i.di, t_j.di)
            val = theta * t_i.weight * t_j.weight
            weight_mat[i, j] = val
            weight_mat[j, i] = val
    return weight_mat
