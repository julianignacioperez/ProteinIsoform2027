"""Bitarray splice-index grid and kernel pattern matching for AS events."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ASEventPattern:
    """Bitarray pattern specification for a single alternative splicing event type."""

    event_type: str
    kernel: np.ndarray
    coord_indexes: tuple[int, ...]
    labels: tuple[str, ...]


AS_PATTERNS: tuple[ASEventPattern, ...] = (
    ASEventPattern(
        event_type="mutually_exclusive",
        kernel=np.array([[1, 0, 1, 0, 0, 0, 1], [1, 0, 0, 0, 1, 0, 1]]),
        coord_indexes=(1, 2, 4),
        labels=("proximal", "distal"),
    ),
    ASEventPattern(
        event_type="exon_skipping",
        kernel=np.array([[1, 0, 1, 0, 1], [1, 0, 0, 0, 1]]),
        coord_indexes=(1, 2, 4),
        labels=("proximal", "distal"),
    ),
    ASEventPattern(
        event_type="alt_three_prime",
        kernel=np.array([[1, 0, 1, 1], [1, 0, 0, 1]]),
        coord_indexes=(1, 2, 3),
        labels=("proximal", "distal"),
    ),
    ASEventPattern(
        event_type="alt_five_prime",
        kernel=np.array([[1, 0, 0, 1], [1, 1, 0, 1]]),
        coord_indexes=(1, 2, 3),
        labels=("proximal", "distal"),
    ),
    ASEventPattern(
        event_type="intron_retention",
        kernel=np.array([[1, 1, 1], [1, 0, 1]]),
        coord_indexes=(1, 2),
        labels=("retain", "removed"),
    ),
    ASEventPattern(
        event_type="twintron",
        kernel=np.array([[1, 0, 0, 0, 1], [1, 1, 0, 1, 1]]),
        coord_indexes=(1, 2),
        labels=("proximal", "distal"),
    ),
)


def compute_splice_index(
    junctions: list[int],
    exons: tuple[tuple[int, int], ...] | list[tuple[int, int]],
) -> np.ndarray:
    """
    Encode exonic (1), intronic (0), and pre-TSS (-1) intervals across sorted splice junctions.
    """
    junc_arr = np.asarray(junctions)
    exon_arr = np.asarray(exons)
    n = len(junc_arr) - 1
    splice_index = np.zeros(n, dtype=int)
    first_exon_start = exon_arr[0, 0] if len(exon_arr) > 0 else np.inf

    e = 0
    for j in range(n):
        j_start, j_end = junc_arr[j], junc_arr[j + 1]
        if j_end <= first_exon_start:
            splice_index[j] = -1
            continue

        while e < len(exon_arr) and exon_arr[e, 1] <= j_start:
            e += 1

        has_overlap = e < len(exon_arr) and exon_arr[e, 0] < j_end and exon_arr[e, 1] > j_start
        splice_index[j] = 1 if has_overlap else 0

    return splice_index


def find_subarray(template: np.ndarray, kernel: np.ndarray) -> tuple[list[int], list[int]]:
    """
    Find starting indices where `kernel` matches `template` in forward or row-swapped orientation.
    """
    n, k = template.shape[1], kernel.shape[1]
    if n < k:
        return [], []

    forward: list[int] = []
    reverse: list[int] = []
    swapped_kernel = kernel[[1, 0]]
    for i in range(n - k + 1):
        window = template[:, i : i + k]
        if np.all(window == kernel):
            forward.append(i)
        if np.all(window == swapped_kernel):
            reverse.append(i)
    return forward, reverse
