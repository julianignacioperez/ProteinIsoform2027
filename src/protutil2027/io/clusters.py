"""CAGE (5' promoter) and 3P-seq (3' termination) cluster loaders."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class ClusterAssignment:
    """CAGE and 3P-seq cluster IDs associated with a transcript."""

    transcript_id: str
    cage_id: str
    term_id: str


def load_cluster_assignments(cage_path: str | Path) -> dict[str, ClusterAssignment]:
    """Load CAGE and 3P-seq cluster assignments keyed by transcript_ID."""
    df = pd.read_table(cage_path)
    required = {"transcript_ID", "ccCAGE_ID", "cc3Pseq_ID"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Cluster file missing required columns: {sorted(missing)}")

    result: dict[str, ClusterAssignment] = {}
    for tid, cage_id, term_id in zip(
        df["transcript_ID"].astype(str),
        df["ccCAGE_ID"].astype(str),
        df["cc3Pseq_ID"].astype(str),
    ):
        result[tid] = ClusterAssignment(
            transcript_id=tid,
            cage_id=cage_id,
            term_id=term_id,
        )
    return result


def load_gene_whitelist(gene_names_path: str | Path) -> list[str]:
    """Load target gene symbols from a tab-separated file (last column, skipping '_' names)."""
    df = pd.read_csv(gene_names_path, sep="\t", header=None)
    raw_names = df[df.columns[-1]].astype(str).tolist()
    seen: set[str] = set()
    cleaned: list[str] = []
    for name in raw_names:
        name = name.strip()
        if not name or "_" in name or name in seen:
            continue
        seen.add(name)
        cleaned.append(name)
    return cleaned
