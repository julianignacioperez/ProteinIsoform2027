"""Differential expression table loader and transcript weight computation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class TranscriptExpression:
    """Expression metrics and switching weight for a single transcript."""

    transcript_id: str
    control_exp: float
    test_exp: float
    log2fc: float
    weight: float
    di: float


def load_expression_table(expression_path: str | Path) -> dict[str, TranscriptExpression]:
    """
    Load a tappAS DEA transcript table and compute switching weights and shifts.

    Weight formula: (1 + |log2((Control + eps) / (Test + eps))|) * ((Control + Test) / 2).
    Direction shift: di = Test - Control.
    """
    df = pd.read_csv(expression_path, sep="\t")
    required = {"#Transcript", "Control MeanExpLevel", "Test MeanExpLevel"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Expression file missing required columns: {sorted(missing)}")

    eps = float(np.finfo(float).eps)
    control = df["Control MeanExpLevel"].to_numpy(dtype=float)
    test = df["Test MeanExpLevel"].to_numpy(dtype=float)
    fc = np.abs(np.log2(control + eps) - np.log2(test + eps))
    mean_v = (control + test) / 2.0
    weights = (1.0 + fc) * mean_v
    dis = test - control
    raw_log2fc = df["Log2FC"].to_numpy(dtype=float) if "Log2FC" in df.columns else (
        np.log2(test + eps) - np.log2(control + eps)
    )

    result: dict[str, TranscriptExpression] = {}
    for idx, tid in enumerate(df["#Transcript"].astype(str)):
        result[tid] = TranscriptExpression(
            transcript_id=tid,
            control_exp=float(control[idx]),
            test_exp=float(test[idx]),
            log2fc=float(raw_log2fc[idx]),
            weight=float(weights[idx]),
            di=float(dis[idx]),
        )
    return result
