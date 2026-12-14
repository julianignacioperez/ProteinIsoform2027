"""Gene-level PST matrix aggregation and table generation."""

from __future__ import annotations

from typing import Mapping

import numpy as np
import pandas as pd

from ..models.events import ASTypeCode, BoundaryMode, PSTResult
from ..models.gene import Gene
from .boundaries import classify_as_diff, is_tss_diff, is_tts_diff
from .weights import compute_weight_matrix


def analyze_gene(gene: Gene, mode: BoundaryMode = BoundaryMode.CDS) -> PSTResult:
    """
    Compute pairwise event matrices, CAGE/3P-seq filtering, and PST scores for a Gene.
    """
    transcripts = gene.transcripts
    n = len(transcripts)

    tss_mat = np.zeros((n, n), dtype=float)
    tts_mat = np.zeros((n, n), dtype=float)
    as_mat = np.zeros((n, n), dtype=float)
    as_type_mat = np.zeros((n, n), dtype=float)

    flag_none = False
    flag_no_explanation = False
    flag_same_cds = False

    for i in range(n):
        t_i = transcripts[i]
        for j in range(i + 1, n):
            t_j = transcripts[j]
            tss_val = 1.0 if is_tss_diff(t_i, t_j, mode) else 0.0
            tts_val = 1.0 if is_tts_diff(t_i, t_j, mode) else 0.0
            as_code = classify_as_diff(t_i, t_j, mode)
            as_val = 1.0 if as_code > 0 else 0.0

            tss_mat[i, j] = tss_mat[j, i] = tss_val
            tts_mat[i, j] = tts_mat[j, i] = tts_val
            as_mat[i, j] = as_mat[j, i] = as_val
            as_type_mat[i, j] = as_type_mat[j, i] = float(as_code)

            if not (tss_val or tts_val or as_val):
                flag_none = True
            if as_code == ASTypeCode.UNEXPLAINED:
                flag_no_explanation = True
            if as_code == ASTypeCode.SAME_BOUNDARY:
                flag_same_cds = True

    # Zero out TSS/TTS differences when transcripts share the same CAGE / 3P-seq cluster
    for i, t_i in enumerate(transcripts):
        for j, t_j in enumerate(transcripts):
            if t_i.cage_id == t_j.cage_id:
                tss_mat[i, j] = 0.0
            if t_i.term_id == t_j.term_id:
                tts_mat[i, j] = 0.0

    weight_mat = compute_weight_matrix(transcripts, mode=mode)

    score_tss = float(np.sum(weight_mat * tss_mat))
    score_tts = float(np.sum(weight_mat * tts_mat))
    score_as = float(np.sum(weight_mat * as_mat))
    raw_scores = (score_tss, score_tts, score_as)
    total_raw = sum(raw_scores)

    if total_raw > 0.0:
        norm_scores = (score_tss / total_raw, score_tts / total_raw, score_as / total_raw)
        flag_zero_score = False
    else:
        norm_scores = raw_scores
        flag_zero_score = True

    event_mask = (tss_mat + tts_mat + as_mat) != 0
    event_pair_weight_sum = float(weight_mat[event_mask].sum()) if event_mask.any() else 0.0
    if event_pair_weight_sum > 0.0:
        # Column order for PST table: Promoter (TSS), Splicing (AS), Termination (TTS)
        pst_scores = (
            score_tss / event_pair_weight_sum,
            score_as / event_pair_weight_sum,
            score_tts / event_pair_weight_sum,
        )
    else:
        pst_scores = (0.0, 0.0, 0.0)

    return PSTResult(
        mode=mode,
        tss_mat=tss_mat,
        tts_mat=tts_mat,
        as_mat=as_mat,
        as_type_mat=as_type_mat,
        weight_mat=weight_mat,
        raw_scores=raw_scores,
        norm_scores=norm_scores,
        event_pair_weight_sum=event_pair_weight_sum,
        pst_scores=pst_scores,
        flags={
            "none": flag_none,
            "no_explanation": flag_no_explanation,
            "same_cds": flag_same_cds,
            "zero_score": flag_zero_score,
        },
    )


def compute_heatmap_category_matrix(
    gene: Gene,
    mode: BoundaryMode = BoundaryMode.CDS,
) -> np.ndarray:
    """
    Encode pairwise (TSS, TTS, AS) combinations into category integers 0..7.
    """
    res = gene.analyze(mode)
    n = len(gene)
    converter = {
        (0, 0, 0): 0,
        (1, 0, 0): 1,
        (0, 1, 0): 2,
        (0, 0, 1): 3,
        (1, 1, 0): 4,
        (1, 0, 1): 5,
        (0, 1, 1): 6,
        (1, 1, 1): 7,
    }
    mat_full = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(n):
            key = (int(res.tss_mat[i, j]), int(res.tts_mat[i, j]), int(res.as_mat[i, j]))
            mat_full[i, j] = converter[key]
    return mat_full


def build_pst_table(
    genes: Mapping[str, Gene],
    mode: BoundaryMode = BoundaryMode.CDS,
) -> pd.DataFrame:
    """
    Build the per-gene PST score table across all genes with non-zero event weight.
    """
    rows: list[tuple[float, float, float]] = []
    names: list[str] = []

    for name, gene in genes.items():
        res = gene.analyze(mode)
        if res.event_pair_weight_sum <= 0.0:
            continue
        if any(np.isnan(v) for v in res.pst_scores):
            continue
        names.append(name)
        rows.append(res.pst_scores)

    return pd.DataFrame(
        rows,
        index=names,
        columns=[
            "Alt Promoter Site Score",
            "Alt Splicing Score",
            "Alt Termination Site Score",
        ],
    )
