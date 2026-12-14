"""Pairwise weighting and PST scoring API."""

from .boundaries import classify_as_diff, is_tss_diff, is_tts_diff
from .pair_selector import (
    DomainComparison,
    TopSwitchingPair,
    evaluate_domains,
    map_aa_to_normalized_cds,
    select_top_switching_pair,
)
from .pst import analyze_gene, build_pst_table, compute_heatmap_category_matrix
from .weights import compute_pair_angle, compute_weight_matrix

__all__ = [
    "DomainComparison",
    "TopSwitchingPair",
    "analyze_gene",
    "build_pst_table",
    "classify_as_diff",
    "compute_heatmap_category_matrix",
    "compute_pair_angle",
    "compute_weight_matrix",
    "evaluate_domains",
    "is_tss_diff",
    "is_tts_diff",
    "map_aa_to_normalized_cds",
    "select_top_switching_pair",
]
