"""Alternative splicing classification and event extraction."""

from .as_pipeline import compute_as_breakdown_table, extract_as_events, write_as_event_tsvs
from .bitarray_matcher import AS_PATTERNS, ASEventPattern, compute_splice_index, find_subarray
from .intron_classifier import (
    classify_alt_five,
    classify_alt_three,
    classify_cassette_exon,
    classify_intron_removal,
    classify_intron_retention,
    classify_mutually_exclusive,
    get_internal_introns,
)

__all__ = [
    "AS_PATTERNS",
    "ASEventPattern",
    "classify_alt_five",
    "classify_alt_three",
    "classify_cassette_exon",
    "classify_intron_removal",
    "classify_intron_retention",
    "classify_mutually_exclusive",
    "compute_as_breakdown_table",
    "compute_splice_index",
    "extract_as_events",
    "find_subarray",
    "get_internal_introns",
    "write_as_event_tsvs",
]
