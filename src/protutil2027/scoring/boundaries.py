"""Unified boundary comparison classifiers parameterized by BoundaryMode."""

from __future__ import annotations

from ..models.events import ASTypeCode, BoundaryMode
from ..models.transcript import Transcript


def _bounds_for_mode(transcript: Transcript, mode: BoundaryMode) -> tuple[int, ...]:
    return transcript.cds_loc if mode is BoundaryMode.CDS else transcript.chrom_loc


def is_tss_diff(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Check whether two transcripts differ at their 5' start / promoter boundary."""
    if mode is BoundaryMode.CDS:
        return t_i.chrom_loc[0] > t_j.cds_loc[0] or t_j.chrom_loc[0] > t_i.cds_loc[0]
    return t_i.chrom_loc[0] != t_j.chrom_loc[0]


def is_tts_diff(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Check whether two transcripts differ at their 3' termination boundary."""
    if mode is BoundaryMode.CDS:
        return t_i.chrom_loc[-1] < t_j.cds_loc[-1] or t_j.chrom_loc[-1] < t_i.cds_loc[-1]
    return t_i.chrom_loc[-1] != t_j.chrom_loc[-1]


def has_internal_as(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Detect unshared introns within the shared internal bounding window."""
    b_i = _bounds_for_mode(t_i, mode)
    b_j = _bounds_for_mode(t_j, mode)

    largest_bounds = (min(b_i[0], b_j[0]), max(b_i[-1], b_j[-1]))
    smallest_chrom = (max(t_i.chrom_loc[0], t_j.chrom_loc[0]), min(t_i.chrom_loc[-1], t_j.chrom_loc[-1]))
    x_left = max(largest_bounds[0], smallest_chrom[0])
    x_right = min(largest_bounds[1], smallest_chrom[1])

    i_introns = list(t_i.introns)
    j_introns = list(t_j.introns)

    while i_introns and i_introns[0][0] <= x_left:
        i_introns.pop(0)
    while j_introns and j_introns[0][0] <= x_left:
        j_introns.pop(0)
    while i_introns and i_introns[-1][1] >= x_right:
        i_introns.pop(-1)
    while j_introns and j_introns[-1][1] >= x_right:
        j_introns.pop(-1)

    return bool(set(i_introns) ^ set(j_introns))


def has_tss_as(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Check if an intron in one transcript spans the start window of the other."""
    b_i = _bounds_for_mode(t_i, mode)
    b_j = _bounds_for_mode(t_j, mode)

    for a, b in t_i.introns:
        if (a + 1) <= b_j[0] + 2 and (b - 1) >= b_j[0]:
            return True
    for a, b in t_j.introns:
        if (a + 1) <= b_i[0] + 2 and (b - 1) >= b_i[0]:
            return True
    return False


def has_stop_exclusion(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Check if an intron in one transcript spans the 3' stop/end window of the other."""
    b_i = _bounds_for_mode(t_i, mode)
    b_j = _bounds_for_mode(t_j, mode)

    for a, b in t_i.introns:
        if a <= b_j[-1] and b >= b_j[-1] + 2:
            return True
    for a, b in t_j.introns:
        if a <= b_i[-1] and b >= b_i[-1] + 2:
            return True
    return False


def has_bounds_available(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Check if both start sites fall inside exonic regions of the partner transcript."""
    b_i = _bounds_for_mode(t_i, mode)
    b_j = _bounds_for_mode(t_j, mode)
    if b_i[0] == b_j[0]:
        return False

    check_i = any(e0 <= b_j[0] and e1 >= b_j[0] + 2 for e0, e1 in t_i.normalized_exons)
    check_j = any(e0 <= b_i[0] and e1 >= b_i[0] + 2 for e0, e1 in t_j.normalized_exons)
    return check_i and check_j


def has_start_start_intron(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> bool:
    """Check for unshared introns strictly between the two start boundaries."""
    b_i = _bounds_for_mode(t_i, mode)
    b_j = _bounds_for_mode(t_j, mode)
    x_left = min(b_i[0], b_j[0])
    x_right = max(b_i[0], b_j[0])

    in_i = {intr for intr in t_i.introns if intr[0] >= x_left and intr[1] <= x_right}
    in_j = {intr for intr in t_j.introns if intr[0] >= x_left and intr[1] <= x_right}
    return bool(in_i ^ in_j)


def classify_as_diff(t_i: Transcript, t_j: Transcript, mode: BoundaryMode) -> ASTypeCode:
    """Classify the pairwise alternative splicing discrepancy between two transcripts."""
    b_i = _bounds_for_mode(t_i, mode)
    b_j = _bounds_for_mode(t_j, mode)
    if b_i == b_j:
        return ASTypeCode.SAME_BOUNDARY
    if has_internal_as(t_i, t_j, mode):
        return ASTypeCode.INTERNAL_AS
    if has_tss_as(t_i, t_j, mode):
        return ASTypeCode.TSS_AS
    if has_stop_exclusion(t_i, t_j, mode):
        return ASTypeCode.STOP_EXCLUSION
    if has_bounds_available(t_i, t_j, mode):
        if has_start_start_intron(t_i, t_j, mode):
            return ASTypeCode.START_START_INTRON
        return ASTypeCode.UNEXPLAINED
    return ASTypeCode.NONE
