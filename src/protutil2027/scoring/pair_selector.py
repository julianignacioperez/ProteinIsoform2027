"""Select the top switching isoform pair and evaluate protein domain preservation."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..models.events import BoundaryMode, DomainStatus, ProteinDomain
from ..models.gene import Gene
from ..models.transcript import Transcript


@dataclass(frozen=True)
class DomainComparison:
    """Preservation status and coordinates of one protein domain across SG and SC isoforms."""

    domain_id: str
    name: str
    source: str
    description: str
    sg_status: DomainStatus
    sc_status: DomainStatus
    sg_fraction: float
    sc_fraction: float
    sg_aa_range: tuple[int, int] | None
    sc_aa_range: tuple[int, int] | None
    sg_cds_intervals: tuple[tuple[int, int], ...]
    sc_cds_intervals: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class TopSwitchingPair:
    """Highest-weight isoform pair (SG-dominant vs. SC-dominant) for a Gene."""

    gene: Gene
    sg_transcript: Transcript
    sc_transcript: Transcript
    pair_weight: float
    mode: BoundaryMode
    domain_comparisons: tuple[DomainComparison, ...]


def _cds_intervals(tx: Transcript) -> tuple[tuple[int, int], ...]:
    loc = tx.cds_loc
    return tuple((loc[i], loc[i + 1]) for i in range(0, len(loc), 2))


def map_aa_to_normalized_cds(
    tx: Transcript,
    aa_start: int,
    aa_end: int,
) -> tuple[tuple[int, int], ...]:
    """
    Map 1-based protein amino-acid coordinates onto normalized 5'-to-3' CDS intervals.
    """
    blocks = _cds_intervals(tx)
    total_nt = sum(b - a + 1 for a, b in blocks)
    if total_nt == 0:
        return ()

    nt_start = max(1, (aa_start - 1) * 3 + 1)
    nt_end = min(total_nt, aa_end * 3)
    if nt_start > nt_end:
        return ()

    mapped: list[tuple[int, int]] = []
    cursor = 1
    for blk_start, blk_end in blocks:
        blk_len = blk_end - blk_start + 1
        blk_nt_end = cursor + blk_len - 1
        ov_start = max(nt_start, cursor)
        ov_end = min(nt_end, blk_nt_end)
        if ov_start <= ov_end:
            g_start = blk_start + (ov_start - cursor)
            g_end = blk_start + (ov_end - cursor)
            mapped.append((g_start, g_end))
        cursor = blk_nt_end + 1
    return tuple(mapped)


def _interval_overlap_bp(
    intervals_a: tuple[tuple[int, int], ...],
    intervals_b: tuple[tuple[int, int], ...],
) -> tuple[int, tuple[tuple[int, int], ...]]:
    overlap_intervals: list[tuple[int, int]] = []
    total_bp = 0
    for a0, a1 in intervals_a:
        for b0, b1 in intervals_b:
            s, e = max(a0, b0), min(a1, b1)
            if s <= e:
                overlap_intervals.append((s, e))
                total_bp += e - s + 1
    return total_bp, tuple(overlap_intervals)


def _evaluate_isoform_domain(
    target_tx: Transcript,
    explicit_dom: ProteinDomain | None,
    ref_intervals: tuple[tuple[int, int], ...],
    max_aa_len: int,
) -> tuple[DomainStatus, float, tuple[tuple[int, int], ...]]:
    ref_bp = sum(b - a + 1 for a, b in ref_intervals)
    target_cds = _cds_intervals(target_tx)
    ov_bp, ov_intervals = _interval_overlap_bp(ref_intervals, target_cds)
    frac = (ov_bp / ref_bp) if ref_bp > 0 else 0.0

    if explicit_dom is not None:
        aa_ratio = explicit_dom.aa_length / max_aa_len if max_aa_len > 0 else 1.0
        dom_intervals = map_aa_to_normalized_cds(target_tx, explicit_dom.aa_start, explicit_dom.aa_end)
        if aa_ratio >= 0.9 and frac >= 0.9:
            return DomainStatus.FULL, min(1.0, frac), dom_intervals
        return DomainStatus.INTERRUPTED, min(1.0, max(frac, aa_ratio)), dom_intervals

    if ov_bp <= 0:
        return DomainStatus.ABSENT, 0.0, ()
    if ov_bp < ref_bp:
        return DomainStatus.INTERRUPTED, frac, ov_intervals
    return DomainStatus.FULL, 1.0, ov_intervals


def evaluate_domains(sg_tx: Transcript, sc_tx: Transcript) -> tuple[DomainComparison, ...]:
    """Compare all protein domains (including repeated motifs) across SG and SC isoforms."""
    sg_entries: list[tuple[ProteinDomain, tuple[tuple[int, int], ...]]] = [
        (d, map_aa_to_normalized_cds(sg_tx, d.aa_start, d.aa_end))
        for d in sorted(sg_tx.domains, key=lambda d: (d.aa_start, d.aa_end, d.name, d.source))
    ]
    sc_entries: list[tuple[ProteinDomain, tuple[tuple[int, int], ...]]] = [
        (d, map_aa_to_normalized_cds(sc_tx, d.aa_start, d.aa_end))
        for d in sorted(sc_tx.domains, key=lambda d: (d.aa_start, d.aa_end, d.name, d.source))
    ]

    used_sc: set[int] = set()
    paired: list[tuple[ProteinDomain | None, ProteinDomain | None]] = []

    for sg_dom, sg_ivs in sg_entries:
        best_idx: int | None = None
        best_ov = 0
        for idx, (sc_dom, sc_ivs) in enumerate(sc_entries):
            if idx in used_sc:
                continue
            if (sc_dom.domain_id, sc_dom.name, sc_dom.source) != (
                sg_dom.domain_id,
                sg_dom.name,
                sg_dom.source,
            ):
                continue
            ov_bp, _ = _interval_overlap_bp(sg_ivs, sc_ivs)
            if ov_bp > best_ov:
                best_ov = ov_bp
                best_idx = idx
        if best_idx is not None:
            used_sc.add(best_idx)
            paired.append((sg_dom, sc_entries[best_idx][0]))
        else:
            paired.append((sg_dom, None))

    for idx, (sc_dom, _) in enumerate(sc_entries):
        if idx not in used_sc:
            paired.append((None, sc_dom))

    comparisons: list[DomainComparison] = []
    for sg_dom, sc_dom in paired:
        rep_dom = (
            sg_dom
            if (sg_dom is not None and (sc_dom is None or sg_dom.aa_length >= sc_dom.aa_length))
            else sc_dom
        )
        rep_tx = sg_tx if rep_dom is sg_dom else sc_tx
        assert rep_dom is not None

        max_aa_len = max(
            sg_dom.aa_length if sg_dom is not None else 0,
            sc_dom.aa_length if sc_dom is not None else 0,
        )
        ref_intervals = map_aa_to_normalized_cds(rep_tx, rep_dom.aa_start, rep_dom.aa_end)

        sg_status, sg_frac, sg_ivs = _evaluate_isoform_domain(sg_tx, sg_dom, ref_intervals, max_aa_len)
        sc_status, sc_frac, sc_ivs = _evaluate_isoform_domain(sc_tx, sc_dom, ref_intervals, max_aa_len)

        comparisons.append(
            DomainComparison(
                domain_id=rep_dom.domain_id,
                name=rep_dom.name,
                source=rep_dom.source,
                description=rep_dom.description,
                sg_status=sg_status,
                sc_status=sc_status,
                sg_fraction=sg_frac,
                sc_fraction=sc_frac,
                sg_aa_range=(sg_dom.aa_start, sg_dom.aa_end) if sg_dom is not None else None,
                sc_aa_range=(sc_dom.aa_start, sc_dom.aa_end) if sc_dom is not None else None,
                sg_cds_intervals=sg_ivs,
                sc_cds_intervals=sc_ivs,
            )
        )

    return tuple(comparisons)


def select_top_switching_pair(
    gene: Gene,
    mode: BoundaryMode = BoundaryMode.CDS,
) -> TopSwitchingPair:
    """
    Pick the transcript pair (i, j) with the highest weight in `weight_mat`.

    Falls back to TRANSCRIPT mode if CDS mode has zero weight across all pairs.
    """
    txs = gene.transcripts
    if len(txs) < 2:
        raise ValueError(f"Gene {gene.primary_name!r} must have at least 2 transcripts to select a pair.")

    active_mode = mode
    res = gene.analyze(active_mode)
    if float(np.max(res.weight_mat)) <= 0.0 and active_mode is BoundaryMode.CDS:
        active_mode = BoundaryMode.TRANSCRIPT
        res = gene.analyze(active_mode)

    flat_idx = int(np.argmax(res.weight_mat))
    i, j = divmod(flat_idx, len(txs))
    if i == j:
        i, j = 0, 1

    t_a, t_b = txs[i], txs[j]
    sg_tx, sc_tx = (t_a, t_b) if t_a.di <= t_b.di else (t_b, t_a)
    pair_weight = float(res.weight_mat[i, j])

    return TopSwitchingPair(
        gene=gene,
        sg_transcript=sg_tx,
        sc_transcript=sc_tx,
        pair_weight=pair_weight,
        mode=active_mode,
        domain_comparisons=evaluate_domains(sg_tx, sc_tx),
    )
