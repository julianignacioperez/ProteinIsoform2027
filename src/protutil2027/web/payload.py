"""Structured JSON payload builder for the interactive HTML/SVG gene visualizer."""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass
from typing import Any

from ..models.events import BoundaryMode, DomainStatus, ProteinDomain
from ..models.gene import Gene
from ..models.transcript import Transcript
from ..scoring.pair_selector import _interval_overlap_bp, map_aa_to_normalized_cds

PROTEIN_PALETTE: tuple[str, ...] = (
    "#D4AE4A",  # 1: Ochre
    "#9A85CF",  # 2: Muted Violet
    "#CF6670",  # 3: Rose Red
    "#4FA99A",  # 4: Muted Teal
    "#86B36F",  # 5: Sage
    "#E8873F",  # 6: Orange
    "#BF78B9",  # 7: Mauve
    "#6E97D1",  # 8: Steel Blue
    "#D97F6C",  # 9: Dusty Coral
    "#57A8C2",  # 10: Muted Cyan
    "#9DA856",  # 11: Olive Moss
    "#7F88CE",  # 12: Periwinkle
    "#C97A57",  # 13: Terracotta
    "#64B09B",  # 14: Seafoam
    "#A675A1",  # 15: Dusty Plum
    "#B59876",  # 16: Warm Taupe
    "#5B8DA3",  # 17: Slate Teal
    "#D69F4C",  # 18: Soft Marigold
    "#BA6886",  # 19: Muted Berry
    "#74AD7E",  # 20: Meadow Green
    "#8F99D6",  # 21: Lavender Mist
)
DOMAIN_ACCENT_HEX = "#2D2A6E"  # Deep Indigo

DEFAULT_GENE_ALIASES: dict[str, tuple[str, ...]] = {
    "fzr": ("cdH1", "Cdh1", "Fzr1"),
}


def classify_domain_category(name: str, source: str) -> str:
    """Classify a domain annotation into a concise biological category (e.g., IDR, RRM, WD40)."""
    src_u = source.strip().upper()
    n = name.strip()
    nl = n.lower()
    if src_u == "IDR" or nl.startswith("idrlength"):
        return "IDR"
    if "rrm" in nl:
        return "RRM"
    if "wd40" in nl:
        return "WD40"
    if nl.startswith("znf") or "zinc_finger" in nl:
        return "Znf"
    if "bromodomain" in nl or "bromo" in nl:
        return "Bromodomain"
    if "at_hook" in nl:
        return "AT_hook"
    if "hat_dom" in nl:
        return re.sub(r"_dom$", "", n, flags=re.IGNORECASE)
    cleaned = re.sub(r"(_dom|_rpt|_motif|_sf)$", "", n, flags=re.IGNORECASE)
    return cleaned or n


@dataclass(frozen=True)
class _DomainRef:
    domain_id: str
    name: str
    source: str
    description: str
    aa_start: int
    aa_end: int
    ref_intervals: tuple[tuple[int, int], ...]
    max_aa_len: int


def _cds_intervals(tx: Transcript) -> tuple[tuple[int, int], ...]:
    loc = tx.cds_loc
    return tuple((loc[i], loc[i + 1]) for i in range(0, len(loc), 2))


def _split_exon_utr_cds(
    exon: tuple[int, int],
    cds_start: int,
    cds_end: int,
) -> list[dict[str, Any]]:
    s, e = exon
    if e < cds_start or s > cds_end:
        return [{"start": s, "end": e, "kind": "utr"}]

    parts: list[dict[str, Any]] = []
    if s < cds_start:
        parts.append({"start": s, "end": cds_start - 1, "kind": "utr"})
    c0, c1 = max(s, cds_start), min(e, cds_end)
    if c0 <= c1:
        parts.append({"start": c0, "end": c1, "kind": "cds"})
    if e > cds_end:
        parts.append({"start": cds_end + 1, "end": e, "kind": "utr"})
    return parts


def _build_domain_catalog(major_txs: list[Transcript]) -> list[dict[str, Any]]:
    """
    Build a unified domain catalog across all protein isoforms' major transcripts,
    preserving repeated motifs and classifying Full / Interrupted / Absent per protein.
    """
    # Collect domain occurrences per protein (in normalized CDS coords)
    per_tx_entries: list[list[tuple[ProteinDomain, tuple[tuple[int, int], ...]]]] = []
    for tx in major_txs:
        entries = [
            (d, map_aa_to_normalized_cds(tx, d.aa_start, d.aa_end))
            for d in sorted(tx.domains, key=lambda d: (d.aa_start, d.aa_end, d.name, d.source))
        ]
        per_tx_entries.append(entries)

    # Match occurrences across proteins by (domain_id, name, source) + overlapping CDS coords
    clusters: list[dict[int, tuple[ProteinDomain, tuple[tuple[int, int], ...]]]] = []
    for p_idx, entries in enumerate(per_tx_entries):
        for dom, ivs in entries:
            best_c: int | None = None
            best_ov = 0
            for c_idx, cmap in enumerate(clusters):
                if p_idx in cmap:
                    continue
                sample_dom, sample_ivs = next(iter(cmap.values()))
                if (sample_dom.domain_id, sample_dom.name, sample_dom.source) != (
                    dom.domain_id,
                    dom.name,
                    dom.source,
                ):
                    continue
                ov_bp, _ = _interval_overlap_bp(ivs, sample_ivs)
                if ov_bp > best_ov:
                    best_ov = ov_bp
                    best_c = c_idx
            if best_c is not None:
                clusters[best_c][p_idx] = (dom, ivs)
            else:
                clusters.append({p_idx: (dom, ivs)})

    catalog: list[dict[str, Any]] = []
    for cmap in clusters:
        # Pick representative longest domain occurrence
        rep_p_idx, (rep_dom, rep_ivs) = max(cmap.items(), key=lambda kv: kv[1][0].aa_length)
        max_aa_len = max(dom.aa_length for dom, _ in cmap.values())
        ref_bp = sum(b - a + 1 for a, b in rep_ivs)

        statuses: list[dict[str, Any]] = []
        for p_idx, tx in enumerate(major_txs):
            tx_cds = _cds_intervals(tx)
            ov_bp, ov_ivs = _interval_overlap_bp(rep_ivs, tx_cds)
            frac = (ov_bp / ref_bp) if ref_bp > 0 else 0.0
            explicit = cmap.get(p_idx)

            if explicit is not None:
                ed, e_ivs = explicit
                aa_ratio = ed.aa_length / max_aa_len if max_aa_len > 0 else 1.0
                if aa_ratio >= 0.9 and frac >= 0.9:
                    status = DomainStatus.FULL.value
                    eff_frac = min(1.0, frac)
                else:
                    status = DomainStatus.INTERRUPTED.value
                    eff_frac = min(1.0, max(frac, aa_ratio))
                dom_ivs = [[s, e] for s, e in e_ivs]
            elif ov_bp <= 0:
                status = DomainStatus.ABSENT.value
                eff_frac = 0.0
                dom_ivs = []
            elif ov_bp < ref_bp:
                status = DomainStatus.INTERRUPTED.value
                eff_frac = frac
                dom_ivs = [[s, e] for s, e in ov_ivs]
            else:
                status = DomainStatus.FULL.value
                eff_frac = 1.0
                dom_ivs = [[s, e] for s, e in ov_ivs]

            statuses.append(
                {
                    "protein_id": tx.protein_id,
                    "status": status,
                    "fraction": round(eff_frac, 4),
                    "cds_intervals": dom_ivs,
                }
            )

        catalog.append(
            {
                "domain_id": rep_dom.domain_id,
                "name": rep_dom.name,
                "category": classify_domain_category(rep_dom.name, rep_dom.source),
                "source": rep_dom.source,
                "description": rep_dom.description or rep_dom.domain_id,
                "aa_start": rep_dom.aa_start,
                "aa_end": rep_dom.aa_end,
                "statuses": statuses,
            }
        )

    catalog.sort(key=lambda d: (min((iv[0] for st in d["statuses"] for iv in st["cds_intervals"]), default=0), d["name"]))
    return catalog


def build_gene_visualizer_payload(
    gene: Gene,
    aliases: tuple[str, ...] = (),
    mode: BoundaryMode = BoundaryMode.CDS,
) -> dict[str, Any]:
    """
    Build a JSON-serializable payload grouping transcripts by protein isoform.

    Protein isoforms are ordered by descending switching/expression relevance
    (summed transcript `weight`, then summed `control_exp + test_exp`) and assigned
    colors from PROTEIN_PALETTE so the two main switching isoforms appear as P1 and P2.
    """
    by_protein: dict[str, list[Transcript]] = defaultdict(list)
    for tx in gene.transcripts:
        by_protein[tx.protein_id].append(tx)

    sorted_groups = sorted(
        by_protein.items(),
        key=lambda kv: (
            sum(t.weight for t in kv[1]),
            sum(t.control_exp + t.test_exp for t in kv[1]),
        ),
        reverse=True,
    )

    proteins_payload: list[dict[str, Any]] = []
    major_txs: list[Transcript] = []

    for idx, (pid, txs) in enumerate(sorted_groups):
        ordered_txs = sorted(txs, key=lambda t: (t.weight, t.control_exp + t.test_exp), reverse=True)
        major_txs.append(ordered_txs[0])
        color = PROTEIN_PALETTE[idx % len(PROTEIN_PALETTE)]
        sg_sum = sum(t.control_exp for t in ordered_txs)
        sc_sum = sum(t.test_exp for t in ordered_txs)

        tx_payloads: list[dict[str, Any]] = []
        for tx in ordered_txs:
            cds_s, cds_e = tx.cds_loc[0], tx.cds_loc[-1]
            segments = []
            for ex in tx.normalized_exons:
                segments.extend(_split_exon_utr_cds(ex, cds_s, cds_e))

            dom_spans = []
            for dom in sorted(tx.domains, key=lambda d: (d.aa_start, d.aa_end, d.name)):
                ivs = map_aa_to_normalized_cds(tx, dom.aa_start, dom.aa_end)
                if ivs:
                    dom_spans.append(
                        {
                            "name": dom.name,
                            "category": classify_domain_category(dom.name, dom.source),
                            "domain_id": dom.domain_id,
                            "source": dom.source,
                            "aa_start": dom.aa_start,
                            "aa_end": dom.aa_end,
                            "intervals": [[s, e] for s, e in ivs],
                        }
                    )

            cds_blocks = [[s, e] for s, e in _cds_intervals(tx)]
            cds_aa = sum(e - s + 1 for s, e in cds_blocks) // 3
            tx_payloads.append(
                {
                    "transcript_id": tx.transcript_id,
                    "protein_id": tx.protein_id,
                    "chrom_start": tx.chrom_loc[0],
                    "chrom_end": tx.chrom_loc[-1],
                    "segments": segments,
                    "exons": [[s, e] for s, e in tx.normalized_exons],
                    "introns": [[s, e] for s, e in tx.introns],
                    "cds_blocks": cds_blocks,
                    "cds_aa": cds_aa,
                    "control_exp": round(tx.control_exp, 4),
                    "test_exp": round(tx.test_exp, 4),
                    "weight": round(tx.weight, 4),
                    "di": round(tx.di, 4),
                    "cage_id": tx.cage_id,
                    "term_id": tx.term_id,
                    "domain_spans": dom_spans,
                }
            )

        proteins_payload.append(
            {
                "order": idx + 1,
                "protein_id": pid,
                "color": color,
                "sg_sum": round(sg_sum, 4),
                "sc_sum": round(sc_sum, 4),
                "major_transcript_id": ordered_txs[0].transcript_id,
                "transcripts": tx_payloads,
            }
        )

    res = gene.analyze(mode)
    first_tx = major_txs[0] if major_txs else gene.transcripts[0]
    domain_catalog = _build_domain_catalog(major_txs)

    return {
        "gene_id": gene.gene_id,
        "gene_name": gene.primary_name,
        "aliases": list(aliases),
        "chrom": first_tx.chrom,
        "strand": first_tx.strand.value,
        "pst_scores": {
            "promoter": round(res.pst_scores[0], 4),
            "splicing": round(res.pst_scores[1], 4),
            "termination": round(res.pst_scores[2], 4),
        },
        "transcript_count": len(gene),
        "protein_count": len(proteins_payload),
        "accent_color": DOMAIN_ACCENT_HEX,
        "proteins": proteins_payload,
        "domain_catalog": domain_catalog,
    }
