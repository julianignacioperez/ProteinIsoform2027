"""Gene-level AS breakdown and pairwise AS event extraction pipelines."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd

from ..config import PipelineConfig
from ..models.events import BoundaryMode, SpliceEvent
from ..models.gene import Gene
from .bitarray_matcher import AS_PATTERNS, compute_splice_index, find_subarray
from .intron_classifier import (
    classify_alt_five,
    classify_alt_three,
    classify_cassette_exon,
    classify_intron_removal,
    classify_intron_retention,
    classify_mutually_exclusive,
    get_internal_introns,
)


def compute_as_breakdown_table(
    genes: Mapping[str, Gene],
    as_dominance_cutoff: float = 0.5,
) -> pd.DataFrame:
    """
    Break down splicing-dominated genes into 6 hierarchical AS categories.

    Filters to genes where TRANSCRIPT-mode normalized splicing score >= `as_dominance_cutoff`.
    """
    selected: dict[str, Gene] = {}
    for name, gene in genes.items():
        res_t = gene.analyze(BoundaryMode.TRANSCRIPT)
        if sum(res_t.norm_scores) > 0 and res_t.norm_scores[2] >= as_dominance_cutoff:
            selected[name] = gene

    columns = [
        "Mutually Exclusive",
        "Cassette",
        "Alt 5 Prime",
        "Alt 3 Prime",
        "Intron Retention",
        "Intron Removal",
    ]
    if not selected:
        return pd.DataFrame(columns=columns)

    rows: list[list[float]] = []
    names: list[str] = []
    for name, gene in selected.items():
        txs = gene.transcripts
        n = len(txs)
        res_t = gene.analyze(BoundaryMode.TRANSCRIPT)
        w_mat = res_t.weight_mat
        w_sum = float(w_mat.sum())
        if w_sum == 0.0:
            continue

        me_mat = np.zeros((n, n), dtype=float)
        cas_mat = np.zeros((n, n), dtype=float)
        five_mat = np.zeros((n, n), dtype=float)
        three_mat = np.zeros((n, n), dtype=float)
        ret_mat = np.zeros((n, n), dtype=float)
        rem_mat = np.zeros((n, n), dtype=float)

        for i in range(n):
            for j in range(i, n):
                ti, tj = txs[i], txs[j]
                introns_i, introns_j = get_internal_introns(ti, tj)

                me_mat[i, j], introns_i, introns_j, _ = classify_mutually_exclusive(introns_i, introns_j)
                cas_mat[i, j], introns_i, introns_j, _ = classify_cassette_exon(introns_i, introns_j)
                five_mat[i, j], introns_i, introns_j, _ = classify_alt_five(introns_i, introns_j)
                three_mat[i, j], introns_i, introns_j, _ = classify_alt_three(introns_i, introns_j)
                ret_mat[i, j], introns_i, introns_j, _ = classify_intron_retention(
                    introns_i, introns_j, ti.di, tj.di
                )
                rem_mat[i, j], introns_i, introns_j, _ = classify_intron_removal(
                    introns_i, introns_j, ti.di, tj.di
                )

        names.append(name)
        rows.append(
            [
                float((mat * w_mat).sum() / w_sum)
                for mat in (me_mat, cas_mat, five_mat, three_mat, ret_mat, rem_mat)
            ]
        )

    return pd.DataFrame(rows, index=names, columns=columns)


def extract_as_events(
    genes: Mapping[str, Gene],
    config: PipelineConfig | None = None,
) -> dict[str, list[SpliceEvent]]:
    """
    Extract pairwise alternative splicing events across all genes using bitarray pattern matching.
    """
    cfg = config or PipelineConfig()
    events_by_type: dict[str, list[SpliceEvent]] = {p.event_type: [] for p in AS_PATTERNS}

    for gene in genes.values():
        res_t = gene.analyze(BoundaryMode.TRANSCRIPT)
        scaled_weights = np.round(res_t.weight_mat / cfg.weight_scale_factor, 3)
        txs = gene.transcripts

        for i in range(len(txs)):
            for j in range(i + 1, len(txs)):
                ti, tj = txs[i], txs[j]
                weight = float(scaled_weights[i, j])
                t_gonia, t_cyte = (tj, ti) if ti.di > tj.di else (ti, tj)

                splice_junctions = sorted(set(t_gonia.chrom_loc + t_cyte.chrom_loc))
                if len(splice_junctions) < 2:
                    continue

                idx_mat = np.array(
                    [
                        compute_splice_index(splice_junctions, t_gonia.normalized_exons),
                        compute_splice_index(splice_junctions, t_cyte.normalized_exons),
                    ]
                )

                for pattern in AS_PATTERNS:
                    fwd_matches, rev_matches = find_subarray(idx_mat, pattern.kernel)
                    for idx in fwd_matches:
                        events_by_type[pattern.event_type].append(
                            SpliceEvent(
                                gene_name=gene.primary_name,
                                gene_id=gene.gene_id,
                                t_gonia_id=t_gonia.transcript_id,
                                t_cyte_id=t_cyte.transcript_id,
                                event_type=pattern.event_type,
                                strand_sign=int(np.sign(splice_junctions[idx + pattern.coord_indexes[0]])),
                                coords=tuple(int(abs(splice_junctions[idx + k])) for k in pattern.coord_indexes),
                                labels=pattern.labels,
                                weight=weight,
                            )
                        )
                    for idx in rev_matches:
                        events_by_type[pattern.event_type].append(
                            SpliceEvent(
                                gene_name=gene.primary_name,
                                gene_id=gene.gene_id,
                                t_gonia_id=t_gonia.transcript_id,
                                t_cyte_id=t_cyte.transcript_id,
                                event_type=pattern.event_type,
                                strand_sign=int(np.sign(splice_junctions[idx + pattern.coord_indexes[0]])),
                                coords=tuple(int(abs(splice_junctions[idx + k])) for k in pattern.coord_indexes),
                                labels=pattern.labels[::-1],
                                weight=weight,
                            )
                        )

    return events_by_type


def write_as_event_tsvs(
    events_by_type: Mapping[str, list[SpliceEvent]],
    output_dir: str | Path,
    include_header: bool = False,
) -> dict[str, Path]:
    """Write extracted AS events per event type to TSV files."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}

    for pattern in AS_PATTERNS:
        etype = pattern.event_type
        events = events_by_type.get(etype, [])
        file_path = out / f"{etype}.tsv"
        n_coords = len(pattern.coord_indexes)
        coord_cols = [f"coord_{k + 1}" for k in range(n_coords)]
        cols = ["gene", "t_gonia_id", "t_cyte_id", "sign", *coord_cols, "label_1", "label_2", "weight"]

        rows = [
            [ev.gene_name, ev.t_gonia_id, ev.t_cyte_id, ev.strand_sign, *ev.coords, *ev.labels, ev.weight]
            for ev in events
        ]
        df = pd.DataFrame(rows, columns=cols)
        df.to_csv(file_path, sep="\t", index=False, header=include_header)
        written[etype] = file_path

    return written
