"""Dataset builder combining GFF3 annotations, expression metrics, and CAGE/3P-seq clusters."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from ..config import PipelineConfig
from ..models.gene import Gene
from ..models.transcript import Transcript
from .clusters import load_cluster_assignments, load_gene_whitelist
from .expression import TranscriptExpression, load_expression_table
from .gff3 import RawTranscriptAnnotation, parse_gff3


@dataclass(frozen=True)
class BuildSummary:
    """Diagnostics summarizing gene construction and filtering."""

    genes_requested: int
    genes_built: int
    genes_skipped_missing: int
    genes_skipped_low_weight: int
    transcripts_skipped_noncoding: int
    transcripts_skipped_cutoff: int


def build_genes_from_inputs(
    transcriptome_path: str | Path,
    expression_path: str | Path,
    gene_names_path: str | Path,
    cage_path: str | Path,
    config: PipelineConfig | None = None,
) -> tuple[dict[str, Gene], BuildSummary]:
    """
    Build validated Gene objects keyed by gene symbol from raw tappAS and cluster inputs.
    """
    cfg = config or PipelineConfig()
    whitelist = load_gene_whitelist(gene_names_path)
    allowed_set = set(whitelist)

    raw_txs = parse_gff3(transcriptome_path, allowed_gene_names=allowed_set)
    exp_map = load_expression_table(expression_path)
    cluster_map = load_cluster_assignments(cage_path)

    by_gene_name: dict[str, list[RawTranscriptAnnotation]] = defaultdict(list)
    for rec in raw_txs.values():
        by_gene_name[rec.gene_name].append(rec)

    genes: dict[str, Gene] = {}
    skipped_missing = 0
    skipped_low_weight = 0
    skipped_noncoding = 0
    skipped_cutoff = 0

    for gname in whitelist:
        recs = by_gene_name.get(gname)
        if not recs:
            skipped_missing += 1
            continue

        # Compute total gene weight across all transcripts matching this gene name
        # (matching legacy create_gene_object behavior before non-coding/cutoff skips)
        total_weight = 0.0
        tx_exps: dict[str, TranscriptExpression] = {}
        for rec in recs:
            exp = exp_map.get(rec.transcript_id)
            w = exp.weight if exp is not None else 0.0
            total_weight += w
            if exp is not None:
                tx_exps[rec.transcript_id] = exp

        if total_weight <= cfg.min_gene_total_weight:
            skipped_low_weight += 1
            continue

        built_txs: list[Transcript] = []
        for rec in sorted(recs, key=lambda r: r.transcript_id):
            if not rec.is_coding_valid or rec.cds_rel is None:
                skipped_noncoding += 1
                continue

            exp = tx_exps.get(rec.transcript_id)
            weight = exp.weight if exp is not None else 0.0
            if (weight / total_weight) <= cfg.stringent_cutoff:
                skipped_cutoff += 1
                continue

            cluster = cluster_map.get(rec.transcript_id)
            cage_id = cluster.cage_id if cluster is not None else ""
            term_id = cluster.term_id if cluster is not None else ""

            built_txs.append(
                Transcript(
                    transcript_id=rec.transcript_id,
                    gene_id=rec.gene_id,
                    gene_name=rec.gene_name,
                    protein_id=rec.protein_id,
                    chrom=rec.chrom,
                    strand=rec.strand,
                    exons=tuple(rec.exons),
                    cds_rel=rec.cds_rel,
                    control_exp=exp.control_exp if exp is not None else 0.0,
                    test_exp=exp.test_exp if exp is not None else 0.0,
                    log2fc=exp.log2fc if exp is not None else 0.0,
                    weight=weight,
                    di=exp.di if exp is not None else 0.0,
                    cage_id=cage_id,
                    term_id=term_id,
                    domains=tuple(sorted(rec.domains, key=lambda d: (d.aa_start, d.aa_end, d.name))),
                )
            )

        gene_id = recs[0].gene_id
        extra_names: set[str] = set()
        for rec in recs:
            extra_names.update(rec.alt_names)
        ordered_names = [gname, *sorted(extra_names - {gname})]
        genes[gname] = Gene(gene_id=gene_id, transcripts=built_txs, gene_names=ordered_names)

    summary = BuildSummary(
        genes_requested=len(whitelist),
        genes_built=len(genes),
        genes_skipped_missing=skipped_missing,
        genes_skipped_low_weight=skipped_low_weight,
        transcripts_skipped_noncoding=skipped_noncoding,
        transcripts_skipped_cutoff=skipped_cutoff,
    )
    return genes, summary
