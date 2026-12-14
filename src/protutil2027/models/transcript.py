"""Transcript domain model."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

from .coords import (
    Exon,
    Strand,
    compute_relative_loc,
    map_cds_to_normalized,
    normalize_exons_5to3,
    normalized_flat_to_genomic_exons,
)
from .events import ProteinDomain


@dataclass(frozen=True)
class Transcript:
    """
    Immutable representation of a single coding RNA transcript isoform.

    Stores true genomic exon coordinates alongside explicit strand orientation,
    while exposing normalized 5'-to-3' coordinates for downstream comparisons.
    """

    transcript_id: str
    gene_id: str
    gene_name: str
    protein_id: str
    chrom: str
    strand: Strand
    exons: tuple[Exon, ...]
    cds_rel: tuple[int, int]
    control_exp: float
    test_exp: float
    log2fc: float
    weight: float
    di: float
    cage_id: str
    term_id: str
    domains: tuple[ProteinDomain, ...] = ()

    @cached_property
    def chrom_loc(self) -> tuple[int, ...]:
        """Normalized 5'-to-3' flat exon coordinates."""
        return normalize_exons_5to3(self.exons, self.strand)

    @cached_property
    def cds_loc(self) -> tuple[int, ...]:
        """Normalized 5'-to-3' flat CDS exon coordinates."""
        return map_cds_to_normalized(self.chrom_loc, self.cds_rel[0], self.cds_rel[1])

    @cached_property
    def cds_exons(self) -> tuple[Exon, ...]:
        """True genomic CDS exon intervals sorted ascending."""
        return normalized_flat_to_genomic_exons(self.cds_loc, self.strand)

    @cached_property
    def relative_loc(self) -> tuple[int, ...]:
        """Cumulative 1-based transcript-relative exon coordinates."""
        return compute_relative_loc(self.chrom_loc)

    @cached_property
    def introns(self) -> tuple[tuple[int, int], ...]:
        """Normalized 5'-to-3' intron intervals as (donor_exon_end, acceptor_exon_start)."""
        loc = self.chrom_loc
        return tuple((loc[i], loc[i + 1]) for i in range(1, len(loc) - 1, 2))

    @cached_property
    def normalized_exons(self) -> tuple[tuple[int, int], ...]:
        """Normalized 5'-to-3' exon intervals."""
        loc = self.chrom_loc
        return tuple((loc[i], loc[i + 1]) for i in range(0, len(loc), 2))
