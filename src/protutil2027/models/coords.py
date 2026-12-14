"""Genomic coordinate primitives and strand-normalization utilities."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class Strand(str, Enum):
    """Genomic strand orientation."""

    PLUS = "+"
    MINUS = "-"

    @property
    def sign(self) -> int:
        return 1 if self is Strand.PLUS else -1


@dataclass(frozen=True)
class Exon:
    """Genomic exon interval with 1-based closed coordinates (start <= end)."""

    start: int
    end: int

    def __post_init__(self) -> None:
        if self.start > self.end:
            raise ValueError(f"Exon start ({self.start}) must be <= end ({self.end}).")

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def to_tuple(self) -> tuple[int, int]:
        return (self.start, self.end)


def normalize_exons_5to3(exons: tuple[Exon, ...], strand: Strand) -> tuple[int, ...]:
    """
    Convert genomic exons into a strictly increasing 5'-to-3' flat coordinate tuple.

    On the '+' strand, exons are ordered ascending by genomic start.
    On the '-' strand, exons are ordered descending by genomic start and negated
    as (-end, -start), matching legacy `-np.fliplr(chrom_loc)` ordering.
    """
    if not exons:
        return ()
    if strand is Strand.PLUS:
        ordered = sorted(exons, key=lambda e: (e.start, e.end))
        flat: list[int] = []
        for exon in ordered:
            flat.extend((exon.start, exon.end))
        return tuple(flat)

    ordered = sorted(exons, key=lambda e: (e.start, e.end), reverse=True)
    flat = []
    for exon in ordered:
        flat.extend((-exon.end, -exon.start))
    return tuple(flat)


def map_cds_to_normalized(
    chrom_loc: tuple[int, ...],
    cds_rel_start: int,
    cds_rel_end: int,
) -> tuple[int, ...]:
    """
    Project 1-based transcript-relative CDS bounds onto normalized 5'-to-3' exon coordinates.
    """
    if not chrom_loc or len(chrom_loc) % 2 != 0:
        raise ValueError("chrom_loc must be a non-empty even-length tuple.")

    x = list(chrom_loc)
    i = 0
    remaining_bp = cds_rel_start
    while x[i + 1] - x[i] + 1 < remaining_bp:
        remaining_bp -= x[i + 1] - x[i] + 1
        i += 2
    start_bp = x[i] + remaining_bp - 1

    j = i
    remaining_bp = cds_rel_end - cds_rel_start + 1
    z = list(x)
    z[j] = start_bp
    while z[j + 1] - z[j] + 1 < remaining_bp:
        remaining_bp -= z[j + 1] - z[j] + 1
        j += 2
    end_bp = z[j] + remaining_bp - 1
    z[j + 1] = end_bp
    return tuple(z[i : j + 2])


def normalized_flat_to_genomic_exons(
    flat_coords: tuple[int, ...],
    strand: Strand,
) -> tuple[Exon, ...]:
    """Convert normalized 5'-to-3' flat coordinates back into genomic Exon objects."""
    exons: list[Exon] = []
    for idx in range(0, len(flat_coords), 2):
        a, b = flat_coords[idx], flat_coords[idx + 1]
        if strand is Strand.PLUS:
            exons.append(Exon(a, b))
        else:
            exons.append(Exon(-b, -a))
    return tuple(sorted(exons, key=lambda e: (e.start, e.end)))


def compute_relative_loc(chrom_loc: tuple[int, ...]) -> tuple[int, ...]:
    """Compute cumulative 1-based transcript-relative exon coordinates."""
    if not chrom_loc:
        return ()
    delta = abs(chrom_loc[1] - chrom_loc[0])
    rel = [1, 1 + delta]
    for i in range(1, len(chrom_loc) // 2):
        delta = abs(chrom_loc[2 * i + 1] - chrom_loc[2 * i])
        rel.append(rel[2 * i - 1] + 1)
        rel.append(rel[2 * i] + delta)
    return tuple(rel)
