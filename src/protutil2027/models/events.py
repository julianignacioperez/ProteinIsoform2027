"""Typed result structures and event classifications."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum, IntEnum

import numpy as np


class BoundaryMode(str, Enum):
    """Comparison mode: CDS-level (protein-switching) vs. full transcript-level."""

    CDS = "cds"
    TRANSCRIPT = "transcript"


class ASTypeCode(IntEnum):
    """Pairwise alternative splicing discrepancy codes."""

    SAME_BOUNDARY = -2
    UNEXPLAINED = -1
    NONE = 0
    INTERNAL_AS = 1
    TSS_AS = 2
    STOP_EXCLUSION = 3
    START_START_INTRON = 4


class DomainStatus(str, Enum):
    """Presence status of a protein domain in an isoform."""

    FULL = "full"
    INTERRUPTED = "interrupted"
    ABSENT = "absent"


@dataclass(frozen=True)
class ProteinDomain:
    """Protein domain or IDR annotation in 1-based amino acid coordinates."""

    domain_id: str
    name: str
    source: str
    description: str
    aa_start: int
    aa_end: int

    @property
    def aa_length(self) -> int:
        return self.aa_end - self.aa_start + 1

    @property
    def label(self) -> str:
        return self.name or self.domain_id


@dataclass(frozen=True)
class PSTResult:
    """Immutable container for pairwise matrices and aggregated PST scores."""

    mode: BoundaryMode
    tss_mat: np.ndarray
    tts_mat: np.ndarray
    as_mat: np.ndarray
    as_type_mat: np.ndarray
    weight_mat: np.ndarray
    raw_scores: tuple[float, float, float]
    norm_scores: tuple[float, float, float]
    event_pair_weight_sum: float
    pst_scores: tuple[float, float, float]
    flags: dict[str, bool]


@dataclass(frozen=True)
class SpliceEvent:
    """Single extracted alternative splicing event between two transcripts."""

    gene_name: str
    gene_id: str
    t_gonia_id: str
    t_cyte_id: str
    event_type: str
    strand_sign: int
    coords: tuple[int, ...]
    labels: tuple[str, ...]
    weight: float
