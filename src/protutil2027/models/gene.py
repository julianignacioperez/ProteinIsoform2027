"""Encapsulated Gene domain model."""

from __future__ import annotations

from typing import TYPE_CHECKING, Sequence

from .events import BoundaryMode, PSTResult
from .transcript import Transcript

if TYPE_CHECKING:
    from ..scoring.pst import analyze_gene


class Gene:
    """
    Represents a gene and its filtered coding transcripts with cached PST analysis.

    Transcripts are deterministically ordered by (protein_id, transcript_id) to match
    legacy matrix indexing without exposing mutable internal arrays.
    """

    def __init__(
        self,
        gene_id: str,
        transcripts: Sequence[Transcript],
        gene_names: Sequence[str] | None = None,
    ) -> None:
        self.gene_id = gene_id
        # Sort transcripts by transcript_id first, then group by sorted protein_id
        by_tid = sorted(transcripts, key=lambda t: t.transcript_id)
        protein_ids = sorted({t.protein_id for t in by_tid})
        ordered: list[Transcript] = []
        for pid in protein_ids:
            ordered.extend(t for t in by_tid if t.protein_id == pid)
        self._transcripts: tuple[Transcript, ...] = tuple(ordered)

        if gene_names is not None:
            unique_names = list(dict.fromkeys(gene_names))
            self._gene_names = tuple(unique_names)
        else:
            self._gene_names = tuple(sorted({t.gene_name for t in self._transcripts}))

        self._results: dict[BoundaryMode, PSTResult] = {}

    @property
    def transcripts(self) -> tuple[Transcript, ...]:
        return self._transcripts

    @property
    def gene_names(self) -> tuple[str, ...]:
        return self._gene_names

    @property
    def primary_name(self) -> str:
        return self._gene_names[0] if self._gene_names else self.gene_id

    def analyze(self, mode: BoundaryMode = BoundaryMode.CDS) -> PSTResult:
        """Compute (or return cached) PST matrices and scores for the given mode."""
        if mode not in self._results:
            from ..scoring.pst import analyze_gene

            self._results[mode] = analyze_gene(self, mode=mode)
        return self._results[mode]

    def __len__(self) -> int:
        return len(self._transcripts)

    def __repr__(self) -> str:
        return f"Gene(gene_id={self.gene_id!r}, names={self._gene_names!r}, n_transcripts={len(self)})"
