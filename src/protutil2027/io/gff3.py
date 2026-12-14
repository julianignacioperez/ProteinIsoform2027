"""Safe, transcript_id-keyed GFF3 parser for tappAS transcriptome annotations."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ..models.coords import Exon, Strand
from ..models.events import ProteinDomain


@dataclass
class RawTranscriptAnnotation:
    """Parsed GFF3 annotation records for a single transcript."""

    transcript_id: str
    gene_id: str
    gene_name: str = ""
    alt_names: set[str] = field(default_factory=set)
    protein_id: str = ""
    chrom: str = ""
    strand: Strand = Strand.PLUS
    exons: list[Exon] = field(default_factory=list)
    cds_rel: tuple[int, int] | None = None
    domains: list[ProteinDomain] = field(default_factory=list)

    @property
    def is_coding_valid(self) -> bool:
        return bool(self.exons and self.cds_rel is not None and self.gene_name)


def _parse_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        part = item.strip()
        if "=" in part:
            key, val = part.split("=", 1)
            attrs[key.strip()] = val.strip()
    return attrs


def parse_gff3(
    gff3_path: str | Path,
    allowed_gene_names: set[str] | None = None,
) -> dict[str, RawTranscriptAnnotation]:
    """
    Stream-parse a tappAS GFF3 file into transcript annotations keyed by transcript_id.

    Joins gene, exon, and CDS records explicitly by transcript_id rather than
    relying on positional row alignment, and safely skips non-coding `CDS . .` rows.
    """
    records: dict[str, RawTranscriptAnnotation] = {}
    path = Path(gff3_path)

    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9:
                continue

            tid, source_id, feature_type, x1_str, x2_str, _, strand_str, _, attr_str = cols[:9]
            if feature_type not in {"gene", "exon", "CDS", "DOMAIN"}:
                continue

            rec = records.get(tid)
            if rec is None:
                rec = RawTranscriptAnnotation(
                    transcript_id=tid,
                    gene_id=tid.split(".")[0],
                    strand=Strand.MINUS if strand_str == "-" else Strand.PLUS,
                )
                records[tid] = rec

            attrs = _parse_attrs(attr_str)

            if feature_type == "gene":
                rec.gene_name = attrs.get("ID", attrs.get("Name", ""))
                for key in ("Name", "Desc"):
                    val = attrs.get(key, "").strip()
                    if val and val != rec.gene_name:
                        rec.alt_names.add(val)
                rec.strand = Strand.MINUS if strand_str == "-" else Strand.PLUS
            elif feature_type == "exon":
                if x1_str.isdigit() and x2_str.isdigit():
                    start, end = int(x1_str), int(x2_str)
                    rec.exons.append(Exon(min(start, end), max(start, end)))
                if not rec.chrom and "Chr" in attrs:
                    rec.chrom = attrs["Chr"]
            elif feature_type == "CDS" and source_id == "tappAS":
                rec.protein_id = attrs.get("ID", rec.protein_id)
                if x1_str.isdigit() and x2_str.isdigit():
                    rec.cds_rel = (int(x1_str), int(x2_str))
            elif feature_type == "DOMAIN":
                if x1_str.isdigit() and x2_str.isdigit():
                    aa1, aa2 = int(x1_str), int(x2_str)
                    rec.domains.append(
                        ProteinDomain(
                            domain_id=attrs.get("ID", ""),
                            name=attrs.get("Name", attrs.get("ID", "")),
                            source=source_id,
                            description=attrs.get("Desc", ""),
                            aa_start=min(aa1, aa2),
                            aa_end=max(aa1, aa2),
                        )
                    )

    for rec in records.values():
        rec.exons.sort(key=lambda e: (e.start, e.end))

    if allowed_gene_names is not None:
        return {
            tid: rec
            for tid, rec in records.items()
            if rec.gene_name in allowed_gene_names
        }
    return records
