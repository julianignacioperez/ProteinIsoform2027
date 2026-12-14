"""ProtUtil2027: Modular isoform-switching (PST) scoring and transcript database toolkit."""

from .config import PipelineConfig
from .io import build_genes_from_inputs, export_json_bundle, export_sqlite
from .models import ASTypeCode, BoundaryMode, DomainStatus, Exon, Gene, PSTResult, ProteinDomain, SpliceEvent, Strand, Transcript
from .scoring import analyze_gene, build_pst_table, select_top_switching_pair
from .splicing import compute_as_breakdown_table, extract_as_events, write_as_event_tsvs
from .web import render_gene_browser_html, render_gene_html, write_gene_browser_html, write_gene_html

__version__ = "0.1.0"

__all__ = [
    "ASTypeCode",
    "BoundaryMode",
    "DomainStatus",
    "Exon",
    "Gene",
    "PSTResult",
    "PipelineConfig",
    "ProteinDomain",
    "SpliceEvent",
    "Strand",
    "Transcript",
    "analyze_gene",
    "build_genes_from_inputs",
    "build_pst_table",
    "compute_as_breakdown_table",
    "export_json_bundle",
    "export_sqlite",
    "extract_as_events",
    "render_gene_browser_html",
    "render_gene_html",
    "select_top_switching_pair",
    "write_as_event_tsvs",
    "write_gene_browser_html",
    "write_gene_html",
]
