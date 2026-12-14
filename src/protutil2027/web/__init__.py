"""Browser visualization renderers for ProtUtil2027_Web."""

from .html_renderer import (
    DEFAULT_GENE_ALIASES,
    render_gene_browser_html,
    render_gene_html,
    render_web_app_html,
    write_gene_browser_html,
    write_gene_html,
)
from .payload import DOMAIN_ACCENT_HEX, PROTEIN_PALETTE, build_gene_visualizer_payload
from .server import create_app

__all__ = [
    "DEFAULT_GENE_ALIASES",
    "DOMAIN_ACCENT_HEX",
    "PROTEIN_PALETTE",
    "build_gene_visualizer_payload",
    "create_app",
    "render_gene_browser_html",
    "render_gene_html",
    "render_web_app_html",
    "write_gene_browser_html",
    "write_gene_html",
]
