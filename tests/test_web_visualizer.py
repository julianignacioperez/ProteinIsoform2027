"""Tests for top switching pair selection, domain evaluation, and HTML visualizer."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027 import cli
from protutil2027.models import BoundaryMode, DomainStatus, Exon, Gene, ProteinDomain, Strand, Transcript
from protutil2027.scoring import select_top_switching_pair
from protutil2027.web import (
    DOMAIN_ACCENT_HEX,
    PROTEIN_PALETTE,
    build_gene_visualizer_payload,
    render_gene_browser_html,
    render_gene_html,
)


class TestWebVisualizer(unittest.TestCase):
    def _make_neos_like_gene(self) -> Gene:
        # Mimics Neos (G5386.14 vs G5386.18) with N-terminal truncation cutting through IDR
        dom_rrm = ProteinDomain("PF00076", "RRM_dom", "PFAM", "RNA recognition motif domain", 22, 81)
        dom_idr = ProteinDomain("MetapredictV3_30", "IDRLength_30", "IDR", "Disordered region", 95, 123)

        tx_sg = Transcript(
            transcript_id="G5386.14",
            gene_id="G5386",
            gene_name="Neos",
            protein_id="Protein_G5386.16",
            chrom="3L",
            strand=Strand.PLUS,
            exons=(Exon(7241633, 7241722), Exon(7241790, 7242296), Exon(7242360, 7243139)),
            cds_rel=(176, 1291),
            control_exp=1700.7,
            test_exp=0.0,
            log2fc=-18.0,
            weight=54194.4,
            di=-1700.7,
            cage_id="ccCAGE_9143",
            term_id="cc3Pseq_19777",
            domains=(dom_rrm, dom_idr),
        )
        tx_sc = Transcript(
            transcript_id="G5386.18",
            gene_id="G5386",
            gene_name="Neos",
            protein_id="Protein_G5386.18",
            chrom="3L",
            strand=Strand.PLUS,
            exons=(Exon(7242201, 7242296), Exon(7242360, 7243130)),
            cds_rel=(20, 790),
            control_exp=878.37,
            test_exp=18147.91,
            log2fc=4.37,
            weight=51074.4,
            di=17269.54,
            cage_id="ccCAGE_9145",
            term_id="cc3Pseq_19777",
            domains=(),
        )
        tx_minor = Transcript(
            transcript_id="G5386.13",
            gene_id="G5386",
            gene_name="Neos",
            protein_id="Protein_G5386.16",
            chrom="3L",
            strand=Strand.PLUS,
            exons=(Exon(7241790, 7242296), Exon(7242360, 7243139)),
            cds_rel=(86, 1201),
            control_exp=1446.2,
            test_exp=1095.71,
            log2fc=-0.4,
            weight=1779.8,
            di=-350.49,
            cage_id="ccCAGE_9143",
            term_id="cc3Pseq_19777",
            domains=(dom_rrm, dom_idr),
        )
        return Gene("G5386", [tx_minor, tx_sg, tx_sc])

    def test_select_top_switching_pair_and_domain_statuses(self) -> None:
        gene = self._make_neos_like_gene()
        pair = select_top_switching_pair(gene, mode=BoundaryMode.CDS)

        self.assertEqual(pair.sg_transcript.transcript_id, "G5386.14")
        self.assertEqual(pair.sc_transcript.transcript_id, "G5386.18")
        self.assertEqual(len(pair.domain_comparisons), 2)

        by_name = {d.name: d for d in pair.domain_comparisons}
        self.assertEqual(by_name["RRM_dom"].sg_status, DomainStatus.FULL)
        self.assertEqual(by_name["RRM_dom"].sc_status, DomainStatus.ABSENT)
        self.assertEqual(by_name["IDRLength_30"].sg_status, DomainStatus.FULL)
        self.assertEqual(by_name["IDRLength_30"].sc_status, DomainStatus.INTERRUPTED)
        self.assertGreater(by_name["IDRLength_30"].sc_fraction, 0.2)
        self.assertLess(by_name["IDRLength_30"].sc_fraction, 0.4)

    def test_render_gene_html_contains_required_panels(self) -> None:
        gene = self._make_neos_like_gene()
        payload = build_gene_visualizer_payload(gene)
        self.assertEqual(payload["proteins"][0]["color"], PROTEIN_PALETTE[0])
        self.assertEqual(payload["proteins"][1]["color"], PROTEIN_PALETTE[1])
        self.assertEqual(payload["accent_color"], DOMAIN_ACCENT_HEX)
        # Summed abundance for Protein_G5386.16 = G5386.14 + G5386.13
        by_pid = {p["protein_id"]: p for p in payload["proteins"]}
        self.assertAlmostEqual(by_pid["Protein_G5386.16"]["sg_sum"], 1700.7 + 1446.2, places=2)
        self.assertAlmostEqual(by_pid["Protein_G5386.16"]["sc_sum"], 0.0 + 1095.71, places=2)

        doc = render_gene_html(gene)
        for token in (
            "Neos",
            "G5386.14",
            "G5386.18",
            "Predicted Protein Isoform Abundance",
            "#D4AE4A",
            "#9A85CF",
            "#2D2A6E",
            "tx-btn",
            "getAllTranscripts",
            "win-track",
            "win-sel",
            "isoform-row",
            "RRM_dom",
            "IDRLength_30",
        ):
            self.assertIn(token, doc)

    def test_protein_palette_has_21_unique_colors(self):
        from protutil2027.web.payload import PROTEIN_PALETTE
        self.assertEqual(len(PROTEIN_PALETTE), 21)
        self.assertEqual(len(set(PROTEIN_PALETTE)), 21)

    def test_cli_render_html_single_file(self) -> None:
        fixtures = Path(__file__).resolve().parent / "fixtures"
        with tempfile.TemporaryDirectory() as tmpdir:
            out_file = Path(tmpdir) / "Abl.html"
            rc = cli.main(
                [
                    "render-html",
                    "-t",
                    str(fixtures / "sample.gff3"),
                    "-e",
                    str(fixtures / "sample_dea.tsv"),
                    "-g",
                    str(fixtures / "sample_genes.txt"),
                    "-c",
                    str(fixtures / "sample_clusters.txt"),
                    "--genes",
                    "Abl",
                    "-o",
                    str(out_file),
                ]
            )
            self.assertEqual(rc, 0)
            self.assertTrue(out_file.exists())
            self.assertIn("Abl", out_file.read_text(encoding="utf-8"))

    def test_render_gene_browser_html_and_repeated_domains(self) -> None:
        wd1 = ProteinDomain("PF00400", "WD40_rpt", "PFAM", "WD40 repeat", 5, 30)
        wd2 = ProteinDomain("PF00400", "WD40_rpt", "PFAM", "WD40 repeat", 45, 75)
        exons = (Exon(100, 500),)
        t1 = Transcript("G99.1", "G99", "fzr", "P1", "X", Strand.MINUS, exons, (1, 300), 1000.0, 0.0, -10.0, 5000.0, -1000.0, "C1", "T1", (wd1, wd2))
        t2 = Transcript("G99.2", "G99", "fzr", "P1", "X", Strand.MINUS, exons, (1, 300), 0.0, 1000.0, 10.0, 5000.0, 1000.0, "C2", "T1", (wd1, wd2))
        fzr_gene = Gene("G99", [t1, t2])

        neos_gene = self._make_neos_like_gene()
        pair = select_top_switching_pair(fzr_gene)
        self.assertEqual(len(pair.domain_comparisons), 2)

        browser_doc = render_gene_browser_html({"Neos": neos_gene, "fzr": fzr_gene})
        for token in ("topGeneSearch", "searchDropdown", "cdH1", "fzr", "Neos", "WD40_rpt", "domPat_"):
            self.assertIn(token, browser_doc)
        self.assertNotIn("Gene Lookup", browser_doc)

    def test_web_app_optional_login_gate(self) -> None:
        from protutil2027.web.html_renderer import compute_auth_token, render_web_app_html

        open_doc = render_web_app_html(api_mode="static")
        self.assertNotIn('id="authOverlay"', open_doc)
        self.assertIn("const AUTH_HASH = null;", open_doc)

        token = compute_auth_token("eric", "my-secret-pw")
        gated_doc = render_web_app_html(api_mode="static", auth_token_hash=token)
        self.assertIn('id="authOverlay"', gated_doc)
        self.assertIn(token, gated_doc)
        self.assertNotIn("my-secret-pw", gated_doc)


if __name__ == "__main__":
    unittest.main()
