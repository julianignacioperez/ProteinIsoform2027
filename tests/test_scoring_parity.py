"""Regression parity tests comparing ProtUtil2027 against legacy protiso_util.py outputs."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027.config import PipelineConfig
from protutil2027.io import build_genes_from_inputs
from protutil2027.models import BoundaryMode
from protutil2027.scoring import build_pst_table

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class TestScoringParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        with (FIXTURES / "golden_legacy.json").open("r", encoding="utf-8") as fh:
            cls.golden = json.load(fh)
        cls.genes, _ = build_genes_from_inputs(
            transcriptome_path=FIXTURES / "sample.gff3",
            expression_path=FIXTURES / "sample_dea.tsv",
            gene_names_path=FIXTURES / "sample_genes.txt",
            cage_path=FIXTURES / "sample_clusters.txt",
            config=PipelineConfig(stringent_cutoff=0.0),
        )

    def test_exact_parity_cds_and_transcript_modes(self) -> None:
        for name, expected in self.golden.items():
            with self.subTest(gene=name):
                gene = self.genes[name]
                self.assertEqual([t.transcript_id for t in gene.transcripts], expected["transcript_ids"])

                res_cds = gene.analyze(BoundaryMode.CDS)
                for a, b in zip(res_cds.raw_scores, expected["score"]):
                    self.assertTrue(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-9), f"{a} != {b}")
                for a, b in zip(res_cds.norm_scores, expected["score_norm"]):
                    self.assertAlmostEqual(a, b, places=8)
                for a, b in zip(res_cds.pst_scores, expected["pst_table"]):
                    self.assertAlmostEqual(a, b, places=8)
                self.assertAlmostEqual(float(res_cds.tss_mat.sum()), expected["tss_sum"], places=8)
                self.assertAlmostEqual(float(res_cds.tts_mat.sum()), expected["tts_sum"], places=8)
                self.assertAlmostEqual(float(res_cds.as_mat.sum()), expected["as_sum"], places=8)

                res_tx = gene.analyze(BoundaryMode.TRANSCRIPT)
                for a, b in zip(res_tx.raw_scores, expected["score_T"]):
                    self.assertTrue(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-9), f"{a} != {b}")
                for a, b in zip(res_tx.norm_scores, expected["score_norm_T"]):
                    self.assertAlmostEqual(a, b, places=8)
                for a, b in zip(res_tx.pst_scores, expected["pst_table_T"]):
                    self.assertAlmostEqual(a, b, places=8)
                self.assertAlmostEqual(float(res_tx.tss_mat.sum()), expected["tss_sum_T"], places=8)
                self.assertAlmostEqual(float(res_tx.tts_mat.sum()), expected["tts_sum_T"], places=8)
                self.assertAlmostEqual(float(res_tx.as_mat.sum()), expected["as_sum_T"], places=8)

    def test_pst_tables_build_for_both_modes(self) -> None:
        df_cds = build_pst_table(self.genes, mode=BoundaryMode.CDS)
        df_tx = build_pst_table(self.genes, mode=BoundaryMode.TRANSCRIPT)
        self.assertEqual(len(df_cds), 12)
        self.assertEqual(len(df_tx), 12)
        self.assertEqual(
            list(df_cds.columns),
            ["Alt Promoter Site Score", "Alt Splicing Score", "Alt Termination Site Score"],
        )


if __name__ == "__main__":
    unittest.main()
