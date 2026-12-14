"""Unit tests for GFF3, expression, cluster, and dataset-builder I/O."""

from __future__ import annotations

import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027.config import PipelineConfig
from protutil2027.io import build_genes_from_inputs, parse_gff3

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class TestParsers(unittest.TestCase):
    def test_parse_gff3_handles_noncoding_cds_dots(self) -> None:
        records = parse_gff3(FIXTURES / "sample.gff3")
        self.assertIn("G3104.31", records)
        self.assertFalse(records["G3104.31"].is_coding_valid)
        self.assertIsNone(records["G3104.31"].cds_rel)

    def test_build_genes_from_fixture(self) -> None:
        genes, summary = build_genes_from_inputs(
            transcriptome_path=FIXTURES / "sample.gff3",
            expression_path=FIXTURES / "sample_dea.tsv",
            gene_names_path=FIXTURES / "sample_genes.txt",
            cage_path=FIXTURES / "sample_clusters.txt",
            config=PipelineConfig(stringent_cutoff=0.0),
        )
        self.assertEqual(summary.genes_requested, 12)
        self.assertEqual(summary.genes_built, 12)
        self.assertEqual(summary.transcripts_skipped_noncoding, 6)
        self.assertIn("14-3-3epsilon", genes)
        self.assertIn("AdipoR", genes)


if __name__ == "__main__":
    unittest.main()
