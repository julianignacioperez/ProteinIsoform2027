"""Tests for SQLite database export, JSON bundle export, and unified CLI."""

from __future__ import annotations

import json
import sqlite3
import sys
import tempfile
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027 import cli
from protutil2027.config import PipelineConfig
from protutil2027.io import build_genes_from_inputs, export_json_bundle, export_sqlite

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class TestDBAndCLI(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.genes, _ = build_genes_from_inputs(
            transcriptome_path=FIXTURES / "sample.gff3",
            expression_path=FIXTURES / "sample_dea.tsv",
            gene_names_path=FIXTURES / "sample_genes.txt",
            cage_path=FIXTURES / "sample_clusters.txt",
            config=PipelineConfig(stringent_cutoff=0.0),
        )

    def test_export_sqlite_and_json_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            db_path = export_sqlite(
                self.genes,
                tmp / "protiso.db",
                dataset_name="fixture_test",
                control_label="0hrs",
                test_label="72hrs",
            )
            self.assertTrue(db_path.exists())

            conn = sqlite3.connect(db_path)
            try:
                gene_count = conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
                tx_count = conn.execute("SELECT COUNT(*) FROM transcripts").fetchone()[0]
                as_count = conn.execute("SELECT COUNT(*) FROM as_events").fetchone()[0]
                self.assertEqual(gene_count, 12)
                self.assertGreater(tx_count, 50)
                self.assertEqual(as_count, 208)

                # Verify minus-strand gene stored true positive genomic exons
                row = conn.execute(
                    "SELECT strand, exons_json FROM transcripts WHERE gene_id = "
                    "(SELECT gene_id FROM genes WHERE gene_name = 'Abl') LIMIT 1"
                ).fetchone()
                self.assertEqual(row[0], "-")
                exons = json.loads(row[1])
                self.assertTrue(all(s > 0 and e >= s for s, e in exons))
            finally:
                conn.close()

            json_dir = export_json_bundle(self.genes, tmp / "web_json")
            index_data = json.loads((json_dir / "index.json").read_text(encoding="utf-8"))
            self.assertEqual(len(index_data), 12)
            self.assertTrue((json_dir / "genes" / "Abl.json").exists())

    def test_cli_run_all_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir) / "results"
            rc = cli.main(
                [
                    "run-all",
                    "-t",
                    str(FIXTURES / "sample.gff3"),
                    "-e",
                    str(FIXTURES / "sample_dea.tsv"),
                    "-g",
                    str(FIXTURES / "sample_genes.txt"),
                    "-c",
                    str(FIXTURES / "sample_clusters.txt"),
                    "-o",
                    str(out_dir),
                    "--img-format",
                    "png",
                    "--top-events",
                    "2",
                ]
            )
            self.assertEqual(rc, 0)
            self.assertTrue((out_dir / "PST_Heatmap" / "AltPSTTable.csv").exists())
            self.assertTrue((out_dir / "PST_Heatmap" / "AltPSTHeatmap.png").exists())
            self.assertTrue((out_dir / "AS_Heatmap" / "AltSpliceHeatmap.csv").exists())
            self.assertTrue((out_dir / "AS_Events" / "exon_skipping.tsv").exists())
            self.assertTrue((out_dir / "TranscriptImages" / "AdipoR.png").exists())
            self.assertTrue((out_dir / "protiso.db").exists())
            self.assertTrue((out_dir / "web_json" / "index.json").exists())

    def test_cli_plot_genes_and_plot_events(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rc_g = cli.main(
                [
                    "plot-genes",
                    "-t",
                    str(FIXTURES / "sample.gff3"),
                    "-e",
                    str(FIXTURES / "sample_dea.tsv"),
                    "-g",
                    str(FIXTURES / "sample_genes.txt"),
                    "-c",
                    str(FIXTURES / "sample_clusters.txt"),
                    "-o",
                    str(tmp / "genes"),
                    "--genes",
                    "Abl",
                    "AdipoR",
                ]
            )
            self.assertEqual(rc_g, 0)
            self.assertTrue((tmp / "genes" / "Abl.png").exists())
            self.assertTrue((tmp / "genes" / "AdipoR.png").exists())

            rc_e = cli.main(
                [
                    "plot-events",
                    "-t",
                    str(FIXTURES / "sample.gff3"),
                    "-e",
                    str(FIXTURES / "sample_dea.tsv"),
                    "-g",
                    str(FIXTURES / "sample_genes.txt"),
                    "-c",
                    str(FIXTURES / "sample_clusters.txt"),
                    "-o",
                    str(tmp / "events"),
                    "--top-events",
                    "1",
                    "--sort-by-weight",
                ]
            )
            self.assertEqual(rc_e, 0)
            self.assertTrue(any((tmp / "events").glob("*.png")))


if __name__ == "__main__":
    unittest.main()
