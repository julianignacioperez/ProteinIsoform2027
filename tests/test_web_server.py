"""Tests for Flask web server, alias search, and static web bundle export."""

from __future__ import annotations

import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027.config import PipelineConfig
from protutil2027.io import build_genes_from_inputs, export_json_bundle, export_sqlite
from protutil2027.web import create_app

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class TestWebServer(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.genes, _ = build_genes_from_inputs(
            transcriptome_path=FIXTURES / "sample.gff3",
            expression_path=FIXTURES / "sample_dea.tsv",
            gene_names_path=FIXTURES / "sample_genes.txt",
            cage_path=FIXTURES / "sample_clusters.txt",
            config=PipelineConfig(stringent_cutoff=0.0),
        )

    def test_flask_app_endpoints_and_static_index_html(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            db_path = export_sqlite(self.genes, tmp / "protiso.db")
            json_dir = export_json_bundle(self.genes, tmp / "web_json")

            self.assertTrue((json_dir / "index.html").exists())
            self.assertIn("topGeneSearch", (json_dir / "index.html").read_text(encoding="utf-8"))
            abl_json = json.loads((json_dir / "genes" / "Abl.json").read_text(encoding="utf-8"))
            self.assertIn("proteins", abl_json)
            self.assertIn("domain_catalog", abl_json)

            with sqlite3.connect(db_path) as conn:
                alias_cnt = conn.execute("SELECT COUNT(*) FROM gene_aliases").fetchone()[0]
                self.assertGreaterEqual(alias_cnt, 12)

            app = create_app(db_path)
            client = app.test_client()

            r_home = client.get("/")
            self.assertEqual(r_home.status_code, 200)
            self.assertIn(b"topGeneSearch", r_home.data)

            r_idx = client.get("/api/index")
            self.assertEqual(r_idx.status_code, 200)
            self.assertEqual(len(r_idx.get_json()), 12)

            r_search = client.get("/api/search?q=ab")
            self.assertEqual(r_search.status_code, 200)
            hits = [item["gene_name"] for item in r_search.get_json()]
            self.assertIn("Abl", hits)

            r_gene = client.get("/api/gene/Abl")
            self.assertEqual(r_gene.status_code, 200)
            payload = r_gene.get_json()
            self.assertEqual(payload["gene_name"], "Abl")
            self.assertIn("proteins", payload)
            self.assertIn("domain_catalog", payload)


if __name__ == "__main__":
    unittest.main()
