"""Tests for AS event extraction parity and AS subtype breakdown."""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027.config import PipelineConfig
from protutil2027.io import build_genes_from_inputs
from protutil2027.splicing import compute_as_breakdown_table, extract_as_events, write_as_event_tsvs

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class TestSplicing(unittest.TestCase):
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

    def test_extract_as_events_matches_legacy_golden(self) -> None:
        events_by_type = extract_as_events(self.genes)
        flattened = [ev for evs in events_by_type.values() for ev in evs]

        expected_all = []
        for name, info in self.golden.items():
            for ev in info["as_events"]:
                expected_all.append(
                    (
                        ev["gene"],
                        ev["t_gonia"],
                        ev["t_cyte"],
                        ev["event_type"],
                        ev["sign"],
                        tuple(ev["coords"]),
                        tuple(ev["labels"]),
                        ev["weight"],
                    )
                )

        actual_all = [
            (
                ev.gene_name,
                ev.t_gonia_id,
                ev.t_cyte_id,
                ev.event_type,
                ev.strand_sign,
                ev.coords,
                ev.labels,
                ev.weight,
            )
            for ev in flattened
        ]
        self.assertEqual(sorted(actual_all), sorted(expected_all))

    def test_as_breakdown_table_runs_cleanly(self) -> None:
        # Legacy generate_AS_heatmap crashed on 3-vs-4-tuple unpacking; verify fixed version runs
        df = compute_as_breakdown_table(self.genes, as_dominance_cutoff=0.5)
        self.assertFalse(df.empty)
        self.assertEqual(
            list(df.columns),
            [
                "Mutually Exclusive",
                "Cassette",
                "Alt 5 Prime",
                "Alt 3 Prime",
                "Intron Retention",
                "Intron Removal",
            ],
        )

    def test_write_as_event_tsvs_with_headers(self) -> None:
        events = extract_as_events(self.genes)
        with tempfile.TemporaryDirectory() as tmpdir:
            written = write_as_event_tsvs(events, tmpdir, include_header=True)
            self.assertEqual(len(written), 6)
            for path in written.values():
                self.assertTrue(path.exists())


if __name__ == "__main__":
    unittest.main()
