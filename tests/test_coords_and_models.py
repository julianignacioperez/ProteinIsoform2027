"""Unit tests for genomic coordinates and domain models."""

from __future__ import annotations

import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protutil2027.models.coords import (
    Exon,
    Strand,
    map_cds_to_normalized,
    normalize_exons_5to3,
    normalized_flat_to_genomic_exons,
)
from protutil2027.models.gene import Gene
from protutil2027.models.transcript import Transcript


class TestCoordsAndModels(unittest.TestCase):
    def test_exon_validation(self) -> None:
        with self.assertRaises(ValueError):
            Exon(200, 100)
        ex = Exon(100, 199)
        self.assertEqual(ex.length, 100)

    def test_plus_and_minus_normalization_roundtrip(self) -> None:
        exons = (Exon(100, 150), Exon(300, 380))
        norm_plus = normalize_exons_5to3(exons, Strand.PLUS)
        self.assertEqual(norm_plus, (100, 150, 300, 380))
        self.assertEqual(normalized_flat_to_genomic_exons(norm_plus, Strand.PLUS), exons)

        norm_minus = normalize_exons_5to3(exons, Strand.MINUS)
        self.assertEqual(norm_minus, (-380, -300, -150, -100))
        self.assertEqual(normalized_flat_to_genomic_exons(norm_minus, Strand.MINUS), exons)

    def test_cds_projection_and_genomic_recovery(self) -> None:
        # Minus strand gene: exon2 (300..380, len 81) is 5', exon1 (100..150, len 51) is 3'
        exons = (Exon(100, 150), Exon(300, 380))
        norm = normalize_exons_5to3(exons, Strand.MINUS)
        # CDS starts 11 bp into exon2 and ends 10 bp into exon1 -> rel 11..91
        cds_norm = map_cds_to_normalized(norm, 11, 91)
        # In -380..-300: start = -380 + 10 = -370; end = -150 + 9 = -141
        self.assertEqual(cds_norm, (-370, -300, -150, -141))
        cds_genomic = normalized_flat_to_genomic_exons(cds_norm, Strand.MINUS)
        self.assertEqual(cds_genomic, (Exon(141, 150), Exon(300, 370)))

    def test_gene_orders_transcripts_deterministically(self) -> None:
        exons = (Exon(100, 200), Exon(300, 400))
        t_b = Transcript("G1.2", "G1", "GeneA", "P2", "2L", Strand.PLUS, exons, (1, 150), 10, 20, 1.0, 30.0, 10.0, "C1", "T1")
        t_a = Transcript("G1.1", "G1", "GeneA", "P1", "2L", Strand.PLUS, exons, (1, 150), 20, 10, -1.0, 30.0, -10.0, "C2", "T2")
        gene = Gene("G1", [t_b, t_a])
        self.assertEqual([t.transcript_id for t in gene.transcripts], ["G1.1", "G1.2"])
        self.assertEqual(gene.primary_name, "GeneA")


if __name__ == "__main__":
    unittest.main()
