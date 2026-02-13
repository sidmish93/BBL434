#!/usr/bin/env python3
"""
test_plasmid.py
===============
Automated test suite for the Universal Plasmid Maker.

Run with:
    python -m pytest test_plasmid.py -v
or:
    python test_plasmid.py
"""

from __future__ import annotations

import os
import unittest

from plasmid_maker.sequence_loader import SequenceLoader
from plasmid_maker.ori_finder import OriFinder
from plasmid_maker.plasmid_builder import PlasmidBuilder
from plasmid_maker.lookup_library import SEQUENCE_LIBRARY


# ── Paths (relative to the repo root) ─────────────────────────────────
_DIR = os.path.dirname(os.path.abspath(__file__))
FASTA_PATH   = os.path.join(_DIR, "pUC19.fa")
DESIGN_PATH  = os.path.join(_DIR, "Design_pUC19.txt")
MARKERS_PATH = os.path.join(_DIR, "markers.tab")
OUTPUT_PATH  = os.path.join(_DIR, "Output.Fa")


class TestSequenceLoader(unittest.TestCase):
    """Tests for FASTA / design / markers parsing."""

    def test_fasta_loading(self):
        """FASTA file returns a non-empty header and sequence."""
        header, seq = SequenceLoader.load_fasta(FASTA_PATH)
        self.assertTrue(len(header) > 0, "Header should not be empty")
        self.assertTrue(len(seq) > 0, "Sequence should not be empty")
        # pUC19 is 2686 bp
        self.assertEqual(len(seq), 2686, "pUC19 should be 2686 bp")

    def test_design_parsing(self):
        """Design file should contain the expected number of parts."""
        parts = SequenceLoader.load_design(DESIGN_PATH)
        self.assertEqual(len(parts), 12, "Design file should list 12 parts")
        part_names = [p[0] for p in parts]
        self.assertIn("BamHI_site", part_names)
        self.assertIn("AmpR_gene", part_names)
        self.assertIn("ori_pMB1", part_names)

    def test_markers_loading(self):
        """Markers DB should include key enzymes and markers."""
        db = SequenceLoader.load_markers(MARKERS_PATH)
        self.assertIn("EcoRI", db)
        self.assertIn("BamHI", db)
        self.assertIn("AmpR", db)


class TestOriFinder(unittest.TestCase):
    """Tests for the GC-skew ORI detection algorithm."""

    def test_ori_detection(self):
        """ORI should be found within a plausible region of pUC19."""
        _, seq = SequenceLoader.load_fasta(FASTA_PATH)
        finder = OriFinder(window_size=500, step_size=100, ori_extract_len=500)
        ori_seq, ori_pos = finder.find_ori(seq)

        self.assertEqual(len(ori_seq), 500, "Extracted ORI should be 500 bp")
        self.assertGreaterEqual(ori_pos, 0)
        self.assertLess(ori_pos, len(seq))


class TestPlasmidAssembly(unittest.TestCase):
    """End-to-end assembly and validation tests."""

    @classmethod
    def setUpClass(cls):
        """Run the full pipeline once and cache results."""
        loader = SequenceLoader()
        cls.header, cls.sequence = loader.load_fasta(FASTA_PATH)
        cls.design = loader.load_design(DESIGN_PATH)
        cls.markers = loader.load_markers(MARKERS_PATH)

        finder = OriFinder()
        cls.ori_seq, cls.ori_pos = finder.find_ori(cls.sequence)

        builder = PlasmidBuilder()
        cls.plasmid = builder.build(cls.ori_seq, cls.design, SEQUENCE_LIBRARY)

        # Sanitize: remove unwanted restriction sites
        cls.plasmid = builder.sanitize(cls.plasmid, cls.design, cls.markers)

        cls.violations = builder.validate(cls.plasmid, cls.design, cls.markers)

        # Write output for format test
        builder.write_fasta(
            "Synthetic_Plasmid test_run", cls.plasmid, OUTPUT_PATH
        )

    # ────────────────────────────────────────────────────────────────── #

    def test_ecori_absent(self):
        """
        CRITICAL: EcoRI (GAATTC) must NOT be present in the assembled
        plasmid because it is not listed in Design_pUC19.txt.
        """
        self.assertNotIn(
            "GAATTC", self.plasmid.upper(),
            "EcoRI site (GAATTC) should be absent — it was not in the design file."
        )

    def test_bamhi_present(self):
        """BamHI (GGATCC) IS in the design, so it must be in the plasmid."""
        self.assertIn(
            "GGATCC", self.plasmid.upper(),
            "BamHI site (GGATCC) should be present — it was in the design file."
        )

    def test_no_validation_violations(self):
        """validate() should return zero violations for this design."""
        self.assertEqual(
            len(self.violations), 0,
            f"Validation violations detected: {self.violations}"
        )

    def test_output_fasta_format(self):
        """Output.Fa should be a valid FASTA file."""
        self.assertTrue(os.path.exists(OUTPUT_PATH), "Output.Fa should exist")
        with open(OUTPUT_PATH, "r", encoding="utf-8") as fh:
            first_line = fh.readline().strip()
        self.assertTrue(
            first_line.startswith(">"),
            "FASTA file must start with '>' header line."
        )

        # Re-read and verify all sequence characters are valid nucleotides
        _, out_seq = SequenceLoader.load_fasta(OUTPUT_PATH)
        valid_chars = set("ACGTNRYSWKMBDHV")
        for ch in out_seq:
            self.assertIn(
                ch, valid_chars,
                f"Invalid nucleotide character '{ch}' in output sequence."
            )

    def test_plasmid_length(self):
        """Assembled plasmid should be longer than just the ORI."""
        self.assertGreater(
            len(self.plasmid), 500,
            "Plasmid should be longer than the ORI alone."
        )


if __name__ == "__main__":
    unittest.main()
