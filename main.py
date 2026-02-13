#!/usr/bin/env python3
"""
main.py – Universal Plasmid Maker
===================================
Entry-point script that orchestrates the full pipeline:

    1. Load input FASTA, design file, and markers database.
    2. Detect the Origin of Replication (ORI) via GC-skew.
    3. Assemble the plasmid from ORI + design parts.
    4. Validate the assembly (no unwanted restriction sites).
    5. Write Output.Fa.

Usage
-----
    python main.py [--fasta FILE] [--design FILE] [--markers FILE] [--output FILE]

Defaults assume the standard filenames in the working directory.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from plasmid_maker.sequence_loader import SequenceLoader
from plasmid_maker.ori_finder import OriFinder
from plasmid_maker.plasmid_builder import PlasmidBuilder
from plasmid_maker.lookup_library import SEQUENCE_LIBRARY


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Universal Plasmid Maker — construct a synthetic plasmid "
                    "from an input sequence, a design file, and a marker database."
    )
    parser.add_argument(
        "--fasta", default="pUC19.fa",
        help="Path to input FASTA file (default: pUC19.fa)",
    )
    parser.add_argument(
        "--design", default="Design_pUC19.txt",
        help="Path to design specification file (default: Design_pUC19.txt)",
    )
    parser.add_argument(
        "--markers", default="markers.tab",
        help="Path to markers database (default: markers.tab)",
    )
    parser.add_argument(
        "--output", default="Output.Fa",
        help="Path for output FASTA file (default: Output.Fa)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    print("=" * 60)
    print("  Universal Plasmid Maker")
    print("=" * 60)

    # ── Step 1: Load inputs ──────────────────────────────────────────
    print("\n[1] Loading input files ...")
    loader = SequenceLoader()

    header, sequence = loader.load_fasta(args.fasta)
    print(f"    FASTA : {header}  ({len(sequence)} bp)")

    design_parts = loader.load_design(args.design)
    print(f"    Design: {len(design_parts)} parts specified")
    for name, desc in design_parts:
        print(f"      - {name:20s}  {desc}")

    markers_db = loader.load_markers(args.markers)
    print(f"    Markers DB : {len(markers_db)} entries loaded")

    # ── Step 2: Detect ORI ───────────────────────────────────────────
    print("\n[2] Detecting Origin of Replication (cumulative GC-skew) ...")
    finder = OriFinder(window_size=500, step_size=100, ori_extract_len=500)
    ori_seq, ori_pos = finder.find_ori(sequence)
    print(f"    ORI detected at position {ori_pos}  ({len(ori_seq)} bp extracted)")

    # ── Step 3: Assemble plasmid ─────────────────────────────────────
    print("\n[3] Assembling plasmid ...")
    builder = PlasmidBuilder()
    plasmid_seq = builder.build(ori_seq, design_parts, SEQUENCE_LIBRARY)
    print(f"    Assembled plasmid length: {len(plasmid_seq)} bp")

    # ── Step 4: Sanitize — remove unwanted restriction sites ──────────
    print("\n[4] Sanitizing plasmid (removing unwanted RE sites) ...")
    plasmid_seq = builder.sanitize(plasmid_seq, design_parts, markers_db)
    print(f"    Sanitized plasmid length: {len(plasmid_seq)} bp")

    # ── Step 5: Validate ─────────────────────────────────────────────
    print("\n[5] Validating assembled plasmid ...")
    violations = builder.validate(plasmid_seq, design_parts, markers_db)
    if violations:
        print("    [!!] Validation FAILED:")
        for v in violations:
            print(f"      [X] {v}")
    else:
        print("    [OK] No unwanted restriction sites detected -- validation PASSED.")

    # Quick explicit check for EcoRI
    ecori_site = "GAATTC"
    if ecori_site in plasmid_seq.upper():
        print(f"\n    [!!] EcoRI site ({ecori_site}) found in plasmid -- "
              f"this should NOT be present per the design file!")
    else:
        print(f"\n    [OK] EcoRI site ({ecori_site}) correctly absent from plasmid.")

    # ── Step 6: Write output ─────────────────────────────────────────
    print(f"\n[6] Writing output to {args.output} ...")
    out_header = "Synthetic_Plasmid derived_from=" + header.split()[0]
    builder.write_fasta(out_header, plasmid_seq, args.output)

    print("\n" + "=" * 60)
    print("  Done.")
    print("=" * 60)


if __name__ == "__main__":
    main()
