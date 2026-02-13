"""
sequence_loader.py
------------------
Handles parsing of FASTA files, design specification files,
and the markers database (tab-delimited table).
"""

import re
from pathlib import Path


class SequenceLoader:
    """Parses all input files required by the Universal Plasmid Maker."""

    # ------------------------------------------------------------------ #
    #  FASTA
    # ------------------------------------------------------------------ #
    @staticmethod
    def load_fasta(filepath: str) -> tuple[str, str]:
        """
        Read a single-record FASTA file.

        Returns
        -------
        (header, sequence) where *header* is the first line (without '>'),
        and *sequence* is the concatenated nucleotide string (upper-cased,
        whitespace stripped).
        """
        path = Path(filepath)
        if not path.exists():
            raise FileNotFoundError(f"FASTA file not found: {filepath}")

        header = ""
        seq_lines: list[str] = []

        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    header = line[1:].strip()
                else:
                    seq_lines.append(line.upper())

        sequence = "".join(seq_lines)
        if not sequence:
            raise ValueError("FASTA file contained no sequence data.")
        return header, sequence

    # ------------------------------------------------------------------ #
    #  Design file
    # ------------------------------------------------------------------ #
    @staticmethod
    def load_design(filepath: str) -> list[tuple[str, str]]:
        """
        Parse a design specification file.

        Each non-empty line is expected to be:
            part_name, description
        Returns a list of (part_name, description) tuples.
        """
        path = Path(filepath)
        if not path.exists():
            raise FileNotFoundError(f"Design file not found: {filepath}")

        parts: list[tuple[str, str]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                tokens = [t.strip() for t in line.split(",", maxsplit=1)]
                if len(tokens) == 2:
                    parts.append((tokens[0], tokens[1]))
                elif len(tokens) == 1:
                    parts.append((tokens[0], ""))
        return parts

    # ------------------------------------------------------------------ #
    #  Markers / Enzyme database
    # ------------------------------------------------------------------ #
    @staticmethod
    def load_markers(filepath: str) -> dict[str, dict]:
        """
        Parse the markers.tab file (pipe-delimited Markdown table).

        Returns a dictionary keyed by short name, e.g.::

            {
                "EcoRI": {
                    "category": "Restriction enzyme",
                    "recognition": "GAATTC",
                    "usage": "Classic cloning …"
                },
                "AmpR": {
                    "category": "Selection marker (antibiotic)",
                    "recognition": "Ampicillin resistance (β-lactamase)",
                    "usage": "Most common …"
                },
                ...
            }
        """
        path = Path(filepath)
        if not path.exists():
            raise FileNotFoundError(f"Markers file not found: {filepath}")

        markers: dict[str, dict] = {}
        recognition_re = re.compile(r"Recognizes\s+([ACGTRYSWKMBDHVN]+)", re.IGNORECASE)

        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                # Skip header / separator rows
                if not line or line.startswith("|--") or line.startswith("| Category"):
                    continue
                # Also skip pure separator lines
                if set(line.replace("|", "").strip()) <= {"-", " "}:
                    continue

                cols = [c.strip() for c in line.split("|")]
                # After split on '|', first and last elements are empty strings
                cols = [c for c in cols if c]

                if len(cols) < 4:
                    continue

                category = cols[0].strip()
                raw_name = cols[1].strip()
                recognition_text = cols[2].strip()
                usage = cols[3].strip() if len(cols) > 3 else ""

                # Extract the short name (before parenthetical alternate names)
                short_name = raw_name.split("(")[0].strip()

                # Try to pull out a pure recognition sequence for enzymes
                match = recognition_re.search(recognition_text)
                recognition_site = match.group(1).upper() if match else ""

                markers[short_name] = {
                    "category": category,
                    "recognition": recognition_site if recognition_site else recognition_text,
                    "usage": usage,
                }

        return markers
