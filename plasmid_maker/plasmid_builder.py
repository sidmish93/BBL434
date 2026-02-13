"""
plasmid_builder.py
------------------
Assembles and validates a synthetic plasmid from an ORI sequence and
the parts specified in a design file.
"""

from __future__ import annotations

import textwrap
from pathlib import Path


class PlasmidBuilder:
    """Build, validate, and export a synthetic plasmid."""

    # ------------------------------------------------------------------ #
    #  Assembly
    # ------------------------------------------------------------------ #
    @staticmethod
    def build(
        ori_seq: str,
        design_parts: list[tuple[str, str]],
        library: dict[str, str],
    ) -> str:
        """
        Construct a plasmid sequence.

        Order: ORI → each design part in declaration order.
        Parts whose name is ``'ori_pMB1'`` are skipped (ORI is already
        prepended).  Parts not found in the library emit a warning and
        are skipped.

        Parameters
        ----------
        ori_seq : str
            The detected ORI sequence.
        design_parts : list of (part_name, description) tuples.
        library : dict mapping part_name → DNA sequence.

        Returns
        -------
        str  – the assembled plasmid sequence (upper-case).
        """
        segments: list[str] = [ori_seq.upper()]

        for part_name, _desc in design_parts:
            # ORI is already the first segment
            if part_name.lower().startswith("ori"):
                continue

            seq = library.get(part_name)
            if seq is None:
                print(f"  [WARNING] Part '{part_name}' not found in "
                      f"sequence library — skipped.")
                continue

            segments.append(seq.upper())

        return "".join(segments)

    # ------------------------------------------------------------------ #
    #  Sanitization — remove unwanted restriction sites
    # ------------------------------------------------------------------ #
    @staticmethod
    def _collect_unwanted_sites(
        design_parts: list[tuple[str, str]],
        markers_db: dict[str, dict],
    ) -> dict[str, str]:
        """
        Return ``{enzyme_name: recognition_site}`` for every restriction
        enzyme in the markers database that is **not** whitelisted in the
        design file.
        """
        whitelisted: set[str] = set()
        for part_name, _desc in design_parts:
            enzyme = part_name.replace("_site", "")
            whitelisted.add(enzyme)

        unwanted: dict[str, str] = {}
        for enzyme_name, info in markers_db.items():
            cat = info.get("category", "").lower()
            if "restriction" not in cat:
                continue
            recognition = info.get("recognition", "")
            if not recognition or not all(c in "ACGTRYSWKMBDHVN" for c in recognition):
                continue
            if enzyme_name not in whitelisted:
                unwanted[enzyme_name] = recognition
        return unwanted

    # Simple substitution map: last base of site → a different base.
    _SUB = {"A": "T", "T": "A", "G": "C", "C": "G"}

    @classmethod
    def sanitize(
        cls,
        plasmid_seq: str,
        design_parts: list[tuple[str, str]],
        markers_db: dict[str, dict],
    ) -> str:
        """
        Remove every occurrence of unwanted restriction-enzyme sites from
        *plasmid_seq* by substituting the **last nucleotide** of each
        motif with a different base.

        This mimics the real-world strategy of introducing a silent point
        mutation to knock out an RE site.

        Returns the sanitized sequence.
        """
        unwanted = cls._collect_unwanted_sites(design_parts, markers_db)
        seq = plasmid_seq.upper()

        for enzyme, site in unwanted.items():
            while site in seq:
                idx = seq.index(site)
                last_base = site[-1]
                new_base = cls._SUB.get(last_base, "A")
                seq = seq[:idx + len(site) - 1] + new_base + seq[idx + len(site):]
                print(f"  [SANITIZE] Removed {enzyme} site ({site}) at position {idx}")

        return seq

    # ------------------------------------------------------------------ #
    #  Validation
    # ------------------------------------------------------------------ #
    @staticmethod
    def validate(
        plasmid_seq: str,
        design_parts: list[tuple[str, str]],
        markers_db: dict[str, dict],
    ) -> list[str]:
        """
        Check that the assembled plasmid does **not** contain restriction
        sites that were intentionally omitted from the design file.

        Parameters
        ----------
        plasmid_seq : str
            The final plasmid sequence.
        design_parts : list of (part_name, description) tuples from the
            design file (the whitelist).
        markers_db : dict from ``SequenceLoader.load_markers``.

        Returns
        -------
        list[str]
            A list of violation messages.  Empty means the plasmid is
            clean.
        """
        # Build set of whitelisted enzyme names from design
        whitelisted: set[str] = set()
        for part_name, _desc in design_parts:
            # Strip the '_site' suffix to get the enzyme short name
            enzyme = part_name.replace("_site", "")
            whitelisted.add(enzyme)

        violations: list[str] = []
        plasmid_upper = plasmid_seq.upper()

        for enzyme_name, info in markers_db.items():
            # Only check restriction-enzyme entries
            cat = info.get("category", "").lower()
            if "restriction" not in cat:
                continue

            recognition = info.get("recognition", "")
            # Only check if we have a pure nucleotide recognition site
            if not recognition or not all(c in "ACGTRYSWKMBDHVN" for c in recognition):
                continue

            if enzyme_name in whitelisted:
                continue  # allowed

            if recognition in plasmid_upper:
                violations.append(
                    f"Unwanted site found: {enzyme_name} ({recognition}) "
                    f"is present in the plasmid but was NOT in the design file."
                )

        return violations

    # ------------------------------------------------------------------ #
    #  FASTA output
    # ------------------------------------------------------------------ #
    @staticmethod
    def write_fasta(header: str, sequence: str, filepath: str, line_width: int = 70) -> None:
        """
        Write a single-record FASTA file.

        Parameters
        ----------
        header : str
            Description line (without the leading ``>``).
        sequence : str
            Nucleotide sequence.
        filepath : str
            Destination path for the output file.
        line_width : int
            Number of characters per sequence line (default 70).
        """
        path = Path(filepath)
        wrapped = textwrap.fill(sequence, width=line_width)

        with open(path, "w", encoding="utf-8") as fh:
            fh.write(f">{header}\n")
            fh.write(wrapped + "\n")

        print(f"  [OK] Plasmid written to {path}")
