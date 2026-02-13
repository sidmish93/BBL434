"""
ori_finder.py
-------------
Identifies the Origin of Replication (ORI) in a DNA sequence using
cumulative GC-skew analysis.

Algorithm
~~~~~~~~~
1. Walk the sequence with a sliding window (default 500 bp, step 100 bp).
2. At each window compute the GC skew:  ``(G - C) / (G + C)``  (0 if G+C == 0).
3. Build a cumulative sum of these per-window skew values.
4. The **minimum** of the cumulative GC-skew curve marks the position
   where the leading strand switches — this is the canonical location
   of the ORI in circular prokaryotic replicons.
5. Extract a region of configurable length centred on that minimum.
"""

from __future__ import annotations


class OriFinder:
    """Locate the Origin of Replication via cumulative GC-skew."""

    def __init__(
        self,
        window_size: int = 500,
        step_size: int = 100,
        ori_extract_len: int = 500,
    ) -> None:
        self.window_size = window_size
        self.step_size = step_size
        self.ori_extract_len = ori_extract_len

    # ------------------------------------------------------------------ #
    #  Public API
    # ------------------------------------------------------------------ #
    def find_ori(self, sequence: str) -> tuple[str, int]:
        """
        Detect the ORI in *sequence*.

        Returns
        -------
        (ori_sequence, ori_position)
            The extracted ORI sub-sequence and its start position (0-based).
        """
        sequence = sequence.upper()
        skew_values, positions = self._compute_gc_skew(sequence)
        cumulative = self._cumulative_skew(skew_values)

        # Position of the minimum cumulative skew
        min_idx = cumulative.index(min(cumulative))
        ori_centre = positions[min_idx] + self.window_size // 2

        # Extract ORI region centred on that position
        half = self.ori_extract_len // 2
        seq_len = len(sequence)

        start = ori_centre - half
        end = ori_centre + half

        # Handle circular wrap-around
        if start < 0:
            ori_seq = sequence[start % seq_len:] + sequence[:end]
        elif end > seq_len:
            ori_seq = sequence[start:] + sequence[: end % seq_len]
        else:
            ori_seq = sequence[start:end]

        ori_position = max(start, 0)
        return ori_seq, ori_position

    # ------------------------------------------------------------------ #
    #  Internal helpers
    # ------------------------------------------------------------------ #
    def _compute_gc_skew(self, sequence: str) -> tuple[list[float], list[int]]:
        """Return per-window GC-skew values and their start positions."""
        skew_values: list[float] = []
        positions: list[int] = []
        seq_len = len(sequence)

        for i in range(0, seq_len - self.window_size + 1, self.step_size):
            window = sequence[i : i + self.window_size]
            g = window.count("G")
            c = window.count("C")
            if g + c == 0:
                skew_values.append(0.0)
            else:
                skew_values.append((g - c) / (g + c))
            positions.append(i)

        return skew_values, positions

    @staticmethod
    def _cumulative_skew(skew_values: list[float]) -> list[float]:
        """Compute the running cumulative sum of skew values."""
        cumulative: list[float] = []
        running = 0.0
        for val in skew_values:
            running += val
            cumulative.append(running)
        return cumulative
