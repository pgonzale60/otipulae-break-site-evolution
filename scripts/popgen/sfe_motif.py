"""Shared SFE motif configuration for Oscheius tipulae popgen analyses (#304).

All downstream popgen motif consumers point here rather than hard-coding a
MEME path, motif width, or p-value cut-off.

Calibration source (M1, PR #303):
  `results/UNFROZEN/popgen/break_motif_origin/m1_fimo_specificity/foci_r50/summary.tsv`
  - Motif: `configs/motifs/nxOscTipu1.1.sfe_foci_r50.meme` (`R50_oriented`, 33 bp)
  - Lowest held-out END-seq alternative (`chrIV-L-a1` / `common_22`): `23.1743`
  - Highest retained-core locus (`II:8,537,170-8,537,202`): `15.0092`
  - Margin: `+8.1651` score units (0 retained-core loci >= `23.1743`)
"""

from __future__ import annotations

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SFE_MOTIF = REPO_ROOT / "configs" / "motifs" / "nxOscTipu1.1.sfe_foci_r50.meme"

SFE_FUNCTIONAL_SCORE = 23.17
SFE_CORE_MAX_SCORE = 15.01
SFE_CALIBRATION_SOURCE = (
    "results/UNFROZEN/popgen/break_motif_origin/m1_fimo_specificity/foci_r50/summary.tsv"
)

_WIDTH_PATTERNS = (
    re.compile(r"letter-probability matrix:.*?\bw=\s*(\d+)"),
    re.compile(r"^MOTIF\s+.*?\bwidth\s*=\s*(\d+)", re.MULTILINE),
)


def read_meme_width(meme_path: str | Path) -> int:
    """Read the motif width dynamically from a MEME text/minimal file."""
    text = Path(meme_path).read_text()
    for pat in _WIDTH_PATTERNS:
        match = pat.search(text)
        if match:
            return int(match.group(1))
    raise ValueError(f"Could not determine motif width from MEME file: {meme_path}")
