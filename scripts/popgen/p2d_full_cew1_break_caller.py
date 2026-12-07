#!/usr/bin/env python3
"""Full-CEW1 telomere-healed somatic break-site caller (P2d3 / #98).

Evaluates telomere-clipped short-read alignments mapped to the full CEW1
reference genome (`nxOscTipu1.1`) using the written call rule:
  - Primary, non-secondary, non-supplementary alignments with MAPQ >= 20
    (all-MAPQ counts are also reported for transparency).
  - Telomere-side orientation check: for left (`L`) chromosome ends, the
    soft-clipped telomere repeat `(TTAGGC|GCCTAA){2,}` (>=12 bp clip) must lie
    on the distal (5'/left) side of the alignment (`reference_start`); for
    right (`R`) ends, it must lie on the distal (3'/right) side
    (`reference_end`). Wrong-side (proximal) telomere clips are counted
    separately and excluded from retained-end calls.
  - Optional BED mask (`--blacklist-bed`) excluding internal telomere-repeat
    tracts (e.g., `cew1_itr_blacklist_pm200bp.bed`, ±200 bp around R1 arrays)
    from non-canonical peak calling.
  - Call thresholds: canonical if `at_canon_mq20 >= N_MIN` (within ±100 bp of
    the CEW1 canonical break site); non-canonical if `at_canon_mq20 == 0` and
    a masked non-canonical peak (>150 bp from canonical) has `>= N_MIN`
    distal-side MAPQ>=20 reads; dual (`canonical_plus_alt`) if both canonical
    and a >150 bp peak reach `>= N_MIN`; `canonical_low_mapq` if
    `at_canon_mq20 < N_MIN` (and not non-canonical) but `at_canon_all >= N_MIN`;
    otherwise `unresolved` (0 or 1–4 canonical reads).
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

TELO_L_REV_UNIT = "AATCCG"
TELO_R_FWD_UNIT = "TTAGGC"

# Standard Illumina TruSeq / Nextera / small-RNA adapter sequences (distal clip tip)
R_ADAPTER_SEQS = ("AGATCGGAAGAGC", "CTGTCTCTTATA", "TGGAATTCTCGG")
L_ADAPTER_SEQS = ("GCTCTTCCGATCT", "TATAAGAGACAG", "CCGAGAATTCCA")


def trim_distal_adapter(clip_seq: str, clip_side: str) -> str:
    """Strip standard Illumina adapter sequences from the distal end of a soft-clip."""
    seq = clip_seq.upper()
    if clip_side == "R":
        for adap in R_ADAPTER_SEQS:
            idx = seq.find(adap[:10])
            if idx != -1:
                return seq[:idx]
            for k in range(min(9, len(seq)), 5, -1):
                if seq.endswith(adap[:k]):
                    return seq[:-k]
    else:
        for adap in L_ADAPTER_SEQS:
            idx = seq.rfind(adap[-10:])
            if idx != -1:
                return seq[idx + 10 :]
            for k in range(min(9, len(seq)), 5, -1):
                if seq.startswith(adap[-k:]):
                    return seq[k:]
    return seq


def has_junction_telomere(
    clip_seq: str,
    clip_side: str,
    min_clip_bp: int = 12,
    max_junction_offset: int = 3,
    min_coverage: float = 0.90,
    long_run_bp: int = 24,
) -> bool:
    """Return True if a soft-clip carries a strand-correct telomere repeat run from the junction.

    After stripping any distal Illumina adapter sequence (`trim_distal_adapter`),
    a clip of length >= `min_clip_bp` (default 12 bp) counts if a strand-correct
    telomere repeat run (`GCCTAA` phase on `L` clips, `TTAGGC` phase on `R`
    clips) starting within `max_junction_offset` bp (default 3 bp) of the
    junction, allowing at most 1 edit per 3 repeat units (`run_len // 18`):
      - covers >= `min_coverage` (default 90%) of the trimmed clip length, OR
      - extends for at least `long_run_bp` bp (default 24 bp = 4 units) from
        the junction (recovering genuine healed reads whose distal tail degrades
        due to Illumina G-quadruplex phasing or foldback chimeras while still
        rejecting non-telomeric SV/insertion breakpoints carrying <=2-3 units).
    """
    seq = trim_distal_adapter(clip_seq, clip_side)
    n = len(seq)
    if n < min_clip_bp:
        return False

    if clip_side == "L":
        outward = seq[::-1]
        unit = TELO_L_REV_UNIT
    else:
        outward = seq
        unit = TELO_R_FWD_UNIT

    min_run_bp = int((min_coverage * n) + 1e-9)
    if min_run_bp < min_coverage * n - 1e-12:
        min_run_bp += 1

    max_allowed_total = n // 18
    for offset in range(0, min(max_junction_offset, n - min_clip_bp) + 1):
        sub = outward[offset:]
        sub_len = len(sub)
        if sub_len < min(min_run_bp, long_run_bp):
            continue
        # 6-state cyclic edit-distance DP against (unit)* starting in any phase
        dp = [0, 0, 0, 0, 0, 0]
        best_valid_len = 0
        for idx, ch in enumerate(sub, 1):
            ndp = [
                min(
                    dp[(j - 1) % 6] + (0 if ch == unit[j] else 1),  # match / subst
                    dp[j] + 1,  # 1-bp insertion in read
                )
                for j in range(6)
            ]
            # Propagate deletions along the 6-base cycle
            for _ in range(2):
                for j in range(6):
                    cand = ndp[(j - 1) % 6] + 1
                    if cand < ndp[j]:
                        ndp[j] = cand
            dp = ndp
            best_ed = min(dp)
            if best_ed <= idx // 18:
                best_valid_len = idx
            elif best_ed > max_allowed_total + 2:
                break
        if (best_valid_len >= min_run_bp and best_valid_len >= min_clip_bp) or best_valid_len >= long_run_bp:
            return True
    return False

# Canonical CEW1 break distances from chromosome tips (nxOscTipu1.1)
CEW1_CANONICAL_BREAKS: Dict[str, Tuple[str, str, int]] = {
    "I-L": ("I", "L", 27184),
    "I-R": ("I", "R", 55709),
    "II-L": ("II", "L", 25180),
    "II-R": ("II", "R", 30214),
    "III-L": ("III", "L", 16298),
    "III-R": ("III", "R", 39120),
    "IV-L": ("IV", "L", 39782),
    "IV-R": ("IV", "R", 5170),
    "V-L": ("V", "L", 30663),
    "V-R": ("V", "R", 34022),
    "X-L": ("X", "L", 51845),
    "X-R": ("X", "R", 147653),
}


@dataclass(frozen=True)
class ClippedHit:
    pos: int
    mapq: int
    distal_side: bool  # True if telomere clip is on the expected distal side


def load_blacklist_bed(bed_path: Optional[Path]) -> Dict[str, List[Tuple[int, int]]]:
    """Load 0-based half-open intervals from a BED file keyed by chromosome."""
    intervals: Dict[str, List[Tuple[int, int]]] = {}
    if bed_path is None:
        return intervals
    with bed_path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split("\t")
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            intervals.setdefault(chrom, []).append((start, end))
    return intervals


def is_masked(chrom: str, pos: int, blacklist: Dict[str, List[Tuple[int, int]]]) -> bool:
    for s, e in blacklist.get(chrom, ()):
        if s <= pos < e:
            return True
    return False


def classify_end_hits(
    hits: Iterable[ClippedHit],
    chrom: str,
    canon_pos: int,
    blacklist: Optional[Dict[str, List[Tuple[int, int]]]] = None,
    min_mapq: int = 20,
    n_min: int = 5,
    canon_window: int = 100,
    sep_bp: int = 150,
    bin_bp: int = 50,
) -> Dict[str, object]:
    """Apply the written full-CEW1 call rule to telomere-clipped hits."""
    bl = blacklist or {}
    at_canon_mq20 = 0
    at_canon_all = 0
    wrong_side_mq20 = 0
    masked_hits_mq20 = 0
    pk20: Counter[int] = Counter()

    for h in hits:
        if not h.distal_side:
            if h.mapq >= min_mapq:
                wrong_side_mq20 += 1
            continue
        if abs(h.pos - canon_pos) <= canon_window:
            at_canon_all += 1
            if h.mapq >= min_mapq:
                at_canon_mq20 += 1
        if h.mapq >= min_mapq:
            if is_masked(chrom, h.pos, bl):
                masked_hits_mq20 += 1
                continue
            b = (h.pos // bin_bp) * bin_bp
            pk20[b] += 1

    non_canon_peaks = [
        (p, cnt) for p, cnt in pk20.most_common(10) if abs(p - canon_pos) > sep_bp
    ]
    top_nc_pos, top_nc_cnt = non_canon_peaks[0] if non_canon_peaks else (0, 0)

    if at_canon_mq20 >= n_min and top_nc_cnt >= n_min:
        call = "canonical_plus_alt"
    elif at_canon_mq20 >= n_min:
        call = "canonical"
    elif at_canon_mq20 == 0 and top_nc_cnt >= n_min:
        call = "non-canonical"
    elif at_canon_all >= n_min:
        call = "canonical_low_mapq"
    else:
        call = "unresolved"

    return {
        "canon_pos": canon_pos,
        "at_canon_mq20": at_canon_mq20,
        "at_canon_all": at_canon_all,
        "top_nc_pos": top_nc_pos,
        "top_nc_cnt": top_nc_cnt,
        "wrong_side_mq20": wrong_side_mq20,
        "masked_hits_mq20": masked_hits_mq20,
        "call": call,
    }


def extract_end_hits_from_bam(
    bam,
    chrom: str,
    side: str,
    min_clip_bp: int = 12,
    max_junction_offset: int = 3,
    min_coverage: float = 0.90,
    left_window_bp: int = 100_000,
    right_window_bp: int = 200_000,
) -> List[ClippedHit]:
    """Extract telomere-clipped primary alignments from a BAM near one end."""
    clen = bam.get_reference_length(chrom)
    start, end = (0, min(clen, left_window_bp)) if side == "L" else (max(0, clen - right_window_bp), clen)
    hits: List[ClippedHit] = []
    for aln in bam.fetch(chrom, start, end):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or not aln.cigartuples:
            continue
        seq = aln.query_sequence or ""
        c0_op, c0_len = aln.cigartuples[0]
        c1_op, c1_len = aln.cigartuples[-1]
        has_left_telo = (
            c0_op == 4
            and c0_len >= min_clip_bp
            and has_junction_telomere(
                seq[:c0_len],
                "L",
                min_clip_bp=min_clip_bp,
                max_junction_offset=max_junction_offset,
                min_coverage=min_coverage,
            )
        )
        has_right_telo = (
            c1_op == 4
            and c1_len >= min_clip_bp
            and has_junction_telomere(
                seq[-c1_len:],
                "R",
                min_clip_bp=min_clip_bp,
                max_junction_offset=max_junction_offset,
                min_coverage=min_coverage,
            )
        )
        if side == "L":
            if has_left_telo:
                hits.append(ClippedHit(aln.reference_start, aln.mapping_quality, True))
            if has_right_telo:
                hits.append(ClippedHit(aln.reference_end, aln.mapping_quality, False))
        else:
            if has_right_telo:
                hits.append(ClippedHit(aln.reference_end, aln.mapping_quality, True))
            if has_left_telo:
                hits.append(ClippedHit(aln.reference_start, aln.mapping_quality, False))
    return hits


def call_bam(
    strain: str,
    bam_path: Path,
    blacklist: Dict[str, List[Tuple[int, int]]],
    min_mapq: int = 20,
    n_min: int = 5,
    canon_window: int = 100,
    sep_bp: int = 150,
    min_clip_bp: int = 12,
) -> List[Dict[str, object]]:
    import pysam  # lazy import for unit testability without pysam

    rows: List[Dict[str, object]] = []
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for end_name, (chrom, side, dist_from_tip) in CEW1_CANONICAL_BREAKS.items():
            clen = bam.get_reference_length(chrom)
            canon_pos = dist_from_tip if side == "L" else clen - dist_from_tip
            hits = extract_end_hits_from_bam(bam, chrom, side, min_clip_bp=min_clip_bp)
            res = classify_end_hits(
                hits,
                chrom=chrom,
                canon_pos=canon_pos,
                blacklist=blacklist,
                min_mapq=min_mapq,
                n_min=n_min,
                canon_window=canon_window,
                sep_bp=sep_bp,
            )
            rows.append({"strain": strain, "end": end_name, **res})
    return rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bam-spec",
        action="append",
        required=True,
        help="Repeatable STRAIN=PATH_TO_BAM specification.",
    )
    parser.add_argument("--blacklist-bed", type=Path, default=None, help="Optional R1 ITR mask BED.")
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--n-min", type=int, default=5)
    parser.add_argument("--canon-window", type=int, default=100)
    parser.add_argument("--sep-bp", type=int, default=150)
    parser.add_argument("--min-clip-bp", type=int, default=12)
    parser.add_argument("--out-tsv", type=Path, required=True)
    args = parser.parse_args(argv)

    blacklist = load_blacklist_bed(args.blacklist_bed)
    all_rows: List[Dict[str, object]] = []
    for spec in args.bam_spec:
        strain, bam_str = spec.split("=", 1)
        all_rows.extend(
            call_bam(
                strain=strain,
                bam_path=Path(bam_str),
                blacklist=blacklist,
                min_mapq=args.min_mapq,
                n_min=args.n_min,
                canon_window=args.canon_window,
                sep_bp=args.sep_bp,
                min_clip_bp=args.min_clip_bp,
            )
        )

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "strain",
        "end",
        "canon_pos",
        "at_canon_mq20",
        "at_canon_all",
        "top_nc_pos",
        "top_nc_cnt",
        "wrong_side_mq20",
        "masked_hits_mq20",
        "call",
    ]
    with args.out_tsv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
