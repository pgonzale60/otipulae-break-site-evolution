#!/usr/bin/env python3
"""Phase 2 CBM/GRS prototype reconstruction pipeline for Oscheius tipulae.

Implements:
- list-prototype-targets: emit the prototype targets or the registered biological cohort
- make-synth-cew1: strip all 12 GRS ends from CEW1 and inject controlled somatic/foldback/no-telo tips
- sanitize-assembly: classify and deterministically trim terminal somatic telomeres & fold-back artifacts
- reconstruct-ends: tiered ONT/Illumina GRS reconstruction with anti-chimera filtering & 2-pass polishing
- verify-ends: blinded verification of somatic breaks, spanning reads, depth profiles, and 501 bp windows
- finalize-cbms: parse FIMO hits, compute CBM Illumina/replicate depth & alt-frac, grade, and emit tables
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Optional

_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from diagnose_insdc_ends import (  # noqa: E402
    ALL_ENDS,
    CHROMS,
    NEG_HEX_RX,
    POS_HEX_RX,
    add_span_to_bins,
    cluster_clip_events,
    compute_genome_median,
    count_canonical_hex_bp,
    extract_distal_clip_slices,
    finalize_bins,
    is_telo_clip,
    load_cew1_breaks,
    load_fasta,
    load_targets,
    open_text,
    scan_telomere_tracts,
    window_median,
)

REPO_ROOT = _THIS_DIR.parent.parent
DEFAULT_MEME_PATH = REPO_ROOT / "configs" / "motifs" / "nxOscTipu1.1.sfe_foci_r50.meme"

PROTOTYPE_ORDER = ("CEW1", "CEW1_SYNTH_TRIM", "DF5062", "CEZ-274", "CEZ-119")

SYNTH_SOMATIC_TELO_ENDS = frozenset({"I-L", "II-R", "III-L", "IV-L", "V-L", "X-R"})
SYNTH_FOLDBACK_ENDS = frozenset({"I-R", "II-L", "V-R", "X-L"})
SYNTH_NO_TELO_ENDS = frozenset({"III-R", "IV-R"})

CBM_RECONSTRUCTION_COLUMNS: tuple[str, ...] = (
    "target_id",
    "isolate_id",
    "assembly_id",
    "end_label",
    "contig",
    "distal_tip",
    "orig_diag_class",
    "regime",
    "trim_d",
    "recon_tier",
    "n_germ_ont_raw",
    "n_germ_ont_kept",
    "n_germ_ont_rejected",
    "n_germ_ill_recruited",
    "verified_break_d",
    "verified_break_source",
    "ver_ont_telo_clips",
    "ver_ill_telo_clips",
    "ver_ont_spanning",
    "ver_ill_spanning",
    "ver_inward_ont_rel",
    "ver_outward_ont_rel",
    "ver_inward_ill_rel",
    "ver_outward_ill_rel",
    "grs_assembled_bp",
    "distal_germline_telo_bp",
    "trapped_telo_near_break_bp",
    "cbm_found",
    "cbm_offset_bp",
    "cbm_strand_vs_grs",
    "cbm_score",
    "cbm_pvalue",
    "cbm_qvalue",
    "cbm_seq",
    "cbm_start_501",
    "cbm_stop_501",
    "cbm_ill_min_depth",
    "cbm_ill_mean_depth",
    "cbm_ill_max_alt_frac",
    "replicate_ill_telo_clips",
    "replicate_ill_spanning",
    "replicate_cbm_min_depth",
    "replicate_cbm_max_alt_frac",
    "grade",
    "notes",
)

PHASE1_END_DIAG_COLUMNS: tuple[str, ...] = (
    "isolate_id",
    "assembly_id",
    "chrom",
    "side",
    "end_label",
    "diagnosis_class",
    "contig",
    "contig_len",
    "distal_tip",
    "main_strand",
    "anchor_conf",
    "distal_unaligned_overhang_bp",
    "cew1_aligned_past_break_bp",
    "chimeric_distal_fusion",
    "distal_other_chr_hit",
    "has_terminal_telo",
    "terminal_telo_len_bp",
    "terminal_telo_matched_bp",
    "terminal_telo_strand",
    "has_any_internal_telo",
    "n_internal_telos",
    "internal_telo_coords",
    "internal_telo_subtype",
    "genome_median_ont_depth",
    "genome_median_ill_depth",
    "proximal_ont_rel_depth",
    "proximal_ont_all_rel_depth",
    "proximal_ill_rel_depth",
    "is_rdna_or_repeat",
    "break_d",
    "break_source",
    "break_inward_ont_rel",
    "break_outward_ont_rel",
    "break_inward_ill_rel",
    "break_outward_ill_rel",
    "germline_spanning_ont_reads",
    "ont_telo_peak_d",
    "ont_telo_peak_reads",
    "ill_telo_peak_d",
    "ill_telo_peak_reads",
    "tip_or_telo_edge_d",
    "ont_telo_clips_at_tip",
    "ill_telo_clips_at_tip",
    "germ_nontelo_ont_clips_at_telo_or_tip",
    "germ_nontelo_peak_d",
    "germ_nontelo_peak_reads",
    "germ_nontelo_median_clip_len",
    "germ_nontelo_max_clip_len",
    "germ_nontelo_with_distal_telo",
    "germ_nontelo_with_sa_tag",
    "germ_nontelo_ill_clips_at_telo_or_tip",
    "cew1_break_grs_bp",
)

TELO_TRACTS_COLUMNS: tuple[str, ...] = (
    "isolate_id",
    "assembly_id",
    "contig",
    "contig_len",
    "start",
    "end",
    "strand",
    "tract_len",
    "matched_bp",
    "density",
    "position_class",
    "dist_left",
    "dist_right",
)

GERMLINE_ASSEMBLY_SUMMARY_COLUMNS: tuple[str, ...] = (
    "target_id",
    "end_label",
    "pre_grs_bp",
    "post_grs_bp",
    "added_bp",
    "ext_source",
    "n_flye_contigs_total",
    "n_flye_hops",
    "n_walk_hops",
    "reached_distal_telo",
    "ext_notes",
)

_COMP_TABLE = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
_CIGAR_OP_RX = re.compile(r"(\d+)([MIDNSHP=X])")
_POS_5MER_RX = re.compile(r"(?=(?:TTAGG|TAGGC|AGGCT|GGCTT|GCTTA|CTTAG))")
_NEG_5MER_RX = re.compile(r"(?=(?:GCCTA|CCTAA|CTAAG|TAAGC|AAGCC|AGCCT))")
_ADAPTER_12MERS = ("AGATCGGAAGAG", "GCTCTTCCGATC", "CTGTCTCTTATA", "TATAAGAGACAG")


def revcomp(seq: str) -> str:
    """Return reverse-complement of a DNA sequence."""
    return seq.translate(_COMP_TABLE)[::-1]


def write_fasta(path: str | Path, seqs: dict[str, str], wrap: int = 80) -> None:
    """Write sequences to a FASTA file (gzipped if path ends with .gz)."""
    p = str(path)
    opener = gzip.open if p.endswith(".gz") else open
    with opener(p, "wt", encoding="utf-8") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            if wrap > 0 and seq:
                for i in range(0, len(seq), wrap):
                    fh.write(seq[i : i + wrap] + "\n")
            else:
                fh.write(seq + "\n")


def read_tsv(path: str | Path) -> list[dict[str, str]]:
    """Read a TSV file into a list of dicts keyed by header columns."""
    rows: list[dict[str, str]] = []
    with open_text(path) as fh:
        header: Optional[list[str]] = None
        for line in fh:
            raw = line.rstrip("\n")
            if not raw.strip():
                continue
            if header is None:
                header = raw.split("\t")
                continue
            cols = raw.split("\t")
            while len(cols) < len(header):
                cols.append("")
            rows.append(dict(zip(header, cols)))
    return rows


def write_tsv(path: str | Path, rows: list[dict[str, Any]], fieldnames: tuple[str, ...] | list[str]) -> None:
    """Write rows to a TSV file with exact column order."""
    with open(path, "wt", encoding="utf-8") as fh:
        fh.write("\t".join(fieldnames) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in fieldnames) + "\n")


def parse_bool(val: Any) -> bool:
    """Parse boolean strings from TSV values."""
    if isinstance(val, bool):
        return val
    return str(val).strip().lower() in ("true", "1", "yes")


def kmer_set(seq: str, k: int = 15) -> set[str]:
    """Return set of uppercase k-mers (excluding N-containing k-mers)."""
    up = seq.upper()
    if len(up) < k:
        return set()
    return {up[i : i + k] for i in range(len(up) - k + 1) if "N" not in up[i : i + k]}


def jaccard_15mer(seq1: str, seq2: str, k: int = 15) -> float:
    """Compute k-mer Jaccard similarity between two sequences."""
    s1 = kmer_set(seq1, k=k)
    s2 = kmer_set(seq2, k=k)
    if not s1 or not s2:
        return 0.0
    return len(s1 & s2) / len(s1 | s2)


def orient_to_grs(seq: str, distal_tip: str) -> str:
    """Convert contig-forward sequence into retained_soma -> GRS orientation."""
    return seq if distal_tip == "END" else revcomp(seq)


def telomere_5mer_frac(seq: str) -> float:
    """Return max merged base coverage fraction of canonical 5-mers on + or - strand."""
    if not seq:
        return 0.0
    upper = seq.upper()
    n = len(upper)
    best_cov = 0
    for rx in (_POS_5MER_RX, _NEG_5MER_RX):
        covered = 0
        cur_s = -1
        cur_e = -1
        for m in rx.finditer(upper):
            s = m.start()
            e = s + 5
            if cur_s < 0:
                cur_s, cur_e = s, e
            elif s <= cur_e:
                if e > cur_e:
                    cur_e = e
            else:
                covered += cur_e - cur_s
                cur_s, cur_e = s, e
        if cur_s >= 0:
            covered += cur_e - cur_s
        if covered > best_cov:
            best_cov = covered
    return best_cov / n


def has_sequencing_adapter(seq: str) -> bool:
    """Return True if seq contains any Illumina/Nextera 12-mer sequencing adapter."""
    if not seq or len(seq) < 12:
        return False
    up = seq.upper()
    return any(ad in up for ad in _ADAPTER_12MERS)


def load_meme_log_odds(meme_path: str | Path) -> Optional[list[dict[str, float]]]:
    """Parse log-odds matrix from a MEME text file (scaled from 100x ints to bits)."""
    p = Path(meme_path)
    if not p.is_file():
        return None
    matrix: list[dict[str, float]] = []
    in_mat = False
    with open(p, "rt", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("log-odds matrix:"):
                in_mat = True
                matrix = []
                continue
            if in_mat:
                if not s or s.startswith("---"):
                    if matrix:
                        break
                    continue
                parts = s.split()
                if len(parts) == 4:
                    matrix.append(
                        {
                            "A": int(parts[0]) / 100.0,
                            "C": int(parts[1]) / 100.0,
                            "G": int(parts[2]) / 100.0,
                            "T": int(parts[3]) / 100.0,
                        }
                    )
    return matrix if matrix else None


def best_pwm_score_near_break(
    window_501: str,
    log_odds: list[dict[str, float]],
    max_offset: int = 50,
) -> float:
    """Score both + and - strands across motif-width windows within max_offset of 1-based pos 251."""
    if not log_odds or not window_501:
        return -999.0
    w = len(log_odds)
    up = window_501.upper()
    if len(up) < w:
        return -999.0
    best = -999.0
    found = False
    for i in range(len(up) - w + 1):
        center_1 = i + 1 + (w - 1) / 2.0
        if abs(center_1 - 251.0) > max_offset:
            continue
        sub = up[i : i + w]
        if "N" in sub or telomere_5mer_frac(sub) >= 0.65:
            continue
        sc_pos = sum(log_odds[j].get(ch, -10.35) for j, ch in enumerate(sub))
        rc_sub = revcomp(sub)
        sc_neg = sum(log_odds[j].get(ch, -10.35) for j, ch in enumerate(rc_sub))
        sc = max(sc_pos, sc_neg)
        if not found or sc > best:
            best = sc
            found = True
    return best if found else -999.0


def has_cbm_candidate_in_window(
    seq_window: str,
    meme_path: Optional[str | Path] = None,
    min_score: float = 9.0,
) -> bool:
    """Lightweight PWM scan using staged MEME log-odds matrix on both strands."""
    mpath = Path(meme_path) if meme_path else DEFAULT_MEME_PATH
    mat = load_meme_log_odds(mpath)
    if not mat:
        return False
    w = len(mat)
    up = seq_window.upper()
    for strand_seq in (up, revcomp(up)):
        if len(strand_seq) < w:
            continue
        for i in range(len(strand_seq) - w + 1):
            sub = strand_seq[i : i + w]
            if "N" in sub:
                continue
            sc = sum(mat[j].get(ch, -10.35) for j, ch in enumerate(sub))
            if sc >= min_score:
                return True
    return False


# ---------------------------------------------------------------------------
# Subcommand (a): list-prototype-targets
# ---------------------------------------------------------------------------

def build_prototype_targets(registry_path: str | Path, *, cohort: bool = False) -> list[dict[str, str]]:
    """Select the prototype controls or all biological targets in Phase 1 order."""
    rows = load_targets(registry_path)
    by_iso = {r.isolate_id: r for r in rows}

    target_ids = tuple(by_iso) if cohort else PROTOTYPE_ORDER
    missing = set(target_ids) - set(by_iso) - {"CEW1_SYNTH_TRIM"}
    if missing:
        raise ValueError(f"Required isolates missing from registry {registry_path}: {sorted(missing)}")

    out: list[dict[str, str]] = []
    for index, tid in enumerate(target_ids, start=1):
        synthetic = tid == "CEW1_SYNTH_TRIM"
        tr = by_iso["CEW1" if synthetic else tid]
        out.append(
            {
                "idx": str(index),
                "target_id": tid,
                "isolate_id": tr.isolate_id,
                "assembly_id": tid if synthetic else tr.assembly_id,
                "insdc_accession": tr.insdc_accession,
                "fasta_path": tr.fasta_path,
                "ont_accession": tr.ont_accession,
                "ont_dir": tr.ont_dir,
                "illumina_accession": tr.illumina_accession,
                "illumina_dir": tr.illumina_dir,
                "preexisting_ont_bam": tr.preexisting_ont_bam,
            }
        )
    return out


def cmd_list_prototype_targets(args: argparse.Namespace) -> None:
    rows = build_prototype_targets(args.registry, cohort=args.cohort)
    cols = (
        "idx",
        "target_id",
        "isolate_id",
        "assembly_id",
        "insdc_accession",
        "fasta_path",
        "ont_accession",
        "ont_dir",
        "illumina_accession",
        "illumina_dir",
        "preexisting_ont_bam",
    )
    if args.index is not None:
        matches = [r for r in rows if int(r["idx"]) == args.index]
        if not matches:
            sys.exit(f"Reconstruction target index {args.index} not found")
        print("\t".join(matches[0][c] for c in cols))
        return
    if args.target is not None:
        matches = [r for r in rows if r["target_id"] == args.target]
        if not matches:
            sys.exit(f"Reconstruction target {args.target} not found")
        print("\t".join(matches[0][c] for c in cols))
        return
    if not args.no_header:
        print("\t".join(cols))
    for r in rows:
        print("\t".join(r[c] for c in cols))


# ---------------------------------------------------------------------------
# Subcommand (b): make-synth-cew1
# ---------------------------------------------------------------------------

def _make_tip_artifact(retained_seq: str, side: str, end_label: str) -> str:
    """Build synthetic tip sequence for CEW1_SYNTH_TRIM."""
    if end_label in SYNTH_NO_TELO_ENDS:
        return ""
    if end_label in SYNTH_SOMATIC_TELO_ENDS:
        if side == "L":
            # Ends with GCCTAA right at the somatic break junction.
            return ("GCCTAA" * 167)[-1000:]
        # Starts with TTAGGC right at the somatic break junction.
        return ("TTAGGC" * 167)[:1000]
    if end_label in SYNTH_FOLDBACK_ENDS:
        if len(retained_seq) < 25_000:
            raise ValueError(f"Retained sequence too short for 25 kb foldback on {end_label}: {len(retained_seq)}")
        telo_pos = ("TTAGGC" * 84)[:500]
        telo_neg = ("GCCTAA" * 84)[-500:]
        if side == "L":
            # Tip -> inward: revcomp(25kb) + (+ 500bp)(TTAGGC) + (- 500bp)(GCCTAA) + retained
            return revcomp(retained_seq[:25_000]) + telo_pos + telo_neg
        # Tip at right: retained + (+ 500bp)(TTAGGC) + (- 500bp)(GCCTAA) + revcomp(last 25kb)
        return telo_pos + telo_neg + revcomp(retained_seq[-25_000:])
    raise ValueError(f"Unknown end_label in make-synth-cew1: {end_label}")


def _to_tracts_d(tracts_contig: list[dict[str, Any]], clen: int, tip: str, window_bp: int = 200_000) -> list[dict[str, Any]]:
    w = min(clen, window_bp)
    tracts_d: list[dict[str, Any]] = []
    for t in tracts_contig:
        if tip == "START":
            d0, d1 = int(t["start"]), int(t["end"])
        else:
            d0, d1 = clen - int(t["end"]), clen - int(t["start"])
        if d0 < w and d1 > 0:
            tracts_d.append(
                {
                    "d_start": max(0, d0),
                    "d_end": min(w, d1),
                    "strand": t["strand"],
                    "tract_len": int(t["tract_len"]),
                    "matched_bp": int(t["matched_bp"]),
                    "density": float(t["density"]),
                }
            )
    tracts_d.sort(key=lambda x: x["d_start"])
    return tracts_d


def generate_synth_cew1(
    cew1_fasta: str | Path,
    cew1_breaks_bed: str | Path,
    out_fasta: str | Path,
    out_diag_tsv: str | Path,
    out_tracts_tsv: str | Path,
) -> None:
    """Create CEW1_SYNTH_TRIM assembly FASTA and Phase-1-schema diagnosis/tracts TSVs."""
    cew1_seqs = load_fasta(cew1_fasta)
    cew1_lens = {k: len(v) for k, v in cew1_seqs.items()}
    breaks_grs_bp = load_cew1_breaks(cew1_breaks_bed, cew1_lens)

    synth_seqs: dict[str, str] = {}
    for chrom in CHROMS:
        if chrom not in cew1_seqs:
            raise ValueError(f"Chromosome {chrom} missing from {cew1_fasta}")
        full_seq = cew1_seqs[chrom]
        l_cut = breaks_grs_bp[f"{chrom}-L"]
        r_grs = breaks_grs_bp[f"{chrom}-R"]
        if l_cut < 0 or r_grs < 0:
            raise ValueError(f"Missing CEW1 break coordinates for {chrom} in {cew1_breaks_bed}")
        r_cut = len(full_seq) - r_grs
        if not (0 <= l_cut < r_cut <= len(full_seq)):
            raise ValueError(f"Invalid cut coordinates for {chrom}: {l_cut}..{r_cut} (len={len(full_seq)})")
        retained = full_seq[l_cut:r_cut]
        left_art = _make_tip_artifact(retained, "L", f"{chrom}-L")
        right_art = _make_tip_artifact(retained, "R", f"{chrom}-R")
        synth_seqs[chrom] = left_art + retained + right_art

    # Preserve any non-CHROMS contigs untouched if present
    for ctg, seq in cew1_seqs.items():
        if ctg not in synth_seqs:
            synth_seqs[ctg] = seq

    write_fasta(out_fasta, synth_seqs)

    tracts_by_ctg: dict[str, list[dict[str, Any]]] = {}
    telo_rows: list[dict[str, Any]] = []
    for ctg, seq in synth_seqs.items():
        tracts = scan_telomere_tracts(seq)
        tracts_by_ctg[ctg] = tracts
        clen = len(seq)
        for t in tracts:
            telo_rows.append(
                {
                    "isolate_id": "CEW1",
                    "assembly_id": "CEW1_SYNTH_TRIM",
                    "contig": ctg,
                    "contig_len": clen,
                    **t,
                }
            )
    write_tsv(out_tracts_tsv, telo_rows, TELO_TRACTS_COLUMNS)

    diag_rows: list[dict[str, Any]] = []
    for end_lbl in ALL_ENDS:
        chrom, side = end_lbl.split("-")
        tip = "START" if side == "L" else "END"
        canon_strand = "-" if tip == "START" else "+"
        clen = len(synth_seqs[chrom])
        tracts_d = _to_tracts_d(tracts_by_ctg[chrom], clen, tip)

        terminal_tracts: list[dict[str, Any]] = []
        terminal_end_d = 0
        for t in tracts_d:
            if t["strand"] == canon_strand and t["d_start"] <= max(500, terminal_end_d + 500):
                terminal_tracts.append(t)
                terminal_end_d = max(terminal_end_d, t["d_end"])

        has_term = len(terminal_tracts) > 0
        term_matched = sum(t["matched_bp"] for t in terminal_tracts)
        internal_tracts = [t for t in tracts_d if t not in terminal_tracts and t["d_start"] > 500]

        if end_lbl in SYNTH_FOLDBACK_ENDS:
            diag_cls = "INTERNAL_TELO_ARTIFACT"
            int_subtype = "PALINDROMIC_FOLDBACK"
        elif end_lbl in SYNTH_SOMATIC_TELO_ENDS:
            diag_cls = "SOMATIC_TELO_IN_ASM"
            int_subtype = "-"
        else:
            diag_cls = "SOMATIC_BREAK_NO_TELO"
            int_subtype = "-"

        int_coords = (
            ";".join(f"{t['d_start']}-{t['d_end']}({t['strand']}:{t['matched_bp']}bp)" for t in internal_tracts)
            if internal_tracts
            else "-"
        )
        diag_rows.append(
            {
                "isolate_id": "CEW1",
                "assembly_id": "CEW1_SYNTH_TRIM",
                "chrom": chrom,
                "side": side,
                "end_label": end_lbl,
                "diagnosis_class": diag_cls,
                "contig": chrom,
                "contig_len": clen,
                "distal_tip": tip,
                "main_strand": "+",
                "anchor_conf": "SELF",
                "distal_unaligned_overhang_bp": 0,
                "cew1_aligned_past_break_bp": 0,
                "chimeric_distal_fusion": False,
                "distal_other_chr_hit": "-",
                "has_terminal_telo": has_term,
                "terminal_telo_len_bp": terminal_end_d,
                "terminal_telo_matched_bp": term_matched,
                "terminal_telo_strand": canon_strand if has_term else "-",
                "has_any_internal_telo": len(internal_tracts) > 0,
                "n_internal_telos": len(internal_tracts),
                "internal_telo_coords": int_coords,
                "internal_telo_subtype": int_subtype,
                "genome_median_ont_depth": 100.0,
                "genome_median_ill_depth": 100.0,
                "proximal_ont_rel_depth": 1.0,
                "proximal_ont_all_rel_depth": 1.0,
                "proximal_ill_rel_depth": 1.0,
                "is_rdna_or_repeat": False,
                "break_d": -1,
                "break_source": "-",
                "break_inward_ont_rel": -1.0,
                "break_outward_ont_rel": -1.0,
                "break_inward_ill_rel": -1.0,
                "break_outward_ill_rel": -1.0,
                "germline_spanning_ont_reads": 0,
                "ont_telo_peak_d": 0 if end_lbl in SYNTH_NO_TELO_ENDS else -1,
                "ont_telo_peak_reads": 30 if end_lbl in SYNTH_NO_TELO_ENDS else 0,
                "ill_telo_peak_d": -1,
                "ill_telo_peak_reads": 0,
                "tip_or_telo_edge_d": terminal_end_d,
                "ont_telo_clips_at_tip": 30 if end_lbl in SYNTH_NO_TELO_ENDS else 0,
                "ill_telo_clips_at_tip": 0,
                "germ_nontelo_ont_clips_at_telo_or_tip": 0,
                "germ_nontelo_peak_d": -1,
                "germ_nontelo_peak_reads": 0,
                "germ_nontelo_median_clip_len": 0,
                "germ_nontelo_max_clip_len": 0,
                "germ_nontelo_with_distal_telo": 0,
                "germ_nontelo_with_sa_tag": 0,
                "germ_nontelo_ill_clips_at_telo_or_tip": 0,
                "cew1_break_grs_bp": breaks_grs_bp[end_lbl],
            }
        )
    write_tsv(out_diag_tsv, diag_rows, PHASE1_END_DIAG_COLUMNS)


def cmd_make_synth_cew1(args: argparse.Namespace) -> None:
    generate_synth_cew1(
        cew1_fasta=args.cew1_fasta,
        cew1_breaks_bed=args.cew1_breaks_bed,
        out_fasta=args.out_fasta,
        out_diag_tsv=args.out_diag_tsv,
        out_tracts_tsv=args.out_tracts_tsv,
    )


# ---------------------------------------------------------------------------
# Subcommand (c): sanitize-assembly
# ---------------------------------------------------------------------------

def detect_foldback_and_large_internal_telo(
    tracts_d: list[dict[str, Any]],
    terminal_telo_len_bp: int,
    internal_telo_subtype: str,
    contig_len: int = 10_000_000,
) -> tuple[int, int]:
    """Return (foldback_max_d, large_int_telo_max_d) within 150 kb of tip (excluding opposite tip)."""
    min_int_d = max(500, terminal_telo_len_bp)
    max_d_allowed = min(150_000, max(0, contig_len - 500))
    within_150k = [t for t in tracts_d if t["d_start"] > min_int_d and t["d_end"] <= max_d_allowed]
    foldback_max_d = 0

    for min_len in (100, 50):
        cands = sorted([t for t in within_150k if t["tract_len"] >= min_len], key=lambda x: x["d_start"])
        for i in range(len(cands)):
            for j in range(i + 1, len(cands)):
                t1, t2 = cands[i], cands[j]
                if t2["d_start"] - t1["d_end"] > 500:
                    break
                if t1["strand"] != t2["strand"]:
                    foldback_max_d = max(foldback_max_d, t1["d_end"], t2["d_end"])
        if foldback_max_d > 0 or internal_telo_subtype != "PALINDROMIC_FOLDBACK":
            break

    large_int_telo_max_d = 0
    for t in tracts_d:
        if t["d_start"] <= terminal_telo_len_bp:
            continue
        if t["tract_len"] >= 250 and 250 <= t["d_start"] and t["d_end"] <= max_d_allowed:
            large_int_telo_max_d = max(large_int_telo_max_d, t["d_end"])

    return foldback_max_d, large_int_telo_max_d


def _residual_hex_extension_bp(seq: str, clen: int, tip: str, trim_d: int) -> int:
    """Extend trim_d by up to 40 bp only if residual canonical hexamer tract starts within <=12 bp inward."""
    if trim_d <= 0 or trim_d >= clen:
        return 0
    if tip == "START":
        window = seq[trim_d : min(clen, trim_d + 40)].upper()
        rx = NEG_HEX_RX
        matches = [(m.start(), m.start() + 6) for m in rx.finditer(window)]
        if not matches:
            return 0
        # Merge overlapping matches
        merged: list[list[int]] = []
        for s, e in matches:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        first_s, first_e = merged[0]
        if first_s > 12:
            return 0
        end_pos = first_e
        total_bp = first_e - first_s
        for s, e in merged[1:]:
            if s - end_pos <= 6:
                end_pos = e
                total_bp += e - s
            else:
                break
        return min(40, end_pos) if total_bp >= 12 else 0

    # END tip: d = trim_d corresponds to contig pos (clen - trim_d). Inward 40 bp is [clen - trim_d - 40, clen - trim_d).
    seg_start = max(0, clen - trim_d - 40)
    seg_end = clen - trim_d
    window = seq[seg_start:seg_end].upper()
    wlen = len(window)
    # Convert matches to d-offset inward from trim_d: offset_s = wlen - e, offset_e = wlen - s
    matches = sorted([(wlen - (m.start() + 6), wlen - m.start()) for m in POS_HEX_RX.finditer(window)])
    if not matches:
        return 0
    merged = []
    for s, e in matches:
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    first_s, first_e = merged[0]
    if first_s > 12:
        return 0
    end_pos = first_e
    total_bp = first_e - first_s
    for s, e in merged[1:]:
        if s - end_pos <= 6:
            end_pos = e
            total_bp += e - s
        else:
            break
    return min(40, end_pos) if total_bp >= 12 else 0


def classify_sanitize_end(
    diag_row: dict[str, str],
    contig_seq: Optional[str],
    tracts_contig: list[dict[str, Any]],
) -> dict[str, Any]:
    """Classify one chromosome end into ALREADY_IN_ASM / TRIM_FOLDBACK / TRIM_SOMATIC_TELO / CLEAN_TIP."""
    end_lbl = diag_row["end_label"]
    contig = diag_row["contig"]
    tip = diag_row["distal_tip"]
    orig_diag_class = diag_row["diagnosis_class"]

    if contig == "-" or not contig_seq:
        return {
            "end_label": end_lbl,
            "chrom": diag_row["chrom"],
            "side": diag_row["side"],
            "contig": contig,
            "distal_tip": tip,
            "orig_contig_len": 0,
            "sanitized_contig_len": 0,
            "orig_diag_class": orig_diag_class,
            "regime": "UNASSIGNED",
            "trim_d": 0,
            "foldback_max_d": 0,
            "large_int_telo_max_d": 0,
            "orig_break_d": -1,
            "updated_break_d": -1,
            "break_source": "-",
            "ont_telo_peak_d": -1,
            "ont_telo_peak_reads": 0,
            "ill_telo_peak_d": -1,
            "ill_telo_peak_reads": 0,
            "terminal_telo_len_bp": 0,
            "cew1_break_grs_bp": int(diag_row.get("cew1_break_grs_bp") or -1),
        }

    clen = len(contig_seq)
    term_len = int(diag_row.get("terminal_telo_len_bp") or 0)
    int_subtype = diag_row.get("internal_telo_subtype") or "-"
    break_d = int(diag_row.get("break_d") or -1)
    break_source = diag_row.get("break_source") or "-"
    ont_peak_d = int(diag_row.get("ont_telo_peak_d") or -1)
    ont_peak_reads = int(diag_row.get("ont_telo_peak_reads") or 0)
    ill_peak_d = int(diag_row.get("ill_telo_peak_d") or -1)
    ill_peak_reads = int(diag_row.get("ill_telo_peak_reads") or 0)

    tracts_d = _to_tracts_d(tracts_contig, clen, tip, window_bp=200_000)
    foldback_max_d, large_int_telo_max_d = detect_foldback_and_large_internal_telo(
        tracts_d=tracts_d,
        terminal_telo_len_bp=term_len,
        internal_telo_subtype=int_subtype,
        contig_len=clen,
    )

    already_ok_complete = (
        orig_diag_class == "GRS_COMPLETE_IN_ASM"
        and break_d > 0
        and break_d >= term_len + 250
        and (foldback_max_d == 0 or break_d > foldback_max_d + 1000)
        and break_source in ("TELO_CLIP+COV_DROP", "COV_DROP_ONLY")
    )
    already_ok = (
        (
            break_source == "TELO_CLIP+COV_DROP"
            and break_d > 0
            and (ont_peak_reads >= 5 or ill_peak_reads >= 5)
            and break_d >= term_len + 250
            and (foldback_max_d == 0 or break_d > foldback_max_d + 1000)
        )
        or already_ok_complete
    )

    if already_ok:
        regime = "ALREADY_IN_ASM"
        trim_d = foldback_max_d if foldback_max_d > 0 else 0
        updated_break_d = break_d - trim_d
    elif foldback_max_d > 0 or large_int_telo_max_d > 0:
        regime = "TRIM_FOLDBACK"
        trim_d = foldback_max_d if foldback_max_d > 0 else large_int_telo_max_d
        if clen - trim_d < 10_000:
            raise ValueError(
                f"TRIM_FOLDBACK on {end_lbl} ({contig}) leaves <10 kb: clen={clen}, trim_d={trim_d}"
            )
        updated_break_d = -1
    elif term_len > 0:
        regime = "TRIM_SOMATIC_TELO"
        extra = _residual_hex_extension_bp(contig_seq, clen, tip, term_len)
        trim_d = term_len + extra
        updated_break_d = -1
    else:
        regime = "CLEAN_TIP"
        trim_d = 0
        updated_break_d = -1

    return {
        "end_label": end_lbl,
        "chrom": diag_row["chrom"],
        "side": diag_row["side"],
        "contig": contig,
        "distal_tip": tip,
        "orig_contig_len": clen,
        "sanitized_contig_len": clen - trim_d,
        "orig_diag_class": orig_diag_class,
        "regime": regime,
        "trim_d": trim_d,
        "foldback_max_d": foldback_max_d,
        "large_int_telo_max_d": large_int_telo_max_d,
        "orig_break_d": break_d,
        "updated_break_d": updated_break_d,
        "break_source": break_source,
        "ont_telo_peak_d": ont_peak_d,
        "ont_telo_peak_reads": ont_peak_reads,
        "ill_telo_peak_d": ill_peak_d,
        "ill_telo_peak_reads": ill_peak_reads,
        "terminal_telo_len_bp": term_len,
        "cew1_break_grs_bp": int(diag_row.get("cew1_break_grs_bp") or -1),
    }


def sanitize_assembly(
    fasta_path: str | Path,
    end_diagnosis_path: str | Path,
    telomere_tracts_path: str | Path,
    out_fasta: str | Path,
    out_plan: str | Path,
) -> dict[str, Any]:
    """Sanitize an assembly by trimming somatic telomeres and fold-back artifacts."""
    seqs = load_fasta(fasta_path)
    diag_rows = read_tsv(end_diagnosis_path)
    tract_rows = read_tsv(telomere_tracts_path)

    tracts_by_ctg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for tr in tract_rows:
        tracts_by_ctg[tr["contig"]].append(
            {
                "start": int(tr["start"]),
                "end": int(tr["end"]),
                "strand": tr["strand"],
                "tract_len": int(tr["tract_len"]),
                "matched_bp": int(tr["matched_bp"]),
                "density": float(tr["density"]),
            }
        )

    isolate_id = diag_rows[0]["isolate_id"] if diag_rows else "UNKNOWN"
    assembly_id = diag_rows[0]["assembly_id"] if diag_rows else "UNKNOWN"

    ends_plan: dict[str, dict[str, Any]] = {}
    contig_left_trim: dict[str, int] = defaultdict(int)
    contig_right_trim: dict[str, int] = defaultdict(int)

    for dr in diag_rows:
        ctg = dr["contig"]
        info = classify_sanitize_end(dr, seqs.get(ctg), tracts_by_ctg.get(ctg, []))
        ends_plan[info["end_label"]] = info
        if ctg != "-" and info["trim_d"] > 0:
            if info["distal_tip"] == "START":
                contig_left_trim[ctg] = max(contig_left_trim[ctg], info["trim_d"])
            elif info["distal_tip"] == "END":
                contig_right_trim[ctg] = max(contig_right_trim[ctg], info["trim_d"])

    sanitized_seqs: dict[str, str] = {}
    contig_trims: dict[str, dict[str, int]] = {}
    for ctg, seq in seqs.items():
        lt = contig_left_trim.get(ctg, 0)
        rt = contig_right_trim.get(ctg, 0)
        if lt + rt >= len(seq):
            raise ValueError(f"Combined trims ({lt} + {rt}) exceed contig length {len(seq)} for {ctg}")
        new_seq = seq[lt : len(seq) - rt] if (lt > 0 or rt > 0) else seq
        sanitized_seqs[ctg] = new_seq
        contig_trims[ctg] = {
            "left_trim": lt,
            "right_trim": rt,
            "orig_len": len(seq),
            "sanitized_len": len(new_seq),
        }

    for info in ends_plan.values():
        ctg = info["contig"]
        if ctg in contig_trims:
            info["sanitized_contig_len"] = contig_trims[ctg]["sanitized_len"]

    write_fasta(out_fasta, sanitized_seqs)
    plan = {
        "isolate_id": isolate_id,
        "assembly_id": assembly_id,
        "contig_trims": contig_trims,
        "ends": ends_plan,
    }
    with open(out_plan, "wt", encoding="utf-8") as fh:
        json.dump(plan, fh, indent=2)
    return plan


def cmd_sanitize_assembly(args: argparse.Namespace) -> None:
    sanitize_assembly(
        fasta_path=args.fasta,
        end_diagnosis_path=args.end_diagnosis,
        telomere_tracts_path=args.telomere_tracts,
        out_fasta=args.out_fasta,
        out_plan=args.out_plan,
    )


# ---------------------------------------------------------------------------
# Subcommand (d): reconstruct-ends
# ---------------------------------------------------------------------------

def cigar_ref_and_query_len(cigar_str: str) -> tuple[int, int]:
    """Return (ref_consumed_len, query_aligned_len) from a CIGAR string."""
    rlen = 0
    qlen = 0
    for n_str, op in _CIGAR_OP_RX.findall(cigar_str):
        n = int(n_str)
        if op in ("M", "D", "N", "=", "X"):
            rlen += n
        if op in ("M", "I", "S", "=", "X"):
            if op != "S":
                qlen += n
    return rlen, qlen


def parse_sa_tag(sa_val: str) -> list[dict[str, Any]]:
    """Parse SAM SA:Z tag into structured records."""
    out: list[dict[str, Any]] = []
    for entry in sa_val.split(";"):
        if not entry.strip():
            continue
        parts = entry.split(",")
        if len(parts) < 6:
            continue
        rname, pos_s, strand, cigar, mq_s, _nm = parts[:6]
        rlen, q_alen = cigar_ref_and_query_len(cigar)
        pos0 = int(pos_s) - 1
        out.append(
            {
                "rname": rname,
                "pos0": pos0,
                "end0": pos0 + rlen,
                "strand": strand,
                "cigar": cigar,
                "mapq": int(mq_s),
                "ref_alen": rlen,
                "query_alen": q_alen,
            }
        )
    return out


def query_pos_at_ref(
    cigartuples: list[tuple[int, int]],
    ref_start: int,
    target_ref: int,
) -> Optional[int]:
    """Map a reference coordinate within an alignment to 0-based query coordinate."""
    r_pos = ref_start
    q_pos = 0
    for op, length in cigartuples:
        if op in (4, 1):  # S or I
            q_pos += length
        elif op in (0, 7, 8):  # M, =, X
            if r_pos <= target_ref <= r_pos + length:
                return q_pos + (target_ref - r_pos)
            r_pos += length
            q_pos += length
        elif op in (2, 3):  # D, N
            if r_pos <= target_ref <= r_pos + length:
                return q_pos
            r_pos += length
        elif op == 5:  # H
            continue
    return None


def extract_oriented_clip_from_anchor(
    query_seq: str,
    cigartuples: list[tuple[int, int]],
    ref_start: int,
    ref_end: int,
    contig_len: int,
    distal_tip: str,
    anchor_d: int,
    max_anchor_tol: int = 250,
) -> Optional[tuple[int, str]]:
    """Extract clip in retained_soma -> GRS orientation starting cleanly at anchor_d.

    Returns (d_clip, clip_oriented) or None if alignment does not qualify.
    """
    if not cigartuples or not query_seq:
        return None

    if distal_tip == "START":
        if cigartuples[0][0] != 4:
            return None
        d_clip = ref_start
        if abs(d_clip - anchor_d) > max_anchor_tol:
            return None
        # Require >= 500 bp anchored inward of anchor_d
        if ref_end - max(ref_start, anchor_d) < 500:
            return None
        clip_len = cigartuples[0][1]
        if anchor_d <= ref_start:
            # Read stopped inward of anchor_d: portion [anchor_d, ref_start) is inside the clip
            offset_in_clip = ref_start - anchor_d
            if clip_len <= offset_in_clip:
                return None
            raw_clip = query_seq[: clip_len - offset_in_clip]
        else:
            # Read aligned past anchor_d into [anchor_d, ref_end): find query pos at anchor_d
            q_anc = query_pos_at_ref(cigartuples, ref_start, anchor_d)
            if q_anc is None or q_anc <= 0:
                return None
            raw_clip = query_seq[:q_anc]
        return d_clip, revcomp(raw_clip)

    # END
    if cigartuples[-1][0] != 4:
        return None
    d_clip = contig_len - ref_end
    if abs(d_clip - anchor_d) > max_anchor_tol:
        return None
    anchor_pos = contig_len - anchor_d
    if min(ref_end, anchor_pos) - ref_start < 500:
        return None
    clip_len = cigartuples[-1][1]
    if anchor_d <= d_clip:
        # Read stopped inward of anchor_d: [ref_end, anchor_pos) is inside the right soft-clip
        offset_in_clip = d_clip - anchor_d
        if clip_len <= offset_in_clip:
            return None
        raw_clip = query_seq[len(query_seq) - clip_len + offset_in_clip :]
    else:
        q_anc = query_pos_at_ref(cigartuples, ref_start, anchor_pos)
        if q_anc is None or q_anc >= len(query_seq):
            return None
        raw_clip = query_seq[q_anc:]
    return d_clip, raw_clip


def is_collinear_span_across_break(
    cigartuples: Optional[list[tuple[int, int]]],
    ref_start: int,
    bpos: int,
    flank_bp: int = 100,
    max_single_indel: int = 20,
    max_total_indel: int = 35,
) -> bool:
    """Return True if alignment spans [bpos - flank_bp, bpos + flank_bp] without large indels."""
    if not cigartuples or ref_start < 0:
        return False
    win_lo = bpos - flank_bp
    win_hi = bpos + flank_bp
    if win_lo < 0 or ref_start > win_lo:
        return False

    r_pos = ref_start
    total_indel = 0
    for op, length in cigartuples:
        if op in (0, 7, 8):  # M, =, X
            r_pos += length
        elif op in (2, 3):  # D, N
            d_lo, d_hi = r_pos, r_pos + length
            if d_lo < win_hi and d_hi > win_lo:
                if length >= max_single_indel:
                    return False
                total_indel += length
                if total_indel > max_total_indel:
                    return False
            r_pos = d_hi
        elif op == 1:  # I
            if win_lo <= r_pos <= win_hi:
                if length >= max_single_indel:
                    return False
                total_indel += length
                if total_indel > max_total_indel:
                    return False
        # op 4 (S) and 5 (H) do not advance reference
    return r_pos >= win_hi


def is_chimeric_ont_clip(
    clip_oriented: str,
    flank_2kb_oriented: str,
    contig: str,
    contig_len: int,
    distal_tip: str,
    read_strand: str,
    sa_records: list[dict[str, Any]],
    contig_lens: dict[str, int],
) -> tuple[bool, str]:
    """Apply all anti-chimera rejection rules to a candidate germline ONT clip."""
    if len(clip_oriented) < 250:
        return True, "CLIP_TOO_SHORT"

    # 1. Proximal break-junction telomere filter on prox200 (plus prox120 hexamer check);
    # do NOT filter [:500]/[:1000] so short real GRS (<=500 bp + distal telomere) survive.
    prox200 = clip_oriented[:200]
    if scan_telomere_tracts(
        prox200, min_matched_bp=24, min_density=0.50, max_gap=18, allowed_strands=("+", "-")
    ):
        return True, "PROXIMAL_TELO_TRACT"
    if telomere_5mer_frac(prox200) >= 0.40:
        return True, "PROXIMAL_TELO_5MER"
    prox120 = clip_oriented[:120]
    hex_bp = max(count_canonical_hex_bp(prox120, "+"), count_canonical_hex_bp(prox120, "-"))
    if len(prox120) > 0 and (hex_bp / len(prox120)) >= 0.35:
        return True, "PROXIMAL_TELO_DENSITY"

    # 2a. SA maps clip to opposite strand of same contig within 100 kb of tip
    for sa in sa_records:
        if sa["rname"] == contig and sa["strand"] != read_strand:
            if distal_tip == "START" and sa["pos0"] < 100_000:
                return True, "SA_SAME_CONTIG_OPP_STRAND_FOLDBACK"
            if distal_tip == "END" and sa["end0"] > max(0, contig_len - 100_000):
                return True, "SA_SAME_CONTIG_OPP_STRAND_FOLDBACK"

    # 2b. >=30% 15-mers in proximal 500 bp match revcomp of adjacent 2 kb retained flank
    prox500 = clip_oriented[:500]
    if len(prox500) >= 15 and len(flank_2kb_oriented) >= 15:
        rc_flank_kmers = kmer_set(revcomp(flank_2kb_oriented), k=15)
        up500 = prox500.upper()
        total_15 = len(up500) - 14
        if total_15 > 0 and rc_flank_kmers:
            hits = sum(1 for i in range(total_15) if up500[i : i + 15] in rc_flank_kmers)
            if (hits / total_15) >= 0.30:
                return True, "KMER_PALINDROMIC_FOLDBACK"

    # 3. SA deep-core chimera (only if <=3 SA records, MAPQ>=40, ref_alen>=2000; avoids subtelomeric duplicons)
    if len(sa_records) <= 3:
        for sa in sa_records:
            rlen = contig_lens.get(sa["rname"], 0)
            if sa["mapq"] >= 40 and sa["ref_alen"] >= 2000 and rlen > 0:
                if sa["pos0"] > 200_000 and (rlen - sa["end0"]) > 200_000:
                    return True, "SA_DEEP_CORE_CHIMERA"

    return False, "OK"


def _rank_candidate_clip(
    clip: str,
    ill_kmers: set[str],
    anchor_250: str = "",
    log_odds: Optional[list[dict[str, float]]] = None,
) -> tuple[int, int, int, float, int, int]:
    """Rank an oriented candidate GRS clip for singleton / discordant tie-breaking."""
    no_prox_telo = 0 if _has_proximal_telomere_contamination(clip) else 1
    ill_overlap = len(kmer_set(clip[:500], k=15) & ill_kmers) if ill_kmers else 0
    if log_odds is not None and anchor_250:
        anc_pad = ("N" * max(0, 250 - len(anchor_250))) + anchor_250[-250:]
        pwm_sc = best_pwm_score_near_break(anc_pad + clip[:251], log_odds, max_offset=50)
    else:
        pwm_sc = 0.0
    pwm_ok = 1 if pwm_sc >= 12.0 else 0
    has_distal_telo = (
        1
        if scan_telomere_tracts(
            clip[-1000:], min_matched_bp=60, min_density=0.55, allowed_strands=("+",)
        )
        else 0
    )
    return (no_prox_telo, ill_overlap, pwm_ok, pwm_sc, has_distal_telo, len(clip))


def cluster_reads_by_jaccard(
    clips_oriented: list[str],
    min_jaccard: float = 0.08,
    ill_clips_oriented: Optional[list[str]] = None,
    anchor_250: str = "",
    log_odds: Optional[list[dict[str, float]]] = None,
) -> tuple[list[int], list[int]]:
    """Cluster surviving ONT clips by proximal-500bp 15-mer Jaccard similarity.

    If >=3 reads survive, keeps the dominant cluster if >=2 reads; otherwise falls back to
    selecting the single best candidate via _rank_candidate_clip.
    Returns (kept_indices, rejected_indices).
    """
    n = len(clips_oriented)
    if n == 0:
        return [], []
    if n < 3:
        return list(range(n)), []

    ksets = [kmer_set(c[:500], k=15) for c in clips_oriented]
    adj: list[list[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            s1, s2 = ksets[i], ksets[j]
            if not s1 or not s2:
                continue
            jacc = len(s1 & s2) / len(s1 | s2)
            if jacc >= min_jaccard:
                adj[i].append(j)
                adj[j].append(i)

    visited = [False] * n
    comps: list[list[int]] = []
    for i in range(n):
        if visited[i]:
            continue
        stack = [i]
        visited[i] = True
        comp: list[int] = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not visited[v]:
                    visited[v] = True
                    stack.append(v)
        comps.append(sorted(comp))

    def _has_distal_telo(c: str) -> int:
        if len(c) < 100:
            return 0
        return 1 if scan_telomere_tracts(c[max(0, len(c) - 1000) :], min_matched_bp=60, min_density=0.55, allowed_strands=("+",)) else 0

    comps.sort(
        key=lambda grp: (
            len(grp),
            sum(_has_distal_telo(clips_oriented[idx]) for idx in grp),
            sum(len(clips_oriented[idx]) for idx in grp),
        ),
        reverse=True,
    )
    dom = comps[0]
    if len(dom) < 2:
        ill_kmers: set[str] = set()
        if ill_clips_oriented:
            for ic in ill_clips_oriented:
                ill_kmers.update(kmer_set(ic, k=15))
        best_idx = max(
            range(n),
            key=lambda idx: _rank_candidate_clip(clips_oriented[idx], ill_kmers, anchor_250, log_odds),
        )
        return [best_idx], [i for i in range(n) if i != best_idx]
    dom_set = set(dom)
    return dom, [i for i in range(n) if i not in dom_set]


def run_abpoa_consensus(seqs: list[str], work_dir: Path, tag: str) -> str:
    """Run abpoa -m 2 -L on a list of sequences and return consensus sequence."""
    if not seqs:
        return ""
    if len(seqs) == 1:
        return seqs[0]
    work_dir.mkdir(parents=True, exist_ok=True)
    in_fa = work_dir / f"{tag}.abpoa_in.fa"
    with open(in_fa, "wt", encoding="utf-8") as fh:
        for i, s in enumerate(seqs):
            fh.write(f">r{i}\n{s}\n")
    res = subprocess.run(
        ["abpoa", "-m", "2", "-L", str(in_fa)],
        capture_output=True,
        text=True,
        check=True,
    )
    buf: list[str] = []
    in_first = False
    for line in res.stdout.splitlines():
        if line.startswith(">"):
            if in_first:
                break
            in_first = True
        elif in_first:
            buf.append(line.strip())
    return "".join(buf).upper()


def extract_grs_from_anchored_consensus(cons_seq: str, anchor_seq: str) -> str:
    """Locate the end of anchor_seq inside cons_seq and return the GRS tail after it."""
    if not cons_seq:
        return ""
    up = cons_seq.upper()
    anc_up = anchor_seq.upper()
    # Try exact match of suffix windows of anchor_seq
    for probe_len in (200, 100, 50, 25):
        if len(anc_up) >= probe_len:
            probe = anc_up[-probe_len:]
            idx = up.find(probe)
            if idx >= 0:
                return up[idx + probe_len :]
    # Fallback: slice at len(anc_up)
    return up[len(anc_up) :] if len(up) > len(anc_up) else ""


def stitch_distal_tail(core_grs: str, guide_clip: str) -> str:
    """Stitch the distal tail of a longer guide read cleanly onto abpoa core_grs."""
    if len(guide_clip) <= len(core_grs):
        return core_grs
    tail_probe = core_grs[-min(400, len(core_grs)) :]
    if len(tail_probe) < 30:
        return core_grs + guide_clip[len(core_grs) :]

    # Search for 15-mer anchors in guide_clip around expected junction [max(0, len(core_grs)-800) .. len(core_grs)+800]
    k = 15
    p_len = len(tail_probe)
    s_lo = max(0, len(core_grs) - len(tail_probe) - 800)
    s_hi = min(len(guide_clip), len(core_grs) + 800)
    search_region = guide_clip[s_lo:s_hi]

    probe_kmers: dict[str, list[int]] = defaultdict(list)
    for i in range(0, p_len - k + 1, 5):
        km = tail_probe[i : i + k]
        if "N" not in km:
            probe_kmers[km].append(i)

    offset_votes: Counter[int] = Counter()
    for j in range(len(search_region) - k + 1):
        km = search_region[j : j + k]
        for pi in probe_kmers.get(km, ()):
            # guide_pos = s_lo + j aligns to core_pos = (len(core_grs) - p_len) + pi
            # offset = guide_pos - core_pos
            delta = (s_lo + j) - ((len(core_grs) - p_len) + pi)
            offset_votes[delta] += 1

    if not offset_votes:
        return core_grs + guide_clip[len(core_grs) :]

    best_delta, best_cnt = offset_votes.most_common(1)[0]
    if best_cnt < 3:
        return core_grs + guide_clip[len(core_grs) :]

    j_guide = len(core_grs) + best_delta
    if j_guide < 0 or j_guide >= len(guide_clip):
        return core_grs + guide_clip[len(core_grs) :]
    return core_grs + guide_clip[j_guide:]


def pysam_pileup_polish(
    draft_seq: str,
    bam_path: Path,
    contig_name: str,
    freeze_prefix_len: int,
    min_depth: int,
    major_af: float,
    adaptive_sr: bool = False,
    break_idx: Optional[int] = None,
    allow_depth1_sr: bool = False,
) -> str:
    """Polish draft_seq[freeze_prefix_len:] using pysam pileup SNPs and indels."""
    import pysam

    seq_len = len(draft_seq)
    if freeze_prefix_len >= seq_len:
        return draft_seq

    subs: dict[int, str] = {}
    ins_after: dict[int, str] = {}

    with pysam.AlignmentFile(str(bam_path), "rb") as sam:
        if contig_name not in set(sam.references):
            return draft_seq
        for col in sam.pileup(
            contig_name,
            start=freeze_prefix_len,
            stop=seq_len,
            truncate=True,
            stepper="all",
            min_base_quality=15,
            ignore_overlaps=False,
        ):
            pos = col.reference_pos
            if pos < freeze_prefix_len or pos >= seq_len:
                continue
            in_break_zone = adaptive_sr and break_idx is not None and (break_idx - 15) <= pos <= (break_idx + 15)
            base_counts: Counter[str] = Counter()
            ins_counts: Counter[str] = Counter()
            hq_base_counts: Counter[str] = Counter()
            hq_ins_counts: Counter[str] = Counter()
            depth = 0
            hq_depth = 0
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                if aln.mapping_quality < 10:
                    continue
                if in_break_zone and break_idx is not None:
                    r_end = aln.reference_end
                    if r_end is None or (break_idx - 10) <= r_end <= (break_idx + 8):
                        continue
                depth += 1
                if pr.is_del or pr.is_refskip or pr.query_position is None:
                    base_counts["*"] += 1
                    ins_counts[""] += 1
                else:
                    qseq = aln.query_sequence
                    if not qseq:
                        continue
                    qpos = pr.query_position
                    base_ch = qseq[qpos].upper()
                    base_counts[base_ch] += 1
                    if pr.indel > 0:
                        ins_seq = qseq[qpos + 1 : qpos + 1 + pr.indel].upper()
                        ins_counts[ins_seq] += 1
                    else:
                        ins_counts[""] += 1

                    qquals = getattr(aln, "query_qualities", None)
                    if aln.mapping_quality >= 20 and qquals is not None and qpos < len(qquals) and qquals[qpos] >= 25:
                        hq_depth += 1
                        hq_base_counts[base_ch] += 1
                        if pr.indel > 0:
                            ins_end = qpos + 1 + pr.indel
                            ins_quals = qquals[qpos + 1 : ins_end]
                            if (
                                len(ins_quals) == pr.indel
                                and min(ins_quals) >= 25
                                and (sum(ins_quals) / len(ins_quals)) >= 25
                            ):
                                hq_ins_counts[ins_seq] += 1
                            else:
                                hq_ins_counts[""] += 1
                        else:
                            hq_ins_counts[""] += 1

            if adaptive_sr:
                if depth == 1:
                    if allow_depth1_sr and hq_depth == 1 and (break_idx is None or pos >= break_idx):
                        use_base_counts = hq_base_counts
                        use_ins_counts = hq_ins_counts
                        use_depth = hq_depth
                        eff_af = 1.0
                    else:
                        continue
                elif depth < 2:
                    continue
                else:
                    use_base_counts = base_counts
                    use_ins_counts = ins_counts
                    use_depth = depth
                    eff_af = 1.0 if depth == 2 else major_af
            else:
                if depth < min_depth:
                    continue
                use_base_counts = base_counts
                use_ins_counts = ins_counts
                use_depth = depth
                eff_af = major_af

            if not use_base_counts or use_depth <= 0:
                continue
            top_base, top_cnt = use_base_counts.most_common(1)[0]
            if (top_cnt / use_depth) >= eff_af and top_base != draft_seq[pos].upper():
                subs[pos] = top_base
            if use_ins_counts:
                top_ins, ins_cnt = use_ins_counts.most_common(1)[0]
                if top_ins and (ins_cnt / use_depth) >= eff_af:
                    ins_after[pos] = top_ins

    if not subs and not ins_after:
        return draft_seq

    out: list[str] = [draft_seq[:freeze_prefix_len]]
    for pos in range(freeze_prefix_len, seq_len):
        call = subs.get(pos, draft_seq[pos].upper())
        if call != "*":
            out.append(call)
        if pos in ins_after:
            out.append(ins_after[pos])
    return "".join(out)


def _map_and_polish_2pass(
    anchor_1000: str,
    grs_draft: str,
    reads_fasta_or_fastq: list[tuple[str, str]],
    mm2_preset: str,
    min_depth: int,
    major_af: float,
    work_dir: Path,
    tag: str,
    threads: int = 4,
    allow_depth1_sr: bool = False,
    read_quals: Optional[dict[tuple[str, str], str]] = None,
) -> tuple[str, str]:
    """Run 2-pass minimap2 + samtools sort + pysam_pileup_polish.

    For 'sr' (Illumina), unfreezes the final min(len(anchor_1000), 30) bp of the anchor
    and returns (polished_anchor_tail, polished_grs). For 'map-ont', keeps anchor_1000
    frozen and returns ("", polished_grs).
    """
    if not grs_draft or not reads_fasta_or_fastq:
        return "", grs_draft
    work_dir.mkdir(parents=True, exist_ok=True)

    is_sr = mm2_preset == "sr"
    use_fastq = bool(
        is_sr
        and read_quals
        and any((rname, rseq) in read_quals and len(read_quals[(rname, rseq)]) == len(rseq) for rname, rseq in reads_fasta_or_fastq)
    )
    if use_fastq and read_quals is not None:
        reads_path = work_dir / f"{tag}.reads.fq"
        with open(reads_path, "wt", encoding="utf-8") as fh:
            for rname, rseq in reads_fasta_or_fastq:
                qq = read_quals.get((rname, rseq), "")
                if len(qq) != len(rseq):
                    qq = "!" * len(rseq)
                fh.write(f"@{rname}\n{rseq}\n+\n{qq}\n")
    else:
        reads_path = work_dir / f"{tag}.reads.fa"
        with open(reads_path, "wt", encoding="utf-8") as fh:
            for rname, rseq in reads_fasta_or_fastq:
                fh.write(f">{rname}\n{rseq}\n")

    unfreeze_bp = min(len(anchor_1000), 30) if is_sr else 0
    freeze_prefix_len = len(anchor_1000) - unfreeze_bp
    frozen_prefix = anchor_1000[:freeze_prefix_len]
    cur_suffix = anchor_1000[freeze_prefix_len:] + grs_draft

    for p_idx in (1, 2):
        ref_fa = work_dir / f"{tag}.pass{p_idx}.fa"
        bam_path = work_dir / f"{tag}.pass{p_idx}.bam"
        ctg_name = "draft_end"
        write_fasta(ref_fa, {ctg_name: frozen_prefix + cur_suffix})
        mm2_cmd = ["minimap2", "-ax", mm2_preset, "-t", str(threads), str(ref_fa), str(reads_path)]
        sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", str(bam_path), "-"]
        p1 = subprocess.Popen(mm2_cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        subprocess.run(sort_cmd, stdin=p1.stdout, check=True, stderr=subprocess.DEVNULL)
        if p1.stdout is not None:
            p1.stdout.close()
        rc = p1.wait()
        if rc != 0:
            raise subprocess.CalledProcessError(rc, mm2_cmd)
        subprocess.run(["samtools", "index", str(bam_path)], check=True, stderr=subprocess.DEVNULL)
        polished = pysam_pileup_polish(
            draft_seq=frozen_prefix + cur_suffix,
            bam_path=bam_path,
            contig_name=ctg_name,
            freeze_prefix_len=freeze_prefix_len,
            min_depth=min_depth,
            major_af=major_af,
            adaptive_sr=is_sr,
            break_idx=len(anchor_1000) if is_sr else None,
            allow_depth1_sr=allow_depth1_sr if is_sr else False,
        )
        cur_suffix = polished[freeze_prefix_len:]

    if unfreeze_bp > 0:
        return cur_suffix[:unfreeze_bp], cur_suffix[unfreeze_bp:]
    return "", cur_suffix


def _scan_end_reads_for_recon(
    ont_bam: Path,
    ill_bam: Optional[Path],
    contig: str,
    contig_len: int,
    distal_tip: str,
    center_d: int = 0,
    half_window_bp: int = 5000,
) -> dict[str, Any]:
    """Scan BAM reads around center_d (tip or updated_break_d) for clips, mates, and spans."""
    import pysam

    canon_strand = "-" if distal_tip == "START" else "+"
    d_min = max(0, center_d - half_window_bp)
    d_max = min(contig_len, center_d + half_window_bp)
    if distal_tip == "START":
        ref_lo, ref_hi = d_min, d_max
    else:
        ref_lo, ref_hi = max(0, contig_len - d_max), min(contig_len, contig_len - d_min)

    ont_telo_events: list[dict[str, Any]] = []
    ont_nontelo_tip: list[dict[str, Any]] = []
    ont_spans: list[tuple[int, int]] = []
    ont_span_alns: list[tuple[int, list[tuple[int, int]]]] = []
    ont_candidates_raw: list[dict[str, Any]] = []

    with pysam.AlignmentFile(str(ont_bam), "rb") as sam:
        contig_lens = dict(zip(sam.references, sam.lengths))
        if contig in set(sam.references):
            for read in sam.fetch(contig, ref_lo, ref_hi):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                    continue
                if read.mapping_quality < 10:
                    continue
                rs = read.reference_start
                re_pos = read.reference_end
                if rs < 0 or re_pos is None or re_pos <= rs:
                    continue
                if distal_tip == "START":
                    d0, d1 = rs, re_pos
                else:
                    d0, d1 = contig_len - re_pos, contig_len - rs
                ct = read.cigartuples
                if d1 - d0 >= 200:
                    ont_spans.append((d0, d1))
                    if ct:
                        ont_span_alns.append((rs, ct))

                qseq = read.query_sequence
                if not ct or not qseq:
                    continue
                sliced = extract_distal_clip_slices(qseq, ct, rs, re_pos, contig_len, distal_tip)
                if sliced is not None:
                    d_clip, clip_len, prox, adj, _ = sliced
                    if d_min <= d_clip <= d_max:
                        telo_hit = is_telo_clip(prox, adj, canon_strand)
                        if clip_len >= 30 and telo_hit:
                            ont_telo_events.append({"d_clip": d_clip, "clip_len": clip_len})
                        elif clip_len >= 250 and not telo_hit and abs(d_clip - center_d) <= 200:
                            ont_nontelo_tip.append(
                                {
                                    "d_clip": d_clip,
                                    "clip_len": clip_len,
                                    "query_seq": qseq,
                                    "cigartuples": ct,
                                    "ref_start": rs,
                                    "ref_end": re_pos,
                                    "read_strand": "-" if read.is_reverse else "+",
                                    "sa_records": parse_sa_tag(read.get_tag("SA")) if read.has_tag("SA") else [],
                                }
                            )
                        if clip_len >= 250:
                            ont_candidates_raw.append(
                                {
                                    "qname": read.query_name,
                                    "d_clip": d_clip,
                                    "clip_len": clip_len,
                                    "telo_hit": telo_hit,
                                    "query_seq": qseq,
                                    "cigartuples": ct,
                                    "ref_start": rs,
                                    "ref_end": re_pos,
                                    "read_strand": "-" if read.is_reverse else "+",
                                    "sa_records": parse_sa_tag(read.get_tag("SA")) if read.has_tag("SA") else [],
                                }
                            )

    ill_telo_events: list[dict[str, Any]] = []
    ill_spans: list[tuple[int, int]] = []
    ill_raw_reads: list[dict[str, Any]] = []
    ill_unmapped_by_qname: dict[str, list[str]] = defaultdict(list)
    ill_unmapped_qual_by_qname: dict[str, list[tuple[str, str]]] = defaultdict(list)

    if ill_bam is not None:
        with pysam.AlignmentFile(str(ill_bam), "rb") as sam:
            if contig in set(sam.references):
                for read in sam.fetch(contig, ref_lo, ref_hi):
                    if read.is_secondary or read.is_supplementary or read.is_duplicate:
                        continue
                    qseq = read.query_sequence
                    if not qseq:
                        continue
                    qquals = getattr(read, "query_qualities", None)
                    qqual_str = (
                        "".join(chr(q + 33) for q in qquals)
                        if qquals is not None and len(qquals) == len(qseq)
                        else ""
                    )
                    if read.is_unmapped:
                        ill_unmapped_by_qname[read.query_name].append(qseq)
                        if qqual_str:
                            ill_unmapped_qual_by_qname[read.query_name].append((qseq, qqual_str))
                        continue
                    if read.mapping_quality < 10:
                        continue
                    rs = read.reference_start
                    re_pos = read.reference_end
                    if rs < 0 or re_pos is None or re_pos <= rs:
                        continue
                    if distal_tip == "START":
                        d0, d1 = rs, re_pos
                    else:
                        d0, d1 = contig_len - re_pos, contig_len - rs
                    ill_spans.append((d0, d1))
                    ct = read.cigartuples
                    sliced = extract_distal_clip_slices(qseq, ct, rs, re_pos, contig_len, distal_tip) if ct else None
                    if sliced is not None:
                        d_clip, clip_len, prox, adj, _ = sliced
                        if d_min <= d_clip <= d_max and clip_len >= 15 and is_telo_clip(prox, adj, canon_strand):
                            ill_telo_events.append({"d_clip": d_clip, "clip_len": clip_len})
                    ill_raw_reads.append(
                        {
                            "qname": read.query_name,
                            "rs": rs,
                            "re": re_pos,
                            "d0": d0,
                            "d1": d1,
                            "is_reverse": read.is_reverse,
                            "is_proper_pair": read.is_proper_pair,
                            "mate_is_unmapped": read.mate_is_unmapped,
                            "cigartuples": ct,
                            "qseq": qseq,
                            "qqual": qqual_str,
                        }
                    )

    return {
        "contig_lens": contig_lens,
        "ont_telo_events": ont_telo_events,
        "ont_nontelo_tip": ont_nontelo_tip,
        "ont_spans": ont_spans,
        "ont_span_alns": ont_span_alns,
        "ont_candidates_raw": ont_candidates_raw,
        "ill_telo_events": ill_telo_events,
        "ill_spans": ill_spans,
        "ill_raw_reads": ill_raw_reads,
        "ill_unmapped_by_qname": ill_unmapped_by_qname,
        "ill_unmapped_qual_by_qname": ill_unmapped_qual_by_qname,
    }


def _is_somatic_telo_clip_read(
    qseq: str,
    cigartuples: Optional[list[tuple[int, int]]],
    distal_tip: str,
    min_clip_bp: int = 10,
) -> bool:
    """Return True if read has an outward-facing distal soft-clip >= min_clip_bp of telomere."""
    if not cigartuples or not qseq:
        return False
    canon_strand = "-" if distal_tip == "START" else "+"
    if distal_tip == "START":
        if cigartuples[0][0] != 4 or cigartuples[0][1] < min_clip_bp:
            return False
        clip_seq = qseq[: cigartuples[0][1]]
        prox = clip_seq[-150:]
        adj = clip_seq[-60:]
    else:
        if cigartuples[-1][0] != 4 or cigartuples[-1][1] < min_clip_bp:
            return False
        clip_seq = qseq[-cigartuples[-1][1] :]
        prox = clip_seq[:150]
        adj = clip_seq[:60]
    return telomere_5mer_frac(clip_seq) >= 0.40 or is_telo_clip(prox, adj, canon_strand)


def _recruit_illumina_reads(
    scan_data: dict[str, Any],
    contig_len: int,
    distal_tip: str,
    anchor_d: int,
) -> tuple[list[tuple[str, str]], list[tuple[str, str]], list[tuple[str, str]]]:
    """Recruit Illumina non-telo clips (at anchor_d+-100) and outward mates (anchor <=800bp inward).

    Rejects reads/clips/mates containing sequencing adapters and excludes somatic TELO_CLIP
    reads from local_for_polish.
    Returns (ill_clips_oriented, ill_mates_oriented, local_ill_all_oriented_for_polish).
    """
    ill_clips: list[tuple[str, str]] = []
    ill_mates: list[tuple[str, str]] = []
    local_for_polish: list[tuple[str, str]] = []
    outward_anchor_qnames: set[str] = set()

    for r in scan_data["ill_raw_reads"]:
        qseq = r["qseq"]
        if has_sequencing_adapter(qseq):
            continue
        ct = r["cigartuples"]
        is_soma_telo = _is_somatic_telo_clip_read(qseq, ct, distal_tip, min_clip_bp=3)
        q_ori = orient_to_grs(qseq, distal_tip)
        out_telo_40 = telomere_5mer_frac(q_ori[-40:]) >= 0.35 if len(q_ori) >= 20 else False
        if ct:
            outward_clip_len = (ct[0][1] if ct[0][0] == 4 else 0) if distal_tip == "START" else (ct[-1][1] if ct[-1][0] == 4 else 0)
        else:
            outward_clip_len = 0
        stops_at_break = (anchor_d - 8 <= r["d0"] <= anchor_d + 8) and ((r["d0"] - outward_clip_len) > anchor_d - 10)

        # Collect clean germline/local reads near anchor_d for polishing
        if (
            not is_soma_telo
            and not out_telo_40
            and not stops_at_break
            and r["d0"] <= anchor_d + 1500
            and r["d1"] >= max(0, anchor_d - 200)
        ):
            local_for_polish.append((r["qname"], q_ori))

        # Check outward clip >=15 bp at anchor_d +- 100 bp, anchored >=25 bp inward
        if ct:
            if distal_tip == "START" and ct[0][0] == 4:
                d_clip = r["rs"]
                clen_clip = ct[0][1]
                anchored_in = r["re"] - max(r["rs"], anchor_d)
                if abs(d_clip - anchor_d) <= 100 and clen_clip >= 15 and anchored_in >= 25:
                    raw_clip = qseq[:clen_clip]
                    clip_ori = revcomp(raw_clip)
                    prox = clip_ori[:150]
                    t_hits = scan_telomere_tracts(prox, min_matched_bp=15, min_density=0.50, allowed_strands=("+", "-"))
                    dens = max(count_canonical_hex_bp(prox, "+"), count_canonical_hex_bp(prox, "-")) / len(prox) if prox else 0.0
                    if not t_hits and dens < 0.45 and telomere_5mer_frac(prox) < 0.40 and not has_sequencing_adapter(clip_ori):
                        ill_clips.append((r["qname"], clip_ori))
            elif distal_tip == "END" and ct[-1][0] == 4:
                d_clip = contig_len - r["re"]
                clen_clip = ct[-1][1]
                anchored_in = min(r["re"], contig_len - anchor_d) - r["rs"]
                if abs(d_clip - anchor_d) <= 100 and clen_clip >= 15 and anchored_in >= 25:
                    raw_clip = qseq[-clen_clip:]
                    clip_ori = raw_clip
                    prox = clip_ori[:150]
                    t_hits = scan_telomere_tracts(prox, min_matched_bp=15, min_density=0.50, allowed_strands=("+", "-"))
                    dens = max(count_canonical_hex_bp(prox, "+"), count_canonical_hex_bp(prox, "-")) / len(prox) if prox else 0.0
                    if not t_hits and dens < 0.45 and telomere_5mer_frac(prox) < 0.40 and not has_sequencing_adapter(clip_ori):
                        ill_clips.append((r["qname"], clip_ori))

        # Check outward-pointing anchor within 800 bp inward of anchor_d
        inward_dist = r["d0"] - anchor_d
        if 0 <= inward_dist <= 800:
            pointing_out = r["is_reverse"] if distal_tip == "START" else (not r["is_reverse"])
            if pointing_out and (r["mate_is_unmapped"] or not r["is_proper_pair"]):
                outward_anchor_qnames.add(r["qname"])

    for qn in outward_anchor_qnames:
        for mseq in scan_data["ill_unmapped_by_qname"].get(qn, ()):
            if has_sequencing_adapter(mseq):
                continue
            m_ori = revcomp(mseq)
            dens = max(count_canonical_hex_bp(m_ori, "+"), count_canonical_hex_bp(m_ori, "-")) / len(m_ori) if m_ori else 1.0
            if dens < 0.45 and telomere_5mer_frac(m_ori) < 0.40:
                ill_mates.append((f"{qn}_mate", m_ori))
                local_for_polish.append((f"{qn}_mate", m_ori))

    return ill_clips, ill_mates, local_for_polish


def _extend_illumina_tier3(
    anchor_100: str,
    ill_clips: list[tuple[str, str]],
    ill_mates: list[tuple[str, str]],
    work_dir: Path,
    tag: str,
) -> str:
    """Build Illumina-only Tier 3 junction consensus and extend via overlap/mates."""
    seqs = [anchor_100 + c for _, c in ill_clips]
    cons = run_abpoa_consensus(seqs, work_dir, f"{tag}_tier3")
    grs = extract_grs_from_anchored_consensus(cons, anchor_100)
    if not grs:
        grs = max((c for _, c in ill_clips), key=len, default="")
    # Iterative greedy overlap extension with mates/clips
    pool = [c for _, c in ill_clips] + [m for _, m in ill_mates]
    for _ in range(3):
        extended = False
        if len(grs) < 25:
            break
        tail = grs[-25:]
        best_ext = ""
        for rseq in pool:
            for cand in (rseq, revcomp(rseq)):
                pos = cand.find(tail)
                if pos >= 0:
                    suffix = cand[pos + 25 :]
                    if len(suffix) > len(best_ext):
                        best_ext = suffix
        if len(best_ext) >= 5:
            grs += best_ext
            extended = True
        if not extended:
            break
    return grs


def _has_proximal_telomere_contamination(seq: str) -> bool:
    """Return True if a reconstructed GRS junction begins with somatic telomere contamination."""
    if not seq:
        return False
    if scan_telomere_tracts(seq[:150], min_matched_bp=24, min_density=0.50, max_gap=18, allowed_strands=("+", "-")):
        return True
    return telomere_5mer_frac(seq[:250]) >= 0.40


def _build_oriented_ill_quals(scan_data: dict[str, Any], distal_tip: str) -> dict[tuple[str, str], str]:
    """Build (qname, oriented_seq) -> oriented Phred+33 quality string lookup for Illumina polishing."""
    quals: dict[tuple[str, str], str] = {}
    for r in scan_data.get("ill_raw_reads", ()):
        qq = r.get("qqual", "")
        if qq:
            q_ori = orient_to_grs(r["qseq"], distal_tip)
            qq_ori = qq[::-1] if distal_tip == "START" else qq
            quals[(r["qname"], q_ori)] = qq_ori
    for qn, pairs in scan_data.get("ill_unmapped_qual_by_qname", {}).items():
        for mseq, mqual in pairs:
            quals[(f"{qn}_mate", revcomp(mseq))] = mqual[::-1]
    return quals


def _apply_sr_polish_with_unfrozen_junction(
    anchor_for_grs: str,
    grs_seq: str,
    local_ill: list[tuple[str, str]],
    work_dir: Path,
    tag: str,
    somatic_flank_seq: str,
    allow_depth1_sr: bool = False,
    read_quals: Optional[dict[tuple[str, str], str]] = None,
) -> tuple[str, str, int]:
    """Run 2-pass sr polish (unfreezing final 30 bp of anchor) and splice cleanly."""
    polished_tail, polished_grs = _map_and_polish_2pass(
        anchor_for_grs,
        grs_seq,
        local_ill,
        "sr",
        min_depth=3,
        major_af=0.70,
        work_dir=work_dir,
        tag=tag,
        allow_depth1_sr=allow_depth1_sr,
        read_quals=read_quals,
    )
    if not polished_tail:
        return somatic_flank_seq, polished_grs, 0
    unfreeze_bp = min(len(anchor_for_grs), 30)
    if somatic_flank_seq:
        if len(somatic_flank_seq) >= unfreeze_bp:
            return somatic_flank_seq[:-unfreeze_bp] + polished_tail, polished_grs, 0
        overlap_on_contig = unfreeze_bp - len(somatic_flank_seq)
        return "", polished_tail + polished_grs, overlap_on_contig
    return "", polished_tail + polished_grs, unfreeze_bp


def _run_regime_b_for_end(
    end_info: dict[str, Any],
    contig_seq: str,
    ont_bam: Path,
    ill_bam: Optional[Path],
    work_dir: Path,
    polish_ont_only: bool = False,
    fallback_anchor_d: Optional[int] = None,
    log_odds: Optional[list[dict[str, float]]] = None,
) -> dict[str, Any]:
    """Run Regime B reconstruction for one end in retained_soma -> GRS orientation."""
    end_lbl = end_info["end_label"]
    contig = end_info["contig"]
    clen = len(contig_seq)
    tip = end_info["distal_tip"]

    center_d = fallback_anchor_d if fallback_anchor_d is not None else 0
    scan_data = _scan_end_reads_for_recon(ont_bam, ill_bam, contig, clen, tip, center_d=center_d, half_window_bp=5000)
    ont_telo_peaks = cluster_clip_events(scan_data["ont_telo_events"], tol_bp=50)
    ill_telo_peaks = cluster_clip_events(scan_data["ill_telo_events"], tol_bp=15)

    telo_0_500 = sum(1 for e in scan_data["ont_telo_events"] if 0 <= e["d_clip"] <= 500) + sum(
        1 for e in scan_data["ill_telo_events"] if 0 <= e["d_clip"] <= 500
    )

    notes: list[str] = []
    extra_trim_d = 0
    anchor_d = 0
    two_pass_mode = False
    shifted_from_zero_depth = False
    two_pass_cands = scan_data["ont_nontelo_tip"]

    if fallback_anchor_d is not None:
        anchor_d = fallback_anchor_d
        extra_trim_d = fallback_anchor_d
    else:
        # Check inward TELO_CLIP peak (150 < peak_d <= 2000)
        inward_ont_peaks = [p for p in ont_telo_peaks if 150 < p["peak_d"] <= 2000]
        inward_ill_peaks = [p for p in ill_telo_peaks if 150 < p["peak_d"] <= 2000]
        best_inward_d = -1
        if inward_ont_peaks and inward_ont_peaks[0]["n_reads"] >= 3:
            best_inward_d = inward_ont_peaks[0]["peak_d"]
        elif inward_ill_peaks and inward_ill_peaks[0]["n_reads"] >= 5:
            best_inward_d = inward_ill_peaks[0]["peak_d"]

        if best_inward_d > 0 and telo_0_500 < 5:
            bpos_in = best_inward_d if tip == "START" else clen - best_inward_d
            n_ont_span = (
                sum(
                    1
                    for rs, ct in scan_data["ont_span_alns"]
                    if is_collinear_span_across_break(ct, rs, bpos_in, flank_bp=100)
                )
                if best_inward_d >= 100
                else 0
            )
            n_ill_span = sum(1 for d0, d1 in scan_data["ill_spans"] if d0 <= best_inward_d - 15 and d1 >= best_inward_d + 15)
            asm_pwm_sc = (
                best_pwm_score_near_break(build_501bp_break_window(contig_seq, tip, best_inward_d), log_odds, max_offset=50)
                if log_odds is not None
                else None
            )
            if (n_ont_span >= 1 or n_ill_span >= 3) and (asm_pwm_sc is None or asm_pwm_sc >= 12.0):
                return {
                    "end_label": end_lbl,
                    "recon_tier": "RECOVERED_IN_TRIMMED_ASM",
                    "extra_trim_d": 0,
                    "grs_tail_oriented": "",
                    "somatic_flank_added_bp": 0,
                    "grs_added_bp": 0,
                    "n_germ_ont_raw": 0,
                    "n_germ_ont_kept": 0,
                    "n_germ_ont_rejected": 0,
                    "n_germ_ill_recruited": 0,
                    "notes": f"RECOVERED_IN_TRIMMED_ASM(peak_d={best_inward_d},ont_span={n_ont_span},ill_span={n_ill_span})",
                }
            if (n_ont_span >= 1 or n_ill_span >= 3) and asm_pwm_sc is not None and asm_pwm_sc < 12.0:
                notes.append(f"CHIMERIC_RECOVERED_BYPASSED(asm_sc={asm_pwm_sc:.2f})")
            anchor_d = best_inward_d
            extra_trim_d = best_inward_d
            notes.append(f"TRIMMED_INWARD_ARTIFACT({best_inward_d}bp)")
        elif telo_0_500 < 5 and len(scan_data["ont_nontelo_tip"]) >= 3:
            two_pass_mode = True
            anchor_d = 0
        else:
            # Fix 6C: check zero-depth post-trim artifact shift (d_clip in [200..5000])
            shifted = False
            if telo_0_500 < 5 and len(scan_data["ont_nontelo_tip"]) < 3:
                zd_events = [c for c in scan_data["ont_candidates_raw"] if 200 <= c["d_clip"] <= 5000]
                zd_peaks = cluster_clip_events(zd_events, tol_bp=50)
                if zd_peaks and zd_peaks[0]["n_reads"] >= 5:
                    peak_d = zd_peaks[0]["peak_d"]
                    n_span_peak = sum(
                        1 for d0, d1 in scan_data["ont_spans"] if d0 <= peak_d - 200 and d1 >= peak_d + 200
                    )
                    if n_span_peak < 3:
                        anchor_d = peak_d
                        extra_trim_d = peak_d
                        shifted = True
                        shifted_from_zero_depth = True
                        notes.append(f"TRIMMED_ZERO_DEPTH_ARTIFACT({peak_d}bp)")
                        telo_at_anc = sum(
                            1 for e in scan_data["ont_telo_events"] if abs(e["d_clip"] - anchor_d) <= 250
                        ) + sum(1 for e in scan_data["ill_telo_events"] if abs(e["d_clip"] - anchor_d) <= 250)
                        nontelo_at_anc = [
                            c
                            for c in scan_data["ont_candidates_raw"]
                            if not c.get("telo_hit") and abs(c["d_clip"] - anchor_d) <= 200
                        ]
                        if telo_at_anc < 5 and len(nontelo_at_anc) >= 3:
                            two_pass_mode = True
                            two_pass_cands = nontelo_at_anc

            if not shifted:
                tip_ont_peaks = [p for p in ont_telo_peaks if p["peak_d"] <= 150]
                tip_ill_peaks = [p for p in ill_telo_peaks if p["peak_d"] <= 150]
                if tip_ont_peaks:
                    anchor_d = tip_ont_peaks[0]["peak_d"]
                elif tip_ill_peaks:
                    anchor_d = tip_ill_peaks[0]["peak_d"]
                else:
                    anchor_d = 0
                if anchor_d > 0:
                    extra_trim_d = anchor_d

    # Recruit Illumina reads at anchor_d early so 15-mers can guide Jaccard singleton fallback (Fix 6A)
    ill_clips, ill_mates, local_ill = _recruit_illumina_reads(scan_data, clen, tip, anchor_d)
    n_ill_recruited = len(ill_clips) + len(ill_mates)
    ill_clips_seq = [c for _, c in ill_clips]
    ill_kmers: set[str] = set()
    for ic in ill_clips_seq:
        ill_kmers.update(kmer_set(ic, k=15))
    ill_quals = _build_oriented_ill_quals(scan_data, tip)

    # Retained somatic anchors in retained_soma -> GRS orientation
    if tip == "START":
        anchor_1000 = revcomp(contig_seq[anchor_d : min(clen, anchor_d + 1000)])
        flank_2kb = revcomp(contig_seq[anchor_d : min(clen, anchor_d + 2000)])
    else:
        anc_end = clen - anchor_d
        anchor_1000 = contig_seq[max(0, anc_end - 1000) : anc_end]
        flank_2kb = contig_seq[max(0, anc_end - 2000) : anc_end]

    # Two-pass somatic-flank extension when TRUNCATED_BEFORE_BREAK
    somatic_flank_seq = ""
    used_standard_recon = not two_pass_mode
    if two_pass_mode:
        # Pass 1: find first internal (TTAGGC)n >=30 bp on oriented non-telo clips at anchor_d
        l_soma_hits: list[tuple[int, str]] = []
        all_tip_clips: list[str] = []
        for cand in two_pass_cands:
            ex = extract_oriented_clip_from_anchor(
                cand["query_seq"],
                cand["cigartuples"],
                cand["ref_start"],
                cand["ref_end"],
                clen,
                tip,
                anchor_d=anchor_d,
                max_anchor_tol=250,
            )
            if ex is None:
                continue
            _, clip_ori = ex
            rej, _ = is_chimeric_ont_clip(
                clip_ori, flank_2kb, contig, clen, tip, cand["read_strand"], cand["sa_records"], scan_data["contig_lens"]
            )
            if rej:
                continue
            all_tip_clips.append(clip_ori)
            t_tracts = scan_telomere_tracts(
                clip_ori, min_matched_bp=30, min_density=0.65, max_gap=18, allowed_strands=("+",)
            )
            if t_tracts:
                l_soma_hits.append((t_tracts[0]["start"], clip_ori))

        if l_soma_hits:
            med_l = int(round(statistics.median([x[0] for x in l_soma_hits])))
            consistent = [(pos, seq) for pos, seq in l_soma_hits if abs(pos - med_l) <= 500]
        else:
            med_l = 0
            consistent = []

        if len(consistent) >= 3 and med_l > 0:
            l_soma = int(round(statistics.median([pos for pos, _ in consistent])))
            flank_inputs = [anchor_1000 + seq[:pos] for pos, seq in consistent]
            germ_past: list[str] = []
            for seq in all_tip_clips:
                if len(seq) >= l_soma + 250:
                    post = seq[l_soma : l_soma + 150]
                    t_post = scan_telomere_tracts(
                        post, min_matched_bp=24, min_density=0.50, max_gap=18, allowed_strands=("+", "-")
                    )
                    dens = max(count_canonical_hex_bp(post, "+"), count_canonical_hex_bp(post, "-")) / len(post) if post else 1.0
                    if not t_post and dens < 0.35 and telomere_5mer_frac(post) < 0.40:
                        flank_inputs.append(anchor_1000 + seq[:l_soma])
                        germ_past.append(seq[l_soma:])

            if shifted_from_zero_depth and not germ_past:
                # L_soma was the distal germline telomere of already-reached GRS, not a missing somatic flank
                used_standard_recon = True
            else:
                cons_flank = run_abpoa_consensus(flank_inputs, work_dir, f"{end_lbl}_soma_flank")
                somatic_flank_seq = extract_grs_from_anchored_consensus(cons_flank, anchor_1000)
                notes.append(f"TWO_PASS_SOMATIC_FLANK(L_soma={l_soma},n_soma={len(consistent)},n_germ={len(germ_past)})")
                if germ_past:
                    anchor_for_grs = (anchor_1000 + somatic_flank_seq)[-1000:]
                    kept_ont = germ_past
                    n_raw = len(all_tip_clips)
                    if len(kept_ont) >= 3:
                        k_idx, _ = cluster_reads_by_jaccard(
                            kept_ont,
                            ill_clips_oriented=ill_clips_seq,
                            anchor_250=anchor_for_grs[-250:],
                            log_odds=log_odds,
                        )
                        if len(k_idx) == 1:
                            notes.append("SINGLETON_FROM_UNCLUSTERED")
                        kept_ont = [kept_ont[i] for i in k_idx]
                    n_kept = len(kept_ont)
                    n_rej = max(0, n_raw - n_kept)
                else:
                    kept_ont = []
                    n_raw = len(all_tip_clips)
                    n_kept = 0
                    n_rej = n_raw
                    anchor_for_grs = anchor_1000
        elif shifted_from_zero_depth:
            used_standard_recon = True
        else:
            # Extend as far as consensus reaches and flag TRUNCATED_BEYOND_READ_REACH
            notes.append("TRUNCATED_BEYOND_READ_REACH")
            anchor_for_grs = anchor_1000
            if len(all_tip_clips) >= 3:
                k_idx, _ = cluster_reads_by_jaccard(
                    all_tip_clips,
                    ill_clips_oriented=ill_clips_seq,
                    anchor_250=anchor_for_grs[-250:],
                    log_odds=log_odds,
                )
                if len(k_idx) == 1:
                    notes.append("SINGLETON_FROM_UNCLUSTERED")
                kept_ont = [all_tip_clips[i] for i in k_idx]
            else:
                kept_ont = all_tip_clips
            n_raw = len(two_pass_cands)
            n_kept = len(kept_ont)
            n_rej = max(0, n_raw - n_kept)

    if used_standard_recon:
        anchor_for_grs = anchor_1000
        # Standard Regime B ONT recruitment + anti-chimera filter
        n_raw = 0
        surviving_clips: list[str] = []
        n_anti_chimera_rej = 0
        for cand in scan_data["ont_candidates_raw"]:
            ex = extract_oriented_clip_from_anchor(
                cand["query_seq"],
                cand["cigartuples"],
                cand["ref_start"],
                cand["ref_end"],
                clen,
                tip,
                anchor_d=anchor_d,
                max_anchor_tol=250,
            )
            if ex is None:
                continue
            _, clip_ori = ex
            if len(clip_ori) < 250:
                continue
            n_raw += 1
            rej, _ = is_chimeric_ont_clip(
                clip_ori,
                flank_2kb,
                contig,
                clen,
                tip,
                cand["read_strand"],
                cand["sa_records"],
                scan_data["contig_lens"],
            )
            if rej:
                n_anti_chimera_rej += 1
            else:
                surviving_clips.append(clip_ori)

        kept_idx, rej_idx = cluster_reads_by_jaccard(
            surviving_clips,
            min_jaccard=0.08,
            ill_clips_oriented=ill_clips_seq,
            anchor_250=anchor_for_grs[-250:],
            log_odds=log_odds,
        )
        if len(surviving_clips) >= 3 and len(kept_idx) == 1:
            notes.append("SINGLETON_FROM_UNCLUSTERED")
        kept_ont = [surviving_clips[i] for i in kept_idx]
        n_kept = len(kept_ont)
        n_rej = n_anti_chimera_rej + len(rej_idx)

    somatic_flank_orig = somatic_flank_seq
    unfreeze_trim_d = 0

    # Tiered consensus & polishing
    if n_kept >= 3:
        recon_tier = "TIER1_ABPOA_ONT_ILL"
        inputs_abpoa = [anchor_for_grs + c[:2500] for c in kept_ont]
        cons_full = run_abpoa_consensus(inputs_abpoa, work_dir, f"{end_lbl}_t1")
        grs_core = extract_grs_from_anchored_consensus(cons_full, anchor_for_grs)
        if not grs_core:
            grs_core = max(kept_ont, key=len)[:2500]

        def _has_dist_telo(c: str) -> int:
            return 1 if scan_telomere_tracts(c[max(0, len(c) - 1000) :], min_matched_bp=60, min_density=0.55, allowed_strands=("+",)) else 0

        guide = max(kept_ont, key=lambda c: (_has_dist_telo(c), len(c)))
        grs_raw = stitch_distal_tail(grs_core, guide) if len(guide) > 2500 else grs_core
        ont_reads_for_polish = [(f"ont_{i}", anchor_for_grs + c) for i, c in enumerate(kept_ont)]
        _, grs_ont_pol = _map_and_polish_2pass(
            anchor_for_grs, grs_raw, ont_reads_for_polish, "map-ont", min_depth=2, major_af=0.55, work_dir=work_dir, tag=f"{end_lbl}_ont"
        )
        if not polish_ont_only and local_ill:
            somatic_flank_seq, grs_final, unfreeze_trim_d = _apply_sr_polish_with_unfrozen_junction(
                anchor_for_grs,
                grs_ont_pol,
                local_ill,
                work_dir,
                f"{end_lbl}_ill",
                somatic_flank_seq,
                allow_depth1_sr=False,
                read_quals=ill_quals,
            )
        else:
            grs_final = grs_ont_pol
            if polish_ont_only or ill_bam is None:
                notes.append("ONT_ONLY_POLISH")
    elif 1 <= n_kept <= 2:
        recon_tier = "TIER2_LOW_ONT_ILL"
        if n_kept == 2:
            jacc = jaccard_15mer(kept_ont[0][:500], kept_ont[1][:500], k=15)
            if jacc < 0.08:
                notes.append("TWO_READ_DISCORDANCE")
                grs_raw = max(
                    kept_ont,
                    key=lambda c: _rank_candidate_clip(c, ill_kmers, anchor_for_grs[-250:], log_odds),
                )
            else:
                inputs_abpoa = [anchor_for_grs + c[:2500] for c in kept_ont]
                cons_full = run_abpoa_consensus(inputs_abpoa, work_dir, f"{end_lbl}_t2")
                grs_core = extract_grs_from_anchored_consensus(cons_full, anchor_for_grs) or max(kept_ont, key=len)[:2500]
                guide = max(kept_ont, key=len)
                grs_raw = stitch_distal_tail(grs_core, guide) if len(guide) > 2500 else grs_core
        else:
            grs_raw = kept_ont[0]

        if not polish_ont_only and local_ill:
            somatic_flank_seq, grs_final, unfreeze_trim_d = _apply_sr_polish_with_unfrozen_junction(
                anchor_for_grs,
                grs_raw,
                local_ill,
                work_dir,
                f"{end_lbl}_t2ill",
                somatic_flank_seq,
                allow_depth1_sr=True,
                read_quals=ill_quals,
            )
        else:
            grs_final = grs_raw
            if polish_ont_only or ill_bam is None:
                notes.append("ONT_ONLY_POLISH")
    elif len(ill_clips) >= 5 and not polish_ont_only:
        recon_tier = "TIER3_ILLUMINA_JUNCTION_ONLY"
        anchor_100 = anchor_for_grs[-100:]
        grs_raw = _extend_illumina_tier3(anchor_100, ill_clips, ill_mates, work_dir, end_lbl)
        if local_ill:
            somatic_flank_seq, grs_final, unfreeze_trim_d = _apply_sr_polish_with_unfrozen_junction(
                anchor_for_grs,
                grs_raw,
                local_ill,
                work_dir,
                f"{end_lbl}_t3ill",
                somatic_flank_seq,
                allow_depth1_sr=False,
                read_quals=ill_quals,
            )
        else:
            grs_final = grs_raw
    else:
        recon_tier = "NO_GERMLINE_READS"
        grs_final = ""
        if not somatic_flank_seq:
            extra_trim_d = 0

    # Fix A: Post-consensus telomere gate on grs_final[:150] / grs_final[:250]
    if _has_proximal_telomere_contamination(grs_final):
        notes.append("REJECTED_TELO_CONSENSUS")
        somatic_flank_seq = somatic_flank_orig
        unfreeze_trim_d = 0
        if recon_tier != "TIER3_ILLUMINA_JUNCTION_ONLY" and len(ill_clips) >= 5 and not polish_ont_only:
            anchor_100 = anchor_for_grs[-100:]
            t3_raw = _extend_illumina_tier3(anchor_100, ill_clips, ill_mates, work_dir, f"{end_lbl}_t3fb")
            if local_ill:
                somatic_flank_seq, t3_pol, unfreeze_trim_d = _apply_sr_polish_with_unfrozen_junction(
                    anchor_for_grs,
                    t3_raw,
                    local_ill,
                    work_dir,
                    f"{end_lbl}_t3fbill",
                    somatic_flank_seq,
                    allow_depth1_sr=False,
                    read_quals=ill_quals,
                )
            else:
                t3_pol = t3_raw
            if not _has_proximal_telomere_contamination(t3_pol):
                recon_tier = "TIER3_ILLUMINA_JUNCTION_ONLY"
                grs_final = t3_pol
            else:
                somatic_flank_seq = somatic_flank_orig
                unfreeze_trim_d = 0
                recon_tier = "NO_GERMLINE_READS"
                grs_final = ""
                if not somatic_flank_seq:
                    extra_trim_d = 0
        else:
            recon_tier = "NO_GERMLINE_READS"
            grs_final = ""
            if not somatic_flank_seq:
                extra_trim_d = 0

    extra_trim_d += unfreeze_trim_d
    full_tail = somatic_flank_seq + grs_final
    is_truncated = "TRUNCATED_BEYOND_READ_REACH" in notes or recon_tier == "NO_GERMLINE_READS"
    return {
        "end_label": end_lbl,
        "recon_tier": recon_tier,
        "extra_trim_d": extra_trim_d,
        "grs_tail_oriented": full_tail,
        "somatic_flank_added_bp": len(somatic_flank_seq),
        "grs_added_bp": 0 if is_truncated else len(grs_final),
        "n_germ_ont_raw": n_raw,
        "n_germ_ont_kept": n_kept,
        "n_germ_ont_rejected": n_rej,
        "n_germ_ill_recruited": n_ill_recruited,
        "notes": ";".join(notes) if notes else "-",
    }


def reconstruct_ends(
    sanitized_fasta: str | Path,
    trim_plan_path: str | Path,
    ont_bam: str | Path,
    illumina_bam: Optional[str | Path],
    out_verified_genome: str | Path,
    out_recon_meta: str | Path,
    work_dir: str | Path,
    polish_ont_only: bool = False,
    meme_path: Optional[str | Path] = None,
) -> dict[str, Any]:
    """Reconstruct GRS ends onto sanitized assembly and emit verified_genome.fa + recon_meta.json."""
    seqs = load_fasta(sanitized_fasta)
    with open(trim_plan_path, "rt", encoding="utf-8") as fh:
        plan = json.load(fh)

    wdir = Path(work_dir)
    wdir.mkdir(parents=True, exist_ok=True)
    ont_p = Path(ont_bam)
    ill_p = Path(illumina_bam) if illumina_bam else None
    log_odds = load_meme_log_odds(meme_path or DEFAULT_MEME_PATH)

    end_recon: dict[str, Any] = {}
    contig_edits: dict[str, dict[str, Any]] = defaultdict(
        lambda: {"left_trim": 0, "left_tail": "", "right_trim": 0, "right_tail": ""}
    )

    for end_lbl in ALL_ENDS:
        einfo = plan["ends"][end_lbl]
        ctg = einfo["contig"]
        regime = einfo["regime"]
        if ctg == "-" or ctg not in seqs:
            end_recon[end_lbl] = {
                **einfo,
                "recon_tier": "UNASSIGNED",
                "extra_trim_d": 0,
                "grs_tail_len": 0,
                "somatic_flank_added_bp": 0,
                "grs_added_bp": 0,
                "n_germ_ont_raw": 0,
                "n_germ_ont_kept": 0,
                "n_germ_ont_rejected": 0,
                "n_germ_ill_recruited": 0,
                "notes": "NO_CONTIG",
            }
            continue

        cseq = seqs[ctg]
        clen = len(cseq)
        tip = einfo["distal_tip"]

        if regime == "ALREADY_IN_ASM":
            ubrk = int(einfo["updated_break_d"])
            scan_data = _scan_end_reads_for_recon(
                ont_p, ill_p, ctg, clen, tip, center_d=ubrk, half_window_bp=2500
            )
            bpos = ubrk if tip == "START" else clen - ubrk
            n_ont_span = (
                sum(
                    1
                    for rs, ct in scan_data["ont_span_alns"]
                    if is_collinear_span_across_break(ct, rs, bpos, flank_bp=100)
                )
                if ubrk >= 100
                else 0
            )
            n_ill_span = sum(1 for d0, d1 in scan_data["ill_spans"] if d0 <= ubrk - 15 and d1 >= ubrk + 15)

            w501_asm = build_501bp_break_window(cseq, tip, ubrk)
            asm_pwm_sc = best_pwm_score_near_break(w501_asm, log_odds, max_offset=50) if log_odds is not None else None

            need_check = (n_ont_span == 0 and n_ill_span < 3) or (asm_pwm_sc is not None and asm_pwm_sc < 12.0)
            if need_check:
                regb = _run_regime_b_for_end(
                    einfo,
                    cseq,
                    ont_p,
                    ill_p,
                    wdir / end_lbl,
                    polish_ont_only=polish_ont_only,
                    fallback_anchor_d=ubrk,
                    log_odds=log_odds,
                )
                regb_ok = regb["recon_tier"] in (
                    "TIER1_ABPOA_ONT_ILL",
                    "TIER2_LOW_ONT_ILL",
                    "TIER3_ILLUMINA_JUNCTION_ONLY",
                ) and len(regb["grs_tail_oriented"]) > 0

                should_replace = False
                regb_pwm_sc = 0.0
                tail_ori = regb["grs_tail_oriented"]
                has_stub_telo = bool(
                    scan_telomere_tracts(
                        tail_ori[:500],
                        min_matched_bp=60,
                        min_density=0.55,
                        max_gap=24,
                        allowed_strands=("+", "-"),
                    )
                    and not (
                        len(tail_ori) >= 1500
                        and not scan_telomere_tracts(
                            tail_ori[:400],
                            min_matched_bp=60,
                            min_density=0.55,
                            max_gap=24,
                            allowed_strands=("+", "-"),
                        )
                    )
                )
                if regb_ok and not _has_proximal_telomere_contamination(tail_ori) and not has_stub_telo:
                    if log_odds is not None:
                        et = int(regb["extra_trim_d"])
                        if tip == "START":
                            anc_250_raw = revcomp(cseq[et : min(clen, et + 250)])
                        else:
                            anc_250_raw = cseq[max(0, clen - et - 250) : clen - et]
                        anc_250 = ("N" * max(0, 250 - len(anc_250_raw))) + anc_250_raw[-250:]
                        grs_251_raw = regb["grs_tail_oriented"][:251]
                        grs_251 = grs_251_raw + ("N" * max(0, 251 - len(grs_251_raw)))
                        regb_pwm_sc = best_pwm_score_near_break(anc_250 + grs_251, log_odds, max_offset=50)
                        if regb_pwm_sc >= 15.0:
                            should_replace = True
                    elif n_ont_span == 0 and n_ill_span == 0:
                        should_replace = True

                if should_replace:
                    asm_sc_s = f"{asm_pwm_sc:.2f}" if asm_pwm_sc is not None else "NA"
                    note_str = (
                        f"CHIMERIC_ASM_REPAIRED_BY_REGIME_B(asm_sc={asm_sc_s},regb_sc={regb_pwm_sc:.2f};{regb['notes']})"
                    )
                    end_recon[end_lbl] = {
                        **einfo,
                        "regime": f"ALREADY_IN_ASM->{regb['recon_tier']}",
                        "recon_tier": regb["recon_tier"],
                        "extra_trim_d": regb["extra_trim_d"],
                        "grs_tail_len": len(regb["grs_tail_oriented"]),
                        "somatic_flank_added_bp": regb["somatic_flank_added_bp"],
                        "grs_added_bp": regb["grs_added_bp"],
                        "n_germ_ont_raw": regb["n_germ_ont_raw"],
                        "n_germ_ont_kept": regb["n_germ_ont_kept"],
                        "n_germ_ont_rejected": regb["n_germ_ont_rejected"],
                        "n_germ_ill_recruited": regb["n_germ_ill_recruited"],
                        "notes": note_str,
                    }
                    if tip == "START":
                        contig_edits[ctg]["left_trim"] = regb["extra_trim_d"]
                        contig_edits[ctg]["left_tail"] = revcomp(regb["grs_tail_oriented"])
                    else:
                        contig_edits[ctg]["right_trim"] = regb["extra_trim_d"]
                        contig_edits[ctg]["right_tail"] = regb["grs_tail_oriented"]
                else:
                    asm_sc_s = f"{asm_pwm_sc:.2f}" if asm_pwm_sc is not None else "NA"
                    end_recon[end_lbl] = {
                        **einfo,
                        "recon_tier": "ALREADY_IN_ASM",
                        "extra_trim_d": 0,
                        "grs_tail_len": 0,
                        "somatic_flank_added_bp": 0,
                        "grs_added_bp": ubrk,
                        "n_germ_ont_raw": regb["n_germ_ont_raw"],
                        "n_germ_ont_kept": regb["n_germ_ont_kept"],
                        "n_germ_ont_rejected": regb["n_germ_ont_rejected"],
                        "n_germ_ill_recruited": regb["n_germ_ill_recruited"],
                        "notes": f"LOW_SPAN_OR_SCORE_CHECKED(ont_span={n_ont_span},ill_span={n_ill_span},asm_sc={asm_sc_s},regB={regb['recon_tier']})",
                    }
            else:
                end_recon[end_lbl] = {
                    **einfo,
                    "recon_tier": "ALREADY_IN_ASM",
                    "extra_trim_d": 0,
                    "grs_tail_len": 0,
                    "somatic_flank_added_bp": 0,
                    "grs_added_bp": ubrk,
                    "n_germ_ont_raw": 0,
                    "n_germ_ont_kept": 0,
                    "n_germ_ont_rejected": 0,
                    "n_germ_ill_recruited": 0,
                    "notes": "-",
                }
        else:
            regb = _run_regime_b_for_end(
                einfo,
                cseq,
                ont_p,
                ill_p,
                wdir / end_lbl,
                polish_ont_only=polish_ont_only,
                log_odds=log_odds,
            )
            end_recon[end_lbl] = {
                **einfo,
                "recon_tier": regb["recon_tier"],
                "extra_trim_d": regb["extra_trim_d"],
                "grs_tail_len": len(regb["grs_tail_oriented"]),
                "somatic_flank_added_bp": regb["somatic_flank_added_bp"],
                "grs_added_bp": regb["grs_added_bp"],
                "n_germ_ont_raw": regb["n_germ_ont_raw"],
                "n_germ_ont_kept": regb["n_germ_ont_kept"],
                "n_germ_ont_rejected": regb["n_germ_ont_rejected"],
                "n_germ_ill_recruited": regb["n_germ_ill_recruited"],
                "notes": regb["notes"],
            }
            if regb["grs_tail_oriented"]:
                if tip == "START":
                    contig_edits[ctg]["left_trim"] = regb["extra_trim_d"]
                    contig_edits[ctg]["left_tail"] = revcomp(regb["grs_tail_oriented"])
                else:
                    contig_edits[ctg]["right_trim"] = regb["extra_trim_d"]
                    contig_edits[ctg]["right_tail"] = regb["grs_tail_oriented"]

    verified_seqs: dict[str, str] = {}
    for ctg, seq in seqs.items():
        if ctg in contig_edits:
            ed = contig_edits[ctg]
            lt = ed["left_trim"]
            rt = ed["right_trim"]
            core = seq[lt : len(seq) - rt] if (lt > 0 or rt > 0) else seq
            verified_seqs[ctg] = ed["left_tail"] + core + ed["right_tail"]
        else:
            verified_seqs[ctg] = seq

    for einfo in end_recon.values():
        ctg = einfo["contig"]
        if ctg in verified_seqs:
            einfo["verified_contig_len"] = len(verified_seqs[ctg])

    write_fasta(out_verified_genome, verified_seqs)
    meta = {
        "isolate_id": plan["isolate_id"],
        "assembly_id": plan["assembly_id"],
        "ends": end_recon,
    }
    with open(out_recon_meta, "wt", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)
    return meta


def cmd_reconstruct_ends(args: argparse.Namespace) -> None:
    reconstruct_ends(
        sanitized_fasta=args.sanitized_fasta,
        trim_plan_path=args.trim_plan,
        ont_bam=args.ont_bam,
        illumina_bam=args.illumina_bam,
        out_verified_genome=args.out_verified_genome,
        out_recon_meta=args.out_recon_meta,
        work_dir=args.work_dir,
        polish_ont_only=args.polish_ont_only,
        meme_path=args.meme_file,
    )


# ---------------------------------------------------------------------------
# Subcommand (e): verify-ends
# ---------------------------------------------------------------------------

def build_501bp_break_window(seq: str, distal_tip: str, break_d: int) -> str:
    """Extract 501 bp window centered at break_d (1-based pos 251 = first base of GRS) in retained->GRS orientation."""
    clen = len(seq)
    d_center = max(0, break_d)
    if distal_tip == "END":
        b = clen - d_center
        left_raw = seq[max(0, b - 250) : b]
        right_raw = seq[b : min(clen, b + 251)]
    else:
        b = d_center
        left_raw = revcomp(seq[b : min(clen, b + 250)])
        right_raw = revcomp(seq[max(0, b - 251) : b])
    left_250 = ("N" * max(0, 250 - len(left_raw))) + left_raw[-250:]
    right_251 = right_raw[:251] + ("N" * max(0, 251 - len(right_raw)))
    return left_250 + right_251


def _scan_verified_bam(
    bam_path: Optional[Path],
    contig_lens: dict[str, int],
    end_specs_by_contig: dict[str, list[dict[str, Any]]],
    mapq_bins: int,
    mapq_clip_span: int,
    bin_bp: int,
    window_bp: int,
    is_ont: bool,
) -> dict[str, Any]:
    """Single-pass scan of verified_genome BAM for bins, TELO_CLIP events, and spans."""
    contig_filt: dict[str, list[float]] = {}
    end_data: dict[str, dict[str, Any]] = {}
    if not bam_path:
        return {"contig_filt": contig_filt, "ends": end_data}

    import pysam

    min_telo_clip = 30 if is_ont else 15

    for elist in end_specs_by_contig.values():
        for spec in elist:
            w = min(spec["contig_len"], window_bp)
            nb = math.ceil(w / bin_bp)
            end_data[spec["end_label"]] = {
                "W": w,
                "cov_filt": [0.0] * nb,
                "diff_filt": [0.0] * (nb + 1),
                "telo_events": [],
                "span_intervals": [],
                "span_alns": [],
            }

    with pysam.AlignmentFile(str(bam_path), "rb") as sam:
        bam_refs = set(sam.references)
        for ctg, clen in contig_lens.items():
            nb_ctg = math.ceil(clen / bin_bp)
            cov_f = [0.0] * nb_ctg
            diff_f = [0.0] * (nb_ctg + 1)
            specs = end_specs_by_contig.get(ctg, [])
            if ctg in bam_refs:
                for read in sam.fetch(ctg):
                    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                        continue
                    rs = read.reference_start
                    re_pos = read.reference_end
                    if rs < 0 or re_pos is None or re_pos <= rs:
                        continue
                    re_clamped = min(re_pos, clen)
                    mq = read.mapping_quality
                    if mq >= mapq_bins:
                        add_span_to_bins(cov_f, diff_f, rs, re_clamped, bin_bp)
                    for spec in specs:
                        elbl = spec["end_label"]
                        ed = end_data[elbl]
                        w = ed["W"]
                        tip = spec["distal_tip"]
                        if tip == "START":
                            if rs >= w:
                                continue
                            d0 = rs
                            d1 = min(re_clamped, w)
                        else:
                            if re_clamped <= clen - w:
                                continue
                            d0 = max(0, clen - re_clamped)
                            d1 = clen - max(rs, clen - w)
                        if d1 > d0 and mq >= mapq_bins:
                            add_span_to_bins(ed["cov_filt"], ed["diff_filt"], d0, d1, bin_bp)
                        if mq >= mapq_clip_span:
                            if tip == "START":
                                d0_full, d1_full = rs, re_pos
                            else:
                                d0_full, d1_full = clen - re_pos, clen - rs
                            ed["span_intervals"].append((d0_full, d1_full))
                            ct = read.cigartuples
                            if is_ont and ct:
                                ed["span_alns"].append((rs, ct))
                            qseq = read.query_sequence
                            sliced = extract_distal_clip_slices(qseq, ct, rs, re_pos, clen, tip) if (qseq and ct) else None
                            if sliced is not None:
                                d_clip, clip_len, prox, adj, _ = sliced
                                if 0 <= d_clip < w and clip_len >= min_telo_clip:
                                    c_strand = "-" if tip == "START" else "+"
                                    if is_telo_clip(prox, adj, c_strand):
                                        ed["telo_events"].append({"d_clip": d_clip, "clip_len": clip_len})
            contig_filt[ctg] = finalize_bins(cov_f, diff_f, bin_bp, clen)
            for spec in specs:
                ed = end_data[spec["end_label"]]
                ed["bins_filt"] = finalize_bins(ed["cov_filt"], ed["diff_filt"], bin_bp, ed["W"])
                del ed["cov_filt"], ed["diff_filt"]

    return {"contig_filt": contig_filt, "ends": end_data}


def verify_ends(
    verified_genome: str | Path,
    recon_meta_path: str | Path,
    ont_bam: str | Path,
    illumina_bam: Optional[str | Path],
    replicate_illumina_bam: Optional[str | Path],
    out_dir: str | Path,
    target_id: str,
    bin_bp: int = 250,
    window_bp: int = 200_000,
) -> dict[str, Any]:
    """Perform blinded verification on verified_genome.fa and write windows, ends FA, and profiles JSON."""
    out_p = Path(out_dir)
    out_p.mkdir(parents=True, exist_ok=True)

    seqs = load_fasta(verified_genome)
    contig_lens = {k: len(v) for k, v in seqs.items()}
    with open(recon_meta_path, "rt", encoding="utf-8") as fh:
        recon_meta = json.load(fh)

    end_specs_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for end_lbl in ALL_ENDS:
        einfo = recon_meta["ends"][end_lbl]
        ctg = einfo["contig"]
        if ctg != "-" and ctg in contig_lens:
            end_specs_by_contig[ctg].append(
                {
                    "end_label": end_lbl,
                    "contig": ctg,
                    "contig_len": contig_lens[ctg],
                    "distal_tip": einfo["distal_tip"],
                }
            )

    ont_scan = _scan_verified_bam(
        Path(ont_bam), contig_lens, end_specs_by_contig, mapq_bins=10, mapq_clip_span=10, bin_bp=bin_bp, window_bp=window_bp, is_ont=True
    )
    ill_scan = (
        _scan_verified_bam(
            Path(illumina_bam), contig_lens, end_specs_by_contig, mapq_bins=20, mapq_clip_span=10, bin_bp=bin_bp, window_bp=window_bp, is_ont=False
        )
        if illumina_bam
        else None
    )
    rep_scan = (
        _scan_verified_bam(
            Path(replicate_illumina_bam), contig_lens, end_specs_by_contig, mapq_bins=20, mapq_clip_span=10, bin_bp=bin_bp, window_bp=window_bp, is_ont=False
        )
        if replicate_illumina_bam
        else None
    )

    gmed_ont = compute_genome_median(ont_scan["contig_filt"], contig_lens)
    gmed_ill = compute_genome_median(ill_scan["contig_filt"], contig_lens) if ill_scan else 0.0

    windows_501: dict[str, str] = {}
    verified_ends_fa: dict[str, str] = {}
    ends_payload: dict[str, Any] = {}

    for end_lbl in ALL_ENDS:
        einfo = recon_meta["ends"][end_lbl]
        ctg = einfo["contig"]
        tip = einfo["distal_tip"]
        clen = contig_lens.get(ctg, 0)

        if ctg == "-" or clen == 0 or end_lbl not in ont_scan["ends"]:
            windows_501[f"{target_id}__{end_lbl}"] = "N" * 501
            verified_ends_fa[f"{target_id}__{end_lbl}"] = "N" * 100
            ends_payload[end_lbl] = {
                "target_id": target_id,
                "isolate_id": recon_meta["isolate_id"],
                "assembly_id": recon_meta["assembly_id"],
                "end_label": end_lbl,
                "contig": ctg,
                "distal_tip": tip,
                "orig_diag_class": einfo["orig_diag_class"],
                "regime": einfo["regime"],
                "trim_d": einfo["trim_d"],
                "recon_tier": einfo["recon_tier"],
                "n_germ_ont_raw": einfo["n_germ_ont_raw"],
                "n_germ_ont_kept": einfo["n_germ_ont_kept"],
                "n_germ_ont_rejected": einfo["n_germ_ont_rejected"],
                "n_germ_ill_recruited": einfo["n_germ_ill_recruited"],
                "verified_break_d": -1,
                "verified_break_source": "-",
                "ver_ont_telo_clips": 0,
                "ver_ill_telo_clips": 0,
                "ver_ont_spanning": 0,
                "ver_ill_spanning": 0,
                "ver_inward_ont_rel": -1.0,
                "ver_outward_ont_rel": -1.0,
                "ver_inward_ill_rel": -1.0,
                "ver_outward_ill_rel": -1.0,
                "grs_assembled_bp": 0,
                "distal_germline_telo_bp": 0,
                "trapped_telo_near_break_bp": 0,
                "cbm_found": False,
                "cbm_offset_bp": "NA",
                "cbm_strand_vs_grs": "-",
                "cbm_score": "NA",
                "cbm_pvalue": "NA",
                "cbm_qvalue": "NA",
                "cbm_seq": "-",
                "cbm_start_501": 0,
                "cbm_stop_501": 0,
                "cbm_ill_min_depth": -1,
                "cbm_ill_mean_depth": -1.0,
                "cbm_ill_max_alt_frac": "NA",
                "replicate_ill_telo_clips": -1,
                "replicate_ill_spanning": -1,
                "replicate_cbm_min_depth": -1,
                "replicate_cbm_max_alt_frac": "NA",
                "grade": "NEEDS_INSPECTION",
                "notes": einfo.get("notes", "-"),
                "contig_len": 0,
                "window_bp": 0,
                "ont_rel_bins": [],
                "ill_rel_bins": [],
                "telo_tracts_in_window": [],
                "ont_telo_peaks": [],
                "ill_telo_peaks": [],
            }
            continue

        cseq = seqs[ctg]
        canon_strand = "-" if tip == "START" else "+"
        tracts_d = _to_tracts_d(scan_telomere_tracts(cseq), clen, tip, window_bp=window_bp)

        # Distal germline telomere at d <= 500 (chained within 500 bp)
        term_end_d = 0
        for t in tracts_d:
            if t["strand"] == canon_strand and t["d_start"] <= max(500, term_end_d + 500):
                term_end_d = max(term_end_d, t["d_end"])

        ont_ed = ont_scan["ends"][end_lbl]
        ill_ed = ill_scan["ends"].get(end_lbl) if ill_scan else None
        rep_ed = rep_scan["ends"].get(end_lbl) if rep_scan else None
        w = ont_ed["W"]

        ont_rel = [round(x / gmed_ont, 3) if gmed_ont > 0 else 0.0 for x in ont_ed["bins_filt"]]
        ill_rel = (
            [round(x / gmed_ill, 3) if gmed_ill > 0 else 0.0 for x in ill_ed["bins_filt"]]
            if (ill_ed and gmed_ill > 0)
            else []
        )

        ont_peaks = cluster_clip_events(ont_ed["telo_events"], tol_bp=50)
        ill_peaks = cluster_clip_events(ill_ed["telo_events"], tol_bp=15) if ill_ed else []

        # Blinded break mode detection from TELO_CLIP peaks
        cand_peaks: list[tuple[int, int]] = []
        for p in ont_peaks:
            ill_m = sum(ip["n_reads"] for ip in ill_peaks if abs(ip["peak_d"] - p["peak_d"]) <= 50)
            cand_peaks.append((p["n_reads"] + ill_m, p["peak_d"]))
        for ip in ill_peaks:
            if not any(abs(d - ip["peak_d"]) <= 50 for _, d in cand_peaks):
                cand_peaks.append((ip["n_reads"], ip["peak_d"]))
        cand_peaks.sort(key=lambda x: (-x[0], x[1]))

        masked_bins = {
            b for t in tracts_d for b in range(t["d_start"] // bin_bp, math.ceil(t["d_end"] / bin_bp))
        }

        if cand_peaks:
            ver_break_d = cand_peaks[0][1]
            ver_ont_clips = sum(1 for e in ont_ed["telo_events"] if abs(e["d_clip"] - ver_break_d) <= 50)
            ver_ill_clips = (
                sum(1 for e in ill_ed["telo_events"] if abs(e["d_clip"] - ver_break_d) <= 50) if ill_ed else 0
            )
            in_ont = window_median(ont_rel, ver_break_d + bin_bp, min(w, ver_break_d + 10_250), bin_bp, masked_bins)
            out_ont = (
                window_median(ont_rel, max(0, ver_break_d - 5000), ver_break_d, bin_bp, masked_bins, allow_masked_fallback=True)
                if ver_break_d > 0
                else -1.0
            )
            in_ill = (
                window_median(ill_rel, ver_break_d + bin_bp, min(w, ver_break_d + 10_250), bin_bp, masked_bins)
                if ill_rel
                else -1.0
            )
            out_ill = (
                window_median(ill_rel, max(0, ver_break_d - 5000), ver_break_d, bin_bp, masked_bins, allow_masked_fallback=True)
                if (ill_rel and ver_break_d > 0)
                else -1.0
            )
            drop_ont = ver_break_d > 0 and in_ont >= 0.45 and out_ont <= 0.35 and (out_ont / in_ont) <= 0.45
            drop_ill = bool(ill_rel) and ver_break_d > 0 and in_ill >= 0.45 and out_ill <= 0.35 and (out_ill / in_ill) <= 0.45
            if ver_break_d == 0:
                ver_break_source = "TELO_CLIP_AT_TIP"
            elif drop_ont or drop_ill:
                ver_break_source = "TELO_CLIP+COV_DROP"
            else:
                ver_break_source = "TELO_CLIP_ONLY"
        else:
            ver_break_d = -1
            ver_break_source = "-"
            ver_ont_clips = 0
            ver_ill_clips = 0
            in_ont = window_median(ont_rel, 0, min(w, 10_000), bin_bp, masked_bins)
            out_ont = -1.0
            in_ill = window_median(ill_rel, 0, min(w, 10_000), bin_bp, masked_bins) if ill_rel else -1.0
            out_ill = -1.0

        if ver_break_d >= 100:
            bpos_ver = ver_break_d if tip == "START" else clen - ver_break_d
            ver_ont_span = sum(
                1
                for rs, ct in ont_ed["span_alns"]
                if is_collinear_span_across_break(ct, rs, bpos_ver, flank_bp=100)
            )
        else:
            ver_ont_span = 0
        ver_ill_span = (
            sum(1 for d0, d1 in ill_ed["span_intervals"] if d0 <= ver_break_d - 15 and d1 >= ver_break_d + 15)
            if (ill_ed and ver_break_d >= 15)
            else 0
        )

        if rep_ed and ver_break_d >= 0:
            rep_ill_clips = sum(1 for e in rep_ed["telo_events"] if abs(e["d_clip"] - ver_break_d) <= 50)
            rep_ill_span = (
                sum(1 for d0, d1 in rep_ed["span_intervals"] if d0 <= ver_break_d - 15 and d1 >= ver_break_d + 15)
                if ver_break_d >= 15
                else 0
            )
        else:
            rep_ill_clips = -1
            rep_ill_span = -1

        trapped_bp = 0
        if ver_break_d >= 0:
            for t in tracts_d:
                if t["tract_len"] >= 24 and t["d_start"] <= ver_break_d + 150 and t["d_end"] >= ver_break_d - 150:
                    trapped_bp += t["tract_len"]

        scaffold_join = einfo.get("synteny_scaffold")
        grs_assembled_bp = max(0, ver_break_d)
        if scaffold_join:
            gap_in_grs = min(scaffold_join["estimated_gap_bp"], max(0, ver_break_d - scaffold_join["gap_distal_d"]))
            grs_assembled_bp -= gap_in_grs

        windows_501[f"{target_id}__{end_lbl}"] = build_501bp_break_window(cseq, tip, ver_break_d)
        end_span = min(clen, max(ver_break_d, 0) + 50_000)
        end_slice = cseq[max(0, clen - end_span) : clen] if tip == "END" else revcomp(cseq[:end_span])
        verified_ends_fa[f"{target_id}__{end_lbl}"] = end_slice

        ends_payload[end_lbl] = {
            "target_id": target_id,
            "isolate_id": recon_meta["isolate_id"],
            "assembly_id": recon_meta["assembly_id"],
            "end_label": end_lbl,
            "contig": ctg,
            "distal_tip": tip,
            "orig_diag_class": einfo["orig_diag_class"],
            "regime": einfo["regime"],
            "trim_d": einfo["trim_d"],
            "recon_tier": einfo["recon_tier"],
            "n_germ_ont_raw": einfo["n_germ_ont_raw"],
            "n_germ_ont_kept": einfo["n_germ_ont_kept"],
            "n_germ_ont_rejected": einfo["n_germ_ont_rejected"],
            "n_germ_ill_recruited": einfo["n_germ_ill_recruited"],
            "verified_break_d": ver_break_d,
            "verified_break_source": ver_break_source,
            "ver_ont_telo_clips": ver_ont_clips,
            "ver_ill_telo_clips": ver_ill_clips,
            "ver_ont_spanning": ver_ont_span,
            "ver_ill_spanning": ver_ill_span,
            "ver_inward_ont_rel": round(in_ont, 3) if in_ont >= 0 else -1.0,
            "ver_outward_ont_rel": round(out_ont, 3) if out_ont >= 0 else -1.0,
            "ver_inward_ill_rel": round(in_ill, 3) if in_ill >= 0 else -1.0,
            "ver_outward_ill_rel": round(out_ill, 3) if out_ill >= 0 else -1.0,
            "grs_assembled_bp": grs_assembled_bp,
            "distal_germline_telo_bp": term_end_d,
            "trapped_telo_near_break_bp": trapped_bp,
            "cbm_found": False,
            "cbm_offset_bp": "NA",
            "cbm_strand_vs_grs": "-",
            "cbm_score": "NA",
            "cbm_pvalue": "NA",
            "cbm_qvalue": "NA",
            "cbm_seq": "-",
            "cbm_start_501": 0,
            "cbm_stop_501": 0,
            "cbm_ill_min_depth": -1,
            "cbm_ill_mean_depth": -1.0,
            "cbm_ill_max_alt_frac": "NA",
            "replicate_ill_telo_clips": rep_ill_clips,
            "replicate_ill_spanning": rep_ill_span,
            "replicate_cbm_min_depth": -1,
            "replicate_cbm_max_alt_frac": "NA",
            "grade": "NEEDS_INSPECTION",
            "notes": einfo.get("notes", "-"),
            "contig_len": clen,
            "synteny_scaffold": scaffold_join,
            "window_bp": w,
            "ont_rel_bins": ont_rel,
            "ill_rel_bins": ill_rel,
            "telo_tracts_in_window": [
                {
                    "d_start": t["d_start"],
                    "d_end": t["d_end"],
                    "strand": t["strand"],
                    "tract_len": t["tract_len"],
                }
                for t in tracts_d
            ],
            "ont_telo_peaks": [{"peak_d": p["peak_d"], "n_reads": p["n_reads"]} for p in ont_peaks[:10]],
            "ill_telo_peaks": [{"peak_d": p["peak_d"], "n_reads": p["n_reads"]} for p in ill_peaks[:10]],
        }

    write_fasta(out_p / f"{target_id}.break_windows_501bp.fa", windows_501)
    write_fasta(out_p / f"{target_id}.verified_ends.fa", verified_ends_fa)
    payload = {
        "target_id": target_id,
        "isolate_id": recon_meta["isolate_id"],
        "assembly_id": recon_meta["assembly_id"],
        "genome_median_ont_depth": round(gmed_ont, 2),
        "genome_median_ill_depth": round(gmed_ill, 2),
        "bin_bp": bin_bp,
        "ends": ends_payload,
    }
    with gzip.open(out_p / f"{target_id}.verified_profiles.json.gz", "wt", encoding="utf-8") as fh:
        json.dump(payload, fh)
    return payload


def cmd_verify_ends(args: argparse.Namespace) -> None:
    verify_ends(
        verified_genome=args.verified_genome,
        recon_meta_path=args.recon_meta,
        ont_bam=args.ont_bam,
        illumina_bam=args.illumina_bam,
        replicate_illumina_bam=args.replicate_illumina_bam,
        out_dir=args.out_dir,
        target_id=args.target_id,
        bin_bp=args.bin_bp,
        window_bp=args.window_bp,
    )


# ---------------------------------------------------------------------------
# Subcommand (f): finalize-cbms
# ---------------------------------------------------------------------------

def parse_fimo_hits(fimo_tsv: str | Path) -> dict[str, list[dict[str, Any]]]:
    """Parse FIMO --text TSV output keyed by sequence_name."""
    hits_by_seq: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with open_text(fimo_tsv) as fh:
        header: Optional[list[str]] = None
        for line in fh:
            raw = line.rstrip("\n")
            if not raw.strip() or raw.startswith("#"):
                continue
            cols = raw.split("\t")
            if header is None and cols[0] == "motif_id":
                header = cols
                continue
            if header is None:
                continue
            while len(cols) < len(header):
                cols.append("")
            rec = dict(zip(header, cols))
            seq_name = rec.get("sequence_name", "")
            if not seq_name:
                continue
            start_1 = int(rec["start"])
            stop_1 = int(rec["stop"])
            score = float(rec["score"])
            pval = float(rec["p-value"])
            qval_s = rec.get("q-value", "").strip()
            qval: Any = float(qval_s) if qval_s else "NA"
            hits_by_seq[seq_name].append(
                {
                    "start": start_1,
                    "stop": stop_1,
                    "strand": rec["strand"],
                    "score": score,
                    "pvalue": pval,
                    "qvalue": qval,
                    "matched_sequence": rec["matched_sequence"].upper(),
                }
            )
    return hits_by_seq


def select_best_fimo_hit(hits: list[dict[str, Any]]) -> tuple[Optional[dict[str, Any]], bool]:
    """Select best non-telomere-decoy FIMO hit preferring <=100 bp from center 251, else <=250 bp."""
    clean_hits = [h for h in hits if telomere_5mer_frac(h.get("matched_sequence", "")) < 0.65]
    if not clean_hits:
        return None, False
    within_100 = [h for h in clean_hits if abs(((h["start"] + h["stop"]) / 2.0) - 251.0) <= 100.0]
    if within_100:
        best = min(within_100, key=lambda h: (h["pvalue"], -h["score"]))
        return best, False
    best = min(clean_hits, key=lambda h: (h["pvalue"], -h["score"]))
    return best, True


def compute_cbm_interval_illumina_metrics(
    bam_path: Path,
    contig: str,
    contig_len: int,
    distal_tip: str,
    verified_break_d: int,
    start_501: int,
    stop_501: int,
    ref_seq: Optional[str] = None,
) -> tuple[int, float, Any]:
    """Compute (min_depth, mean_depth, max_alt_frac_or_NA) over the CBM interval.

    Prefers strictly germline-spanning non-telomeric reads crossing >=10 bp into GRS when
    >=3 such reads cover the CBM interval; otherwise falls back to tightened filtered pileup
    (min_clip_bp=3, excluding reads terminating inside [b-8, b+8]).
    """
    import pysam

    start_0 = start_501 - 1
    stop_0 = stop_501
    if distal_tip == "END":
        b = contig_len - verified_break_d
        g_start = max(0, b - 250 + start_0)
        g_end = min(contig_len, b - 250 + stop_0)
    else:
        b = verified_break_d
        g_start = max(0, b + 250 - stop_0)
        g_end = min(contig_len, b + 250 - start_0)

    if g_end <= g_start:
        return 0, 0.0, "NA"

    span_counts: dict[int, Counter[str]] = {p: Counter() for p in range(g_start, g_end)}
    fb_counts: dict[int, Counter[str]] = {p: Counter() for p in range(g_start, g_end)}
    with pysam.AlignmentFile(str(bam_path), "rb") as sam:
        if contig not in set(sam.references):
            return 0, 0.0, "NA"
        for col in sam.pileup(
            contig,
            start=g_start,
            stop=g_end,
            truncate=True,
            stepper="all",
            min_base_quality=15,
            ignore_overlaps=False,
        ):
            p = col.reference_pos
            if p not in span_counts:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                if aln.mapping_quality < 10:
                    continue
                if pr.is_del or pr.is_refskip or pr.query_position is None:
                    continue
                qseq = aln.query_sequence
                if not qseq:
                    continue
                if has_sequencing_adapter(qseq):
                    continue
                ct = aln.cigartuples
                if _is_somatic_telo_clip_read(qseq, ct, distal_tip, min_clip_bp=3):
                    continue
                q_left = ct[0][1] if (ct and ct[0][0] == 4) else 0
                q_right = len(qseq) - (ct[-1][1] if (ct and ct[-1][0] == 4) else 0)
                qp = pr.query_position
                if qp < 3 or qp >= len(qseq) - 3 or qp < q_left + 3 or qp >= q_right - 3:
                    continue
                base = qseq[qp].upper()

                rs = aln.reference_start
                re_pos = aln.reference_end
                if distal_tip == "END":
                    out_term = re_pos
                    is_germ_span = (re_pos is not None and re_pos >= b + 10) and telomere_5mer_frac(qseq[-60:]) < 0.35
                else:
                    out_term = rs
                    is_germ_span = (rs >= 0 and rs <= b - 10) and telomere_5mer_frac(qseq[:60]) < 0.35

                if is_germ_span:
                    span_counts[p][base] += 1
                if out_term is not None and not ((b - 8) <= out_term <= (b + 8)):
                    fb_counts[p][base] += 1

    max_span_depth = max(sum(span_counts[p].values()) for p in range(g_start, g_end))
    chosen = span_counts if max_span_depth >= 3 else fb_counts

    depths: list[int] = []
    alt_fracs_ge3: list[float] = []
    for p in range(g_start, g_end):
        cnt = chosen[p]
        d = sum(cnt.values())
        depths.append(d)
        if d >= 3:
            if ref_seq and p < len(ref_seq):
                rb = ref_seq[p].upper()
                ref_cnt = cnt.get(rb, 0)
            else:
                ref_cnt = cnt.most_common(1)[0][1]
            alt_fracs_ge3.append((d - ref_cnt) / d)

    max_alt: Any = round(max(alt_fracs_ge3), 4) if alt_fracs_ge3 else "NA"
    return min(depths), round(sum(depths) / len(depths), 2), max_alt


def assign_cbm_grade(row: dict[str, Any]) -> str:
    """Assign PASS_GOLD, PASS_SILVER, or NEEDS_INSPECTION from verification & CBM metrics."""
    if not row["cbm_found"]:
        return "NEEDS_INSPECTION"
    if int(row["verified_break_d"]) <= 0:
        return "NEEDS_INSPECTION"
    if int(row["trapped_telo_near_break_bp"]) > 0:
        return "NEEDS_INSPECTION"
    notes_str = str(row.get("notes", ""))
    if "TRUNCATED_BEYOND_READ_REACH" in notes_str or "OUTSIDE_100BP" in notes_str:
        return "NEEDS_INSPECTION"

    offset_abs = abs(int(row["cbm_offset_bp"]))
    if offset_abs > 100:
        return "NEEDS_INSPECTION"

    score = float(row["cbm_score"])
    pval = float(row["cbm_pvalue"])
    if score < 10.0 or pval > 1e-4:
        return "NEEDS_INSPECTION"

    ver_ont_clips = int(row["ver_ont_telo_clips"])
    ver_ill_clips = int(row["ver_ill_telo_clips"])
    if ver_ont_clips < 3 and ver_ill_clips < 3:
        return "NEEDS_INSPECTION"

    ver_ont_span = int(row["ver_ont_spanning"])
    ver_ill_span = int(row["ver_ill_spanning"])
    if ver_ont_span == 0 and ver_ill_span < 3:
        return "NEEDS_INSPECTION"

    ill_alt_raw = row["cbm_ill_max_alt_frac"]
    ill_alt = float(ill_alt_raw) if ill_alt_raw not in ("NA", "", None) else None
    if ill_alt is not None and ill_alt > 0.35:
        return "NEEDS_INSPECTION"

    gold_clips = ver_ont_clips >= 5 or ver_ill_clips >= 5
    gold_span = ver_ont_span >= 2 or (ver_ont_span >= 1 and ver_ill_span >= 2) or ver_ill_span >= 5
    gold_ill = ill_alt is None or ill_alt <= 0.25
    if (
        gold_clips
        and gold_span
        and row["verified_break_source"] == "TELO_CLIP+COV_DROP"
        and offset_abs <= 50
        and score >= 15.0
        and pval <= 1e-6
        and gold_ill
    ):
        return "PASS_GOLD"

    return "PASS_SILVER"


def finalize_cbms(
    target_id: str,
    out_dir: str | Path,
    fimo_tsv: str | Path,
    illumina_bam: Optional[str | Path] = None,
    replicate_illumina_bam: Optional[str | Path] = None,
    verified_genome: Optional[str | Path] = None,
) -> list[dict[str, Any]]:
    """Finalize CBM calls, compute Illumina/replicate CBM pileup metrics, grade, and write outputs."""
    out_p = Path(out_dir)
    prof_path = out_p / f"{target_id}.verified_profiles.json.gz"
    with gzip.open(prof_path, "rt", encoding="utf-8") as fh:
        payload = json.load(fh)

    fimo_hits = parse_fimo_hits(fimo_tsv)
    ver_seqs = load_fasta(verified_genome) if verified_genome else {}

    tsv_rows: list[dict[str, Any]] = []
    for end_lbl in ALL_ENDS:
        ep = payload["ends"][end_lbl]
        seq_key = f"{target_id}__{end_lbl}"
        best, outside_100 = select_best_fimo_hit(fimo_hits.get(seq_key, []))

        notes_list = [n for n in str(ep.get("notes", "-")).split(";") if n and n != "-"]
        if best is not None:
            offset_bp = int(round(((best["start"] + best["stop"]) / 2.0) - 251.0))
            ep["cbm_found"] = True
            ep["cbm_offset_bp"] = offset_bp
            ep["cbm_strand_vs_grs"] = best["strand"]
            ep["cbm_score"] = round(best["score"], 3)
            ep["cbm_pvalue"] = f"{best['pvalue']:.3e}"
            ep["cbm_qvalue"] = f"{best['qvalue']:.3e}" if isinstance(best["qvalue"], float) else best["qvalue"]
            ep["cbm_seq"] = best["matched_sequence"]
            ep["cbm_start_501"] = best["start"]
            ep["cbm_stop_501"] = best["stop"]
            if outside_100 and "OUTSIDE_100BP" not in notes_list:
                notes_list.append("OUTSIDE_100BP")

            ctg = ep["contig"]
            clen = int(ep["contig_len"])
            vbrk = int(ep["verified_break_d"])
            if illumina_bam and ctg != "-" and clen > 0 and vbrk >= 0:
                mn, mean_d, max_af = compute_cbm_interval_illumina_metrics(
                    Path(illumina_bam),
                    ctg,
                    clen,
                    ep["distal_tip"],
                    vbrk,
                    best["start"],
                    best["stop"],
                    ref_seq=ver_seqs.get(ctg),
                )
                ep["cbm_ill_min_depth"] = mn
                ep["cbm_ill_mean_depth"] = mean_d
                ep["cbm_ill_max_alt_frac"] = max_af
            if replicate_illumina_bam and ctg != "-" and clen > 0 and vbrk >= 0:
                rmn, _, rmax_af = compute_cbm_interval_illumina_metrics(
                    Path(replicate_illumina_bam),
                    ctg,
                    clen,
                    ep["distal_tip"],
                    vbrk,
                    best["start"],
                    best["stop"],
                    ref_seq=ver_seqs.get(ctg),
                )
                ep["replicate_cbm_min_depth"] = rmn
                ep["replicate_cbm_max_alt_frac"] = rmax_af
        else:
            ep["cbm_found"] = False
            ep["cbm_offset_bp"] = "NA"
            ep["cbm_strand_vs_grs"] = "-"
            ep["cbm_score"] = "NA"
            ep["cbm_pvalue"] = "NA"
            ep["cbm_qvalue"] = "NA"
            ep["cbm_seq"] = "-"
            ep["cbm_start_501"] = 0
            ep["cbm_stop_501"] = 0
            ep["cbm_ill_min_depth"] = -1
            ep["cbm_ill_mean_depth"] = -1.0
            ep["cbm_ill_max_alt_frac"] = "NA"
            ep["replicate_cbm_min_depth"] = -1
            ep["replicate_cbm_max_alt_frac"] = "NA"

        ep["notes"] = ";".join(notes_list) if notes_list else "-"
        ep["grade"] = assign_cbm_grade(ep)
        tsv_rows.append({col: ep[col] for col in CBM_RECONSTRUCTION_COLUMNS})

    write_tsv(out_p / f"{target_id}.cbm_reconstruction.tsv", tsv_rows, CBM_RECONSTRUCTION_COLUMNS)
    with gzip.open(prof_path, "wt", encoding="utf-8") as fh:
        json.dump(payload, fh)
    return tsv_rows


def cmd_finalize_cbms(args: argparse.Namespace) -> None:
    finalize_cbms(
        target_id=args.target_id,
        out_dir=args.out_dir,
        fimo_tsv=args.fimo_tsv,
        illumina_bam=args.illumina_bam,
        replicate_illumina_bam=args.replicate_illumina_bam,
        verified_genome=args.verified_genome,
    )


# ---------------------------------------------------------------------------
# Subcommand (g): extract-germline-ont & extend-germline-grs (Stage 4B)
# ---------------------------------------------------------------------------

def _inspect_stage4a_end(einfo: dict[str, Any], contig_seq: str) -> dict[str, Any]:
    """Orient Stage 4A end, compute GRS length, and check completeness with distal (+)-strand telomere."""
    tip = einfo.get("distal_tip", "-")
    recon_tier = einfo.get("recon_tier", "UNASSIGNED")
    notes = str(einfo.get("notes", "-"))
    clen = len(contig_seq)

    if recon_tier == "ALREADY_IN_ASM":
        grs_bp = int(einfo.get("grs_added_bp") or 0)
        if grs_bp <= 0:
            grs_bp = max(0, int(einfo.get("updated_break_d") or 0))
    elif "TRUNCATED_BEYOND_READ_REACH" in notes or recon_tier in ("NO_GERMLINE_READS", "UNASSIGNED"):
        grs_bp = 0
    elif recon_tier == "RECOVERED_IN_TRIMMED_ASM":
        m_pk = re.search(r"peak_d=(\d+)", notes)
        grs_bp = int(m_pk.group(1)) if m_pk else 0
    else:
        grs_bp = int(einfo.get("grs_added_bp") or 0)
        if grs_bp <= 0:
            grs_bp = int(einfo.get("grs_tail_len") or 0)

    grs_bp = min(grs_bp, clen) if grs_bp > 0 else 0
    low_span_or_score_bad = False
    if "LOW_SPAN_OR_SCORE_CHECKED" in notes:
        m_sc = re.search(r"asm_sc=([^,)]+)", notes)
        if m_sc and m_sc.group(1) != "NA":
            try:
                if float(m_sc.group(1)) < 12.0:
                    low_span_or_score_bad = True
            except ValueError:
                pass

    if grs_bp > 0 and tip in ("START", "END"):
        tail_seq = revcomp(contig_seq[:grs_bp]) if tip == "START" else contig_seq[clen - grs_bp :]
        has_distal_telo = bool(
            grs_bp >= 1000
            and scan_telomere_tracts(
                tail_seq[-2000:], min_matched_bp=60, min_density=0.55, allowed_strands=("+",)
            )
        )
    else:
        has_distal_telo = False

    is_complete = bool(
        grs_bp >= 1000
        and has_distal_telo
        and "TRUNCATED_BEYOND_READ_REACH" not in notes
        and recon_tier not in ("NO_GERMLINE_READS", "UNASSIGNED")
        and not low_span_or_score_bad
    )
    is_partial_mode1 = bool(
        not is_complete
        and grs_bp >= 500
        and "TRUNCATED_BEYOND_READ_REACH" not in notes
        and recon_tier not in ("NO_GERMLINE_READS", "UNASSIGNED")
        and not low_span_or_score_bad
    )
    return {
        "grs_bp": grs_bp,
        "has_distal_telo": has_distal_telo,
        "low_span_or_score_bad": low_span_or_score_bad,
        "is_complete": is_complete,
        "is_partial_mode1": is_partial_mode1,
    }


def extract_germline_ont_pool(
    sanitized_fasta: str | Path,
    trim_plan_path: str | Path,
    stage4a_genome: str | Path,
    stage4a_meta_path: str | Path,
    ont_bam: str | Path,
    out_fastq: str | Path,
    out_stats_json: str | Path,
    min_read_len: int = 1000,
    max_tip_soma_reads: int = 250,
) -> dict[str, Any]:
    """Stream ONT BAM once to extract unmapped, low-aligned, and end-recruited germline ONT reads."""
    import pysam

    s4_seqs = load_fasta(stage4a_genome)
    with open(stage4a_meta_path, "rt", encoding="utf-8") as fh:
        s4_meta = json.load(fh)

    needing_ends: list[str] = []
    for end_lbl in ALL_ENDS:
        einfo = s4_meta["ends"][end_lbl]
        ctg = einfo["contig"]
        if ctg == "-" or ctg not in s4_seqs:
            continue
        insp = _inspect_stage4a_end(einfo, s4_seqs[ctg])
        if not insp["is_complete"]:
            needing_ends.append(end_lbl)

    out_fq_p = Path(out_fastq)
    out_stats_p = Path(out_stats_json)
    out_fq_p.parent.mkdir(parents=True, exist_ok=True)
    out_stats_p.parent.mkdir(parents=True, exist_ok=True)

    if not needing_ends:
        out_fq_p.write_text("", encoding="utf-8")
        stats: dict[str, Any] = {
            "skipped_all_complete": True,
            "n_reads": 0,
            "total_bp": 0,
            "needing_ends": [],
        }
        out_stats_p.write_text(json.dumps(stats, indent=2), encoding="utf-8")
        return stats

    san_seqs = load_fasta(sanitized_fasta)
    with open(trim_plan_path, "rt", encoding="utf-8") as fh:
        trim_plan = json.load(fh)

    ends_by_ctg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    needing_by_ctg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    needing_set = set(needing_ends)
    for end_lbl in ALL_ENDS:
        pinfo = trim_plan["ends"][end_lbl]
        ctg = pinfo["contig"]
        if ctg == "-" or ctg not in san_seqs:
            continue
        ends_by_ctg[ctg].append(pinfo)
        if end_lbl in needing_set:
            needing_by_ctg[ctg].append(pinfo)

    selected: dict[str, tuple[str, str]] = {}
    tip_anchor_by_end: dict[str, list[tuple[int, str, str, str]]] = defaultdict(list)
    n_unmapped = 0
    n_low_aln = 0
    n_clip_or_outward = 0

    with pysam.AlignmentFile(str(ont_bam), "rb") as sam:
        ref_lens = dict(zip(sam.references, sam.lengths))
        try:
            read_iter = sam.fetch(until_eof=True)
        except TypeError:
            read_iter = iter(sam)
        for read in read_iter:
            if read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            qseq = read.query_sequence
            if not qseq or len(qseq) < min_read_len:
                continue
            if telomere_5mer_frac(qseq) >= 0.75:
                continue
            qname = read.query_name
            qquals = getattr(read, "query_qualities", None)
            qqual_str = (
                "".join(chr(q + 33) for q in qquals)
                if (qquals is not None and len(qquals) == len(qseq))
                else ("I" * len(qseq))
            )

            if read.is_unmapped:
                if qname not in selected:
                    selected[qname] = (qseq, qqual_str)
                    n_unmapped += 1
                continue

            ctg = getattr(read, "reference_name", None)
            if not ctg:
                rid = getattr(read, "reference_id", -1)
                if 0 <= rid < len(sam.references):
                    ctg = sam.references[rid]
            if not ctg:
                continue
            clen = len(san_seqs[ctg]) if ctg in san_seqs else ref_lens.get(ctg, 0)
            rs = read.reference_start
            re_pos = read.reference_end
            ct = read.cigartuples
            if clen <= 0 or rs < 0 or re_pos is None or re_pos <= rs:
                continue

            # Exclude somatic telomere clip reads at chromosome tips or breaks
            is_soma_telo = False
            for pe in ends_by_ctg.get(ctg, ()):
                tip = pe["distal_tip"]
                ubrk = int(pe.get("updated_break_d", -1) or -1)
                if ct:
                    sliced = extract_distal_clip_slices(qseq, ct, rs, re_pos, clen, tip)
                    if sliced is not None:
                        d_clip, _, _, _, _ = sliced
                        near_tip_or_brk = d_clip <= 500 or (ubrk > 0 and abs(d_clip - ubrk) <= 500)
                        if near_tip_or_brk and _is_somatic_telo_clip_read(qseq, ct, tip, min_clip_bp=10):
                            is_soma_telo = True
                            break
            if is_soma_telo:
                continue

            aligned_q_bp = sum(length for op, length in ct if op in (0, 7, 8)) if ct else 0
            blen = sum(length for op, length in ct if op in (0, 1, 2, 7, 8)) if ct else 0
            nm = int(read.get_tag("NM")) if read.has_tag("NM") else 0
            block_id = 1.0 - (nm / max(1, blen))
            left_clip = ct[0][1] if (ct and ct[0][0] == 4) else 0
            right_clip = ct[-1][1] if (ct and ct[-1][0] == 4) else 0
            has_large_nontelo_clip = (
                left_clip >= 1000 and telomere_5mer_frac(qseq[: min(200, left_clip)]) < 0.40
            ) or (
                right_clip >= 1000
                and telomere_5mer_frac(
                    qseq[len(qseq) - right_clip : len(qseq) - right_clip + min(200, right_clip)]
                )
                < 0.40
            )
            if (aligned_q_bp / len(qseq)) < 0.75 or block_id < 0.82 or has_large_nontelo_clip:
                if qname not in selected:
                    selected[qname] = (qseq, qqual_str)
                    n_low_aln += 1
                continue

            for ne in needing_by_ctg.get(ctg, ()):
                tip = ne["distal_tip"]
                d0 = rs if tip == "START" else clen - re_pos
                if d0 >= 25_000:
                    continue
                matched_direct = False
                if ct:
                    sliced = extract_distal_clip_slices(qseq, ct, rs, re_pos, clen, tip)
                    if sliced is not None:
                        d_clip, clip_len, prox, adj, _ = sliced
                        canon_strand = "-" if tip == "START" else "+"
                        if d_clip < 25_000 and clip_len >= 200 and not is_telo_clip(prox, adj, canon_strand):
                            matched_direct = True
                ubrk = int(ne.get("updated_break_d", -1) or -1)
                if not matched_direct and ne.get("regime") == "ALREADY_IN_ASM" and ubrk > 0 and d0 < (ubrk - 20):
                    matched_direct = True
                if matched_direct:
                    if qname not in selected:
                        selected[qname] = (qseq, qqual_str)
                        n_clip_or_outward += 1
                else:
                    tip_anchor_by_end[ne["end_label"]].append((len(qseq), qname, qseq, qqual_str))

    n_tip_anchor = 0
    for end_lbl in needing_ends:
        cands = tip_anchor_by_end.get(end_lbl, [])
        cands.sort(key=lambda x: (-x[0], x[1]))
        for _, qname, qseq, qqual_str in cands[:max_tip_soma_reads]:
            if qname not in selected:
                selected[qname] = (qseq, qqual_str)
                n_tip_anchor += 1

    total_bp = 0
    with open(out_fq_p, "wt", encoding="utf-8") as fh:
        for qname, (qseq, qqual_str) in selected.items():
            fh.write(f"@{qname}\n{qseq}\n+\n{qqual_str}\n")
            total_bp += len(qseq)

    stats = {
        "skipped_all_complete": False,
        "n_reads": len(selected),
        "total_bp": total_bp,
        "needing_ends": needing_ends,
        "n_unmapped": n_unmapped,
        "n_low_aln": n_low_aln,
        "n_clip_or_outward": n_clip_or_outward,
        "n_tip_anchor": n_tip_anchor,
    }
    out_stats_p.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    return stats


def cmd_extract_germline_ont(args: argparse.Namespace) -> None:
    extract_germline_ont_pool(
        sanitized_fasta=args.sanitized_fasta,
        trim_plan_path=args.trim_plan,
        stage4a_genome=args.stage4a_genome,
        stage4a_meta_path=args.stage4a_meta,
        ont_bam=args.ont_bam,
        out_fastq=args.out_fastq,
        out_stats_json=args.out_stats_json,
        min_read_len=args.min_read_len,
        max_tip_soma_reads=args.max_tip_soma_reads,
    )


def _read_fastq_seqs(fq_path: str | Path) -> dict[str, str]:
    """Read FASTQ (plain or gzipped) into {read_id: sequence}."""
    p = Path(fq_path)
    if not p.is_file() or p.stat().st_size == 0:
        return {}
    seqs: dict[str, str] = {}
    with open_text(p) as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            if hdr.startswith("@") and seq:
                rid = hdr[1:].strip().split()[0]
                seqs[rid] = seq
    return seqs


def _run_minimap2_paf(
    preset: str,
    ref_fa: Path,
    query_fa: Path,
    threads: int = 8,
    extra_args: tuple[str, ...] = (),
) -> list[dict[str, Any]]:
    """Run minimap2 and parse PAF alignments."""
    cmd = ["minimap2", "-x", preset, "--secondary=no", *extra_args, "-t", str(threads), str(ref_fa), str(query_fa)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    recs: list[dict[str, Any]] = []
    for line in res.stdout.splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            continue
        recs.append(
            {
                "qname": cols[0],
                "qlen": int(cols[1]),
                "qstart": int(cols[2]),
                "qend": int(cols[3]),
                "strand": cols[4],
                "tname": cols[5],
                "tlen": int(cols[6]),
                "tstart": int(cols[7]),
                "tend": int(cols[8]),
                "nmatch": int(cols[9]),
                "alen": int(cols[10]),
                "mapq": int(cols[11]),
            }
        )
    return recs


def _trim_at_distal_telo(seq: str) -> tuple[str, bool]:
    """Detect canonical (+)-strand distal telomere and trim any >200 bp trailing junk right at telo_end."""
    if not seq:
        return seq, False
    tracts = scan_telomere_tracts(seq, min_matched_bp=100, min_density=0.55, max_gap=24, allowed_strands=("+",))
    qualifying = [t for t in tracts if (len(seq) - t["end"]) <= 300 or t["matched_bp"] >= 1500]
    if not qualifying:
        return seq, False
    chosen = qualifying[-1]
    for idx, t in enumerate(qualifying):
        if t["matched_bp"] >= 1500:
            chosen = t
            for nxt in qualifying[idx + 1 :]:
                if nxt["start"] - chosen["end"] <= 500:
                    chosen = nxt
                else:
                    break
            break
    telo_end = chosen["end"]
    if len(seq) - telo_end > 200:
        return seq[:telo_end], True
    return seq, True


def _is_somatic_core_chimera(
    ext_seq: str,
    masked_core_fa: Path,
    work_dir: Path,
    tag: str,
    threads: int = 8,
) -> bool:
    """Return True if non-telomeric ext_seq maps substantially (MAPQ>=20, id>=0.82, >=2500 bp, >=60%) to somatic core."""
    if not ext_seq:
        return False
    tracts = scan_telomere_tracts(ext_seq, min_matched_bp=100, min_density=0.55, max_gap=24, allowed_strands=("+",))
    qual = [t for t in tracts if (len(ext_seq) - t["end"]) <= 300 or t["matched_bp"] >= 1500]
    non_telo_ext = ext_seq[: qual[0]["start"]] if qual else ext_seq
    if len(non_telo_ext) < 2500:
        return False

    work_dir.mkdir(parents=True, exist_ok=True)
    q_fa = work_dir / f"{tag}.chim_q.fa"
    write_fasta(q_fa, {"ext": non_telo_ext})
    recs = _run_minimap2_paf("map-ont", masked_core_fa, q_fa, threads=threads)
    intervals = sorted(
        (r["qstart"], r["qend"])
        for r in recs
        if r["mapq"] >= 20 and (r["nmatch"] / max(1, r["alen"])) >= 0.82 and r["qend"] > r["qstart"]
    )
    if not intervals:
        return False
    merged: list[tuple[int, int]] = [intervals[0]]
    for s, e in intervals[1:]:
        if s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    cov_bp = sum(e - s for s, e in merged)
    return cov_bp >= 2500 and (cov_bp / len(non_telo_ext)) >= 0.60


def _is_foldback_extension(ext_seq: str, soma_flank_10kb: str) -> bool:
    """Return True if ext_seq contains inverted (-)-strand telomere >=30 bp or foldback 15-mer match."""
    if not ext_seq:
        return False
    if scan_telomere_tracts(ext_seq, min_matched_bp=30, min_density=0.55, max_gap=18, allowed_strands=("-",)):
        return True
    if soma_flank_10kb:
        flank_kmers = kmer_set(revcomp(soma_flank_10kb), k=15)
        if flank_kmers:
            if len(ext_seq) <= 2000:
                windows = [ext_seq]
            else:
                windows = [ext_seq[i : i + 2000] for i in range(0, len(ext_seq) - 2000 + 1, 1000)]
                if (len(ext_seq) - 2000) % 1000 != 0:
                    windows.append(ext_seq[-2000:])
            for win in windows:
                wk = kmer_set(win, k=15)
                if wk and (len(wk & flank_kmers) / len(wk | flank_kmers)) >= 0.05:
                    return True
    return False


def _orient_hit_extension(seq: str, paf_rec: dict[str, Any]) -> tuple[int, str]:
    """Return (inward_overhang_bp, outward_extension_seq) for a PAF alignment in target(+) orientation."""
    qlen = len(seq)
    if paf_rec["strand"] == "+":
        inward_ovh = paf_rec["qstart"]
        ext_seq = seq[paf_rec["qend"] :]
    else:
        rc = revcomp(seq)
        rc_qstart = qlen - paf_rec["qend"]
        rc_qend = qlen - paf_rec["qstart"]
        inward_ovh = rc_qstart
        ext_seq = rc[rc_qend:]
    return inward_ovh, ext_seq


def _polish_walked_suffix_1pass(
    anchor_walk: str,
    draft_suffix: str,
    reads: list[tuple[str, str]],
    work_dir: Path,
    tag: str,
    threads: int = 8,
) -> str:
    """Run 1-pass ONT pileup polish strictly on draft_suffix with anchor_walk frozen."""
    if not draft_suffix or len(reads) < 2:
        return draft_suffix
    work_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = work_dir / f"{tag}.walk_ref.fa"
    reads_fa = work_dir / f"{tag}.walk_reads.fa"
    bam_path = work_dir / f"{tag}.walk.bam"
    ctg_name = "walk_end"
    full_draft = anchor_walk + draft_suffix
    write_fasta(ref_fa, {ctg_name: full_draft})
    with open(reads_fa, "wt", encoding="utf-8") as fh:
        for rname, rseq in reads:
            fh.write(f">{rname}\n{rseq}\n")
    mm2_cmd = ["minimap2", "-ax", "map-ont", "-t", str(threads), str(ref_fa), str(reads_fa)]
    sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", str(bam_path), "-"]
    p1 = subprocess.Popen(mm2_cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    subprocess.run(sort_cmd, stdin=p1.stdout, check=True, stderr=subprocess.DEVNULL)
    if p1.stdout is not None:
        p1.stdout.close()
    rc = p1.wait()
    if rc != 0:
        raise subprocess.CalledProcessError(rc, mm2_cmd)
    subprocess.run(["samtools", "index", str(bam_path)], check=True, stderr=subprocess.DEVNULL)
    polished = pysam_pileup_polish(
        draft_seq=full_draft,
        bam_path=bam_path,
        contig_name=ctg_name,
        freeze_prefix_len=len(anchor_walk),
        min_depth=2,
        major_af=0.55,
    )
    return polished[len(anchor_walk) :]


def extend_germline_grs(
    stage4a_genome: str | Path,
    stage4a_meta_path: str | Path,
    sanitized_fasta: str | Path,
    germline_ont_fastq: str | Path,
    out_verified_genome: str | Path,
    out_recon_meta: str | Path,
    out_summary_tsv: str | Path,
    work_dir: str | Path,
    flye_assembly: Optional[str | Path] = None,
    illumina_bam: Optional[str | Path] = None,
    meme_path: Optional[str | Path] = None,
    threads: int = 8,
    max_grs_bp: int = 190_000,
    target_id: Optional[str] = None,
) -> dict[str, Any]:
    """Extend/rescue Stage 4A GRS ends via Flye contigs and iterative ONT read-walking (Stage 4B)."""
    s4_seqs = load_fasta(stage4a_genome)
    san_seqs = load_fasta(sanitized_fasta)
    with open(stage4a_meta_path, "rt", encoding="utf-8") as fh:
        s4_meta = json.load(fh)

    wdir = Path(work_dir)
    wdir.mkdir(parents=True, exist_ok=True)
    log_odds = load_meme_log_odds(meme_path or DEFAULT_MEME_PATH)
    ill_p = Path(illumina_bam) if illumina_bam else None
    t_id = target_id or s4_meta.get("target_id") or s4_meta.get("isolate_id") or "UNKNOWN"

    # Pre-build somatic-core masking reference (terminal 100 kb of each mapped contig end masked to 'N')
    mask_ranges: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for einfo in s4_meta["ends"].values():
        ctg = einfo["contig"]
        tip = einfo["distal_tip"]
        if ctg != "-" and ctg in san_seqs:
            clen = len(san_seqs[ctg])
            if tip == "START":
                mask_ranges[ctg].append((0, min(clen, 100_000)))
            elif tip == "END":
                mask_ranges[ctg].append((max(0, clen - 100_000), clen))
    masked_seqs: dict[str, str] = {}
    for ctg, seq in san_seqs.items():
        if ctg in mask_ranges:
            buf = list(seq)
            for s, e in mask_ranges[ctg]:
                buf[s:e] = ["N"] * (e - s)
            masked_seqs[ctg] = "".join(buf)
        else:
            masked_seqs[ctg] = seq
    masked_core_fa = wdir / "somatic_core_masked.fa"
    write_fasta(masked_core_fa, masked_seqs)

    flye_contigs: dict[str, str] = {}
    flye_fa_filtered: Optional[Path] = None
    if flye_assembly:
        flye_p = Path(flye_assembly)
        if flye_p.is_file() and flye_p.stat().st_size > 0:
            raw_flye = load_fasta(flye_p)
            flye_contigs = {k: v for k, v in raw_flye.items() if len(v) >= 2000}
            if flye_contigs:
                flye_fa_filtered = wdir / "flye_filtered_2kb.fa"
                write_fasta(flye_fa_filtered, flye_contigs)
    n_flye_total = len(flye_contigs)

    ont_pool = _read_fastq_seqs(germline_ont_fastq)
    ont_pool_fa: Optional[Path] = None
    if ont_pool:
        ont_pool_fa = wdir / "germline_ont_pool.fa"
        write_fasta(ont_pool_fa, ont_pool)

    # Track edits relative to stage4a_seqs[ctg]
    s4_contig_edits: dict[str, dict[str, Any]] = defaultdict(
        lambda: {"left_trim": 0, "left_seq": "", "right_trim": 0, "right_seq": ""}
    )
    updated_ends: dict[str, Any] = {}
    summary_rows: list[dict[str, Any]] = []

    for end_lbl in ALL_ENDS:
        einfo = dict(s4_meta["ends"][end_lbl])
        ctg = einfo["contig"]
        tip = einfo["distal_tip"]

        if ctg == "-" or ctg not in s4_seqs:
            einfo.setdefault("ext_added_bp", 0)
            updated_ends[end_lbl] = einfo
            summary_rows.append(
                {
                    "target_id": t_id,
                    "end_label": end_lbl,
                    "pre_grs_bp": 0,
                    "post_grs_bp": 0,
                    "added_bp": 0,
                    "ext_source": "UNASSIGNED",
                    "n_flye_contigs_total": n_flye_total,
                    "n_flye_hops": 0,
                    "n_walk_hops": 0,
                    "reached_distal_telo": False,
                    "ext_notes": "NO_CONTIG",
                }
            )
            continue

        cseq = s4_seqs[ctg]
        clen = len(cseq)
        insp = _inspect_stage4a_end(einfo, cseq)
        pre_grs_bp = insp["grs_bp"]

        if insp["is_complete"]:
            einfo["ext_added_bp"] = 0
            updated_ends[end_lbl] = einfo
            summary_rows.append(
                {
                    "target_id": t_id,
                    "end_label": end_lbl,
                    "pre_grs_bp": pre_grs_bp,
                    "post_grs_bp": pre_grs_bp,
                    "added_bp": 0,
                    "ext_source": "ALREADY_COMPLETE_TELO",
                    "n_flye_contigs_total": n_flye_total,
                    "n_flye_hops": 0,
                    "n_walk_hops": 0,
                    "reached_distal_telo": True,
                    "ext_notes": "-",
                }
            )
            continue

        end_wdir = wdir / end_lbl
        end_wdir.mkdir(parents=True, exist_ok=True)
        n_flye_hops = 0
        n_walk_hops = 0
        reached_telo = False
        ext_notes: list[str] = []
        ext_source = "NO_EXTENSION"
        post_grs_bp = pre_grs_bp

        if insp["is_partial_mode1"]:
            # Mode 1: Distal extension of verified partial GRS
            slice_len = min(clen, pre_grs_bp + 30_000)
            end_seq = revcomp(cseq[:slice_len]) if tip == "START" else cseq[clen - slice_len :]
            orig_end_len = len(end_seq)
            b_idx = len(end_seq) - pre_grs_bp
            freeze_to = b_idx + min(pre_grs_bp, 2000)
            soma_flank_10kb = end_seq[max(0, b_idx - 10_000) : b_idx]

            # Step 1A: Flye contig chaining (up to 5 hops)
            if flye_fa_filtered is not None:
                for hop in range(5):
                    if reached_telo or (len(end_seq) - b_idx) >= max_grs_bp:
                        break
                    cur_grs_bp = len(end_seq) - b_idx
                    min_ovl = min(2000, max(500, int(0.5 * cur_grs_bp)))
                    tip_fa = end_wdir / f"m1_flye_h{hop}.tip.fa"
                    write_fasta(tip_fa, {"tip": end_seq})
                    recs = _run_minimap2_paf("asm20", tip_fa, flye_fa_filtered, threads=threads, extra_args=("-c",))
                    best_cand: Optional[tuple[tuple[int, int, int], int, str, bool, str]] = None
                    for rec in recs:
                        fc_seq = flye_contigs.get(rec["qname"])
                        if not fc_seq:
                            continue
                        ovl = rec["tend"] - rec["tstart"]
                        ident = rec["nmatch"] / rec["alen"] if rec["alen"] > 0 else 0.0
                        if rec["tend"] < len(end_seq) - 1500 or rec["tend"] < freeze_to:
                            continue
                        if ovl < min_ovl or ident < 0.82:
                            continue
                        inward_ovh, ext_raw = _orient_hit_extension(fc_seq, rec)
                        if inward_ovh >= 1500 or len(ext_raw) < 500:
                            continue
                        if _is_foldback_extension(ext_raw, soma_flank_10kb):
                            continue
                        if _is_somatic_core_chimera(ext_raw, masked_core_fa, end_wdir, f"m1f_h{hop}_{rec['qname']}", threads):
                            continue
                        ext_trimmed, c_telo = _trim_at_distal_telo(ext_raw)
                        net_gain = len(ext_trimmed) - (len(end_seq) - rec["tend"])
                        if net_gain < 500:
                            continue
                        rank_key = (1 if c_telo else 0, ovl, len(ext_trimmed))
                        if best_cand is None or rank_key > best_cand[0]:
                            best_cand = (rank_key, rec["tend"], ext_trimmed, c_telo, rec["qname"])
                    if best_cand is None:
                        break
                    _, splice_t_end, ext_trimmed, _, fc_name = best_cand
                    end_seq = end_seq[:splice_t_end] + ext_trimmed
                    grs_trimmed, reached_telo = _trim_at_distal_telo(end_seq[b_idx:])
                    end_seq = end_seq[:b_idx] + grs_trimmed
                    n_flye_hops += 1
                    ext_notes.append(f"FLYE_HOP{hop + 1}({fc_name},+{len(ext_trimmed)}bp)")

            # Step 1B: Iterative ONT read-walk fallback (up to 18 hops)
            if not reached_telo and (len(end_seq) - b_idx) < max_grs_bp and ont_pool_fa is not None:
                for hop in range(18):
                    if reached_telo or (len(end_seq) - b_idx) >= max_grs_bp:
                        break
                    tip_len = min(len(end_seq), 20_000)
                    tip_offset = len(end_seq) - tip_len
                    tip_seq = end_seq[tip_offset:]
                    tip_fa = end_wdir / f"m1_walk_h{hop}.tip.fa"
                    write_fasta(tip_fa, {"tip": tip_seq})
                    recs = _run_minimap2_paf("map-ont", tip_fa, ont_pool_fa, threads=threads, extra_args=("-c",))

                    best_by_qname: dict[str, tuple[tuple[int, int], dict[str, Any], str, int]] = {}
                    for rec in recs:
                        rseq = ont_pool.get(rec["qname"])
                        if not rseq:
                            continue
                        ovl = rec["tend"] - rec["tstart"]
                        max_tol = 5000 if ovl >= 2500 else 1200
                        if rec["tend"] < tip_len - max_tol:
                            continue
                        inward_ovh, ext_raw = _orient_hit_extension(rseq, rec)
                        if rec["tstart"] > 500 and inward_ovh >= 800:
                            continue
                        net_gain = len(ext_raw) - (tip_len - rec["tend"])
                        if net_gain < 500:
                            continue
                        rank = (ovl, rec["nmatch"])
                        prev = best_by_qname.get(rec["qname"])
                        if prev is None or rank > prev[0]:
                            best_by_qname[rec["qname"]] = (rank, rec, ext_raw, ovl)

                    raw_cands: list[dict[str, Any]] = []
                    for qname, (_, rec, ext_raw, ovl) in best_by_qname.items():
                        splice_pos = tip_offset + rec["tend"]
                        if splice_pos < freeze_to:
                            continue
                        ident = rec["nmatch"] / rec["alen"] if rec["alen"] > 0 else 0.0
                        if ovl < 1500 or ident < 0.78:
                            continue
                        if _is_foldback_extension(ext_raw, soma_flank_10kb):
                            continue
                        if _is_somatic_core_chimera(ext_raw, masked_core_fa, end_wdir, f"m1w_h{hop}_{qname}", threads):
                            continue
                        raw_cands.append(
                            {
                                "qname": qname,
                                "splice_pos": splice_pos,
                                "ext_seq": ext_raw,
                                "ovl": ovl,
                                "ident": ident,
                            }
                        )
                    max_ovl = max((c["ovl"] for c in raw_cands), default=0)
                    min_req_ovl = max(1500, int(0.35 * max_ovl)) if max_ovl >= 4000 else 1500
                    cands = [c for c in raw_cands if c["ovl"] >= min_req_ovl]
                    if not cands:
                        break

                    if len(cands) >= 3:
                        kept_idx, _ = cluster_reads_by_jaccard([c["ext_seq"] for c in cands], min_jaccard=0.08)
                        kept_cands = [cands[i] for i in kept_idx]
                    elif len(cands) == 2:
                        jacc = jaccard_15mer(cands[0]["ext_seq"][:500], cands[1]["ext_seq"][:500], k=15)
                        if jacc >= 0.08:
                            kept_cands = cands
                        else:
                            best_c = max(
                                cands,
                                key=lambda c: _rank_candidate_clip(c["ext_seq"], set()),
                            )
                            kept_cands = [best_c]
                    else:
                        kept_cands = cands

                    if len(kept_cands) == 1:
                        kc = kept_cands[0]
                        if kc["ovl"] < 2000 or kc["ident"] < 0.82:
                            break
                        common_splice = kc["splice_pos"]
                        walked_ext = kc["ext_seq"]
                    else:
                        common_splice = min(c["splice_pos"] for c in kept_cands)
                        anchor_walk = end_seq[max(0, common_splice - 1000) : common_splice]
                        norm_exts = [end_seq[common_splice : c["splice_pos"]] + c["ext_seq"] for c in kept_cands]
                        if len(kept_cands) >= 3:
                            cons_full = run_abpoa_consensus(
                                [anchor_walk + ne[:2500] for ne in norm_exts],
                                end_wdir,
                                f"walk_h{hop}",
                            )
                            core_ext = extract_grs_from_anchored_consensus(cons_full, anchor_walk)
                            if not core_ext:
                                core_ext = max(norm_exts, key=len)[:2500]
                        else:
                            core_ext = max(norm_exts, key=len)[:2500]
                        valid_guides = [
                            ne
                            for ne in norm_exts
                            if len(ne) <= 2500
                            or jaccard_15mer(
                                core_ext[-600:],
                                ne[max(0, len(core_ext) - 800) : min(len(ne), len(core_ext) + 400)],
                                k=15,
                            )
                            >= 0.05
                        ] or norm_exts
                        guide = max(
                            valid_guides,
                            key=lambda s: (
                                1 if scan_telomere_tracts(s[-1000:], min_matched_bp=60, min_density=0.55, allowed_strands=("+",)) else 0,
                                len(s),
                            ),
                        )
                        walked_raw = stitch_distal_tail(core_ext, guide) if len(guide) > 2500 else core_ext
                        walk_reads = [(c["qname"], anchor_walk + ne) for c, ne in zip(kept_cands, norm_exts)]
                        walked_ext = _polish_walked_suffix_1pass(
                            anchor_walk, walked_raw, walk_reads, end_wdir, f"walk_h{hop}", threads=threads
                        )

                    walked_trimmed, _ = _trim_at_distal_telo(walked_ext)
                    new_end_seq = end_seq[:common_splice] + walked_trimmed
                    grs_trimmed, reached_telo = _trim_at_distal_telo(new_end_seq[b_idx:])
                    new_end_seq = new_end_seq[:b_idx] + grs_trimmed
                    if len(new_end_seq) <= len(end_seq) and not reached_telo:
                        break
                    delta_bp = len(new_end_seq) - len(end_seq)
                    end_seq = new_end_seq
                    n_walk_hops += 1
                    ext_notes.append(f"WALK_HOP{hop + 1}(n={len(kept_cands)},+{delta_bp}bp)")

            post_grs_bp = len(end_seq) - b_idx
            changed = len(end_seq) != orig_end_len or end_seq != (
                revcomp(cseq[:orig_end_len]) if tip == "START" else cseq[clen - orig_end_len :]
            )
            if changed:
                if n_flye_hops > 0 and n_walk_hops > 0:
                    ext_source = "MODE1_FLYE+ONT_WALK"
                elif n_flye_hops > 0:
                    ext_source = "MODE1_FLYE"
                elif n_walk_hops > 0:
                    ext_source = "MODE1_ONT_WALK"
                else:
                    ext_source = "MODE1_TRIMMED_TELO"
                if tip == "START":
                    s4_contig_edits[ctg]["left_trim"] = pre_grs_bp
                    s4_contig_edits[ctg]["left_seq"] = revcomp(end_seq[b_idx:])
                else:
                    s4_contig_edits[ctg]["right_trim"] = pre_grs_bp
                    s4_contig_edits[ctg]["right_seq"] = end_seq[b_idx:]
                added_bp = max(0, post_grs_bp - pre_grs_bp)
                einfo["ext_added_bp"] = added_bp
                einfo["grs_added_bp"] = post_grs_bp
                if einfo.get("recon_tier") != "ALREADY_IN_ASM":
                    einfo["grs_tail_len"] = post_grs_bp + int(einfo.get("somatic_flank_added_bp") or 0)
                else:
                    einfo["grs_tail_len"] = max(int(einfo.get("grs_tail_len") or 0), added_bp)
                tag_note = (
                    f"STAGE4B({ext_source},pre={pre_grs_bp},post={post_grs_bp},"
                    f"flye_hops={n_flye_hops},walk_hops={n_walk_hops},telo={reached_telo})"
                )
                prev_notes = [n for n in str(einfo.get("notes", "-")).split(";") if n and n != "-"]
                prev_notes.append(tag_note)
                einfo["notes"] = ";".join(prev_notes)
            else:
                einfo["ext_added_bp"] = 0

        elif flye_fa_filtered is not None and ctg in san_seqs:
            # Mode 2: Flye contig rescue for TRUNCATED_BEYOND_READ_REACH, NO_GERMLINE_READS, or chimeric ALREADY_IN_ASM
            san_seq = san_seqs[ctg]
            san_len = len(san_seq)
            is_chimeric_alr = einfo.get("recon_tier") == "ALREADY_IN_ASM" or "LOW_SPAN_OR_SCORE_CHECKED" in str(
                einfo.get("notes", "")
            )
            trim_from_san = int(einfo.get("updated_break_d") or 0) if is_chimeric_alr else 0
            trim_from_san = max(0, min(trim_from_san, san_len))
            avail_soma = san_len - trim_from_san
            tip_span = min(avail_soma, 30_000)
            if tip_span > 0:
                if tip == "START":
                    tip_seq = revcomp(san_seq[trim_from_san : trim_from_san + tip_span])
                else:
                    tip_seq = san_seq[avail_soma - tip_span : avail_soma]
                tip_fa = end_wdir / "m2_flye.tip.fa"
                write_fasta(tip_fa, {"tip": tip_seq})
                recs = _run_minimap2_paf("asm20", tip_fa, flye_fa_filtered, threads=threads, extra_args=("-c",))
                best_m2: Optional[tuple[tuple[int, float, int, int], int, str, bool, float, str]] = None
                for rec in recs:
                    fc_seq = flye_contigs.get(rec["qname"])
                    if not fc_seq:
                        continue
                    ovl = rec["tend"] - rec["tstart"]
                    ident = rec["nmatch"] / rec["alen"] if rec["alen"] > 0 else 0.0
                    if ovl < 2000 or ident < 0.90 or rec["tend"] < len(tip_seq) - 500:
                        continue
                    inward_ovh, ext_raw = _orient_hit_extension(fc_seq, rec)
                    if inward_ovh >= 500 or len(ext_raw) < 500:
                        continue
                    if _has_proximal_telomere_contamination(ext_raw):
                        continue
                    soma_flank_10kb = tip_seq[max(0, rec["tend"] - 10_000) : rec["tend"]]
                    if _is_foldback_extension(ext_raw, soma_flank_10kb):
                        continue
                    if _is_somatic_core_chimera(ext_raw, masked_core_fa, end_wdir, f"m2_{rec['qname']}", threads):
                        continue
                    pwm_sc = 0.0
                    if log_odds is not None:
                        anc_250_raw = tip_seq[max(0, rec["tend"] - 250) : rec["tend"]]
                        anc_250 = ("N" * max(0, 250 - len(anc_250_raw))) + anc_250_raw
                        grs_251_raw = ext_raw[:251]
                        grs_251 = grs_251_raw + ("N" * max(0, 251 - len(grs_251_raw)))
                        pwm_sc = best_pwm_score_near_break(anc_250 + grs_251, log_odds, max_offset=50)
                    if is_chimeric_alr and log_odds is not None and pwm_sc < 15.0:
                        continue
                    ext_trimmed, c_telo = _trim_at_distal_telo(ext_raw)
                    rank_key = (1 if c_telo else 0, round(pwm_sc, 3), ovl, len(ext_trimmed))
                    if best_m2 is None or rank_key > best_m2[0]:
                        best_m2 = (rank_key, rec["tend"], ext_trimmed, c_telo, pwm_sc, rec["qname"])

                if best_m2 is not None:
                    _, hit_tend, ext_trimmed, reached_telo, pwm_sc, fc_name = best_m2
                    extra_san_trim = len(tip_seq) - hit_tend
                    total_san_trim = trim_from_san + extra_san_trim
                    anchor_1000 = tip_seq[max(0, hit_tend - 1000) : hit_tend]
                    if ill_p is not None:
                        scan_ill = _scan_end_reads_for_recon(
                            ont_bam=ill_p,
                            ill_bam=ill_p,
                            contig=ctg,
                            contig_len=san_len,
                            distal_tip=tip,
                            center_d=total_san_trim,
                            half_window_bp=2000,
                        )
                        _, _, local_ill = _recruit_illumina_reads(scan_ill, san_len, tip, total_san_trim)
                        if local_ill:
                            ill_quals = _build_oriented_ill_quals(scan_ill, tip)
                            _, ext_trimmed, unfreeze_d = _apply_sr_polish_with_unfrozen_junction(
                                anchor_1000,
                                ext_trimmed,
                                local_ill,
                                end_wdir,
                                f"{end_lbl}_m2ill",
                                "",
                                allow_depth1_sr=False,
                                read_quals=ill_quals,
                            )
                            total_san_trim += unfreeze_d
                            ext_trimmed, reached_telo = _trim_at_distal_telo(ext_trimmed)

                    # Map total_san_trim relative to stage4a_seqs[ctg]
                    s4_tail_len = int(einfo.get("grs_tail_len") or 0)
                    s4_trim = int(einfo.get("extra_trim_d") or 0) if s4_tail_len > 0 else 0
                    if tip == "START":
                        if total_san_trim >= s4_trim:
                            s4_contig_edits[ctg]["left_trim"] = s4_tail_len + (total_san_trim - s4_trim)
                            s4_contig_edits[ctg]["left_seq"] = revcomp(ext_trimmed)
                        else:
                            s4_contig_edits[ctg]["left_trim"] = s4_tail_len
                            s4_contig_edits[ctg]["left_seq"] = revcomp(ext_trimmed) + san_seq[total_san_trim:s4_trim]
                    else:
                        if total_san_trim >= s4_trim:
                            s4_contig_edits[ctg]["right_trim"] = s4_tail_len + (total_san_trim - s4_trim)
                            s4_contig_edits[ctg]["right_seq"] = ext_trimmed
                        else:
                            s4_contig_edits[ctg]["right_trim"] = s4_tail_len
                            s4_contig_edits[ctg]["right_seq"] = (
                                san_seq[san_len - s4_trim : san_len - total_san_trim] + ext_trimmed
                            )

                    n_flye_hops = 1
                    post_grs_bp = len(ext_trimmed)
                    ext_source = "MODE2_FLYE_RESCUE"
                    ext_notes.append(f"FLYE_RESCUE({fc_name},pwm={pwm_sc:.2f},len={post_grs_bp})")
                    added_bp = max(0, post_grs_bp - pre_grs_bp)
                    einfo["ext_added_bp"] = post_grs_bp if is_chimeric_alr else added_bp
                    einfo["grs_added_bp"] = post_grs_bp
                    einfo["grs_tail_len"] = post_grs_bp
                    einfo["recon_tier"] = "MODE2_FLYE_RESCUE"
                    if is_chimeric_alr:
                        einfo["regime"] = "ALREADY_IN_ASM->MODE2_FLYE_RESCUE"
                    tag_note = (
                        f"STAGE4B({ext_source},pre={pre_grs_bp},post={post_grs_bp},"
                        f"flye_hops=1,walk_hops=0,telo={reached_telo})"
                    )
                    prev_notes = [n for n in str(einfo.get("notes", "-")).split(";") if n and n != "-"]
                    prev_notes.append(tag_note)
                    einfo["notes"] = ";".join(prev_notes)
                else:
                    einfo["ext_added_bp"] = 0
            else:
                einfo["ext_added_bp"] = 0
        else:
            einfo["ext_added_bp"] = 0

        updated_ends[end_lbl] = einfo
        summary_rows.append(
            {
                "target_id": t_id,
                "end_label": end_lbl,
                "pre_grs_bp": pre_grs_bp,
                "post_grs_bp": post_grs_bp,
                "added_bp": max(0, post_grs_bp - pre_grs_bp),
                "ext_source": ext_source,
                "n_flye_contigs_total": n_flye_total,
                "n_flye_hops": n_flye_hops,
                "n_walk_hops": n_walk_hops,
                "reached_distal_telo": reached_telo,
                "ext_notes": ";".join(ext_notes) if ext_notes else "-",
            }
        )

    verified_seqs: dict[str, str] = {}
    for ctg, seq in s4_seqs.items():
        if ctg in s4_contig_edits:
            ed = s4_contig_edits[ctg]
            lt = ed["left_trim"]
            rt = ed["right_trim"]
            if lt + rt >= len(seq):
                raise ValueError(
                    f"Combined Stage 4B edits ({lt} + {rt}) exceed contig length {len(seq)} for {ctg}"
                )
            core = seq[lt : len(seq) - rt] if (lt > 0 or rt > 0) else seq
            verified_seqs[ctg] = ed["left_seq"] + core + ed["right_seq"]
        else:
            verified_seqs[ctg] = seq

    for einfo in updated_ends.values():
        ctg = einfo["contig"]
        if ctg in verified_seqs:
            einfo["verified_contig_len"] = len(verified_seqs[ctg])

    out_vg_p = Path(out_verified_genome)
    out_meta_p = Path(out_recon_meta)
    out_tsv_p = Path(out_summary_tsv)
    out_vg_p.parent.mkdir(parents=True, exist_ok=True)
    out_meta_p.parent.mkdir(parents=True, exist_ok=True)
    out_tsv_p.parent.mkdir(parents=True, exist_ok=True)

    write_fasta(out_vg_p, verified_seqs)
    out_meta = {
        "isolate_id": s4_meta["isolate_id"],
        "assembly_id": s4_meta["assembly_id"],
        "ends": updated_ends,
    }
    out_meta_p.write_text(json.dumps(out_meta, indent=2), encoding="utf-8")
    write_tsv(out_tsv_p, summary_rows, GERMLINE_ASSEMBLY_SUMMARY_COLUMNS)
    return out_meta


def cmd_extend_germline_grs(args: argparse.Namespace) -> None:
    extend_germline_grs(
        stage4a_genome=args.stage4a_genome,
        stage4a_meta_path=args.stage4a_meta,
        sanitized_fasta=args.sanitized_fasta,
        germline_ont_fastq=args.germline_ont_fastq,
        flye_assembly=args.flye_assembly,
        illumina_bam=args.illumina_bam,
        meme_path=args.meme_file,
        out_verified_genome=args.out_verified_genome,
        out_recon_meta=args.out_recon_meta,
        out_summary_tsv=args.out_summary_tsv,
        work_dir=args.work_dir,
        threads=args.threads,
        max_grs_bp=args.max_grs_bp,
        target_id=args.target_id,
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Phase 2 CBM/GRS prototype reconstruction pipeline")
    sub = p.add_subparsers(dest="subcommand", required=True)

    p_list = sub.add_parser("list-prototype-targets", help="Emit prototype targets or the full registered biological cohort")
    p_list.add_argument("--registry", required=True)
    p_list.add_argument("--cohort", action="store_true")
    p_list.add_argument("--index", type=int, default=None)
    p_list.add_argument("--target", default=None)
    p_list.add_argument("--no-header", action="store_true")

    p_synth = sub.add_parser("make-synth-cew1", help="Create CEW1_SYNTH_TRIM assembly and Phase 1 diagnosis TSVs")
    p_synth.add_argument("--cew1-fasta", required=True)
    p_synth.add_argument("--cew1-breaks-bed", required=True)
    p_synth.add_argument("--out-fasta", required=True)
    p_synth.add_argument("--out-diag-tsv", required=True)
    p_synth.add_argument("--out-tracts-tsv", required=True)

    p_san = sub.add_parser("sanitize-assembly", help="Trim somatic telomeres and fold-back artifacts cleanly")
    p_san.add_argument("--fasta", required=True)
    p_san.add_argument("--end-diagnosis", required=True)
    p_san.add_argument("--telomere-tracts", required=True)
    p_san.add_argument("--out-fasta", required=True)
    p_san.add_argument("--out-plan", required=True)

    p_rec = sub.add_parser("reconstruct-ends", help="Reconstruct GRS ends using tiered ONT/Illumina pipeline")
    p_rec.add_argument("--sanitized-fasta", required=True)
    p_rec.add_argument("--trim-plan", required=True)
    p_rec.add_argument("--ont-bam", required=True)
    p_rec.add_argument("--illumina-bam", default=None)
    p_rec.add_argument("--out-verified-genome", required=True)
    p_rec.add_argument("--out-recon-meta", required=True)
    p_rec.add_argument("--work-dir", required=True)
    p_rec.add_argument("--polish-ont-only", action="store_true")
    p_rec.add_argument("--meme-file", default=None)

    p_ver = sub.add_parser("verify-ends", help="Blinded verification on verified_genome.fa")
    p_ver.add_argument("--verified-genome", required=True)
    p_ver.add_argument("--recon-meta", required=True)
    p_ver.add_argument("--ont-bam", required=True)
    p_ver.add_argument("--illumina-bam", default=None)
    p_ver.add_argument("--replicate-illumina-bam", default=None)
    p_ver.add_argument("--out-dir", required=True)
    p_ver.add_argument("--target-id", required=True)
    p_ver.add_argument("--window-bp", type=int, default=200_000)
    p_ver.add_argument("--bin-bp", type=int, default=250)

    p_fin = sub.add_parser("finalize-cbms", help="Parse FIMO hits, compute CBM pileup metrics, and grade")
    p_fin.add_argument("--target-id", required=True)
    p_fin.add_argument("--out-dir", required=True)
    p_fin.add_argument("--fimo-tsv", required=True)
    p_fin.add_argument("--illumina-bam", default=None)
    p_fin.add_argument("--replicate-illumina-bam", default=None)
    p_fin.add_argument("--verified-genome", default=None)

    p_ext_ont = sub.add_parser("extract-germline-ont", help="Extract germline-enriched ONT read pool for Stage 4B")
    p_ext_ont.add_argument("--sanitized-fasta", required=True)
    p_ext_ont.add_argument("--trim-plan", required=True)
    p_ext_ont.add_argument("--stage4a-genome", required=True)
    p_ext_ont.add_argument("--stage4a-meta", required=True)
    p_ext_ont.add_argument("--ont-bam", required=True)
    p_ext_ont.add_argument("--out-fastq", required=True)
    p_ext_ont.add_argument("--out-stats-json", required=True)
    p_ext_ont.add_argument("--min-read-len", type=int, default=1000)
    p_ext_ont.add_argument("--max-tip-soma-reads", type=int, default=250)

    p_ext_grs = sub.add_parser("extend-germline-grs", help="Extend/rescue Stage 4A GRS ends via Flye + ONT read-walk")
    p_ext_grs.add_argument("--stage4a-genome", required=True)
    p_ext_grs.add_argument("--stage4a-meta", required=True)
    p_ext_grs.add_argument("--sanitized-fasta", required=True)
    p_ext_grs.add_argument("--germline-ont-fastq", required=True)
    p_ext_grs.add_argument("--flye-assembly", default=None)
    p_ext_grs.add_argument("--illumina-bam", default=None)
    p_ext_grs.add_argument("--meme-file", default=None)
    p_ext_grs.add_argument("--out-verified-genome", required=True)
    p_ext_grs.add_argument("--out-recon-meta", required=True)
    p_ext_grs.add_argument("--out-summary-tsv", required=True)
    p_ext_grs.add_argument("--work-dir", required=True)
    p_ext_grs.add_argument("--threads", type=int, default=8)
    p_ext_grs.add_argument("--max-grs-bp", type=int, default=190_000)
    p_ext_grs.add_argument("--target-id", default=None)

    return p


def main(argv: Optional[list[str]] = None) -> None:
    args = build_parser().parse_args(argv)
    if args.subcommand == "list-prototype-targets":
        cmd_list_prototype_targets(args)
    elif args.subcommand == "make-synth-cew1":
        cmd_make_synth_cew1(args)
    elif args.subcommand == "sanitize-assembly":
        cmd_sanitize_assembly(args)
    elif args.subcommand == "reconstruct-ends":
        cmd_reconstruct_ends(args)
    elif args.subcommand == "verify-ends":
        cmd_verify_ends(args)
    elif args.subcommand == "finalize-cbms":
        cmd_finalize_cbms(args)
    elif args.subcommand == "extract-germline-ont":
        cmd_extract_germline_ont(args)
    elif args.subcommand == "extend-germline-grs":
        cmd_extend_germline_grs(args)


if __name__ == "__main__":
    main()
