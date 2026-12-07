#!/usr/bin/env python3
"""Clean, from-scratch diagnosis of INSDC assembly chromosome ends in Oscheius tipulae.

Inspects assembled telomere tracts, CEW1 synteny/overhangs, contig-level depth
(detached GRS candidates), and tip-distance coverage plus soma-vs-germline soft-clip
signatures across all 12 chromosome ends without touching germline_patched/ assemblies.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

CHROMS = ("I", "II", "III", "IV", "V", "X")
SIDES = ("L", "R")
ALL_ENDS = [f"{c}-{s}" for c in CHROMS for s in SIDES]

# All 6 cyclic rotations of the canonical O. tipulae telomere hexamer on each strand.
POS_HEX_RX = re.compile(r"(?=(?:TTAGGC|TAGGCT|AGGCTT|GGCTTA|GCTTAG|CTTAGG))")
NEG_HEX_RX = re.compile(r"(?=(?:GCCTAA|CCTAAG|CTAAGC|TAAGCC|AAGCCT|AGCCTA))")


@dataclass
class TargetRow:
    idx: int
    isolate_id: str
    assembly_id: str
    insdc_accession: str
    fasta_path: str
    ont_accession: str
    ont_dir: str
    illumina_accession: str
    illumina_dir: str
    preexisting_ont_bam: str

    def to_tsv(self) -> str:
        return "\t".join(
            [
                str(self.idx),
                self.isolate_id,
                self.assembly_id,
                self.insdc_accession,
                self.fasta_path,
                self.ont_accession,
                self.ont_dir,
                self.illumina_accession,
                self.illumina_dir,
                self.preexisting_ont_bam,
            ]
        )


def open_text(path: str | Path):
    p = str(path)
    if p.endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8")
    return open(p, "rt", encoding="utf-8")


def load_targets(registry_path: str | Path) -> list[TargetRow]:
    """Load CEW1 control (idx=1) and the 20 PRJNA974388 INSDC isolates (idx=2..21)."""
    with open(registry_path, "rt", encoding="utf-8") as fh:
        data = json.load(fh)

    cew1_row: Optional[TargetRow] = None
    insdc_rows: list[TargetRow] = []

    for iso in data.get("isolates", []):
        iid = iso["isolate_id"]
        datasets = iso.get("sequencing_datasets", [])
        assemblies = iso.get("assemblies", [])

        if iid == "CEW1":
            prim = [a for a in assemblies if a.get("assembly_id") == "nxOscTipu1.primary"]
            if not prim:
                raise ValueError("CEW1 assembly nxOscTipu1.primary missing from registry")
            asm = prim[0]
            alns = asm.get("alignments") or []
            if not alns or not alns[0].get("bam"):
                raise ValueError("CEW1 preexisting ONT BAM missing from registry")
            ills = [
                s for s in datasets
                if s.get("platform") == "ILLUMINA_PE" and s.get("assay") == "WGS"
            ]
            ill_acc = ills[0]["source_uris"][0] if ills else "-"
            ill_dir = ills[0].get("lustre_scratch_path") or "-" if ills else "-"
            cew1_row = TargetRow(
                idx=1,
                isolate_id="CEW1",
                assembly_id=asm["assembly_id"],
                insdc_accession=asm.get("insdc_accession") or "-",
                fasta_path=asm["lustre_fasta_path"],
                ont_accession="-",
                ont_dir="-",
                illumina_accession=ill_acc,
                illumina_dir=ill_dir,
                preexisting_ont_bam=alns[0]["bam"],
            )
            continue

        pub_asms = [a for a in assemblies if a.get("scope_tier") == "PUBLIC_INSDC"]
        if not pub_asms:
            continue
        asm = pub_asms[0]
        onts = [
            s for s in datasets
            if s.get("platform") == "ONT" and s.get("bioproject") == "PRJNA974388"
        ]
        if not onts:
            raise ValueError(f"Missing PRJNA974388 ONT dataset for {iid}")
        ills = [
            s for s in datasets
            if s.get("platform") == "ILLUMINA_PE" and s.get("bioproject") == "PRJNA974388"
        ]
        ill_acc = ills[0]["source_uris"][0] if ills else "-"
        ill_dir = ills[0].get("lustre_scratch_path") or "-" if ills else "-"

        insdc_rows.append(
            TargetRow(
                idx=0,
                isolate_id=iid,
                assembly_id=asm["assembly_id"],
                insdc_accession=asm.get("insdc_accession") or "-",
                fasta_path=asm["lustre_fasta_path"],
                ont_accession=onts[0]["source_uris"][0],
                ont_dir=onts[0].get("lustre_scratch_path") or "-",
                illumina_accession=ill_acc,
                illumina_dir=ill_dir,
                preexisting_ont_bam="-",
            )
        )

    if cew1_row is None:
        raise ValueError("CEW1 isolate missing from registry")
    insdc_rows.sort(key=lambda r: r.isolate_id)
    for idx, row in enumerate(insdc_rows, start=2):
        row.idx = idx
    return [cew1_row] + insdc_rows


def load_fasta(path: str | Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur: Optional[str] = None
    buf: list[str] = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(buf)
    return seqs


def scan_telomere_tracts(
    seq: str,
    min_matched_bp: int = 18,
    min_density: float = 0.65,
    max_gap: int = 18,
    allowed_strands: tuple[str, ...] = ("+", "-"),
) -> list[dict[str, Any]]:
    """Scan a sequence for canonical TTAGGC (+) and GCCTAA (-) telomere tracts."""
    upper = seq.upper()
    contig_len = len(upper)
    tracts: list[dict[str, Any]] = []

    strand_rx = [("+", POS_HEX_RX), ("-", NEG_HEX_RX)]
    for strand, rx in strand_rx:
        if strand not in allowed_strands:
            continue
        intervals: list[tuple[int, int]] = []
        for m in rx.finditer(upper):
            s = m.start()
            e = s + 6
            if intervals and s <= intervals[-1][1]:
                intervals[-1] = (intervals[-1][0], max(intervals[-1][1], e))
            else:
                intervals.append((s, e))

        if not intervals:
            continue

        groups: list[list[tuple[int, int]]] = [[intervals[0]]]
        for s, e in intervals[1:]:
            if s - groups[-1][-1][1] <= max_gap:
                groups[-1].append((s, e))
            else:
                groups.append([(s, e)])

        for grp in groups:
            t_start = grp[0][0]
            t_end = grp[-1][1]
            t_len = t_end - t_start
            matched_bp = sum(e - s for s, e in grp)
            density = matched_bp / t_len if t_len > 0 else 0.0
            if matched_bp >= min_matched_bp and density >= min_density:
                dist_left = t_start
                dist_right = contig_len - t_end
                if dist_left <= 500 and (dist_left <= dist_right or dist_right > 500):
                    pos_class = "TERMINAL_LEFT"
                elif dist_right <= 500:
                    pos_class = "TERMINAL_RIGHT"
                elif dist_left < 200_000 or dist_right < 200_000:
                    pos_class = "SUBTERMINAL_INTERNAL"
                else:
                    pos_class = "DEEP_INTERNAL"
                tracts.append(
                    {
                        "start": t_start,
                        "end": t_end,
                        "strand": strand,
                        "tract_len": t_len,
                        "matched_bp": matched_bp,
                        "density": round(density, 4),
                        "position_class": pos_class,
                        "dist_left": dist_left,
                        "dist_right": dist_right,
                    }
                )
    tracts.sort(key=lambda x: (x["start"], x["strand"]))
    return tracts


def count_canonical_hex_bp(seq: str, strand: str) -> int:
    """Count bases covered by canonical telomere hexamers on a single strand."""
    upper = seq.upper()
    rx = POS_HEX_RX if strand == "+" else NEG_HEX_RX
    covered = 0
    cur_s = -1
    cur_e = -1
    for m in rx.finditer(upper):
        s = m.start()
        e = s + 6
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
    return covered


def load_cew1_fai(path: str | Path) -> dict[str, int]:
    lens: dict[str, int] = {}
    with open_text(path) as fh:
        for line in fh:
            cols = line.strip().split("\t")
            if len(cols) >= 2 and cols[0] in CHROMS:
                lens[cols[0]] = int(cols[1])
    return lens


def load_cew1_breaks(path: str | Path, cew1_lens: dict[str, int]) -> dict[str, int]:
    by_chr: dict[str, list[int]] = defaultdict(list)
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            chrom = cols[0]
            if chrom not in CHROMS:
                continue
            by_chr[chrom].append(int(cols[1]))
    breaks: dict[str, int] = {}
    for chrom in CHROMS:
        pts = sorted(by_chr.get(chrom, []))
        if len(pts) >= 2:
            breaks[f"{chrom}-L"] = pts[0]
            breaks[f"{chrom}-R"] = cew1_lens[chrom] - pts[-1]
        else:
            breaks[f"{chrom}-L"] = -1
            breaks[f"{chrom}-R"] = -1
    return breaks


@dataclass
class PafRecord:
    qname: str
    qlen: int
    qstart: int
    qend: int
    strand: str
    tname: str
    tlen: int
    tstart: int
    tend: int
    nmatch: int
    alen: int
    mapq: int


def parse_paf(path: str | Path) -> list[PafRecord]:
    recs: list[PafRecord] = []
    with open_text(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 12:
                continue
            tags = cols[12:]
            tp_tags = [t for t in tags if t.startswith("tp:A:")]
            if tp_tags and tp_tags[0] == "tp:A:S":
                continue
            tname = cols[5]
            if tname not in CHROMS:
                continue
            recs.append(
                PafRecord(
                    qname=cols[0],
                    qlen=int(cols[1]),
                    qstart=int(cols[2]),
                    qend=int(cols[3]),
                    strand=cols[4],
                    tname=tname,
                    tlen=int(cols[6]),
                    tstart=int(cols[7]),
                    tend=int(cols[8]),
                    nmatch=int(cols[9]),
                    alen=int(cols[10]),
                    mapq=int(cols[11]),
                )
            )
    return recs


def assign_chromosome_ends(
    contig_lens: dict[str, int],
    cew1_lens: dict[str, int],
    cew1_breaks_grs_bp: dict[str, int],
    paf_path: Optional[str | Path],
    is_cew1_self: bool,
) -> tuple[dict[str, dict[str, Any]], dict[str, tuple[str, int]]]:
    """Assign each of the 12 chromosome ends to a contig tip and flag distal rearrangements."""
    assignments: dict[str, dict[str, Any]] = {}
    contig_best_chr: dict[str, tuple[str, int]] = {}

    if is_cew1_self:
        for chrom in CHROMS:
            clen = contig_lens[chrom]
            contig_best_chr[chrom] = (chrom, clen)
            for side in SIDES:
                end_lbl = f"{chrom}-{side}"
                assignments[end_lbl] = {
                    "end_label": end_lbl,
                    "chrom": chrom,
                    "side": side,
                    "contig": chrom,
                    "contig_len": clen,
                    "distal_tip": "START" if side == "L" else "END",
                    "main_strand": "+",
                    "anchor_conf": "SELF",
                    "distal_unaligned_overhang_bp": 0,
                    "cew1_aligned_past_break_bp": cew1_breaks_grs_bp.get(end_lbl, -1),
                    "chimeric_distal_fusion": False,
                    "distal_other_chr_hit": "-",
                }
        return assignments, contig_best_chr

    if not paf_path:
        raise ValueError("--cew1-paf is required unless --is-cew1-self is set")

    recs = parse_paf(paf_path)
    by_q: dict[str, list[PafRecord]] = defaultdict(list)
    by_q_chr: dict[tuple[str, str], list[PafRecord]] = defaultdict(list)
    for r in recs:
        if r.mapq >= 20 and r.alen >= 1000:
            by_q[r.qname].append(r)
            by_q_chr[(r.qname, r.tname)].append(r)

    for qname, bl in by_q.items():
        chr_bases: dict[str, int] = defaultdict(int)
        for b in bl:
            chr_bases[b.tname] += b.alen
        best_c, best_bp = max(chr_bases.items(), key=lambda x: x[1])
        contig_best_chr[qname] = (best_c, best_bp)

    for chrom in CHROMS:
        tlen = cew1_lens[chrom]
        # Candidate contigs genuinely carrying this chromosome (>=20 kb aligned, or best_chr == chrom).
        cand_contigs = {
            q for (q, t), bl in by_q_chr.items()
            if t == chrom and (sum(b.alen for b in bl) >= 20_000 or contig_best_chr.get(q, ("", 0))[0] == chrom)
        }

        for side in SIDES:
            end_lbl = f"{chrom}-{side}"
            l_break = cew1_breaks_grs_bp.get(f"{chrom}-L", -1)
            r_break = tlen - cew1_breaks_grs_bp.get(f"{chrom}-R", -1)

            best_block: Optional[PafRecord] = None
            conf = "HIGH"
            for min_alen, max_tip_dist, tag in (
                (5000, 500_000, "HIGH"),
                (1000, 500_000, "LOW_CONF_ANCHOR"),
                (1000, 1_500_000, "LOW_CONF_ANCHOR"),
            ):
                hits: list[PafRecord] = []
                for q in cand_contigs:
                    for b in by_q_chr[(q, chrom)]:
                        if b.alen < min_alen:
                            continue
                        if side == "L" and b.tstart <= max_tip_dist:
                            hits.append(b)
                        elif side == "R" and b.tend >= tlen - max_tip_dist:
                            hits.append(b)
                if hits:
                    if side == "L":
                        best_block = min(hits, key=lambda b: (b.tstart, -b.alen))
                    else:
                        best_block = max(hits, key=lambda b: (b.tend, b.alen))
                    conf = tag
                    break

            if best_block is None:
                assignments[end_lbl] = {
                    "end_label": end_lbl,
                    "chrom": chrom,
                    "side": side,
                    "contig": "-",
                    "contig_len": 0,
                    "distal_tip": "-",
                    "main_strand": "-",
                    "anchor_conf": "NONE",
                    "distal_unaligned_overhang_bp": -1,
                    "cew1_aligned_past_break_bp": -1,
                    "chimeric_distal_fusion": False,
                    "distal_other_chr_hit": "-",
                }
                continue

            qname = best_block.qname
            qlen = contig_lens.get(qname, best_block.qlen)
            same_chr_blocks = by_q_chr[(qname, chrom)]
            plus_bp = sum(b.alen for b in same_chr_blocks if b.strand == "+")
            minus_bp = sum(b.alen for b in same_chr_blocks if b.strand == "-")
            main_strand = "+" if plus_bp >= minus_bp else "-"

            if (side == "L" and main_strand == "+") or (side == "R" and main_strand == "-"):
                distal_tip = "START"
            else:
                distal_tip = "END"

            # Anchor span on the chosen contig near this tip.
            main_blocks = [b for b in same_chr_blocks if b.strand == main_strand and b.alen >= 5000]
            if not main_blocks:
                main_blocks = same_chr_blocks
            if distal_tip == "START":
                outer_main = min(main_blocks, key=lambda b: b.qstart)
                overhang_bp = min(b.qstart for b in same_chr_blocks)
                overhang_span = (0, outer_main.qstart)
            else:
                outer_main = max(main_blocks, key=lambda b: b.qend)
                overhang_bp = qlen - max(b.qend for b in same_chr_blocks)
                overhang_span = (outer_main.qend, qlen)

            if side == "L":
                cew1_past_bp = (l_break - best_block.tstart) if l_break >= 0 else -1
            else:
                cew1_past_bp = (best_block.tend - r_break) if r_break >= 0 else -1

            # Check for non-syntenic blocks distally inside the overhang.
            other_hits: list[str] = []
            chimeric_fusion = False
            for b in by_q[qname]:
                if b.alen < 5000:
                    continue
                if b.tname == chrom:
                    # Only flag distant same-chr jumps (>500 kb outside main anchor) of >=50 kb.
                    overlaps_main = b.tstart <= best_block.tend and b.tend >= best_block.tstart
                    dist_jump = 0 if overlaps_main else min(
                        abs(b.tstart - best_block.tend),
                        abs(best_block.tstart - b.tend),
                    )
                    if dist_jump <= 500_000:
                        continue
                in_overhang = (
                    (distal_tip == "START" and b.qend <= overhang_span[1] + 500)
                    or (distal_tip == "END" and b.qstart >= overhang_span[0] - 500)
                )
                if in_overhang:
                    other_hits.append(f"{b.tname}:{b.tstart}-{b.tend}({b.alen}bp)")
                    if b.alen >= 50_000:
                        chimeric_fusion = True

            assignments[end_lbl] = {
                "end_label": end_lbl,
                "chrom": chrom,
                "side": side,
                "contig": qname,
                "contig_len": qlen,
                "distal_tip": distal_tip,
                "main_strand": main_strand,
                "anchor_conf": conf,
                "distal_unaligned_overhang_bp": overhang_bp,
                "cew1_aligned_past_break_bp": cew1_past_bp,
                "chimeric_distal_fusion": chimeric_fusion,
                "distal_other_chr_hit": ";".join(other_hits) if other_hits else "-",
            }

    return assignments, contig_best_chr


def add_span_to_bins(cov: list[float], diff: list[float], rs: int, re: int, bin_bp: int) -> None:
    """Accumulate exact base-level coverage on [rs, re) into bins via O(1) difference array."""
    if re <= rs:
        return
    n_bins = len(cov)
    b0 = rs // bin_bp
    b1 = (re - 1) // bin_bp
    if b0 >= n_bins:
        return
    if b1 >= n_bins:
        b1 = n_bins - 1
        re = min(re, n_bins * bin_bp)
    if b0 == b1:
        cov[b0] += re - rs
    else:
        cov[b0] += (b0 + 1) * bin_bp - rs
        cov[b1] += re - b1 * bin_bp
        if b1 - b0 > 1:
            diff[b0 + 1] += bin_bp
            diff[b1] -= bin_bp


def finalize_bins(cov: list[float], diff: list[float], bin_bp: int, seq_len: int) -> list[float]:
    n_bins = len(cov)
    out = [0.0] * n_bins
    running = 0.0
    for i in range(n_bins):
        running += diff[i]
        width = bin_bp if i < n_bins - 1 else (seq_len - i * bin_bp)
        width = max(width, 1)
        out[i] = (cov[i] + running) / width
    return out


def is_telo_clip(proximal_seq: str, adjacent_60: str, canon_strand: str) -> bool:
    """True if proximal soft-clip starts with a canonical telomere tract."""
    tracts = scan_telomere_tracts(
        proximal_seq,
        min_matched_bp=18,
        min_density=0.50,
        max_gap=18,
        allowed_strands=(canon_strand,),
    )
    if tracts:
        return True
    return count_canonical_hex_bp(adjacent_60, canon_strand) >= 18


def extract_distal_clip_slices(
    seq: str,
    ct: list[tuple[int, int]],
    ref_start: int,
    ref_end: int,
    contig_len: int,
    distal_tip: str,
) -> Optional[tuple[int, int, str, str, str]]:
    """Return (d_clip, clip_len, proximal_150, adjacent_60, outward_300plus) or None."""
    if not ct or not seq:
        return None
    if distal_tip == "START":
        if ct[0][0] != 4:
            return None
        clip_len = ct[0][1]
        clip_seq = seq[:clip_len]
        d_clip = ref_start
        prox = clip_seq[-150:]
        adj = clip_seq[-60:]
        outward = clip_seq[:-300] if clip_len > 300 else ""
        return d_clip, clip_len, prox, adj, outward
    if ct[-1][0] != 4:
        return None
    clip_len = ct[-1][1]
    clip_seq = seq[-clip_len:]
    d_clip = contig_len - ref_end
    prox = clip_seq[:150]
    adj = clip_seq[:60]
    outward = clip_seq[300:] if clip_len > 300 else ""
    return d_clip, clip_len, prox, adj, outward


def cluster_clip_events(
    events: list[dict[str, Any]],
    tol_bp: int,
    is_nontelo: bool = False,
) -> list[dict[str, Any]]:
    """Single-linkage cluster clip positions sorted by d_clip."""
    if not events:
        return []
    ordered = sorted(events, key=lambda e: e["d_clip"])
    groups: list[list[dict[str, Any]]] = [[ordered[0]]]
    for ev in ordered[1:]:
        if ev["d_clip"] - groups[-1][-1]["d_clip"] <= tol_bp:
            groups[-1].append(ev)
        else:
            groups.append([ev])

    peaks: list[dict[str, Any]] = []
    for grp in groups:
        ds = [e["d_clip"] for e in grp]
        peak: dict[str, Any] = {
            "peak_d": int(round(statistics.median(ds))),
            "n_reads": len(grp),
            "min_d": min(ds),
            "max_d": max(ds),
        }
        if is_nontelo:
            clens = [e["clip_len"] for e in grp]
            peak["median_clip_len"] = int(round(statistics.median(clens)))
            peak["max_clip_len"] = max(clens)
            peak["n_with_distal_germ_telo"] = sum(1 for e in grp if e.get("has_distal_germ_telo"))
            peak["n_with_sa_tag"] = sum(1 for e in grp if e.get("has_sa_tag"))
        peaks.append(peak)
    peaks.sort(key=lambda p: (-p["n_reads"], p["peak_d"]))
    return peaks


def scan_bam_contig_and_ends(
    bam_path: Optional[str | Path],
    contig_lens: dict[str, int],
    end_specs_by_contig: dict[str, list[dict[str, Any]]],
    mapq_min: int,
    bin_bp: int,
    window_bp: int,
    is_ont: bool,
) -> dict[str, Any]:
    """Single linear pass over a BAM file collecting contig bins plus end profiles."""
    contig_cov_filt: dict[str, list[float]] = {}
    contig_cov_all: dict[str, list[float]] = {}
    end_data: dict[str, dict[str, Any]] = {}

    if not bam_path:
        return {"contig_filt": contig_cov_filt, "contig_all": contig_cov_all, "ends": end_data}

    import pysam

    min_telo_clip = 30 if is_ont else 15
    min_nontelo_clip = 200 if is_ont else 20

    for end_list in end_specs_by_contig.values():
        for spec in end_list:
            w = min(spec["contig_len"], window_bp)
            nb = math.ceil(w / bin_bp)
            end_data[spec["end_label"]] = {
                "W": w,
                "cov_filt": [0.0] * nb,
                "diff_filt": [0.0] * (nb + 1),
                "cov_all": [0.0] * nb,
                "diff_all": [0.0] * (nb + 1),
                "telo_events": [],
                "nontelo_events": [],
                "span_intervals": [],
            }

    with pysam.AlignmentFile(str(bam_path), "rb") as sam:
        bam_refs = set(sam.references)
        for ctg, clen in contig_lens.items():
            nb_ctg = math.ceil(clen / bin_bp)
            cov_f = [0.0] * nb_ctg
            diff_f = [0.0] * (nb_ctg + 1)
            cov_a = [0.0] * nb_ctg
            diff_a = [0.0] * (nb_ctg + 1)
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

                    add_span_to_bins(cov_a, diff_a, rs, re_clamped, bin_bp)
                    if mq >= mapq_min:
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

                        if d1 > d0:
                            add_span_to_bins(ed["cov_all"], ed["diff_all"], d0, d1, bin_bp)
                            if mq >= mapq_min:
                                add_span_to_bins(ed["cov_filt"], ed["diff_filt"], d0, d1, bin_bp)

                        if mq >= mapq_min:
                            if is_ont and (d1 - d0) >= 400:
                                ed["span_intervals"].append((d0, d1))
                            ct = read.cigartuples
                            seq = read.query_sequence
                            sliced = extract_distal_clip_slices(seq, ct, rs, re_pos, clen, tip) if seq else None
                            if sliced is not None:
                                d_clip, clip_len, prox, adj, outward = sliced
                                if 0 <= d_clip < w:
                                    c_strand = "-" if tip == "START" else "+"
                                    telo_hit = is_telo_clip(prox, adj, c_strand)
                                    if clip_len >= min_telo_clip and telo_hit:
                                        ed["telo_events"].append({"d_clip": d_clip, "clip_len": clip_len})
                                    elif clip_len >= min_nontelo_clip and not telo_hit:
                                        has_dist_telo = False
                                        if is_ont and len(outward) >= 18:
                                            has_dist_telo = bool(
                                                scan_telomere_tracts(
                                                    outward,
                                                    min_matched_bp=18,
                                                    min_density=0.50,
                                                    max_gap=18,
                                                    allowed_strands=(c_strand,),
                                                )
                                            )
                                        ed["nontelo_events"].append(
                                            {
                                                "d_clip": d_clip,
                                                "clip_len": clip_len,
                                                "has_distal_germ_telo": has_dist_telo,
                                                "has_sa_tag": read.has_tag("SA"),
                                            }
                                        )

            contig_cov_filt[ctg] = finalize_bins(cov_f, diff_f, bin_bp, clen)
            contig_cov_all[ctg] = finalize_bins(cov_a, diff_a, bin_bp, clen)
            for spec in specs:
                ed = end_data[spec["end_label"]]
                w = ed["W"]
                ed["bins_filt"] = finalize_bins(ed["cov_filt"], ed["diff_filt"], bin_bp, w)
                ed["bins_all"] = finalize_bins(ed["cov_all"], ed["diff_all"], bin_bp, w)
                del ed["cov_filt"], ed["diff_filt"], ed["cov_all"], ed["diff_all"]

    return {"contig_filt": contig_cov_filt, "contig_all": contig_cov_all, "ends": end_data}


def compute_genome_median(contig_bins: dict[str, list[float]], contig_lens: dict[str, int]) -> float:
    """Compute somatic baseline median depth from the middle 50% of the 6 largest contigs."""
    if not contig_bins:
        return 0.0
    large = sorted(
        [(clen, ctg) for ctg, clen in contig_lens.items() if clen >= 1_000_000 and ctg in contig_bins],
        reverse=True,
    )
    if large:
        chosen = [ctg for _, ctg in large[:6]]
    else:
        chosen = [ctg for _, ctg in sorted(((l, c) for c, l in contig_lens.items() if c in contig_bins), reverse=True)[:6]]

    vals: list[float] = []
    for ctg in chosen:
        bins = contig_bins[ctg]
        n = len(bins)
        lo = n // 4
        hi = max(lo + 1, (3 * n) // 4)
        vals.extend(bins[lo:hi])
    if not vals:
        return 0.0
    med = float(statistics.median(vals))
    return med


def window_median(
    bins: list[float],
    d_start: int,
    d_end: int,
    bin_bp: int,
    masked_bins: set[int],
    allow_masked_fallback: bool = False,
) -> float:
    if not bins or d_end <= d_start:
        return 0.0
    b0 = max(0, d_start // bin_bp)
    b1 = min(len(bins), math.ceil(d_end / bin_bp))
    vals = [bins[i] for i in range(b0, b1) if i not in masked_bins]
    if not vals and allow_masked_fallback:
        vals = [bins[i] for i in range(b0, b1)]
    return float(statistics.median(vals)) if vals else 0.0


def count_spanning_reads(span_intervals: list[tuple[int, int]], d_break: int, flank_bp: int = 200) -> int:
    if d_break < 0:
        return 0
    left = d_break - flank_bp
    right = d_break + flank_bp
    return sum(1 for d0, d1 in span_intervals if d0 <= left and d1 >= right)


def detect_best_step_change(
    ont_rel_bins: list[float],
    ont_all_rel_bins: list[float],
    ill_rel_bins: list[float],
    masked_bins: set[int],
    min_d: int,
    max_d: int,
    bin_bp: int,
) -> Optional[tuple[int, float, float, float, float]]:
    """Scan clip-independently for the strongest outward-low to inward-somatic depth step."""
    if not ont_rel_bins or max_d <= min_d + bin_bp:
        return None
    b_min = math.ceil(min_d / bin_bp)
    b_max = min(len(ont_rel_bins) - 4, max_d // bin_bp)
    best: Optional[tuple[float, int, float, float, float, float]] = None

    for b in range(b_min, b_max + 1):
        if b in masked_bins:
            continue
        d_b = b * bin_bp
        out_start = max(0, d_b - 5000)
        # Collect unmasked outward and inward bins.
        b_out0 = out_start // bin_bp
        out_idx = [i for i in range(b_out0, b) if i not in masked_bins]
        in_idx = [i for i in range(b + 1, min(len(ont_rel_bins), b + 41)) if i not in masked_bins]
        if len(out_idx) < 2 or len(in_idx) < 4:
            continue
        out_ont = float(statistics.median([ont_rel_bins[i] for i in out_idx]))
        in_ont = float(statistics.median([ont_rel_bins[i] for i in in_idx]))
        if in_ont < 0.45 or out_ont > 0.30 or (out_ont / in_ont) > 0.35:
            continue

        # Guard against MAPQ=0 collapse on inverted duplicate fold-back arms.
        if ont_all_rel_bins:
            out_ont_all = float(statistics.median([ont_all_rel_bins[i] for i in out_idx]))
            in_ont_all = float(statistics.median([ont_all_rel_bins[i] for i in in_idx]))
            if in_ont_all <= 0 or out_ont_all > 0.45 or (out_ont_all / in_ont_all) > 0.55:
                continue

        in_ill = window_median(ill_rel_bins, d_b + bin_bp, d_b + 10_250, bin_bp, masked_bins) if ill_rel_bins else -1.0
        out_ill = window_median(ill_rel_bins, out_start, d_b, bin_bp, masked_bins) if ill_rel_bins else -1.0
        if ill_rel_bins and in_ill >= 0.45 and out_ill > 0.45:
            continue

        score = in_ont - out_ont
        if best is None or score > best[0]:
            best = (score, d_b, in_ont, out_ont, in_ill, out_ill)

    if best is None:
        return None
    return best[1], best[2], best[3], best[4], best[5]


def classify_chromosome_end(
    spec: dict[str, Any],
    tracts_contig: list[dict[str, Any]],
    ont_end: Optional[dict[str, Any]],
    ill_end: Optional[dict[str, Any]],
    gmed_ont: float,
    gmed_ill: float,
    cew1_grs_bp: int,
    bin_bp: int = 250,
    window_bp: int = 200_000,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Classify one chromosome end into one of the 8 mutually exclusive diagnostic classes."""
    end_lbl = spec["end_label"]
    chrom = spec["chrom"]
    side = spec["side"]
    contig = spec["contig"]
    clen = spec["contig_len"]
    tip = spec["distal_tip"]

    base_row: dict[str, Any] = {
        "isolate_id": spec["isolate_id"],
        "assembly_id": spec["assembly_id"],
        "chrom": chrom,
        "side": side,
        "end_label": end_lbl,
        "diagnosis_class": "UNASSIGNED_OR_BROKEN",
        "contig": contig,
        "contig_len": clen,
        "distal_tip": tip,
        "main_strand": spec["main_strand"],
        "anchor_conf": spec["anchor_conf"],
        "distal_unaligned_overhang_bp": spec["distal_unaligned_overhang_bp"],
        "cew1_aligned_past_break_bp": spec["cew1_aligned_past_break_bp"],
        "chimeric_distal_fusion": spec["chimeric_distal_fusion"],
        "distal_other_chr_hit": spec["distal_other_chr_hit"],
        "has_terminal_telo": False,
        "terminal_telo_len_bp": 0,
        "terminal_telo_matched_bp": 0,
        "terminal_telo_strand": "-",
        "has_any_internal_telo": False,
        "n_internal_telos": 0,
        "internal_telo_coords": "-",
        "internal_telo_subtype": "-",
        "genome_median_ont_depth": round(gmed_ont, 2),
        "genome_median_ill_depth": round(gmed_ill, 2),
        "proximal_ont_rel_depth": 0.0,
        "proximal_ont_all_rel_depth": 0.0,
        "proximal_ill_rel_depth": -1.0,
        "is_rdna_or_repeat": False,
        "break_d": -1,
        "break_source": "-",
        "break_inward_ont_rel": -1.0,
        "break_outward_ont_rel": -1.0,
        "break_inward_ill_rel": -1.0,
        "break_outward_ill_rel": -1.0,
        "germline_spanning_ont_reads": 0,
        "ont_telo_peak_d": -1,
        "ont_telo_peak_reads": 0,
        "ill_telo_peak_d": -1,
        "ill_telo_peak_reads": 0,
        "tip_or_telo_edge_d": 0,
        "ont_telo_clips_at_tip": 0,
        "ill_telo_clips_at_tip": 0,
        "germ_nontelo_ont_clips_at_telo_or_tip": 0,
        "germ_nontelo_peak_d": -1,
        "germ_nontelo_peak_reads": 0,
        "germ_nontelo_median_clip_len": 0,
        "germ_nontelo_max_clip_len": 0,
        "germ_nontelo_with_distal_telo": 0,
        "germ_nontelo_with_sa_tag": 0,
        "germ_nontelo_ill_clips_at_telo_or_tip": 0,
        "cew1_break_grs_bp": cew1_grs_bp,
    }

    if contig == "-" or clen == 0 or ont_end is None:
        return base_row, {"end_label": end_lbl, "diagnosis_class": "UNASSIGNED_OR_BROKEN"}

    w = ont_end["W"]
    canon_strand = "-" if tip == "START" else "+"

    # Transform assembly telomere tracts inside [0, w) to tip-distance d coordinates.
    tracts_d: list[dict[str, Any]] = []
    for t in tracts_contig:
        if tip == "START":
            d0, d1 = t["start"], t["end"]
        else:
            d0, d1 = clen - t["end"], clen - t["start"]
        if d0 < w and d1 > 0:
            tracts_d.append(
                {
                    "d_start": max(0, d0),
                    "d_end": min(w, d1),
                    "strand": t["strand"],
                    "matched_bp": t["matched_bp"],
                    "density": t["density"],
                }
            )
    tracts_d.sort(key=lambda x: x["d_start"])

    # Identify contiguous canonical terminal telomere cap (chaining sub-tracts within 500 bp).
    terminal_tracts: list[dict[str, Any]] = []
    terminal_end_d = 0
    for t in tracts_d:
        if t["strand"] == canon_strand and t["d_start"] <= max(500, terminal_end_d + 500):
            terminal_tracts.append(t)
            terminal_end_d = max(terminal_end_d, t["d_end"])

    has_terminal_telo = len(terminal_tracts) > 0
    term_matched = sum(t["matched_bp"] for t in terminal_tracts)
    internal_tracts = [t for t in tracts_d if t not in terminal_tracts and t["d_start"] > 500]
    internal_artifact_cands = [t for t in internal_tracts if t["d_start"] > max(500, terminal_end_d + 500)]

    base_row["has_terminal_telo"] = has_terminal_telo
    base_row["terminal_telo_len_bp"] = terminal_end_d
    base_row["terminal_telo_matched_bp"] = term_matched
    base_row["terminal_telo_strand"] = canon_strand if has_terminal_telo else "-"
    base_row["tip_or_telo_edge_d"] = terminal_end_d
    base_row["has_any_internal_telo"] = len(internal_tracts) > 0
    base_row["n_internal_telos"] = len(internal_tracts)
    if internal_tracts:
        base_row["internal_telo_coords"] = ";".join(
            f"{t['d_start']}-{t['d_end']}({t['strand']}:{t['matched_bp']}bp)" for t in internal_tracts
        )

    # Mask bins overlapping any telomere tract.
    masked_bins: set[int] = set()
    for t in tracts_d:
        for b in range(t["d_start"] // bin_bp, math.ceil(t["d_end"] / bin_bp)):
            masked_bins.add(b)

    ont_rel = [x / gmed_ont if gmed_ont > 0 else 0.0 for x in ont_end["bins_filt"]]
    ont_all_rel = [x / gmed_ont if gmed_ont > 0 else 0.0 for x in ont_end["bins_all"]]
    ill_rel = (
        [x / gmed_ill if gmed_ill > 0 else 0.0 for x in ill_end["bins_filt"]]
        if (ill_end is not None and gmed_ill > 0)
        else []
    )

    # Proximal window relative depth just inward of terminal telomere.
    prox_start = terminal_end_d
    prox_end = min(w, terminal_end_d + 30_000)
    prox_ont = window_median(ont_rel, prox_start, prox_end, bin_bp, masked_bins, allow_masked_fallback=True)
    prox_ont_all = window_median(ont_all_rel, prox_start, prox_end, bin_bp, masked_bins, allow_masked_fallback=True)
    prox_ill = window_median(ill_rel, prox_start, prox_end, bin_bp, masked_bins, allow_masked_fallback=True) if ill_rel else -1.0

    inward_5k_ont = window_median(
        ont_rel,
        terminal_end_d + 500,
        min(w, terminal_end_d + 5500),
        bin_bp,
        masked_bins,
        allow_masked_fallback=True,
    )
    inward_5k_ill = (
        window_median(
            ill_rel,
            terminal_end_d + 500,
            min(w, terminal_end_d + 5500),
            bin_bp,
            masked_bins,
            allow_masked_fallback=True,
        )
        if ill_rel
        else -1.0
    )

    is_repeat_or_rdna = (
        prox_ont >= 3.0
        or prox_ont_all >= 3.0
        or (prox_ont < 0.15 and prox_ont_all >= 0.45)
    )
    base_row["proximal_ont_rel_depth"] = round(prox_ont, 3)
    base_row["proximal_ont_all_rel_depth"] = round(prox_ont_all, 3)
    base_row["proximal_ill_rel_depth"] = round(prox_ill, 3) if prox_ill >= 0 else -1.0
    base_row["is_rdna_or_repeat"] = is_repeat_or_rdna

    ont_telo_peaks = cluster_clip_events(ont_end["telo_events"], tol_bp=50, is_nontelo=False)
    ont_nontelo_peaks = cluster_clip_events(ont_end["nontelo_events"], tol_bp=100, is_nontelo=True)
    ill_telo_peaks = cluster_clip_events(ill_end["telo_events"], tol_bp=15, is_nontelo=False) if ill_end else []
    ill_nontelo_peaks = cluster_clip_events(ill_end["nontelo_events"], tol_bp=20, is_nontelo=True) if ill_end else []

    if ont_telo_peaks:
        base_row["ont_telo_peak_d"] = ont_telo_peaks[0]["peak_d"]
        base_row["ont_telo_peak_reads"] = ont_telo_peaks[0]["n_reads"]
    if ill_telo_peaks:
        base_row["ill_telo_peak_d"] = ill_telo_peaks[0]["peak_d"]
        base_row["ill_telo_peak_reads"] = ill_telo_peaks[0]["n_reads"]

    tip_ont_telo = sum(e["n_reads"] for e in ont_telo_peaks if e["peak_d"] <= 500)
    tip_ill_telo = sum(e["n_reads"] for e in ill_telo_peaks if e["peak_d"] <= 500)
    base_row["ont_telo_clips_at_tip"] = tip_ont_telo
    base_row["ill_telo_clips_at_tip"] = tip_ill_telo

    # Germline non-telomeric clips near terminal telomere edge (or contig tip if no terminal telo).
    edge_lo = max(0, terminal_end_d - 500) if has_terminal_telo else 0
    edge_hi = (terminal_end_d + 500) if has_terminal_telo else 500
    edge_ont_events = [e for e in ont_end["nontelo_events"] if edge_lo <= e["d_clip"] <= edge_hi]
    edge_ill_events = (
        [e for e in ill_end["nontelo_events"] if edge_lo <= e["d_clip"] <= edge_hi] if ill_end else []
    )
    base_row["germ_nontelo_ont_clips_at_telo_or_tip"] = len(edge_ont_events)
    base_row["germ_nontelo_ill_clips_at_telo_or_tip"] = len(edge_ill_events)
    if edge_ont_events:
        clens = [e["clip_len"] for e in edge_ont_events]
        base_row["germ_nontelo_peak_d"] = int(round(statistics.median([e["d_clip"] for e in edge_ont_events])))
        base_row["germ_nontelo_peak_reads"] = len(edge_ont_events)
        base_row["germ_nontelo_median_clip_len"] = int(round(statistics.median(clens)))
        base_row["germ_nontelo_max_clip_len"] = max(clens)
        base_row["germ_nontelo_with_distal_telo"] = sum(1 for e in edge_ont_events if e.get("has_distal_germ_telo"))
        base_row["germ_nontelo_with_sa_tag"] = sum(1 for e in edge_ont_events if e.get("has_sa_tag"))
    elif ont_nontelo_peaks:
        top_nt = ont_nontelo_peaks[0]
        base_row["germ_nontelo_peak_d"] = top_nt["peak_d"]
        base_row["germ_nontelo_peak_reads"] = top_nt["n_reads"]
        base_row["germ_nontelo_median_clip_len"] = top_nt["median_clip_len"]
        base_row["germ_nontelo_max_clip_len"] = top_nt["max_clip_len"]
        base_row["germ_nontelo_with_distal_telo"] = top_nt["n_with_distal_germ_telo"]
        base_row["germ_nontelo_with_sa_tag"] = top_nt["n_with_sa_tag"]

    # Evaluate internal somatic break candidates (> terminal_end_d + 300 and > 500).
    min_internal_d = max(500, terminal_end_d + 300)
    break_cand: Optional[tuple[int, str, float, float, float, float, int]] = None

    # Candidate 1: strong TELO_CLIP peaks at internal coordinate.
    strong_internal_peaks: list[tuple[int, int]] = []
    for p in ont_telo_peaks:
        if p["peak_d"] <= min_internal_d:
            continue
        ill_match = sum(ip["n_reads"] for ip in ill_telo_peaks if abs(ip["peak_d"] - p["peak_d"]) <= 150)
        if p["n_reads"] >= 3 or (p["n_reads"] >= 2 and ill_match >= 2):
            strong_internal_peaks.append((p["peak_d"], p["n_reads"] + ill_match))
    for ip in ill_telo_peaks:
        if ip["peak_d"] <= min_internal_d or ip["n_reads"] < 5:
            continue
        if not any(abs(d - ip["peak_d"]) <= 150 for d, _ in strong_internal_peaks):
            strong_internal_peaks.append((ip["peak_d"], ip["n_reads"]))

    strong_internal_peaks.sort(key=lambda x: -x[1])
    for cand_d, _ in strong_internal_peaks:
        out_s = max(terminal_end_d, cand_d - 5000)
        out_ont = window_median(ont_rel, out_s, cand_d, bin_bp, masked_bins, allow_masked_fallback=True)
        in_ont = window_median(ont_rel, cand_d + bin_bp, min(w, cand_d + 10_250), bin_bp, masked_bins)
        out_ill = window_median(ill_rel, out_s, cand_d, bin_bp, masked_bins, allow_masked_fallback=True) if ill_rel else -1.0
        in_ill = window_median(ill_rel, cand_d + bin_bp, min(w, cand_d + 10_250), bin_bp, masked_bins) if ill_rel else -1.0
        drop_ok_ont = in_ont >= 0.45 and out_ont <= 0.35 and (out_ont / in_ont) <= 0.45
        drop_ok_ill = bool(ill_rel) and in_ill >= 0.45 and out_ill <= 0.35 and (out_ill / in_ill) <= 0.45
        if drop_ok_ont or drop_ok_ill:
            n_span = count_spanning_reads(ont_end["span_intervals"], cand_d)
            break_cand = (cand_d, "TELO_CLIP+COV_DROP", in_ont, out_ont, in_ill, out_ill, n_span)
            break

    # Candidate 2: clip-independent coverage step-change.
    if break_cand is None:
        step = detect_best_step_change(
            ont_rel, ont_all_rel, ill_rel, masked_bins, min_d=terminal_end_d + 500, max_d=w - 5000, bin_bp=bin_bp
        )
        if step is not None:
            d_b, in_ont, out_ont, in_ill, out_ill = step
            n_span = count_spanning_reads(ont_end["span_intervals"], d_b)
            ill_drop_ok = bool(ill_rel) and in_ill >= 0.45 and out_ill <= 0.35
            if n_span >= 1 or ill_drop_ok:
                break_cand = (d_b, "COV_DROP_ONLY", in_ont, out_ont, in_ill, out_ill, n_span)

    if break_cand is not None:
        base_row["break_d"] = break_cand[0]
        base_row["break_source"] = break_cand[1]
        base_row["break_inward_ont_rel"] = round(break_cand[2], 3)
        base_row["break_outward_ont_rel"] = round(break_cand[3], 3)
        base_row["break_inward_ill_rel"] = round(break_cand[4], 3) if break_cand[4] >= 0 else -1.0
        base_row["break_outward_ill_rel"] = round(break_cand[5], 3) if break_cand[5] >= 0 else -1.0
        base_row["germline_spanning_ont_reads"] = break_cand[6]

    # Check internal telomere artifact condition (priority 2).
    has_internal_artifact = False
    internal_telo_subtype = "-"
    cands_50 = [t for t in internal_artifact_cands if t["matched_bp"] >= 50]
    for i in range(len(cands_50)):
        for j in range(i + 1, len(cands_50)):
            t1, t2 = cands_50[i], cands_50[j]
            if t1["strand"] != t2["strand"] and (t2["d_start"] - t1["d_end"]) <= 500:
                has_internal_artifact = True
                internal_telo_subtype = "PALINDROMIC_FOLDBACK"
                break
        if has_internal_artifact:
            break

    if not has_internal_artifact:
        if any(t["matched_bp"] >= 400 for t in internal_artifact_cands):
            has_internal_artifact = True
            internal_telo_subtype = "LARGE_INTERNAL_TELO"

    if not has_internal_artifact:
        strong_ont_telo = [p for p in ont_telo_peaks if p["n_reads"] >= 3]
        strong_ill_telo = [p for p in ill_telo_peaks if p["n_reads"] >= 5]
        for t in internal_artifact_cands:
            if t["matched_bp"] < 24:
                continue
            near_break = break_cand is not None and (
                t["d_start"] <= break_cand[0] + 2000 and t["d_end"] >= break_cand[0] - 2000
            )
            near_telo_clip = any(
                (t["d_start"] - 500) <= p["peak_d"] <= (t["d_end"] + 500)
                for p in (strong_ont_telo + strong_ill_telo)
            )
            t_ont = window_median(ont_rel, t["d_start"], t["d_end"], bin_bp, set(), allow_masked_fallback=True)
            t_ill = window_median(ill_rel, t["d_start"], t["d_end"], bin_bp, set(), allow_masked_fallback=True) if ill_rel else 0.0
            if near_break or near_telo_clip or max(t_ont, t_ill) >= 2.0:
                has_internal_artifact = True
                internal_telo_subtype = "BREAK_OR_PILEUP_INTERNAL_TELO"
                break

    base_row["internal_telo_subtype"] = internal_telo_subtype

    # Mutually exclusive classification in priority order 1..8.
    tip_telo_supported = (
        tip_ont_telo >= 3
        or tip_ill_telo >= 5
        or (tip_ont_telo >= 2 and tip_ill_telo >= 2)
    )
    if spec["chimeric_distal_fusion"]:
        diag_cls = "UNASSIGNED_OR_BROKEN"
    elif has_internal_artifact:
        diag_cls = "INTERNAL_TELO_ARTIFACT"
    elif break_cand is not None and has_terminal_telo:
        diag_cls = "GRS_COMPLETE_IN_ASM"
    elif break_cand is not None and not has_terminal_telo:
        diag_cls = "GRS_PARTIAL_IN_ASM"
    elif has_terminal_telo and (
        inward_5k_ont >= 0.45
        or inward_5k_ill >= 0.45
        or (ont_all_rel and ont_all_rel[min(len(ont_all_rel) - 1, (terminal_end_d + 1000) // bin_bp)] >= 0.45)
    ):
        diag_cls = "SOMATIC_TELO_IN_ASM"
    elif is_repeat_or_rdna:
        diag_cls = "RDNA_OR_REPEAT_COMPLEX"
    elif (not has_terminal_telo) and tip_telo_supported:
        diag_cls = "SOMATIC_BREAK_NO_TELO"
    else:
        diag_cls = "TRUNCATED_BEFORE_BREAK"

    base_row["diagnosis_class"] = diag_cls

    profile = {
        "end_label": end_lbl,
        "diagnosis_class": diag_cls,
        "contig": contig,
        "contig_len": clen,
        "distal_tip": tip,
        "W": w,
        "bin_bp": bin_bp,
        "has_terminal_telo": has_terminal_telo,
        "terminal_telo_end_d": terminal_end_d,
        "internal_telo_subtype": internal_telo_subtype,
        "break_d": base_row["break_d"],
        "break_source": base_row["break_source"],
        "ont_rel_bins": [round(v, 3) for v in ont_rel],
        "ont_all_rel_bins": [round(v, 3) for v in ont_all_rel],
        "ill_rel_bins": [round(v, 3) for v in ill_rel],
        "tracts_d": tracts_d,
        "ont_telo_peaks": ont_telo_peaks[:10],
        "ill_telo_peaks": ill_telo_peaks[:10],
        "ont_nontelo_peaks": ont_nontelo_peaks[:10],
        "ill_nontelo_peaks": ill_nontelo_peaks[:10],
    }
    return base_row, profile


def cmd_list_targets(args: argparse.Namespace) -> None:
    rows = load_targets(args.registry)
    if args.index is not None:
        matches = [r for r in rows if r.idx == args.index]
        if not matches:
            sys.exit(f"Target index {args.index} not found")
        print(matches[0].to_tsv())
        return
    if args.isolate is not None:
        matches = [r for r in rows if r.isolate_id == args.isolate]
        if not matches:
            sys.exit(f"Isolate {args.isolate} not found")
        print(matches[0].to_tsv())
        return
    if not args.no_header:
        print(
            "\t".join(
                [
                    "idx",
                    "isolate_id",
                    "assembly_id",
                    "insdc_accession",
                    "fasta_path",
                    "ont_accession",
                    "ont_dir",
                    "illumina_accession",
                    "illumina_dir",
                    "preexisting_ont_bam",
                ]
            )
        )
    for r in rows:
        print(r.to_tsv())


def cmd_analyze(args: argparse.Namespace) -> None:
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    seqs = load_fasta(args.fasta)
    contig_lens = {k: len(v) for k, v in seqs.items()}
    cew1_lens = load_cew1_fai(args.cew1_fai)
    cew1_grs_bp = load_cew1_breaks(args.cew1_breaks_bed, cew1_lens)

    tracts_by_contig: dict[str, list[dict[str, Any]]] = {}
    telo_rows: list[dict[str, Any]] = []
    for ctg, seq in seqs.items():
        tracts = scan_telomere_tracts(seq)
        tracts_by_contig[ctg] = tracts
        clen = len(seq)
        for t in tracts:
            telo_rows.append(
                {
                    "isolate_id": args.isolate,
                    "assembly_id": args.assembly_id,
                    "contig": ctg,
                    "contig_len": clen,
                    **t,
                }
            )

    assignments, contig_best_chr = assign_chromosome_ends(
        contig_lens=contig_lens,
        cew1_lens=cew1_lens,
        cew1_breaks_grs_bp=cew1_grs_bp,
        paf_path=args.cew1_paf,
        is_cew1_self=args.is_cew1_self,
    )

    end_specs_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for end_lbl in ALL_ENDS:
        spec = dict(assignments[end_lbl])
        spec["isolate_id"] = args.isolate
        spec["assembly_id"] = args.assembly_id
        assignments[end_lbl] = spec
        if spec["contig"] != "-":
            end_specs_by_contig[spec["contig"]].append(spec)

    ont_scan = scan_bam_contig_and_ends(
        bam_path=args.ont_bam,
        contig_lens=contig_lens,
        end_specs_by_contig=end_specs_by_contig,
        mapq_min=10,
        bin_bp=args.bin_bp,
        window_bp=args.window_bp,
        is_ont=True,
    )
    ill_scan = scan_bam_contig_and_ends(
        bam_path=args.illumina_bam,
        contig_lens=contig_lens,
        end_specs_by_contig=end_specs_by_contig,
        mapq_min=20,
        bin_bp=args.bin_bp,
        window_bp=args.window_bp,
        is_ont=False,
    )

    gmed_ont = compute_genome_median(ont_scan["contig_filt"], contig_lens)
    gmed_ill = compute_genome_median(ill_scan["contig_filt"], contig_lens) if args.illumina_bam else 0.0

    # Contig audit table (detached GRS candidates).
    assigned_contigs_map: dict[str, list[str]] = defaultdict(list)
    for end_lbl, spec in assignments.items():
        if spec["contig"] != "-":
            assigned_contigs_map[spec["contig"]].append(end_lbl)

    contig_audit_rows: list[dict[str, Any]] = []
    for ctg, clen in sorted(contig_lens.items(), key=lambda x: -x[1]):
        ont_med = float(statistics.median(ont_scan["contig_filt"][ctg])) if ont_scan["contig_filt"].get(ctg) else 0.0
        ont_rel = (ont_med / gmed_ont) if gmed_ont > 0 else 0.0
        ill_med = (
            float(statistics.median(ill_scan["contig_filt"][ctg]))
            if ill_scan["contig_filt"].get(ctg)
            else -1.0
        )
        ill_rel = (ill_med / gmed_ill) if (gmed_ill > 0 and ill_med >= 0) else -1.0
        t_list = tracts_by_contig[ctg]
        term_l_bp = max((t["tract_len"] for t in t_list if t["position_class"] == "TERMINAL_LEFT"), default=0)
        term_r_bp = max((t["tract_len"] for t in t_list if t["position_class"] == "TERMINAL_RIGHT"), default=0)
        int_cnt = sum(1 for t in t_list if t["position_class"] in ("SUBTERMINAL_INTERNAL", "DEEP_INTERNAL"))
        best_c, best_bp = contig_best_chr.get(ctg, ("-", 0))
        a_ends = assigned_contigs_map.get(ctg, [])
        is_main_core = clen >= 1_000_000 or len(a_ends) > 0
        cand_detached = (not is_main_core) and (0.02 <= ont_rel <= 0.35)
        contig_audit_rows.append(
            {
                "isolate_id": args.isolate,
                "assembly_id": args.assembly_id,
                "contig": ctg,
                "length": clen,
                "ont_median_depth": round(ont_med, 2),
                "ont_rel_depth": round(ont_rel, 3),
                "ill_median_depth": round(ill_med, 2) if ill_med >= 0 else -1.0,
                "ill_rel_depth": round(ill_rel, 3) if ill_rel >= 0 else -1.0,
                "n_telomere_tracts": len(t_list),
                "terminal_left_telo_bp": term_l_bp,
                "terminal_right_telo_bp": term_r_bp,
                "internal_telo_count": int_cnt,
                "best_cew1_chr": best_c,
                "best_cew1_aligned_bp": best_bp,
                "assigned_ends": ",".join(a_ends) if a_ends else "-",
                "is_assigned_main_core": is_main_core,
                "candidate_detached_grs": cand_detached,
            }
        )

    end_rows: list[dict[str, Any]] = []
    end_profiles: dict[str, Any] = {}
    for end_lbl in ALL_ENDS:
        spec = assignments[end_lbl]
        row, prof = classify_chromosome_end(
            spec=spec,
            tracts_contig=tracts_by_contig.get(spec["contig"], []),
            ont_end=ont_scan["ends"].get(end_lbl),
            ill_end=ill_scan["ends"].get(end_lbl) if args.illumina_bam else None,
            gmed_ont=gmed_ont,
            gmed_ill=gmed_ill,
            cew1_grs_bp=cew1_grs_bp.get(end_lbl, -1),
            bin_bp=args.bin_bp,
            window_bp=args.window_bp,
        )
        end_rows.append(row)
        end_profiles[end_lbl] = prof

    stem = out_dir / args.assembly_id
    write_tsv(f"{stem}.telomere_tracts.tsv", telo_rows, [
        "isolate_id", "assembly_id", "contig", "contig_len", "start", "end",
        "strand", "tract_len", "matched_bp", "density", "position_class", "dist_left", "dist_right",
    ])
    write_tsv(f"{stem}.contigs_audit.tsv", contig_audit_rows, [
        "isolate_id", "assembly_id", "contig", "length", "ont_median_depth", "ont_rel_depth",
        "ill_median_depth", "ill_rel_depth", "n_telomere_tracts", "terminal_left_telo_bp",
        "terminal_right_telo_bp", "internal_telo_count", "best_cew1_chr", "best_cew1_aligned_bp",
        "assigned_ends", "is_assigned_main_core", "candidate_detached_grs",
    ])
    write_tsv(f"{stem}.end_diagnosis.tsv", end_rows, list(end_rows[0].keys()))

    payload = {
        "isolate_id": args.isolate,
        "assembly_id": args.assembly_id,
        "genome_median_ont_depth": round(gmed_ont, 3),
        "genome_median_ill_depth": round(gmed_ill, 3),
        "ends": end_profiles,
    }
    with gzip.open(f"{stem}.end_profiles.json.gz", "wt", encoding="utf-8") as fh:
        json.dump(payload, fh)


def write_tsv(path: str | Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with open(path, "wt", encoding="utf-8") as fh:
        fh.write("\t".join(fieldnames) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in fieldnames) + "\n")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Clean diagnosis of O. tipulae INSDC assembly chromosome ends")
    sub = p.add_subparsers(dest="subcommand", required=True)

    p_list = sub.add_parser("list-targets", help="Emit CEW1 + 20 INSDC targets from Oscheius_tipulae.json")
    p_list.add_argument("--registry", required=True)
    p_list.add_argument("--index", type=int, default=None)
    p_list.add_argument("--isolate", default=None)
    p_list.add_argument("--no-header", action="store_true")

    p_ana = sub.add_parser("analyze", help="Diagnose one assembly using FASTA, PAF, ONT BAM, and optional Illumina BAM")
    p_ana.add_argument("--isolate", required=True)
    p_ana.add_argument("--assembly-id", required=True)
    p_ana.add_argument("--fasta", required=True)
    p_ana.add_argument("--cew1-breaks-bed", required=True)
    p_ana.add_argument("--cew1-fai", required=True)
    p_ana.add_argument("--ont-bam", required=True)
    p_ana.add_argument("--out-dir", required=True)
    p_ana.add_argument("--cew1-paf", default=None)
    p_ana.add_argument("--is-cew1-self", action="store_true")
    p_ana.add_argument("--illumina-bam", default=None)
    p_ana.add_argument("--window-bp", type=int, default=200_000)
    p_ana.add_argument("--bin-bp", type=int, default=250)

    return p


def main(argv: Optional[list[str]] = None) -> None:
    args = build_parser().parse_args(argv)
    if args.subcommand == "list-targets":
        cmd_list_targets(args)
    elif args.subcommand == "analyze":
        cmd_analyze(args)


if __name__ == "__main__":
    main()
