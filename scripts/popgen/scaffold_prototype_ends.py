#!/usr/bin/env python3
"""Scaffold detached terminal contigs using CEW1 order and DF5062-like ONT junctions."""

import argparse
import json
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from diagnose_insdc_ends import PafRecord, load_fasta, parse_paf, scan_telomere_tracts
from reconstruct_prototype_cbms import read_tsv, revcomp, write_fasta, write_tsv

MIN_MAPQ = 20
MIN_SPLIT_READS = 5
MAX_REFERENCE_GAP = 20_000
MAX_READ_GAP = 20_000
MAX_ANCHOR_TIP_DISTANCE = 30_000
PROJECTION_ANCHOR_BP = 500
MAX_CANDIDATE_OVERHANG = 1500
SEARCH_BP = 500
JUNCTION_TOLERANCE_BP = 100
MIN_READ_ANCHOR = 700

COLUMNS = (
    "end_label", "anchor", "anchor_tip", "candidate", "candidate_orientation",
    "cew1_gap_bp", "original_anchor_cut_0", "within_isolate_anchor_cut_0", "candidate_cut_0", "split_reads",
    "estimated_gap_bp", "gap_distal_d", "candidate_terminal_repeat", "status",
)


@dataclass(frozen=True)
class Segment:
    start: int
    end: int
    reverse: bool
    query_start: int
    query_end: int
    primary: bool


def proximal_coordinate(hit: PafRecord, side: str) -> int:
    return hit.qend if (side == "L") == (hit.strand == "+") else hit.qstart


def distal_coordinate(hit: PafRecord, side: str) -> int:
    return hit.qstart if (side == "L") == (hit.strand == "+") else hit.qend


def segments(bam, contig: str, cut: int, tip: str) -> dict[str, list[Segment]]:
    out = defaultdict(list)
    for read in bam.fetch(contig, max(0, cut - SEARCH_BP), cut + SEARCH_BP):
        if read.is_secondary or read.mapping_quality < MIN_MAPQ or not read.cigartuples:
            continue
        start, end = read.reference_start, read.reference_end
        edge = start if tip == "START" else end
        if abs(edge - cut) > SEARCH_BP or end - start < MIN_READ_ANCHOR:
            continue
        span = read.infer_read_length()
        left = 0
        right = 0
        for op, length in read.cigartuples:
            if op not in (4, 5):
                break
            left += length
        for op, length in reversed(read.cigartuples):
            if op not in (4, 5):
                break
            right += length
        qstart, qend = (right, span - left) if read.is_reverse else (left, span - right)
        out[read.query_name].append(Segment(start, end, read.is_reverse, qstart, qend, not read.is_supplementary))
    return out


def junctions(bam, anchor: str, anchor_cut: int, anchor_tip: str,
              candidate: str, candidate_cut: int, candidate_tip: str) -> list[tuple[int, int, int]]:
    """Return paired reference cuts and the intervening length on each read."""
    anchor_hits = segments(bam, anchor, anchor_cut, anchor_tip)
    candidate_hits = segments(bam, candidate, candidate_cut, candidate_tip)
    junctions_by_read = []
    for name in sorted(anchor_hits.keys() & candidate_hits.keys()):
        if len(anchor_hits[name]) != 1 or len(candidate_hits[name]) != 1:
            continue
        a, b = anchor_hits[name][0], candidate_hits[name][0]
        if not (a.primary or b.primary):
            continue
        # Determine whether the read runs from the anchor toward the distal contig.
        anchor_first = a.reverse == (anchor_tip == "START")
        candidate_first = b.reverse == (candidate_tip == "START")
        if anchor_first == candidate_first:
            continue
        gap = b.query_start - a.query_end if anchor_first else a.query_start - b.query_end
        if -JUNCTION_TOLERANCE_BP <= gap <= MAX_READ_GAP:
            junctions_by_read.append((
                a.start if anchor_tip == "START" else a.end,
                b.start if candidate_tip == "START" else b.end,
                gap,
            ))
    return junctions_by_read


def summarize_junctions(observations: list[tuple[int, int, int]]) -> tuple[int, int, int, int] | None:
    """Require agreement on both component boundaries and the estimated gap."""
    if len(observations) < MIN_SPLIT_READS:
        return None
    center = tuple(statistics.median(values) for values in zip(*observations))
    coherent = [
        obs for obs in observations
        if all(abs(value - med) <= JUNCTION_TOLERANCE_BP for value, med in zip(obs, center))
    ]
    if len(coherent) < MIN_SPLIT_READS or len(coherent) < 0.8 * len(observations):
        return None
    a_cut, b_cut, gap = (round(statistics.median(values)) for values in zip(*coherent))
    return a_cut, b_cut, gap, len(coherent)


def distal_fragment(seq: str, cut: int, orientation: str, tip: str) -> str:
    if orientation == "-":
        seq, cut = revcomp(seq), len(seq) - cut
    return seq[:cut] if tip == "START" else seq[cut:]


def has_terminal_repeat(seq: str, tip: str) -> bool:
    window = seq[:500] if tip == "START" else seq[-500:]
    strand = "-" if tip == "START" else "+"
    return any(
        tract["start"] <= 100 if tip == "START" else tract["end"] >= len(window) - 100
        for tract in scan_telomere_tracts(window, allowed_strands=(strand,))
    )


def project_cut(original: str, working: str, cut: int, tip: str) -> int | None:
    if tip == "START":
        flank = original[cut:cut + PROJECTION_ANCHOR_BP]
        offset = 0
    else:
        flank = original[max(0, cut - PROJECTION_ANCHOR_BP):cut]
        offset = len(flank)
    if len(flank) < PROJECTION_ANCHOR_BP:
        return None
    position = working.find(flank)
    if position < 0 or working.find(flank, position + 1) >= 0:
        return None
    cut_on_working = position + offset
    distance = cut_on_working if tip == "START" else len(working) - cut_on_working
    return cut_on_working if distance <= MAX_ANCHOR_TIP_DISTANCE else None


def scan_candidates(seqs, working, diagnoses, meta, complete, hits, bam) -> list[dict]:
    placed = {row["contig"] for row in diagnoses}
    by_chrom = defaultdict(list)
    for hit in hits:
        if (hit.qname in seqs and hit.qlen == len(seqs[hit.qname]) and hit.mapq >= MIN_MAPQ
                and hit.qend - hit.qstart >= 2000):
            by_chrom[hit.tname].append(hit)

    rows = []
    for end in diagnoses:
        anchor, tip = end["contig"], end["distal_tip"]
        if (anchor not in working or anchor not in seqs or tip not in ("START", "END")
                or end["end_label"] in complete or end["diagnosis_class"] == "GRS_COMPLETE_IN_ASM"):
            continue
        previous_end = meta["ends"][end["end_label"]]
        unresolved_seed = "TRUNCATED_BEYOND_READ_REACH" in previous_end.get("notes", "")
        if previous_end.get("grs_tail_len", 0) > 0 and not unresolved_seed:
            continue
        side = end["side"]
        chrom_hits = by_chrom[end["chrom"]]
        anchor_hits = [
            hit for hit in chrom_hits
            if hit.qname == anchor and hit.qend - hit.qstart >= 10_000
            and (tip == "START") == ((side == "L") == (hit.strand == "+"))
        ]
        if not anchor_hits:
            continue
        core = max(anchor_hits, key=lambda hit: hit.qend - hit.qstart)
        core_cut = distal_coordinate(core, side)
        if (core_cut if tip == "START" else core.qlen - core_cut) > MAX_ANCHOR_TIP_DISTANCE:
            continue

        candidates = {}
        for hit in chrom_hits:
            if hit.qname in placed or working.get(hit.qname) != seqs[hit.qname] or hit.alen == 0 or hit.nmatch / hit.alen < 0.80:
                continue
            if hit.qend - hit.qstart < 0.5 * hit.qlen:
                continue
            cut = proximal_coordinate(hit, side)
            far_from_edge = hit.qlen - cut if cut == hit.qend else cut
            ref_gap = core.tstart - hit.tend if side == "L" else hit.tstart - core.tend
            if far_from_edge > MAX_CANDIDATE_OVERHANG or not -SEARCH_BP <= ref_gap <= MAX_REFERENCE_GAP:
                continue
            previous = candidates.get(hit.qname)
            if previous is None or hit.qend - hit.qstart > previous[0].qend - previous[0].qstart:
                candidates[hit.qname] = (hit, cut, ref_gap)

        for hit, cut, ref_gap in candidates.values():
            orientation = "+" if hit.strand == core.strand else "-"
            candidate_tip = "END" if cut == hit.qend else "START"
            observations = junctions(bam, anchor, core_cut, tip, hit.qname, cut, candidate_tip)
            row = dict(end_label=end["end_label"], anchor=anchor, anchor_tip=tip,
                       candidate=hit.qname, candidate_orientation=orientation, cew1_gap_bp=ref_gap,
                       split_reads=len(observations), status="INSUFFICIENT_SPLIT_READS")
            rows.append(row)
            evidence = summarize_junctions(observations)
            if evidence is None:
                continue
            a_cut, b_cut, gap, count = evidence
            fragment = distal_fragment(seqs[hit.qname], b_cut, orientation, tip)
            row.update(original_anchor_cut_0=a_cut, candidate_cut_0=b_cut, split_reads=count,
                       estimated_gap_bp=gap, gap_distal_d=len(fragment),
                       candidate_terminal_repeat=has_terminal_repeat(fragment, tip))
            projected = project_cut(seqs[anchor], working[anchor], a_cut, tip)
            row["within_isolate_anchor_cut_0"] = projected if projected is not None else "-"
            cut_dist = a_cut if tip == "START" else core.qlen - a_cut
            old_break = int(end["break_d"])
            if old_break > 0 and end["break_source"].startswith("TELO_CLIP") and cut_dist > old_break:
                row["status"] = "WOULD_REMOVE_SUPPORTED_BREAK"
            elif projected is None:
                row["status"] = "ANCHOR_PROJECTION_FAILED"
            elif gap <= 0:
                row["status"] = "OVERLAP_REQUIRES_REVIEW"
            elif fragment:
                row["status"] = "SUPPORTED"

    # Reject competing joins regardless of row order or which end is evaluated first.
    supported = [row for row in rows if row["status"] == "SUPPORTED"]
    end_counts = Counter((row["anchor"], row["anchor_tip"]) for row in supported)
    candidate_counts = Counter(row["candidate"] for row in supported)
    for row in supported:
        key = (row["anchor"], row["anchor_tip"])
        row["status"] = "JOINED" if end_counts[key] == candidate_counts[row["candidate"]] == 1 else "AMBIGUOUS"
    return rows


def apply_joins(seqs: dict[str, str], joins: list[dict], agp: Path) -> dict[str, str]:
    by_anchor = defaultdict(dict)
    consumed = set()
    for join in joins:
        by_anchor[join["anchor"]][join["anchor_tip"]] = join
        consumed.add(join["candidate"])
    scaffolded = {}
    with agp.open("w") as out:
        out.write("##agp-version 2.1\n")
        for contig, seq in seqs.items():
            if contig in consumed:
                continue
            ends = by_anchor[contig]
            left, right = ends.get("START"), ends.get("END")
            start = left["within_isolate_anchor_cut_0"] if left else 0
            end = right["within_isolate_anchor_cut_0"] if right else len(seq)
            if start >= end:
                raise ValueError(f"Overlapping terminal joins on {contig}")
            parts = [(seq[start:end], ("W", contig, start + 1, end, "+"))]
            for join, tip in ((left, "START"), (right, "END")):
                if join is None:
                    continue
                name, cut, strand = (join[k] for k in ("candidate", "candidate_cut_0", "candidate_orientation"))
                fragment = distal_fragment(seqs[name], cut, strand, tip)
                is_prefix = (tip == "START") == (strand == "+")
                fields = ("W", name, 1 if is_prefix else cut + 1, cut if is_prefix else len(seqs[name]), strand)
                gap = join["estimated_gap_bp"]
                terminal = [(fragment, fields), ("N" * gap, ("N", gap, "scaffold", "yes", "align_genus;map"))]
                parts = terminal + parts if tip == "START" else parts + terminal[::-1]
            scaffolded[contig] = "".join(part for part, _ in parts)
            pos = 0
            for idx, (part, fields) in enumerate(parts, 1):
                print(contig, pos + 1, pos + len(part), idx, *fields, sep="\t", file=out)
                pos += len(part)
    return scaffolded


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fasta", "within-isolate-fasta", "recon-meta", "extension-summary", "end-diagnosis",
                 "cew1-paf", "ont-bam", "out-fasta", "out-meta", "out-agp", "out-tsv"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args()

    import pysam

    seqs = load_fasta(args.fasta)
    working = load_fasta(args.within_isolate_fasta)
    meta = json.loads(args.recon_meta.read_text())
    complete = {
        row["end_label"] for row in read_tsv(args.extension_summary)
        if row["reached_distal_telo"] == "True"
    }
    with pysam.AlignmentFile(args.ont_bam) as bam:
        rows = scan_candidates(seqs, working, read_tsv(args.end_diagnosis), meta, complete, parse_paf(args.cew1_paf), bam)
    joins = [row for row in rows if row["status"] == "JOINED"]
    scaffolded = apply_joins(working, joins, args.out_agp)
    if joins:
        write_fasta(args.out_fasta, scaffolded)
        for row in joins:
            end = meta["ends"][row["end_label"]]
            end["synteny_scaffold"] = row
            end["notes"] = f'{end["notes"]};SYNTENY_SCAFFOLD_GAP'
        for end in meta["ends"].values():
            if end["contig"] in scaffolded:
                end["verified_contig_len"] = len(scaffolded[end["contig"]])
        args.out_meta.write_text(json.dumps(meta, indent=2) + "\n")
    write_tsv(args.out_tsv, [{key: row.get(key, "-") for key in COLUMNS} for row in rows], COLUMNS)
    print(len(joins))


if __name__ == "__main__":
    main()
