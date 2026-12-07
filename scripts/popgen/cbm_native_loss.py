#!/usr/bin/env python3
"""Project CEW1 loci through native-assembly alignments and audit native read calls."""

import argparse
import gzip
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from cbm_history_tree import rows, write_table
from cbm_matched_loss_calls import ANCHOR_BP, CIGAR, MIN_DELETION_BP, classify_read

PROXIMAL_START = 53_000
PROXIMAL_END = 65_000
WHOLE_START = 10_000
MIN_PROXIMAL_BP = 7_000
MAX_TIP_DISTANCE = 80_000
JUNCTION_PAD = 15


def anchors(args):
    with gzip.open(args.reference, "rt") as handle:
        reference = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
    with args.out.open("w") as handle:
        for chrom in ("IV", "V"):
            seq = reference[chrom].seq
            for name, start in (("proximal", PROXIMAL_START), ("whole", WHOLE_START)):
                handle.write(f">{chrom}.{name}\n{seq[start:PROXIMAL_END]}\n")


def read_projections(path):
    alignments = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if line.startswith("@@"):
                isolate = line.strip()[2:]
                continue
            query, _, qstart, qend, strand, target, tlen, tstart, tend, _, _, mapq, *tags = line.split()
            cigar = next((tag[5:] for tag in tags if tag.startswith("cg:Z:")), None)
            if int(mapq) < 20 or cigar is None:
                continue
            chrom, kind = query.split(".")
            offset = PROXIMAL_START if kind == "proximal" else WHOLE_START
            alignments[isolate, chrom, kind].append((int(qstart) + offset, int(qend) + offset, strand,
                                                     target, int(tlen), int(tstart), int(tend), cigar))
    return alignments


def native_blocks(qstart, qend, strand, tstart, cigar):
    """In this PAF the query is CEW1, so an I consumes deleted CEW1 bases."""
    qpos = qstart if strand == "+" else qend
    tpos = tstart
    matches, gaps = {}, {}
    for size, op in CIGAR.findall(cigar):
        n = int(size)
        if op in "M=XI":
            lo, hi = (qpos, qpos + n) if strand == "+" else (qpos - n, qpos)
            qpos = hi if strand == "+" else lo
            if op != "I":
                matches[lo, hi] = tpos
            elif n >= MIN_DELETION_BP:
                gaps[lo, hi] = tpos
        if op in "M=XDN":
            tpos += n
    return matches, gaps


def native_position(pos, matches, strand):
    for (lo, hi), offset in matches.items():
        if lo <= pos < hi:
            return offset + (pos - lo if strand == "+" else hi - 1 - pos)
    return None


def candidate(feature, chain):
    start, end = int(feature["start12"]), int(feature["end12"])
    lo, hi, strand, target, tlen, a, _, cigar = chain
    matches, gaps = native_blocks(lo, hi, strand, a, cigar)
    label, gap = classify_read(start, end, lo, hi, matches, gaps, False, False)
    if label == "deleted":
        join = gaps[gap]
        return (label, target, join - JUNCTION_PAD, join + JUNCTION_PAD, gap) if ANCHOR_BP <= join <= tlen - ANCHOR_BP else None
    if label == "intact":
        positions = [native_position(point, matches, strand) for point in (start, end - 1)]
        if all(point is not None for point in positions):
            return label, target, min(positions), max(positions) + 1, None
    return None


def arm_chain(chain, anchor):
    _, _, strand, target, _, start, stop, _ = chain
    _, _, anchor_strand, anchor_target, _, inner_start, inner_stop, _ = anchor
    if (target, strand) != (anchor_target, anchor_strand):
        return False
    distance = inner_start - stop if strand == "+" else start - inner_stop
    return distance <= MAX_TIP_DISTANCE if distance >= 0 else start <= inner_stop and stop >= inner_start


def project(args):
    alignments = read_projections(args.paf)
    catalog = [row for row in rows(args.catalog) if row["end"] in {"IV-L", "V-L"}
               and (row["feature_type"] != "motif" or row["locus"] in {"IV-L.1", "IV-L.3", "V-L.3"})]
    projected = []
    for sample in rows(args.sources):
        for feature in catalog:
            isolate, chrom = sample["isolate"], feature["chrom"]
            proximal = [x for x in alignments[isolate, chrom, "proximal"] if x[1] - x[0] >= MIN_PROXIMAL_BP]
            candidates = set()
            if len(proximal) == 1:
                candidates = {hit for chain in alignments[isolate, chrom, "whole"] if arm_chain(chain, proximal[0])
                              if (hit := candidate(feature, chain)) is not None}
            if len(candidates) == 1:
                state, target, lo, hi, gap = next(iter(candidates))
                deletion = f"{chrom}:{gap[0] + 1}-{gap[1]}" if gap else ""
            else:
                state = "competing_projections" if len(candidates) > 1 else "missing_proximal_anchor" if len(proximal) != 1 else "no_two_flank_projection"
                target = lo = hi = deletion = ""
            projected.append((isolate, feature["locus"], feature["feature_type"], feature["end"], state, target, lo, hi, deletion))
    write_table(args.out, "isolate locus feature_type end native_model contig start0 end0 deletion_1p2", projected)


def summarize(args):
    baseline = {(r["isolate"], r["locus"]): r["state"] for r in rows(args.baseline) if r["mode"] == "primary"}
    native = {}
    for path in args.calls.glob("*.tsv"):
        if path.name == "calls.stream.tsv":
            continue
        for row in rows(path):
            if row["mode"] == "primary":
                native[row["isolate"], row["locus"]] = row
    records = []
    for model in rows(args.projections):
        k = model["isolate"], model["locus"]
        call = native.get(k, {})
        after = model["native_model"] if call.get("state") == "intact" else "unresolved"
        before = baseline[k]
        if before in {"intact", "deleted"} and after in {"intact", "deleted"} and before != after:
            assessment = "conflict"
        elif before in {"mixed", "discordant"} and after in {"intact", "deleted"}:
            assessment = "reference_has_conflicting_reads"
        elif before == "unresolved" and after in {"intact", "deleted"}:
            assessment = "rescued"
        elif before == after and after in {"intact", "deleted"}:
            assessment = "corroborated"
        else:
            assessment = "limited_native_evidence"
        records.append((*model.values(), before, call.get("state", ""), call.get("intact_reads", ""),
                        call.get("deletion_reads", ""), after, assessment))
    write_table(args.out, "isolate locus feature_type end native_model contig start0 end0 deletion_1p2 "
                "reference_call native_read_state reads_support_native reads_delete_native native_call assessment", records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(required=True)
    for task, options in ((anchors, ("reference", "out")), (project, ("paf", "catalog", "sources", "out")),
                          (summarize, ("baseline", "projections", "calls", "out"))):
        sub = subs.add_parser(task.__name__)
        sub.set_defaults(task=task)
        for option in options:
            sub.add_argument(f"--{option}", type=Path, required=True)
    args = parser.parse_args()
    args.task(args)


if __name__ == "__main__":
    main()
