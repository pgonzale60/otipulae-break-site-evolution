#!/usr/bin/env python3
"""Screen internal contig windows for concordant relative read-depth shifts."""

import argparse
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import median

from diagnose_insdc_ends import load_fasta
from reconstruct_prototype_cbms import write_tsv

BIN_BP = 10_000
MIN_CONTIG_BP = 1_000_000
TIP_MASK_BP = 100_000
MIN_SEGMENT_BINS = 5
LOSS_RATIO = .65
GAIN_RATIO = 1.5


def regions(fasta, bed):
    rows = []
    with bed.open("w") as handle:
        for ctg, seq in load_fasta(fasta).items():
            if len(seq) < MIN_CONTIG_BP:
                continue
            for start in range(TIP_MASK_BP, len(seq) - TIP_MASK_BP - BIN_BP + 1, BIN_BP):
                chunk = seq[start:start + BIN_BP].upper()
                counts = {base: chunk.count(base) for base in "ACGT"}
                acgt = sum(counts.values())
                if acgt < .98 * BIN_BP:
                    continue
                gc = (counts["G"] + counts["C"]) / acgt
                if not .2 <= gc <= .65:
                    continue
                print(ctg, start, start + BIN_BP, sep="\t", file=handle)
                rows.append(dict(contig=ctg, start_0=start, end_0=start+BIN_BP, gc_fraction=round(gc, 5)))
    if not rows:
        raise ValueError(f"No eligible internal bins in {fasta}")
    return rows


def depth_label(ratio):
    if ratio <= LOSS_RATIO:
        return "LOW"
    if ratio >= GAIN_RATIO:
        return "HIGH"
    return "BASELINE"


def group_segments(rows, depth_key, evidence):
    segments = []
    current = []
    for row in rows:
        category = row[depth_key]
        adjacent = (current and row["contig"] == current[-1]["contig"]
                    and row["start_0"] == current[-1]["end_0"] and category == current[-1][depth_key])
        if not adjacent:
            if len(current) >= MIN_SEGMENT_BINS:
                segments.append(segment(current, depth_key, evidence))
            current = []
        if category in ("HIGH", "LOW"):
            current.append(row)
    if len(current) >= MIN_SEGMENT_BINS:
        segments.append(segment(current, depth_key, evidence))
    return segments


def segment(rows, key, evidence):
    first, last = rows[0], rows[-1]
    return dict(strain=first["strain"], contig=first["contig"], start_0=first["start_0"],
                end_0=last["end_0"], bins=len(rows), direction=first[key], evidence=evidence,
                median_ont_ratio=round(median(row["ont_ratio"] for row in rows), 4),
                median_illumina_ratio=round(median(row["illumina_ratio"] for row in rows), 4)
                if first["illumina_ratio"] != "NA" else "NA")


def screen(args):
    args.outdir.mkdir(parents=True, exist_ok=True)
    bed = args.outdir / "depth_bins.bed"
    rows = regions(args.fasta, bed)
    bams = [args.ont, args.illumina] if args.illumina else [args.ont]
    command = ["samtools", "bedcov", "-Q", "20", "-G", "0x800", "-j", str(bed), *map(str, bams)]
    sums_path = args.outdir / "bedcov.tsv"
    with sums_path.open("w") as handle:
        subprocess.run(command, stdout=handle, check=True)
    with sums_path.open() as handle:
        for row, line in zip(rows, handle, strict=True):
            ctg, start, end, *sums = line.rstrip("\n").split("\t")
            if (ctg, int(start), int(end)) != (row["contig"], row["start_0"], row["end_0"]) or len(sums) != len(bams):
                raise ValueError(f"Depth row does not match the BED: {line}")
            row.update(strain=args.strain, ont_depth=int(sums[0]) / BIN_BP,
                       illumina_depth=int(sums[1]) / BIN_BP if args.illumina else "NA")
    ont_median = median(row["ont_depth"] for row in rows)
    ill_median = median(row["illumina_depth"] for row in rows) if args.illumina else None
    if ont_median <= 0 or (ill_median is not None and ill_median <= 0):
        raise ValueError(f"No positive median depth for {args.strain}")

    by_contig = defaultdict(list)
    for row in rows:
        ont = row["ont_depth"] / ont_median
        ill = row["illumina_depth"] / ill_median if ill_median else "NA"
        ont_label = depth_label(ont)
        ill_label = depth_label(ill) if ill_median else "NA"
        row.update(ont_ratio=round(ont, 5), illumina_ratio=round(ill, 5) if ill_median else "NA",
                   ont_state=ont_label, illumina_state=ill_label,
                   concordant_state=ont_label if ont_label == ill_label else "NA")
        by_contig[row["contig"]].append(row)
    contigs = [dict(strain=args.strain, contig=ctg, bins=len(bins),
                    median_ont_ratio=round(median(r["ont_ratio"] for r in bins), 4),
                    median_illumina_ratio=round(median(r["illumina_ratio"] for r in bins), 4) if ill_median else "NA")
               for ctg, bins in by_contig.items()]
    segments = group_segments(rows, "concordant_state", "ONT_AND_ILLUMINA")
    segments += group_segments(rows, "ont_state", "ONT")
    segments += group_segments(rows, "illumina_state", "ILLUMINA")
    summary = dict(strain=args.strain, usable_bins=len(rows), ont_baseline_depth=round(ont_median, 4),
                   illumina_baseline_depth=round(ill_median, 4) if ill_median else "NA",
                   concordant_candidates=sum(x["evidence"] == "ONT_AND_ILLUMINA" for x in segments),
                   ont_candidates=sum(x["evidence"] == "ONT" for x in segments),
                   illumina_candidates=sum(x["evidence"] == "ILLUMINA" for x in segments))
    write_tsv(args.outdir / "depth_summary.tsv", [summary], list(summary))
    write_tsv(args.outdir / "contig_depth.tsv", contigs, list(contigs[0]))
    write_tsv(args.outdir / "depth_windows.tsv", rows, list(rows[0]))
    write_tsv(args.outdir / "copy_depth_candidates.tsv", segments, (
        "strain", "contig", "start_0", "end_0", "bins", "direction", "evidence", "median_ont_ratio", "median_illumina_ratio"))
    sums_path.unlink()
    bed.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strain", required=True)
    for name in ("fasta", "ont", "outdir"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--illumina", type=Path)
    screen(parser.parse_args())


if __name__ == "__main__":
    main()
