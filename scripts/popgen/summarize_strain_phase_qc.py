#!/usr/bin/env python3
"""Summarize single-strain small variants and phase blocks in native coordinates."""

import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path
from statistics import median

from diagnose_insdc_ends import load_fasta
from reconstruct_prototype_cbms import write_tsv

WINDOW_BP = 1_000_000
COUNTS = ("pass_records", "biallelic_records", "multiallelic_records", "snvs",
          "indels", "other_records", "het_records", "hom_alt_records",
          "other_genotypes", "het_snvs", "phased_het_records", "phased_het_snvs")


def genotype_counts(ref, alts, genotype, phase_set):
    alleles = genotype.replace("|", "/").split("/")
    diploid = len(alleles) == 2 and all(a.isdecimal() for a in alleles)
    het = diploid and alleles[0] != alleles[1]
    hom_alt = diploid and alleles[0] == alleles[1] != "0"
    phased = het and "|" in genotype and phase_set not in ("", ".")
    snv = all(len(allele) == 1 and allele in "ACGT" for allele in [ref, *alts])
    indel = all(alt.isalpha() for alt in alts) and any(len(alt) != len(ref) for alt in alts)
    return (1, len(alts) == 1, len(alts) > 1, snv, indel, not (snv or indel),
            het, hom_alt, not (het or hom_alt), het and snv, phased, phased and snv)


def summarize_vcf(path, strain, seqs):
    totals = [0] * len(COUNTS)
    windows = defaultdict(lambda: [0, 0, 0])
    saw_header = False
    ref_mismatches = 0
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                if line.startswith("#CHROM\t"):
                    if line.rstrip("\n").split("\t")[9:] != [strain]:
                        raise ValueError(f"Incorrect sample header for {strain} in {path}")
                    saw_header = True
                continue
            ctg, pos, _, ref, alt, _, status, _, fmt, sample = line.rstrip("\n").split("\t")
            if status != "PASS" or alt == ".":
                continue
            start = int(pos) - 1
            if ctg not in seqs or not 0 <= start <= len(seqs[ctg]) - len(ref):
                raise ValueError(f"VCF locus does not fit the reconstructed FASTA at {ctg}:{pos}")
            ref_mismatches += seqs[ctg][start:start + len(ref)].upper() != ref.upper()
            tags = dict(zip(fmt.split(":"), sample.split(":")))
            record = genotype_counts(ref, alt.split(","), tags.get("GT", "."), tags.get("PS", "."))
            for i, value in enumerate(record):
                totals[i] += value
            tile = windows[ctg, start // WINDOW_BP]
            tile[0] += record[3]
            tile[1] += record[9]
            tile[2] += record[11]
    if not saw_header:
        raise ValueError(f"Missing VCF sample header in {path}")
    return dict(zip(COUNTS, totals), ref_mismatches=ref_mismatches), windows


def summarize_blocks(path, strain, seqs):
    rows = []
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            ctg, first, last, n = (row[k] for k in ("chromosome", "from", "to", "variants"))
            start, end, count = int(first), int(last), int(n)
            if row["#sample"] != strain or not 1 <= start <= end <= len(seqs.get(ctg, "")):
                raise ValueError(f"Unexpected phase block for {strain}: {row}")
            rows.append(dict(strain=strain, contig=ctg, phase_set=row["phase_set"],
                             start_1=start, end_1=end, span_bp=end-start+1, variants=count))
    return rows


def block_metrics(blocks):
    lengths = sorted(row["span_bp"] for row in blocks)
    if not lengths:
        return dict(phase_blocks=0, median_block_bp="NA", p90_block_bp="NA",
                    p95_block_bp="NA", max_block_bp="NA", block_span_n50_bp="NA")
    half = sum(lengths) / 2
    for length in reversed(lengths):
        half -= length
        if half <= 0:
            break
    return dict(phase_blocks=len(lengths), median_block_bp=median(lengths),
                p90_block_bp=lengths[math.ceil(.9 * len(lengths)) - 1],
                p95_block_bp=lengths[math.ceil(.95 * len(lengths)) - 1],
                max_block_bp=lengths[-1], block_span_n50_bp=length)


def rate(n, d, factor=1):
    return round(n * factor / d, 6) if d else "NA"


def write_variant_qc(args):
    seqs = load_fasta(args.fasta)
    counts, windows = summarize_vcf(args.vcf, args.strain, seqs)
    blocks = summarize_blocks(args.blocks, args.strain, seqs)
    tiles = []
    for contig, sequence in seqs.items():
        for tile, start in enumerate(range(0, len(sequence), WINDOW_BP)):
            chunk = sequence[start:start + WINDOW_BP].upper()
            acgt = sum(chunk.count(base) for base in "ACGT")
            snvs, het_snvs, phased_het_snvs = windows.get((contig, tile), (0, 0, 0))
            tiles.append(dict(strain=args.strain, contig=contig, start_0=start, end_0=start+len(chunk),
                              acgt_bp=acgt, snvs=snvs, het_snvs=het_snvs, phased_het_snvs=phased_het_snvs,
                              snv_per_assembled_mb=rate(snvs, acgt, 1_000_000)))
    acgt = sum(row["acgt_bp"] for row in tiles)
    summary = dict(strain=args.strain, contigs=len(seqs), assembled_acgt_bp=acgt, **counts,
                   biallelic_fraction=rate(counts["biallelic_records"], counts["pass_records"]),
                   snv_per_assembled_mb=rate(counts["snvs"], acgt, 1_000_000),
                   het_snv_per_assembled_mb=rate(counts["het_snvs"], acgt, 1_000_000),
                   phased_het_fraction=rate(counts["phased_het_records"], counts["het_records"]),
                   **block_metrics(blocks))
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.outdir / "strain.tsv", [summary], list(summary))
    write_tsv(args.outdir / "snv_windows.tsv", tiles, list(tiles[0]))
    write_tsv(args.outdir / "phase_blocks.tsv", blocks,
              ("strain", "contig", "phase_set", "start_1", "end_1", "span_bp", "variants"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strain", required=True)
    for name in ("fasta", "vcf", "blocks", "outdir"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    write_variant_qc(parser.parse_args())


if __name__ == "__main__":
    main()
