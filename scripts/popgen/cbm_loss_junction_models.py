#!/usr/bin/env python3
"""Evaluate reported deletion junctions with full-read competitive remapping."""

import argparse
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from cbm_history_tree import rows, write_table
from cbm_matched_loss_calls import CIGAR, interval_coverage

SITES = {"IV-L.1", "IV-L.3", "V-L.3"}
TEMPLATE_FLANK = 1200
BREAKPOINT_TOLERANCE = 10
DIAGNOSTIC_FLANK = 100
DELETION = re.compile(r"D:([^:]+):(\d+)-(\d+):\d+:x(\d+)")


def build(args):
    support = defaultdict(Counter)
    for row in rows(args.events):
        if row["site"] in SITES and row["event"] == "deletion":
            for chrom, lo, hi, n in DELETION.findall(row["changes_1p2"]):
                support[row["site"]][chrom, int(lo) - 1, int(hi)] += int(n)
    models = []
    with gzip.open(args.reference, "rt") as handle, args.fasta.open("w") as output:
        ref = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
        SeqIO.write(ref.values(), output, "fasta")
        for site, counts in sorted(support.items()):
            while counts:
                chrom, lo, hi = counts.most_common(1)[0][0]
                aliases = [key for key in counts if key[0] == chrom and
                           abs(key[1] - lo) <= BREAKPOINT_TOLERANCE and abs(key[2] - hi) <= BREAKPOINT_TOLERANCE]
                for key in aliases:
                    counts.pop(key)
                name = f"JUNC_{site}_{chrom}_{lo + 1}_{hi}"
                seq = ref[chrom].seq
                flank = min(args.template_flank, lo, len(seq) - hi)
                if flank < DIAGNOSTIC_FLANK:
                    raise ValueError(f"Too little reference sequence around {name}")
                output.write(f">{name}\n{seq[lo - flank:lo]}{seq[hi:hi + flank]}\n")
                models.append((name, site, chrom, lo + 1, hi, flank))
    write_table(args.out, "model locus chrom deletion_start1 deletion_end1 junction0", models)


def spans_junction(start, join, cigar, flank=DIAGNOSTIC_FLANK):
    lo, hi = join - flank, join + flank
    matches = []
    for size, op in CIGAR.findall(cigar):
        n = int(size)
        if op in "DN" and n >= 20 and start < hi and start + n > lo:
            return False
        if op == "I" and n >= 20 and lo <= start <= hi:
            return False
        if op == "=":
            matches.append((start, start + n))
        if op in "M=XDN":
            start += n
    return (100 * interval_coverage(matches, lo, join) >= 85 * flank and
            100 * interval_coverage(matches, join, hi) >= 85 * flank)


def summarize(args):
    models = {row["model"]: row for row in rows(args.models)}
    compatible = defaultdict(set)
    genome_hits = defaultdict(list)
    if args.genome_paf:
        with args.genome_paf.open() as handle:
            for line in handle:
                f = line.split()
                if int(f[11]) >= 20:
                    genome_hits[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[2]), int(f[3])))
    anchored = defaultdict(set)
    with args.paf.open() as handle:
        for line in handle:
            f = line.split()
            model = models.get(f[5])
            if model is None or f[0].split("|", 2)[1] != model["locus"]:
                continue
            cigar = next((tag[5:] for tag in f[12:] if tag.startswith("cg:Z:")), "")
            if spans_junction(int(f[7]), int(model["junction0"]), cigar, args.diagnostic_flank):
                compatible[f[0]].add(model["model"])
                lo, hi = int(model["deletion_start1"]) - 1, int(model["deletion_end1"])
                for chrom, start, end, qa, qb in genome_hits[f[0]]:
                    if (chrom == model["chrom"] and start <= lo - DIAGNOSTIC_FLANK and end >= hi + DIAGNOSTIC_FLANK
                            and min(qb, int(f[3])) - max(qa, int(f[2])) >= 2 * DIAGNOSTIC_FLANK):
                        anchored[f[0]].add(model["model"])
    evidence = []
    with gzip.open(args.reads, "rt") as handle:
        for read in SeqIO.parse(handle, "fasta"):
            isolate, locus, name = read.id.split("|", 2)
            hits = sorted(compatible[read.id])
            status = "one_model" if len(hits) == 1 else "multiple_models" if hits else "no_model"
            evidence.append((isolate, locus, name, status, ";".join(hits), ";".join(sorted(anchored[read.id]))))
    write_table(args.out, "isolate locus read diagnostic_status compatible_models same_arm_anchored_models", evidence)


def event_table(args):
    models = {r["model"]: r for r in rows(args.models)}
    features = list(rows(args.catalog))
    votes, totals = defaultdict(Counter), Counter()
    for read in rows(args.evidence):
        totals[read["locus"]] += 1
        model = read["compatible_models"]
        if read["diagnostic_status"] == "one_model" and model == read["same_arm_anchored_models"]:
            votes[model][read["isolate"]] += 1
    outputs = []
    for name, model in models.items():
        lo, hi = int(model["deletion_start1"]) - 1, int(model["deletion_end1"])
        carriers = votes[name]
        related = [other for other, row in models.items() if other != name and row["locus"] == model["locus"]
                   and abs(lo + 1 - int(row["deletion_start1"])) <= BREAKPOINT_TOLERANCE
                   and set(carriers) & set(votes[other])]
        te_hits = [r["locus"] for r in features if r["feature_type"] == "classified_te" and r["chrom"] == model["chrom"]
                   and lo <= int(r["start12"]) and int(r["end12"]) <= hi]
        if not carriers:
            status = "unresolved"
        elif model["locus"] == "IV-L.1":
            status = "positive_control_with_te_coloss"
        elif related:
            status = "nested_configurations_origin_unresolved"
        else:
            status = "junction_supported_origin_unresolved"
        outputs.append((name, model["locus"], model["chrom"], lo + 1, hi, totals[model["locus"]], sum(carriers.values()),
                        ";".join(f"{iso}:{n}" for iso, n in sorted(carriers.items())), ";".join(related), ";".join(te_hits), status))
    write_table(args.out, "model locus chrom deletion_start1 deletion_end1 reads_assayed_at_locus anchored_reads "
                "reads_per_isolate related_model_shared_carrier classified_te_intervals_covered assessment", outputs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(required=True)
    for task, options in ((build, ("events", "reference", "fasta", "out")),
                          (summarize, ("models", "paf", "reads", "out")),
                          (event_table, ("models", "evidence", "catalog", "out"))):
        sub = subs.add_parser(task.__name__)
        sub.set_defaults(task=task)
        for option in options:
            sub.add_argument(f"--{option}", type=Path, required=True)
        if task == build:
            sub.add_argument("--template-flank", type=int, default=TEMPLATE_FLANK)
        elif task == summarize:
            sub.add_argument("--diagnostic-flank", type=int, default=DIAGNOSTIC_FLANK)
            sub.add_argument("--genome-paf", type=Path, help="independent alignments to whole CEW1 without junction models")
    args = parser.parse_args()
    args.task(args)


if __name__ == "__main__":
    main()
