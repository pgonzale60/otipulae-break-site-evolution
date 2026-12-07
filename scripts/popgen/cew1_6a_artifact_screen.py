#!/usr/bin/env python3
"""6a J4a: screen telomere-healed junction sites for reference-artifact candidates.

Usage: cew1_6a_artifact_screen.py OUT_DIR REF_FA ILLUMINA_NONHEALED_BAM > ref_artifact_candidates.tsv

Sites are clusters (gap <= CLUSTER bp) of >= MIN_HEALED healed-read junctions in OUT_DIR/partition/partition.tsv.
At each site the window ref[site-HALF, site+HALF] is compared with what the non-healed ONT reads that span it
carry. Each spanning read is assigned to the reference allele or to the modal non-reference allele by edit distance,
so ONT indel noise does not hide the call. Illumina reads from the non-healed BAM are assigned the same way, to the
ONT alleles. Needs samtools on PATH.
"""
import glob
import gzip
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

CLUSTER = 25
MIN_HEALED = 5
HALF = 18
MIN_SPAN = 5
MIN_ALT = 5
ALT_FRAC = 0.7
MIN_ALT_STRING = 3
ONT_MIN_FRAC_WITH_ILL = 0.2
ILL_ALT_FRAC = 0.8
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def load_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def window_bases(pos, cigar, seq, ws, we):
    """Bases the read places over ref ws..we (1-based, inclusive), insertions included; None unless it spans both ends."""
    r, q = pos, 0
    cols = {}
    for n, op in ((int(a), b) for a, b in CIGAR.findall(cigar)):
        if op in "M=X":
            for i in range(n):
                if ws <= r + i <= we:
                    cols[r + i] = seq[q + i]
            r += n
            q += n
        elif op in "DN":
            for i in range(n):
                if ws <= r + i <= we:
                    cols[r + i] = ""
            r += n
        elif op in "IS":
            if op == "I" and ws <= r - 1 < we and (r - 1) in cols:
                cols[r - 1] += seq[q:q + n]
            q += n
    if ws not in cols or we not in cols or len(cols) < we - ws + 1:
        return None
    return "".join(cols[p] for p in range(ws, we + 1)).upper()


def edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def spanning_strings(bam, contig, ws, we):
    out = subprocess.run(["samtools", "view", "-q", "20", "-F", "2308", bam, f"{contig}:{ws}-{we}"],
                         capture_output=True, text=True, check=True).stdout
    strings = []
    for line in out.splitlines():
        f = line.split("\t")
        s = window_bases(int(f[3]), f[5], f[9], ws, we)
        if s is not None:
            strings.append(s)
    return strings


def assign(strings, ref_s, alt_s):
    c = Counter()
    for s in strings:
        dr, da = edit_distance(s, ref_s), edit_distance(s, alt_s)
        c["ref" if dr < da else "alt" if da < dr else "amb"] += 1
    return c


def sites(part_tsv):
    by_contig = defaultdict(Counter)
    with open(part_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[7] != "healed":
                continue
            for j in f[6].split(";"):
                if j != "none":
                    by_contig[f[1]][int(j.split(":")[1])] += 1
    for contig, counts in by_contig.items():
        group = []
        for pos in sorted(counts):
            if group and pos - group[-1] > CLUSTER:
                yield contig, group, counts
                group = []
            group.append(pos)
        if group:
            yield contig, group, counts


def clair3_calls(out_dir):
    calls = defaultdict(list)
    for vcf in glob.glob(os.path.join(out_dir, "clair3", "*", "merge_output.vcf.gz")):
        with gzip.open(vcf, "rt") as fh:
            for line in fh:
                if line[0] != "#":
                    f = line.split("\t")
                    fmt = f[9].strip().split(":")
                    gt, af = fmt[0], fmt[4] if len(fmt) > 4 else ""
                    calls[f[0]].append((int(f[1]), f[3], f[4], f[6], gt, af))
    return calls


def main():
    out_dir, ref_fa, ill_bam = sys.argv[1:4]
    ref = load_fasta(ref_fa)
    ont_bam = os.path.join(out_dir, "partition", "remaining.bam")
    calls = clair3_calls(out_dir)
    cols = ["contig", "site", "n_healed_junction", "ref_window_start", "ref_window", "ont_alt_window",
            "ont_span", "ont_ref", "ont_alt", "ont_amb", "ont_alt_frac", "ill_span", "ill_ref", "ill_alt",
            "ill_amb", "clair3_in_window", "artifact_candidate"]
    print("\t".join(cols))
    rows = []
    for contig, group, counts in sites(os.path.join(out_dir, "partition", "partition.tsv")):
        n_healed = sum(counts[p] for p in group)
        if n_healed < MIN_HEALED:
            continue
        site = max(group, key=lambda p: counts[p])
        ws, we = max(1, site - HALF), min(len(ref[contig]), site + HALF)
        ref_s = ref[contig][ws - 1:we]
        ont = spanning_strings(ont_bam, contig, ws, we)
        alt_counts = Counter(s for s in ont if s != ref_s)
        alt_s, alt_n = alt_counts.most_common(1)[0] if alt_counts else ("", 0)
        has_alt = alt_n >= MIN_ALT_STRING
        a = assign(ont, ref_s, alt_s) if has_alt else Counter()
        i = assign(spanning_strings(ill_bam, contig, ws, we), ref_s, alt_s) if has_alt else Counter()
        called = a["ref"] + a["alt"]
        frac = a["alt"] / called if called else 0.0
        near = ";".join(f"{p}{r}>{al}({gt},AF{af},{flt})" for p, r, al, flt, gt, af in calls[contig]
                        if ws <= p <= we) or "none"
        ill_called = i["ref"] + i["alt"]
        ill_alt_frac = i["alt"] / ill_called if ill_called else 0.0
        ont_rule = frac >= ALT_FRAC
        # ONT edit-distance assignment is weak for 1 bp differences; Illumina decides when ONT is only mixed.
        ill_rule = frac >= ONT_MIN_FRAC_WITH_ILL and ill_called >= MIN_SPAN and ill_alt_frac >= ILL_ALT_FRAC
        flag = "yes" if (has_alt and len(ont) >= MIN_SPAN and a["alt"] >= MIN_ALT and (ont_rule or ill_rule)) else "no"
        rows.append((a["alt"], [contig, site, n_healed, ws, ref_s, alt_s if has_alt else "none", len(ont),
                                a["ref"], a["alt"], a["amb"], f"{frac:.2f}", sum(i.values()), i["ref"], i["alt"],
                                i["amb"], near, flag]))
    for _, row in sorted(rows, key=lambda r: -r[0]):
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
