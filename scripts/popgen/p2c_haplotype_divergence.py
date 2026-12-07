"""P2c / P2d2: carrier-haplotype reference, per-isolate window divergence, SFE motif integrity.

Subcommands
  build      Write the combined reference (CEW1 chromosomes + carrier end contigs),
             a contig-length table, and the SFE motif loci (best 33 bp PWM hit within
             +/-300 bp of each break) for canonical CEW1 breaks and derived carrier breaks.
  summarize  Read MAPQ-filtered SAM (minimap2 --MD) on stdin; write per-motif
             spanning / exact read counts for one isolate.
  genotype   Per-isolate homozygous-ALT SNV divergence per 5 kb window from samtools
             mpileup (MAPQ >= 20, BQ >= 20; indel-bearing sites masked +/-5 bp).
  aggregate  Concatenate per-isolate TSVs; annotate motif rows with group labels.

Divergence = homozygous-ALT SNVs / callable bp per 5 kb window. Hom-ALT = alt allele in
>= 80% of reads at depth >= 5. Callable = depth in [5, 3 x median depth] and not masked.
Windows with < 1000 callable bp report NA.
Motif integrity: reads fully spanning the motif interval; "exact" = no mismatch and no
indel overlapping the interval; "variant" = at least one.
"""
import argparse
import csv
import gzip
import math
import re
import statistics
import sys
from pathlib import Path

WINDOW = 5000
MIN_ALIGNED = 1000
MOTIF_SEARCH_FLANK = 300
BASES = "ACGT"
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|\^([A-Z]+)|([A-Z])")
CHROM_WINDOW_BP = 120_000  # CEW1 chromosome ends analysed: first 120 kb of each listed chromosome
INDEL_MASK_BP = 5


def read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_meme_pwm(path):
    rows, on = [], False
    for line in open(path):
        if line.startswith("letter-probability matrix"):
            on = True
            continue
        if on:
            parts = line.split()
            if len(parts) == 4:
                rows.append([float(x) for x in parts])
            elif rows:
                break
    if not rows:
        raise ValueError(f"no letter-probability matrix in {path}")
    return rows


def best_pwm_hit(seq, pwm, centre0, flank=MOTIF_SEARCH_FLANK):
    """Best both-strand PWM hit with start within +/-flank of centre0 (0-based)."""
    w = len(pwm)
    eps = 1e-6
    lp = [{b: math.log2(max(pwm[i][k], eps) / 0.25) for k, b in enumerate(BASES)} for i in range(w)]
    lo = max(0, centre0 - flank)
    hi = min(len(seq) - w, centre0 + flank)
    best = None
    for i in range(lo, hi + 1):
        window = seq[i:i + w].upper()
        if any(c not in BASES for c in window):
            continue
        fwd = sum(lp[j][window[j]] for j in range(w))
        rev = sum(lp[w - 1 - j][window[j].translate(COMP)] for j in range(w))
        for score, strand in ((fwd, "+"), (rev, "-")):
            if best is None or score > best[0]:
                best = (score, i, strand)
    if best is None:
        raise ValueError("no valid motif window near break")
    score, i, strand = best
    return score, i + 1, i + w, strand, seq[i:i + w].upper()


def min_hamming(seq, centre0, ref_seq, flank=MOTIF_SEARCH_FLANK):
    """Fewest mismatches of ref_seq (either strand) against any ungapped window within +/-flank of centre0.

    Returns (mismatches, 1-based start, strand)."""
    comp = str.maketrans("ACGTacgt", "TGCAtgca")
    w = len(ref_seq)
    rc = ref_seq.translate(comp)[::-1]
    lo = max(0, centre0 - flank)
    hi = min(len(seq) - w, centre0 + flank)
    best = None
    for i in range(lo, hi + 1):
        win = seq[i:i + w].upper()
        for strand, ref in (("+", ref_seq), ("-", rc)):
            d = sum(a != b for a, b in zip(win, ref))
            if best is None or d < best[0]:
                best = (d, i + 1, strand)
    return best


def cmd_build(args):
    cew1 = read_fasta(args.cew1)
    spec = list(csv.DictReader(open(args.spec), delimiter="\t"))
    pwm = read_meme_pwm(args.meme)
    sources = {}
    ref, lengths, motifs, canon = {}, {}, [], {}
    for chrom in cew1:
        ref[chrom] = cew1[chrom]
    for row in spec:
        src = cew1 if row["source"] == "CEW1" else sources.setdefault(row["source"], read_fasta(row["source"]))
        if row["contig"] not in src:
            raise KeyError(f"{row['contig']} not in {row['source']}")
        seq = src[row["contig"]]
        brk = int(row["break_bp"])
        if brk > len(seq):
            raise ValueError(f"break {brk} beyond {row['contig']} length {len(seq)}")
        if row["kind"] == "derived" and row["contig"] not in ref:
            ref[row["contig"]] = seq
        score, s, e, strand, matched = best_pwm_hit(seq, pwm, brk - 1)
        g_hit = best_pwm_hit(seq, pwm, len(seq) // 2, flank=len(seq)) if len(seq) <= 200_000 else None
        if row["kind"] == "canonical":
            canon[row["end"]] = matched
        ham = min_hamming(seq, brk - 1, canon[row["end"]]) if row["end"] in canon else None
        motifs.append({
            "kind": row["kind"], "label": row["label"], "strain": row["strain"], "end": row["end"],
            "contig": row["contig"], "break_bp": brk, "motif_start": s, "motif_end": e,
            "motif_strand": strand, "motif_score": f"{score:.2f}", "matched_seq": matched,
            "contig_best_start": g_hit[1] if g_hit else "NA", "contig_best_strand": g_hit[3] if g_hit else "NA",
            "contig_best_score": f"{g_hit[0]:.2f}" if g_hit else "NA",
            "min_hamming_to_canonical": ham[0] if ham else "NA",
            "hamming_start": ham[1] if ham else "NA", "hamming_strand": ham[2] if ham else "NA",
        })
    for name, seq in ref.items():
        lengths[name] = len(seq)
    out = Path(args.out_fa)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        for name, seq in ref.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")
    with open(args.out_lengths, "w") as fh:
        fh.write("contig\tlength\n")
        for name, n in lengths.items():
            fh.write(f"{name}\t{n}\n")
    cols = list(motifs[0].keys())
    with open(args.out_motifs, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        wr.writeheader()
        wr.writerows(motifs)


def load_motifs(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def load_lengths(path):
    return {r["contig"]: int(r["length"]) for r in csv.DictReader(open(path), delimiter="\t")}


def window_limits(lengths):
    """Contig -> last reported position. CEW1 chromosomes: first CHROM_WINDOW_BP; carrier contigs: full."""
    return {c: (n if "__" in c else min(n, CHROM_WINDOW_BP)) for c, n in lengths.items()}


def md_mismatch_positions(start, md):
    pos, out = start, []
    for num, dele, base in MD_RE.findall(md):
        if num:
            pos += int(num)
        elif dele:
            pos += len(dele)
        elif base:
            out.append(pos)
            pos += 1
    return out


def parse_record(pos_str, cigar, md):
    """Return (rec_start, rec_end, event positions) on reference coordinates (1-based)."""
    start = int(pos_str)
    ref = start
    events = []
    for n, op in CIG_RE.findall(cigar):
        n = int(n)
        if op in "M=X":
            ref += n
        elif op == "D":
            events.extend(range(ref, ref + n))
            ref += n
        elif op == "I":
            events.extend([ref] * n)
        elif op == "N":
            ref += n
    if md:
        events.extend(md_mismatch_positions(start, md))
    return start, ref - 1, events


def cmd_summarize(args):
    motifs = load_motifs(args.motifs)
    contigs = {m["contig"] for m in motifs}
    spanning = {m["label"]: 0 for m in motifs}
    exact = {m["label"]: 0 for m in motifs}
    by_contig = {}
    for m in motifs:
        by_contig.setdefault(m["contig"], []).append(m)

    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        rname = f[2]
        if int(f[1]) & 0x904 or int(f[4]) < 20 or rname not in contigs:
            continue
        md = next((t[5:] for t in f[11:] if t.startswith("MD:Z:")), "")
        rec_start, rec_end, events = parse_record(f[3], f[5], md)
        for m in by_contig[rname]:
            s, e = int(m["motif_start"]), int(m["motif_end"])
            if rec_start <= s and rec_end >= e:
                spanning[m["label"]] += 1
                if not any(s <= p <= e for p in events):
                    exact[m["label"]] += 1

    with open(args.motif_out, "w", newline="") as fh:
        fh.write("strain\tlabel\tkind\tend\tcontig\tmotif_start\tmotif_end\tmotif_strand\tmatched_seq\tspanning_reads\texact_reads\tvariant_reads\n")
        for m in motifs:
            sp, ex = spanning[m["label"]], exact[m["label"]]
            fh.write(f"{args.strain}\t{m['label']}\t{m['kind']}\t{m['end']}\t{m['contig']}\t{m['motif_start']}\t{m['motif_end']}\t{m['motif_strand']}\t{m['matched_seq']}\t{sp}\t{ex}\t{sp - ex}\n")


INDEL_TOKEN_RE = re.compile(r"[+-](\d+)")
HOM_ALT_FRACTION = 0.8
MIN_DEPTH = 5


def parse_pileup(path, limits):
    """samtools mpileup -> per-position depth, hom-ALT SNV sites, and indel-masked sites."""
    depth = {c: [0] * (n + 1) for c, n in limits.items()}
    homalt, masked = set(), set()
    for line in open(path):
        c, pos, ref, dep, bases = line.split("\t", 5)[:5]
        if c not in limits or int(pos) > limits[c]:
            continue
        p, d, ref = int(pos), int(dep), ref.upper()
        depth[c][p] = d
        counts, indel, i = {}, False, 0
        while i < len(bases):
            ch = bases[i]
            if ch == "^":
                i += 2
            elif ch == "$":
                i += 1
            elif ch in "+-":
                m = INDEL_TOKEN_RE.match(bases, i)
                indel = True
                i = m.end() + int(m.group(1))
            elif ch == "*":
                indel = True
                i += 1
            else:
                if ch.upper() in "ACGT":
                    counts[ch.upper()] = counts.get(ch.upper(), 0) + 1
                i += 1
        if indel:
            masked.update((c, q) for q in range(p - INDEL_MASK_BP, p + INDEL_MASK_BP + 1))
        if counts and d >= MIN_DEPTH:
            alt, n_alt = max(counts.items(), key=lambda kv: kv[1])
            if alt != ref and n_alt >= HOM_ALT_FRACTION * d:
                homalt.add((c, p))
    return depth, homalt, masked


def cmd_genotype(args):
    limits = window_limits(load_lengths(args.lengths))
    depth, homalt, masked = parse_pileup(args.pileup, limits)
    positive = [d for c in limits for d in depth[c][1:] if d > 0]
    med = statistics.median(positive) if positive else 0
    dmax = 3 * med
    with open(args.out, "w", newline="") as fh:
        fh.write("strain\tcontig\twindow_start\twindow_end\tcallable_bp\thomalt_snv\tdivergence_pct\tmedian_depth\tcallable_1kb\n")
        for c, n in sorted(limits.items()):
            for w in range((n - 1) // WINDOW + 1):
                lo, hi = w * WINDOW + 1, min((w + 1) * WINDOW, n)
                cal = snv = 0
                for p in range(lo, hi + 1):
                    if MIN_DEPTH <= depth[c][p] <= dmax and (c, p) not in masked:
                        cal += 1
                        if (c, p) in homalt:
                            snv += 1
                rate = f"{100 * snv / cal:.4f}" if cal >= MIN_ALIGNED else "NA"
                fh.write(f"{args.strain}\t{c}\t{lo}\t{hi}\t{cal}\t{snv}\t{rate}\t{med:g}\t{int(cal >= MIN_ALIGNED)}\n")


def load_groups(path):
    """(end, strain) -> group from the dev group_mapping.tsv; a strain's group is its new_group for that end."""
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["new_group"] in ("NA", ""):
            continue
        for s in r["new_carriers"].split(","):
            out[(r["end"], s)] = r["new_group"]
    return out


def cmd_aggregate(args):
    groups = load_groups(args.groups)
    for pattern, out, annotate in ((args.geno_glob, args.geno_out, False), (args.motif_glob, args.motif_out, True)):
        files = sorted(Path(args.in_dir).glob(pattern))
        if not files:
            raise SystemExit(f"no files for {pattern}")
        with open(out, "w") as fh:
            for i, p in enumerate(files):
                lines = open(p).read().splitlines()
                if i == 0:
                    fh.write(lines[0] + ("\tgroup\n" if annotate else "\n"))
                for line in lines[1:]:
                    if annotate:
                        f = line.split("\t")
                        line += "\t" + groups.get((f[3], f[0]), "NA")
                    fh.write(line + "\n")


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build")
    b.add_argument("--cew1", required=True)
    b.add_argument("--spec", required=True)
    b.add_argument("--meme", required=True)
    b.add_argument("--out-fa", required=True)
    b.add_argument("--out-lengths", required=True)
    b.add_argument("--out-motifs", required=True)
    b.set_defaults(func=cmd_build)

    s = sub.add_parser("summarize")
    s.add_argument("--strain", required=True)
    s.add_argument("--motifs", required=True)
    s.add_argument("--motif-out", required=True)
    s.set_defaults(func=cmd_summarize)

    g = sub.add_parser("genotype")
    g.add_argument("--strain", required=True)
    g.add_argument("--pileup", required=True)
    g.add_argument("--lengths", required=True)
    g.add_argument("--out", required=True)
    g.set_defaults(func=cmd_genotype)

    a = sub.add_parser("aggregate")
    a.add_argument("--in-dir", required=True)
    a.add_argument("--geno-glob", default="*.geno.tsv")
    a.add_argument("--motif-glob", default="*.motif.tsv")
    a.add_argument("--groups", required=True)
    a.add_argument("--geno-out", required=True)
    a.add_argument("--motif-out", required=True)
    a.set_defaults(func=cmd_aggregate)
    return ap


if __name__ == "__main__":
    args = build_parser().parse_args()
    args.func(args)
