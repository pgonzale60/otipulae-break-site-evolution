#!/usr/bin/env python3
"""Is JU1094's III-L telomere junction (III:16,944, nxOscTipu1.2) a somatic break or the germline end?

At a somatic break in whole-worm DNA, germline molecules continue past the junction. At JU1094's
canonical retention boundaries this shows as reads aligned straight through the site (germline)
beside telomere-clipped reads (healed soma). At III:16,944 the CEW1 distal sequence is absent in
JU1094 (zero depth), so a germline continuation would appear as reads clipped at the junction with
non-telomeric sequence. Using each boundary's germline:healed ratio, this predicts how many such
reads III:16,944 should carry if it were a somatic break, and compares with the observed count.

Reads come from the whole-genome Illumina BAM (minimap2 -ax sr to nxOscTipu1.1, MAPQ >= 20,
primary only). To compare like with like, a read counts only if its overhang past the junction is
15 bp or more and no longer than its aligned part on the retained side, so that a germline read
would keep its primary alignment at this locus.

Usage (Farm22): python3 ju1094_iiil_germline_test.py <samtools command prefix> <bam> [depth]
       (local)  python3 ju1094_iiil_germline_test.py halfsite <nxOscTipu1.2.fa> <cbm .meme>
"""
import math
import re
import subprocess
import sys

# nxOscTipu1.2 positions (site_ids.tsv); 1.1 positions are located from the healed-clip mode.
SITES = {
    "I-R.1": ("I", 8861021, "R"), "II-L.1": ("II", 25183, "L"), "II-R.1": ("II", 8999880, "R"),
    "III-R.1": ("III", 9596455, "R"), "IV-L.1": ("IV", 39790, "L"), "IV-R.1": ("IV", 11180053, "R"),
    "V-L.1": ("V", 30670, "L"), "V-R.1": ("V", 10783696, "R"), "X-L.1": ("X", 51848, "L"),
    "X-R.1": ("X", 11175781, "R"),
    "JU1094 III:16944": ("III", 16944, "L"),
}
SEARCH = 80        # bp around the 1.2 position searched for the 1.1 junction
TOL = 6            # clip positions within this distance of the junction mode count
MIN_OVERHANG = 15
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TELO = re.compile(r"TTAGGCTTA|TAGGCTTAG|AGGCTTAGG|GCCTAAGCC|CTAAGCCTA|AAGCCTAAG")


def halfsite(fasta, meme):
    """Retained-side CBM half: score at the 12 CEW1 boundaries versus JU1094 III:16,944 and random 17-mers.

    Every CBM-directed somatic end keeps motif positions 1-17 (the A/T-rich half) on its retained side.
    """
    import csv
    import random
    seqs, cur, buf = {}, None, []
    for line in open(fasta):
        if line[0] == ">":
            if cur:
                seqs[cur] = "".join(buf)
            cur, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip().upper())
    seqs[cur] = "".join(buf)
    text = open(meme).read()
    rows = re.search(r"letter-probability matrix:[^\n]*\n(.*?)(?:\n\s*\n|URL|$)", text, re.S).group(1)
    probs = [list(map(float, l.split())) for l in rows.strip().splitlines() if l.strip()]
    bg = list(map(float, re.search(r"A\s+([\d.]+)\s+C\s+([\d.]+)\s+G\s+([\d.]+)\s+T\s+([\d.]+)", text).groups()))
    w = len(probs)
    pwm = [[math.log2((p + 1e-3) / b) for p, b in zip(row, bg)] for row in probs]
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    score = lambda s, pos: sum(pwm[i][idx[s[i]]] if s[i] in idx else -5 for i in pos)

    print("site\tfull_33mer\tretained_half")
    halves = []
    for r in csv.DictReader(open(SITE_IDS), delimiter="\t"):
        if r["canonical"] != "True":
            continue
        chrom, pos, side = r["contig"], int(r["pos_nxOscTipu1.2"]), r["end"][-1]
        best = max(((score(m, range(w)), st, m, strand)
                    for st in range(pos - 60, pos + 30)
                    for strand, m in (("+", seqs[chrom][st - 1:st - 1 + w]), ("-", rc(seqs[chrom][st - 1:st - 1 + w])))))
        full, st, m, strand = best
        kept = [i for i in range(w) if ((st + i if strand == "+" else st + w - 1 - i) >= pos) == (side == "L")]
        halves.append(score(m, kept))
        print(f"{r['site_id']}\t{full:.1f}\t{halves[-1]:.1f}")
    j = 16944
    cands = []
    for kept_n in range(15, 22):
        st = j - (w - kept_n)
        win = seqs["III"][st - 1:st - 1 + w]
        cands.append(score(rc(win), range(kept_n)))          # standard orientation
        cands.append(score(win, range(w - kept_n, w)))       # inverted orientation
    random.seed(1)
    null = []
    chroms = list(seqs)
    while len(null) < 200000:
        c = random.choice(chroms)
        p = random.randint(100000, len(seqs[c]) - 100000)
        k = seqs[c][p:p + 17]
        if "N" not in k:
            null.append(score(rc(k) + "A" * (w - 17), range(17)))
    print(f"JU1094 III:16944 best retained half over cut positions and orientations: {max(cands):.1f}")
    print(f"random 17-mers: 99th percentile {sorted(null)[int(0.99 * len(null))]:.1f}, max {max(null):.1f}; "
          f"fraction >= {min(halves):.1f} (lowest CEW1 boundary half) {sum(v >= min(halves) for v in null) / len(null):.1e}")


SITE_IDS = "results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv"


def reads(sam, bam, chrom, lo, hi):
    out = subprocess.run(sam + ["view", bam, f"{chrom}:{lo}-{hi}"], capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        f = line.split("\t")
        cig = [(int(n), op) for n, op in CIG.findall(f[5])]
        start = int(f[3])
        ref_len = sum(n for n, op in cig if op in "MDN=X")
        yield start, start + ref_len - 1, cig, f[9]


def classify(sam, bam, chrom, pos, side):
    rs = list(reads(sam, bam, chrom, pos - SEARCH - 300, pos + SEARCH + 300))
    # junction = mode of telomere-side clip positions near the 1.2 coordinate
    clip_pos = []
    for s, e, cig, seq in rs:
        if side == "L" and cig[0][1] == "S" and abs(s - pos) <= SEARCH:
            clip_pos.append(s)
        if side == "R" and cig[-1][1] == "S" and abs(e - pos) <= SEARCH:
            clip_pos.append(e)
    if not clip_pos:
        return None
    j = max(set(clip_pos), key=clip_pos.count)
    healed = foreign = span = 0
    for s, e, cig, seq in rs:
        if side == "L":
            clip = cig[0][0] if cig[0][1] == "S" else 0
            clipseq = seq[:clip]
            at_junction = clip >= MIN_OVERHANG and abs(s - j) <= TOL
            retained = e - j + 1
            overhang = j - s  # bases aligned distal of the junction
        else:
            clip = cig[-1][0] if cig[-1][1] == "S" else 0
            clipseq = seq[len(seq) - clip:] if clip else ""
            at_junction = clip >= MIN_OVERHANG and abs(e - j) <= TOL
            retained = j - s + 1
            overhang = e - j
        if at_junction and clip <= retained:
            if TELO.search(clipseq):
                healed += 1
            else:
                foreign += 1
        elif not clip and MIN_OVERHANG <= overhang <= retained and retained >= 30:
            span += 1
    return j, healed, foreign, span


def mean_depth(sam, bam, chrom, lo, hi):
    out = subprocess.run(sam + ["depth", "-a", "-r", f"{chrom}:{lo}-{hi}", bam], capture_output=True, text=True, check=True).stdout
    d = [int(l.split("\t")[2]) for l in out.splitlines()]
    return sum(d) / len(d)


def crossing(sam, bam, chrom, point):
    """Reads that would count as germline at a junction placed at `point` (left end, telomere left)."""
    n = 0
    for s, e, cig, seq in reads(sam, bam, chrom, point - 200, point + 200):
        overhang, retained = point - s, e - point + 1
        if MIN_OVERHANG <= overhang <= retained and retained >= 30:
            n += 1
    return n


def germline_fraction(sam, bam, chrom, j):
    """Distal (eliminated) over proximal (retained) depth, 200-1,200 bp either side of a left-end junction."""
    return mean_depth(sam, bam, chrom, j - 1200, j - 200) / mean_depth(sam, bam, chrom, j + 200, j + 1200)


def main():
    if sys.argv[1] == "halfsite":
        halfsite(sys.argv[2], sys.argv[3])
        return
    sam, bam = sys.argv[1].split(), sys.argv[2]
    if len(sys.argv) > 3 and sys.argv[3] == "depth":
        obs = classify(sam, bam, "III", 16944, "L")
        print("left-end germline fraction (distal/proximal depth, MAPQ>=20):")
        gs = []
        for name in ("II-L.1", "V-L.1", "X-L.1"):
            chrom, pos, _ = SITES[name]
            j = classify(sam, bam, chrom, pos, "L")[0]
            g = germline_fraction(sam, bam, chrom, j)
            gs.append(g)
            print(f"  {name} junction {j}: {g:.3f}")
        g = sum(gs) / len(gs)
        n = crossing(sam, bam, "III", obs[0] + 500)
        exp = g * n
        print(f"III-L: reads crossing a retained point 500 bp inward with the same overhang rule = {n}")
        print(f"expected germline reads at III:16944 if a somatic break = {g:.3f} x {n} = {exp:.2f}; "
              f"observed non-telomeric clips {obs[2]}; Poisson P(0) = {math.exp(-exp):.2g}")
        j = obs[0]
        for s, e, cig, seq in reads(sam, bam, "III", j - 200, j + 200):
            if cig[0][1] == "S" and cig[0][0] >= MIN_OVERHANG and abs(s - j) <= TOL and not TELO.search(seq[:cig[0][0]]):
                print("  non-telomeric clip:", s, "".join(f"{a}{b}" for a, b in cig), seq[:cig[0][0]])
        return
    print("site\tjunction_1.1\thealed\tforeign_clip\tspanning")
    rows = {}
    for name, (chrom, pos, side) in SITES.items():
        r = classify(sam, bam, chrom, pos, side)
        rows[name] = r
        print(name, *(r if r else ("NA",) * 4), sep="\t")
    canon = [v for k, v in rows.items() if v and not k.startswith("JU1094")]
    H = sum(v[1] for v in canon)
    G = sum(v[3] for v in canon)
    ratio = G / H
    obs = rows["JU1094 III:16944"]
    exp = obs[1] * ratio
    print(f"\ncanonical boundaries: healed {H}, spanning (germline) {G}, germline:healed = {ratio:.3f}")
    print(f"III:16944: healed {obs[1]}, non-telomeric clips {obs[2]}; expected germline reads if a somatic break = {exp:.1f}; "
          f"Poisson P(<= {obs[2]}) = {sum(math.exp(-exp) * exp**k / math.factorial(k) for k in range(obs[2] + 1)):.2g}")
    per = [(k, v[3] / v[1]) for k, v in rows.items() if v and not k.startswith("JU1094") and v[1]]
    print("per-boundary germline:healed:", ", ".join(f"{k} {r:.2f}" for k, r in per))


if __name__ == "__main__":
    main()
