#!/usr/bin/env python3
"""END-seq peaks: pooled WT R1 5'-end weight (frac, MAPQ 0 included, XA-allocated; cew1_endseq_fivep_all.py), local-background
enrichment, and a cross-library reproducibility null for the false-discovery estimate; curated loci give sensitivity.

Usage: cew1_endseq_peaks.py FIVEP_ALL_DIR REF_FA META_TSV LOCI_TSV OUT_PREFIX
  LOCI_TSV: locus, class, contig, mid_1.2 (class canonical | alternative | other_GRS)

Candidates: positions with pooled weight >= MIN_READS and >= MIN_ENRICH x the mean weight in +-BG_HALF bp (+-EXCL bp excluded,
floored at the genome-wide mean), merged within MERGE bp per strand (summit = max).
Calls (OUT.candidates.tsv) use all 15 WT libraries pooled.
FDR: the WT libraries are split by replicate parity into sets A and B (each time point is represented in both where it has >= 2
replicates). Candidates are called in one set and tested for support (weight >= k within +-SUP bp) in the other, in both directions.
Null: the same test with the other set's array shifted by a random offset per contig and strand (NULL_SHIFTS draws), which breaks the
position pairing while keeping each set's weight distribution. FDR(cell) = mean null supported count / real supported count. Thresholds
in this grid refer to half-depth pools. A circular shift of the SAME array (an earlier version) is invalid: it moves the peaks and
leaves the count unchanged.
Outputs: OUT.candidates.tsv (all candidates), OUT.peaks.tsv (the called peak set, see below), OUT.summary.txt, OUT.grid.tsv (split
reproducibility FDR and loci recovered per cell), OUT.sens.tsv (full-pool loci recovery per reads x enrichment), OUT.loci.tsv (best
full-pool candidate near each locus).

Peak set (OUT.peaks.tsv): candidates with summit weight >= SEL_READS, enrichment >= SEL_ENRICH, support in >= SEL_RUNS WT libraries
spanning >= SEL_TPS time points, and not motif_artifact. Each peak is annotated `paired`: an opposite-strand peak of the set lies at
d = pos(+) - pos(-) in [PAIR_DMIN, PAIR_DMAX]. Pairing is an annotation, not a filter; OUT.summary.txt reports the number of pairs and a
strand-shift null (the - strand peaks of each contig shifted by a random offset >= 1 kb, PAIR_NULL_DRAWS draws).

CIRCULARITY (read before citing recovery or pairing numbers). Several parameters were chosen on the 25 curated loci
(cew1_endseq_loci.py: 12 canonical, 12 END-seq alternatives, 1 other_GRS), and the same loci are then used to report recovery:
  - PAIR_DMIN/PAIR_DMAX are the min/max of d at those 25 loci (cew1_endseq_pairs.py prints the derivation). "All 25 loci are paired" is
    therefore true by construction and is not a validation. Only the null (pairs elsewhere in the genome) is independent.
  - SEL_READS follows from the half-depth reproducibility grid (OUT.grid.tsv) and was set to the lowest cell that still recovers all 12
    alternatives; that recovery statement is in-sample.
  - MUT_REL_MAX and the GGCC test of motif_artifact were fitted so the 12 canonical sites are not flagged (the CBM motif contains GGGCC).
    Recovery of the canonical sites after this flag is not independent of it.
  - The FIMO ranking of the 25 loci uses a PWM trained on the 12 canonical sites (in-sample for those 12; independent for the others).
The only independent evidence for a locus is the WGS/ONT DELFIES foci (12 canonical sites) and, for common_01 and copies in identical
sequence blocks, mate-based assignment (not implemented here).
"""
import csv, gzip, math, os, sys
from bisect import bisect_left, bisect_right
from collections import defaultdict
import numpy as np

MIN_READS, MIN_ENRICH = 20.0, 5.0
BG_HALF, EXCL, MERGE, SUP = 10_000, 50, 10, 5
NULL_SHIFTS = 3
READS_GRID = (20, 50, 100, 200, 500, 1000)
ENRICH_GRID = (5, 20, 50, 200)
K_GRID = (3, 10, 30)
LOCUS_WIN = 30
MUT = "SRR37391528"
# Sequence-driven pileups: a GGCC spanning the cut (GG|CC is the HaeIII-type blunt cut; G|GCC and GGC|C carry the same pileups shifted by
# a base) and the two cut sides of GCGATCGC (AsiSI/SgfI-type). The CBM motif contains GGGCC, so the context alone flags real CBM peaks; a
# context match is called an artifact only when the peak is also absent from the PdeSb29 mutant (library-size-normalised mutant/WT ratio
# < MUT_REL_MAX). The mutant is a different BioProject, so this also removes peaks absent from it for other reasons (batch not proven).
ARTIFACT_CTX3 = {"GCG|ATC", "GAT|CGC"}
MUT_REL_MAX = 0.2
# Called peak set (full pool). SEL_READS is the full-pool equivalent (x2 depth) of 100 reads in the half-depth grid.
SEL_READS, SEL_ENRICH, SEL_RUNS, SEL_TPS = 100, 5, 5, 3
# Opposite-strand pair geometry, d = pos(+) - pos(-). Taken from the 25 curated loci (circular, see docstring). Artifact pairs (HaeIII-type)
# sit at d = 5-6, just outside.
PAIR_DMIN, PAIR_DMAX = -1, 4
PAIR_NULL_DRAWS = 20


def read_fasta(path):
    seq, c = {}, None
    for line in open(path):
        if line[0] == ">":
            c = line[1:].split()[0]
            seq[c] = []
        else:
            seq[c].append(line.strip())
    return {k: "".join(v).upper() for k, v in seq.items()}


def call_array(a, gmu):
    """Merged candidates of one strand/contig array: list of (summit, summit_w, peak_sum, lam, start, end)."""
    cs = np.concatenate(([0.0], np.cumsum(a, dtype=np.float64)))
    L = len(a)
    cand = np.nonzero(a >= MIN_READS)[0]
    if not len(cand):
        return []
    lo = np.maximum(0, cand - BG_HALF); hi = np.minimum(L, cand + BG_HALF + 1)
    il = np.maximum(0, cand - EXCL); ih = np.minimum(L, cand + EXCL + 1)
    n = (hi - lo) - (ih - il)
    lam = np.maximum((cs[hi] - cs[lo] - (cs[ih] - cs[il])) / np.maximum(n, 1), gmu)
    ok = a[cand] / lam >= MIN_ENRICH
    cand, lam = cand[ok], lam[ok]
    out, i = [], 0
    while i < len(cand):
        j = i
        while j + 1 < len(cand) and cand[j + 1] - cand[j] <= MERGE:
            j += 1
        k = i + int(np.argmax(a[cand[i:j + 1]]))
        s, e = int(cand[i]), int(cand[j])
        out.append((int(cand[k]), float(a[cand[k]]), float(cs[e + 1] - cs[s]), float(lam[k]), s, e))
        i = j + 1
    return out


def main(d, fa, meta, loci_tsv, prefix):
    rng = np.random.default_rng(154)
    fai = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fa + ".fai")}
    seq = read_fasta(fa)
    meta_rows = list(csv.DictReader(open(meta), delimiter="\t"))
    wt = [r["run"] for r in meta_rows if r["run"] != MUT]
    tp = {r["run"]: r["time_min"] for r in meta_rows}
    pooled = {(s, c): np.zeros(L + 2, dtype=np.float32) for c, L in fai.items() for s in "+-"}
    half = {x: {(s, c): np.zeros(L + 2, dtype=np.float32) for c, L in fai.items() for s in "+-"} for x in "AB"}
    ab = {r["run"]: "A" if int(r["rep"]) % 2 else "B" for r in meta_rows}
    per, tot, tot20 = {}, {}, {}
    for run in wt + [MUT]:
        tmp = defaultdict(lambda: ([], []))
        t, t20 = 0.0, 0
        with gzip.open(f"{d}/{run}.tsv.gz", "rt") as fh:
            for line in fh:
                f = line.split("\t")
                p, w = int(f[2]), float(f[6])
                tmp[(f[1], f[0])][0].append(p); tmp[(f[1], f[0])][1].append(w); t += w; t20 += int(f[3])
        per[run] = {k: (np.array(v[0], dtype=np.int32), np.array(v[1], dtype=np.float32)) for k, v in tmp.items()}
        tot[run] = t; tot20[run] = t20
        if run != MUT:
            for k, (p, w) in per[run].items():
                pooled[k][p] += w
                half[ab[run]][k][p] += w
        print("loaded", run, round(t), file=sys.stderr)
    with open(prefix + ".run_totals.tsv", "w") as o:
        o.write("run\tr1_5p_ends_mq20\tr1_5p_weight_all\n")
        for run in wt + [MUT]:
            o.write(f"{run}\t{tot20[run]}\t{tot[run]:.1f}\n")
    gtot = sum(float(a.sum()) for a in pooled.values())
    gmu = gtot / (2 * sum(fai.values()))
    mut_exp = tot[MUT] / sum(tot[r] for r in wt)

    def win(run, s, c, lo, hi):
        p, w = per[run].get((s, c), (np.empty(0, np.int32), np.empty(0, np.float32)))
        i, j = np.searchsorted(p, [lo, hi + 1])
        return float(w[i:j].sum())

    real = [(c, s) + pk for (s, c), a in pooled.items() for pk in call_array(a, gmu)]
    print("real", len(real), file=sys.stderr)

    hdr = ["contig", "strand", "summit", "summit_w", "peak_w", "local_bg", "enrich", "n_wt_runs", "n_timepoints", "mut_rel", "cut_ctx", "motif_artifact"]
    rows = []
    for c, s, summit, sw, pw, lam, st, en in real:
        sup = [r for r in wt if win(r, s, c, summit - SUP, summit + SUP) >= 2]
        mut = win(MUT, s, c, st, en)
        mrel = mut / max(pw, 1e-9) / mut_exp
        b = summit - 1 if s == "+" else summit
        ctx = seq[c][b - 3:b] + "|" + seq[c][b:b + 3]
        g4 = ctx.replace("|", "")
        art = (any(g4[i:i + 4] == "GGCC" for i in (0, 1, 2)) or ctx in ARTIFACT_CTX3) and mrel < MUT_REL_MAX
        rows.append((c, s, summit, round(sw, 2), round(pw, 2), round(lam, 3), round(sw / lam, 1), len(sup), len({tp[r] for r in sup}), round(mrel, 2), ctx, art))
    rows.sort(key=lambda r: -r[3])
    with open(prefix + ".candidates.tsv", "w") as o:
        o.write("\t".join(hdr) + "\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")

    # called peak set + strand pairing
    sel = [r for r in rows if r[3] >= SEL_READS and r[6] >= SEL_ENRICH and r[7] >= SEL_RUNS and r[8] >= SEL_TPS and not r[11]]
    minus = defaultdict(list)
    plus = defaultdict(list)
    for r in sel:
        (plus if r[1] == "+" else minus)[r[0]].append(r[2])
    for k in minus:
        minus[k].sort()
    partner = {}
    for r in sel:
        if r[1] == "+":
            lst = minus[r[0]]
            for q in lst[bisect_left(lst, r[2] - PAIR_DMAX):bisect_right(lst, r[2] - PAIR_DMIN)]:
                partner[(r[0], "+", r[2])] = q
                partner[(r[0], "-", q)] = r[2]
    n_pairs = sum(1 for k in partner if k[1] == "+")
    null_pairs = []
    for _ in range(PAIR_NULL_DRAWS):
        n = 0
        for c, pl in plus.items():
            L = fai[c]
            o = int(rng.integers(1000, L - 1000))
            mp = sorted((q + o) % L for q in minus.get(c, []))
            for p in pl:
                n += bisect_right(mp, p - PAIR_DMIN) - bisect_left(mp, p - PAIR_DMAX)
        null_pairs.append(n)
    with open(prefix + ".peaks.tsv", "w") as o:
        o.write("\t".join(hdr + ["paired", "pair_partner_summit"]) + "\n")
        for r in sel:
            q = partner.get((r[0], r[1], r[2]))
            o.write("\t".join(map(str, r)) + f"\t{q is not None}\t{'' if q is None else q}\n")
    nm = sum(null_pairs) / len(null_pairs)
    with open(prefix + ".summary.txt", "w") as o:
        o.write(f"candidates {len(rows)}\npeaks {len(sel)}\npaired peaks {sum(1 for r in sel if (r[0], r[1], r[2]) in partner)}\n")
        o.write(f"opposite-strand pairs (d in [{PAIR_DMIN}, {PAIR_DMAX}]) {n_pairs}; strand-shift null mean {nm:.2f} max {max(null_pairs)} over {PAIR_NULL_DRAWS} draws\n")
        o.write("pair d window comes from the 25 curated loci: pairing at those loci is circular (see script docstring)\n")

    loci = list(csv.DictReader(open(loci_tsv), delimiter="\t"))
    by = defaultdict(list)
    for r in rows:
        by[r[0]].append(r)

    def near(l):
        m = int(l["mid_1.2"])
        return [r for r in by[l["contig"]] if abs(r[2] - m) <= LOCUS_WIN]

    nr = np.array([(r[3], r[6]) for r in rows])
    with open(prefix + ".sens.tsv", "w") as o:
        o.write("min_reads\tmin_enrich\tcandidates\tcandidates_nonartifact\tcanonical_of_12\talternative_of_12\tother_GRS_called\n")
        for T in READS_GRID:
            for E in ENRICH_GRID:
                m = (nr[:, 0] >= T) & (nr[:, 1] >= E)
                rec = defaultdict(int)
                for l in loci:
                    if any(r[3] >= T and r[6] >= E and not r[11] for r in near(l)):
                        rec[l["class"]] += 1
                o.write(f"{T}\t{E}\t{int(m.sum())}\t{int((m & ~np.array([r[11] for r in rows])).sum())}\t{rec['canonical']}\t{rec['alternative']}\t{rec['other_GRS']}\n")

    # split reproducibility: call in X, support in Y (real: same position; null: Y shifted)
    ghalf = {x: sum(float(a.sum()) for a in half[x].values()) / (2 * sum(fai.values())) for x in "AB"}
    recs = []  # (contig, summit, reads, enrich, real_support, [null supports])
    for X, Y in (("A", "B"), ("B", "A")):
        for (s, c), a in half[X].items():
            pk = call_array(a, ghalf[X])
            if not pk:
                continue
            y = half[Y][(s, c)]
            cy = np.concatenate(([0.0], np.cumsum(y, dtype=np.float64)))
            L = len(y)
            offs = [int(rng.integers(L // 5, 4 * L // 5)) for _ in range(NULL_SHIFTS)]
            for summit, sw, _pw, lam, _st, _en in pk:
                def ys(pos):
                    pos %= L
                    return float(cy[min(L, pos + SUP + 1)] - cy[max(0, pos - SUP)])
                recs.append((c, summit, sw, sw / lam, ys(summit), [ys(summit + o_) for o_ in offs]))
    print("split candidates", len(recs), file=sys.stderr)
    rc = np.array([r[1] for r in recs]); rr = np.array([(r[2], r[3], r[4]) for r in recs]); rn = np.array([r[5] for r in recs])
    cidx = defaultdict(list)
    for i, r in enumerate(recs):
        cidx[r[0]].append(i)
    lidx = {l["locus"]: [i for i in cidx[l["contig"]] if abs(recs[i][1] - int(l["mid_1.2"])) <= LOCUS_WIN] for l in loci}
    with open(prefix + ".grid.tsv", "w") as o:
        o.write("min_reads_half\tmin_enrich\tk\tcandidates\treproduced\tnull_reproduced\tfdr\tcanonical_of_12\talternative_of_12\tother_GRS\n")
        for T in READS_GRID:
            for E in ENRICH_GRID:
                m = (rr[:, 0] >= T) & (rr[:, 1] >= E)
                for k in K_GRID:
                    n_r = int((m & (rr[:, 2] >= k)).sum())
                    n_n = float((m[:, None] & (rn >= k)).sum()) / NULL_SHIFTS
                    rec = defaultdict(int)
                    for l in loci:
                        if any(m[i] and rr[i, 2] >= k for i in lidx[l["locus"]]):
                            rec[l["class"]] += 1
                    o.write(f"{T}\t{E}\t{k}\t{int(m.sum())}\t{n_r}\t{n_n:.1f}\t{n_n / max(n_r, 1):.3f}\t{rec['canonical']}\t{rec['alternative']}\t{rec['other_GRS']}\n")
    with open(prefix + ".loci.tsv", "w") as o:
        o.write("locus\tclass\tcontig\tmid_1.2\tn_cand_within30\tbest_summit_w\tbest_enrich\tbest_offset\tbest_strand\tn_wt_runs\tn_timepoints\tmut_rel\tflagged\n")
        for l in loci:
            h = near(l); b = max(h, key=lambda r: r[3]) if h else None
            o.write("\t".join(map(str, [l["locus"], l["class"], l["contig"], l["mid_1.2"], len(h)] + ([b[3], b[6], b[2] - int(l["mid_1.2"]), b[1], b[7], b[8], b[9], b[11]] if b else ["-"] * 8))) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:6])
