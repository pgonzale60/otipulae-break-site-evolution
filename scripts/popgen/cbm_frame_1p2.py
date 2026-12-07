#!/usr/bin/env python3
"""Move the GBE draft's nxOscTipu1.1 results onto nxOscTipu1.2 and the 1.2-retrained CBM PWM (#98).

Scores use the scorer of cbm_min_substitutions.py (FIMO log-odds, pseudocount 0.1, motif-file background);
the reference line is `weakest_site` of min_substitutions/thresholds.tsv (lowest of the 25 CEW1 sites).

Subcommands:
  lift EDITS COORDS_TSV OUT            1.1 -> 1.2 coordinates (COORDS_TSV columns: label, contig, pos_1p1, 1-based)
  grs EDITS BED_1P1 FAI_1P2 OUT        lift the 1.1 GRS intervals (0-based BED) to 1.2
  te MEME THRESH TE_FA OUT             best window per TE-indel sequence and minimum substitutions to THRESH
  panscan MEME THRESH EDITS GENOME_1P2 SITE_IDS CONSENSUS_TSV OUT
                                       rescore the #347 read consensus 33-mers; map 1.1 windows to 1.2 site IDs
  genomes MEME THRESH GENOME_1P2 SITE_IDS GENOMES_TSV OUT
                                       scan every 33-mer of each assembly; loci >= REPORT merged within MERGE bp,
                                       with the nearest CEW1 site 33-mer by Hamming distance (both strands)
  edited EDITS SITE_IDS MATRIX OUT     corrections within 200 bp of each canonical site and the 1.1 healed-read yield
                                       (canonical reads per unit local depth, break_matrix_illumina) of that end
  subset EDITS GENOME_1P1 SITE_IDS OUT_FA OUT_SITES
                                       sensitivity frame: nxOscTipu1.1 plus only the break-site corrections (edits whose
                                       note gives healed-junction evidence: "ONT ..." or "same site ..."); sites moved there
"""
import bisect
import csv
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_min_substitutions import encode, kmin, read_fasta, read_meme  # noqa: E402

W = 33
SITE_PAD = 50   # as in cbm_min_substitutions.py
REPORT = 12.0   # loci reported by `genomes`; the best non-site CEW1 locus on 1.2 scores 12.8
MERGE = 50
COPY_MM = 5     # <= 5 of 33 mismatches (>= 85% identity) to a CEW1 site 33-mer = copy of that site
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def threshold(path):
    return {r["threshold"]: float(r["score"]) for r in csv.DictReader(open(path), delimiter="\t")}["weakest_site"]


def write(path, rows, fields=None):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


class Lifter:
    """1-based 1.1 position -> 1.2 position: add the length change of every edit starting before it."""

    def __init__(self, edits):
        by = defaultdict(list)
        for r in csv.DictReader(open(edits), delimiter="\t"):
            by[r["contig"]].append((int(r["pos"]), len(r["alt"]) - len(r["ref"])))
        self.pos, self.cum = {}, {}
        for c, e in by.items():
            e.sort()
            self.pos[c] = [p for p, _ in e]
            self.cum[c] = np.cumsum([0] + [d for _, d in e]).tolist()

    def __call__(self, contig, p):
        if contig not in self.pos:
            return p
        return p + self.cum[contig][bisect.bisect_left(self.pos[contig], p)]

    def edits_between(self, contig, lo, hi):
        ps = self.pos.get(contig, [])
        return bisect.bisect_right(ps, hi) - bisect.bisect_left(ps, lo)


class Scorer:
    def __init__(self, meme):
        L = np.asarray(read_meme(meme), dtype=np.float64)
        self.mats = {"+": L, "-": L[::-1, ::-1].copy()}
        self.colmax = {s: m.max(1) for s, m in self.mats.items()}

    def scores(self, codes, strand):
        """Score of every window start (len(codes)-W+1); windows with a non-ACGT base get -inf."""
        n = len(codes) - W + 1
        if n <= 0:
            return np.empty(0)
        m = np.hstack([self.mats[strand], np.full((W, 1), -np.inf)])  # (W, 5): column 4 = non-ACGT
        S = np.zeros(n)
        for i in range(W):
            S += m[i][codes[i:i + n]]
        return S

    def best(self, seq):
        """(score, strand, offset) of the best window of seq, or None if no window is all ACGT."""
        codes = encode(seq.upper())
        out = None
        for st in "+-":
            S = self.scores(codes, st)
            if len(S) and np.isfinite(S.max()) and (out is None or S.max() > out[0]):
                i = int(S.argmax())
                out = (float(S[i]), st, i)
        return out

    def kmin_seq(self, seq, T):
        """Fewest substitutions that lift any window of seq to T (99 = unreachable or too short)."""
        codes = encode(seq.upper())
        n = len(codes) - W + 1
        if n <= 0:
            return 99
        k = 99
        for st, m in self.mats.items():
            for lo in range(0, n, 200_000):
                idx = np.arange(lo, min(n, lo + 200_000))
                win = codes[idx[:, None] + np.arange(W)]
                bad = (win == 4).any(1)
                win = np.where(win == 4, 0, win)
                per = m[np.arange(W), win]
                cum = np.cumsum(-np.sort(-(self.colmax[st] - per), axis=1), axis=1)
                kk = kmin(per.sum(1), cum, T)
                kk[bad] = 99
                k = min(k, int(kk.min()))
        return k


def site_kmers(scorer, genome, site_tsv):
    """Best 33-mer (motif orientation) within +-SITE_PAD of each CEW1 site on 1.2."""
    out = []
    for s in csv.DictReader(open(site_tsv), delimiter="\t"):
        c, p = s["contig"], int(s["pos_nxOscTipu1.2"])
        lo = max(0, p - SITE_PAD - 1)
        seg = genome[c][lo:p + SITE_PAD + W]
        sc, st, off = scorer.best(seg)
        k = seg[off:off + W]
        out.append({**s, "kmer": k if st == "+" else rc(k), "score": sc, "start_1p2": lo + off + 1, "strand": st})
    return out


def cmd_lift(edits, coords, out):
    lift = Lifter(edits)
    rows = []
    for r in csv.DictReader(open(coords), delimiter="\t"):
        p = int(r["pos_1p1"])
        rows.append({**r, "pos_1p2": lift(r["contig"], p), "edits_within_200bp": lift.edits_between(r["contig"], p - 200, p + 200)})
    write(out, rows)


def cmd_grs(edits, bed, fai, out):
    lift = Lifter(edits)
    length = {l.split()[0]: int(l.split()[1]) for l in open(fai)}
    with open(out, "w") as fh:
        for line in open(bed):
            c, s, e, name = line.split()[:4]
            s, e = int(s), int(e)
            if s == 0:   # left end: [0, e), e = last GRS base (1-based)
                s2, e2 = 0, lift(c, e)
            else:        # right end: [s, contig end), s + 1 = first GRS base (1-based)
                s2, e2 = lift(c, s + 1) - 1, length[c]
            fh.write(f"{c}\t{s2}\t{e2}\t{name}\n")


def cmd_te(meme, thresh, te_fa, out):
    scorer, T = Scorer(meme), threshold(thresh)
    rows = []
    for name, seq in read_fasta(te_fa).items():
        b = scorer.best(seq)
        rows.append({"sv_id": name, "len": len(seq), "best_score_1p2": round(b[0], 2) if b else "",
                     "strand": b[1] if b else "", "best_window": (seq[b[2]:b[2] + W] if b else ""),
                     "k_to_weakest_site": scorer.kmin_seq(seq, T)})
    write(out, rows)


def cmd_panscan(meme, thresh, edits, genome_fa, site_tsv, consensus, out):
    scorer, T, lift = Scorer(meme), threshold(thresh), Lifter(edits)
    genome = read_fasta(genome_fa)
    sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
    rows = []
    for r in csv.DictReader(open(consensus), delimiter="\t"):
        c, a, b = r["chrom"], int(r["start"]), int(r["stop"])
        a2, b2 = lift(c, a), lift(c, b)
        ref12 = genome[c][a2 - 1:b2]
        mid = (a2 + b2) // 2
        d, sid = min((abs(int(s["pos_nxOscTipu1.2"]) - mid), s["site_id"]) for s in sites if s["contig"] == c)
        rb = scorer.best(ref12)
        cons = r["consensus_seq"] if r["consensus_seq"] not in ("", "-") else ""
        cb = scorer.best(cons) if cons else None
        rows.append({"isolate": r["isolate"], "site_1p1": r["site"], "group_1p1": r["group"],
                     "site_id": sid if d <= SITE_PAD else "", "window_1p2": f"{c}:{a2}-{b2}",
                     "edits_in_window": lift.edits_between(c, a, b), "status_1p1": r["status"],
                     "n_spanning_mq20": r["n_spanning_mq20"], "consensus_seq": cons,
                     "cew1_window_score_1p2": round(rb[0], 2) if rb else "",
                     "consensus_score_1p2": round(cb[0], 2) if cb else "",
                     "consensus_ge_weakest_site": (round(cb[0], 2) >= T) if cb else "",
                     "cew1_window_ge_weakest_site": (round(rb[0], 2) >= T) if rb else ""})
    write(out, rows)


def cmd_genomes(meme, thresh, genome_12, site_tsv, genomes_tsv, out):
    scorer, T = Scorer(meme), threshold(thresh)
    kmers = site_kmers(scorer, read_fasta(genome_12), site_tsv)
    K = np.array([encode(k["kmer"]) for k in kmers])
    rows = []
    for g in csv.DictReader(open(genomes_tsv), delimiter="\t"):
        fa = genome_12 if g["isolate"] == "CEW1" else g["genome_fa"]
        for contig, seq in read_fasta(fa).items():
            codes = encode(seq)
            S = {st: scorer.scores(codes, st) for st in "+-"}
            best = np.maximum(S["+"], S["-"])
            hits = np.flatnonzero(best >= REPORT)
            loci, cur = [], []
            for h in hits:                       # merge within MERGE bp, keep the best window
                if cur and h - cur[-1] > MERGE:
                    loci.append(cur)
                    cur = []
                cur.append(h)
            if cur:
                loci.append(cur)
            for lo in loci:
                i = max(lo, key=lambda j: best[j])
                st = "+" if S["+"][i] >= S["-"][i] else "-"
                k = seq[i:i + W]
                k = k if st == "+" else rc(k)
                mm = (K != encode(k)).sum(1)
                j = int(mm.argmin())
                rows.append({"isolate": g["isolate"], "contig": contig, "start": i + 1, "strand": st,
                             "score_1p2": round(float(best[i]), 2), "ge_weakest_site": round(float(best[i]), 2) >= T,
                             "kmer": k, "nearest_site": kmers[j]["site_id"], "nearest_family": kmers[j]["family"],
                             "mismatches": int(mm[j]), "copy_of_cew1_site": int(mm[j]) <= COPY_MM,
                             "dist_to_contig_end": int(min(i, len(seq) - i - W))})
    write(out, rows)


def cmd_edited(edits, site_tsv, matrix, out):
    """Did the uncorrected 1.1 sequence near a canonical site suppress canonical healed-read calls at that end?"""
    lift = Lifter(edits)
    inv = {c: list(zip(ps, lift.cum[c])) for c, ps in lift.pos.items()}   # 1.1 edit positions
    calls = defaultdict(list)
    for r in csv.DictReader(open(matrix), delimiter="\t"):
        d = float(r["local_depth_mean"])
        if d > 0:
            calls[r["end"]].append((int(r["at_canon_all"]) / d, int(r["at_canon_mq20"]) / d))
    rows = []
    for s in csv.DictReader(open(site_tsv), delimiter="\t"):
        if s["canonical"] != "True":
            continue
        c, p12 = s["contig"], int(s["pos_nxOscTipu1.2"])
        near = [p for p, _ in inv.get(c, []) if abs(lift(c, p) - p12) <= 200]
        y = calls[s["end"]]
        rows.append({"end": s["end"], "site_id": s["site_id"], "pos_1p2": p12, "edits_within_200bp": len(near),
                     "edit_pos_1p1": ";".join(map(str, near)), "n_isolates_depth_gt0": len(y),
                     "median_yield_all_mapq": round(float(np.median([a for a, _ in y])), 2),
                     "median_yield_mapq20": round(float(np.median([b for _, b in y])), 2)})
    write(out, rows)


def cmd_subset(edits, genome_11, site_tsv, out_fa, out_sites):
    rows = list(csv.DictReader(open(edits), delimiter="\t"))
    keep = [r for r in rows if r["note"].startswith(("ONT ", "same site"))]
    all_lift, keep_by = Lifter(edits), defaultdict(list)
    for r in keep:
        keep_by[r["contig"]].append((int(r["pos"]), r["ref"], r["alt"]))
    genome = read_fasta(genome_11)
    for c, es in keep_by.items():
        s = genome[c]
        for p, ref, alt in sorted(es, reverse=True):
            assert s[p - 1:p - 1 + len(ref)] == ref.upper(), (c, p, ref)
            s = s[:p - 1] + alt.upper() + s[p - 1 + len(ref):]
        genome[c] = s
    with open(out_fa, "w") as fh:
        for c, s in genome.items():
            fh.write(f">{c}\n")
            fh.writelines(s[i:i + 80] + "\n" for i in range(0, len(s), 80))
    sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
    for s in sites:                       # 1.2 -> 1.1 (all edits) -> subset frame (kept edits only)
        c, p12 = s["contig"], int(s["pos_nxOscTipu1.2"])
        ps, cum = all_lift.pos.get(c, []), all_lift.cum.get(c, [0])
        i = 0
        while i < len(ps) and ps[i] + cum[i] < p12:
            i += 1
        p11 = p12 - cum[i]
        s["pos_nxOscTipu1.2"] = p11 + sum(len(a) - len(r) for p, r, a in keep_by.get(c, []) if p < p11)
    write(out_sites, sites)


if __name__ == "__main__":
    cmds = {"lift": cmd_lift, "grs": cmd_grs, "te": cmd_te, "panscan": cmd_panscan, "genomes": cmd_genomes,
            "edited": cmd_edited, "subset": cmd_subset}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        sys.exit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
