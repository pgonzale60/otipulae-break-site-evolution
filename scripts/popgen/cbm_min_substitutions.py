#!/usr/bin/env python3
"""Minimum base substitutions that turn a CEW1 33-mer into a cut-strength CBM (#98, analysis 3).

Every 33-bp window of nxOscTipu1.2 is scored on both strands with the 1.2-retrained PWM, using
FIMO's log-odds (pseudocount 0.1 x background, log2 against the motif-file background). The PWM is
additive per position, so the fewest substitutions that lift a window to a threshold T is exact by
greedy choice: take the largest per-position gains (column maximum minus current base) until the
score reaches T. Per window start the smaller of the two strands is kept.

Thresholds (computed with this scorer on the 25 known sites, not typed in):
  weakest_site       lowest score among the 25 END-seq sites (all inferred cut on 1.2)
  weakest_canonical  lowest score among the 12 canonical sites
  median_canonical   median score of the 12 canonical sites

Window classes: `site` = overlaps +-SITE_PAD of one of the 25 sites; `grs` = any base distal of the
canonical site of its end; `retained` otherwise. `telo` = the window holds two tandem telomere units
(TTAGGCTTAGGC or its reverse complement), since the motif resembles the telomere repeat.

Usage: [CBM_EXTRA_BARS=26.79,24.21] cbm_min_substitutions.py MEME GENOME_FA SITE_IDS_TSV OUTDIR [EXTRA_TSV]

CBM_EXTRA_BARS (optional, comma-separated scores): further thresholds, named bar_<score>, added to the three above
(used for used-allele scores below the weakest site, #98 pwm_bar). CBM_LIST_K (default 3) sets LIST_K; lower it
when a low bar makes millions of windows list (the post-scan merge is quadratic).

EXTRA_TSV (optional; columns name, sequence): sequences scored at their best 33-bp offset and strand,
with the minimum substitutions to each threshold (extra_sequences.tsv), e.g. isolate alleles.

Outputs (OUTDIR):
  site_scores.tsv      the 25 sites rescored (best window within +-SITE_PAD) next to the FIMO score in site_ids.tsv
  thresholds.tsv       the three thresholds
  kmin_distribution.tsv  window starts per class, telo flag, threshold and minimum substitutions k (k=99: unreachable)
  nearest_loci.tsv     non-site windows with k <= LIST_K for any threshold, merged into loci (+-MERGE bp, best kept)
  top_scores.tsv       best-scoring non-site loci by raw score (for comparison with rank25_retrained.txt)
  listed_windows.tsv   the windows behind nearest_loci.tsv before merging (every non-site window with k <= LIST_K)
  single_mutations.tsv distinct point mutations (contig, 1-based position, alt base) that create a window >= threshold
"""
import csv
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

PSEUDO = 0.1      # FIMO --motif-pseudo default
SITE_PAD = 50     # bp around each of the 25 sites
LIST_K = int(os.environ.get("CBM_LIST_K", 3))  # list non-site windows needing <= LIST_K substitutions
MERGE = 50        # bp; loci merge as in cew1_fimo_rank25.py
CHUNK = 1_000_000
TELO = re.compile(r"(?=(TTAGGCTTAGGC|GCCTAAGCCTAA))")
ALPH = "ACGT"


def read_meme(path):
    bg, rows, nsites, lines = None, [], None, open(path).read().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("Background letter frequencies"):
            f = lines[i + 1].split()
            bg = np.array([float(f[f.index(a) + 1]) for a in ALPH])
        if line.startswith("letter-probability matrix"):
            nsites = float(re.search(r"nsites=\s*(\S+)", line).group(1))
            w = int(re.search(r"w=\s*(\d+)", line).group(1))
            rows = [list(map(float, lines[j].split())) for j in range(i + 1, i + 1 + w)]
            break
    p = np.array(rows)
    p = (p * nsites + PSEUDO * bg) / (nsites + PSEUDO)
    return np.log2(p / bg)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def encode(seq):
    lut = np.full(256, 4, dtype=np.int8)
    for i, a in enumerate(ALPH):
        lut[ord(a)] = i
    return lut[np.frombuffer(seq.encode(), dtype=np.uint8)]


def kmin(S, gains_sorted_cum, T):
    """Fewest substitutions to reach T per window (0 if already there; 99 if unreachable)."""
    need = T - S
    k = 1 + (gains_sorted_cum < need[:, None]).sum(1)
    k[k > gains_sorted_cum.shape[1]] = 99
    k[need <= 0] = 0
    return k


def main(meme, fasta, site_tsv, out, extra=None):
    os.makedirs(out, exist_ok=True)
    L = np.asarray(read_meme(meme), dtype=np.float64)
    W = L.shape[0]
    mats = {"+": L, "-": L[::-1, ::-1].copy()}   # '-' scores the reverse complement of the forward window
    colmax = {s: m.max(1) for s, m in mats.items()}
    genome = read_fasta(fasta)
    sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
    for s in sites:
        s["pos"] = int(s["pos_nxOscTipu1.2"])
    canon = {s["end"]: s["pos"] for s in sites if s["canonical"] == "True"}
    rows = np.arange(W)

    def score_windows(codes, starts, strand):
        win = sliding_window_view(codes, W)[starts]
        bad = (win == 4).any(1)
        win = np.where(win == 4, 0, win)
        per = mats[strand][rows, win]
        S = per.sum(1)
        cum = np.cumsum(-np.sort(-(colmax[strand] - per), axis=1), axis=1)
        return S, cum, bad, win, per

    # 1. Site scores and thresholds (same scorer as everything below).
    site_rows = []
    for s in sites:
        codes = encode(genome[s["contig"]])
        lo, hi = max(0, s["pos"] - SITE_PAD), min(len(codes) - W, s["pos"] + SITE_PAD)
        starts = np.arange(lo, hi + 1)
        best = max((score_windows(codes, starts, st)[0].max(), st) for st in "+-")
        site_rows.append({**{k: s[k] for k in ("site_id", "end", "contig", "canonical", "family")},
                          "pos_nxOscTipu1.2": s["pos"], "fimo_score_1.2": s["fimo_score_1.2"],
                          "score_here": round(float(best[0]), 2), "strand": best[1]})
    with open(f"{out}/site_scores.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(site_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(site_rows)
    canon_scores = [r["score_here"] for r in site_rows if r["canonical"] == "True"]
    T = {"weakest_site": min(r["score_here"] for r in site_rows),
         "weakest_canonical": min(canon_scores),
         "median_canonical": float(np.median(canon_scores))}
    for b in filter(None, os.environ.get("CBM_EXTRA_BARS", "").split(",")):
        T[f"bar_{b}"] = float(b)
    with open(f"{out}/thresholds.tsv", "w") as fh:
        fh.write("threshold\tscore\n" + "".join(f"{k}\t{v:.2f}\n" for k, v in T.items()))
    if extra:
        with open(f"{out}/extra_sequences.tsv", "w") as fh:
            fh.write("name\tsequence\tscore\tstrand\toffset\t" + "\t".join(f"k_{t}" for t in T) + "\n")
            for r in csv.DictReader(open(extra), delimiter="\t"):
                codes = encode(r["sequence"].upper())
                starts = np.arange(len(codes) - W + 1)
                res = []
                for st in "+-":
                    S, cum, bad, _, _ = score_windows(codes, starts, st)
                    S = np.where(bad, -np.inf, S)
                    i = int(S.argmax())
                    res.append((float(S[i]), st, i, [int(kmin(S[i:i + 1], cum[i:i + 1], v)[0]) for v in T.values()]))
                sc, st, i, ks = max(res)
                fh.write(f"{r['name']}\t{r['sequence']}\t{sc:.2f}\t{st}\t{i}\t" + "\t".join(map(str, ks)) + "\n")
    tnames = list(T)

    # 2. Genome-wide scan.
    dist, score_hist = Counter(), Counter()
    listed, top, muts = [], [], defaultdict(set)
    for contig, seq in genome.items():
        codes = encode(seq)
        n = len(codes) - W + 1
        if n <= 0:
            continue
        telo_start = np.zeros(len(codes) + 1, dtype=np.int32)
        for m in TELO.finditer(seq):
            telo_start[m.start() + 1] = 1
        telo_cum = np.cumsum(telo_start)              # telo_cum[i] = tandem-unit starts in [0, i)
        site_mask = np.zeros(n, dtype=bool)
        for s in sites:
            if s["contig"] == contig:
                site_mask[max(0, s["pos"] - SITE_PAD - W + 1):max(0, min(n, s["pos"] + SITE_PAD + 1))] = True
        grs_mask = np.zeros(n, dtype=bool)
        for end, pos in canon.items():
            if end.split("-")[0] != contig:
                continue
            if end.endswith("-L"):
                grs_mask[:max(0, min(n, pos))] = True          # window start < site: some base distal
            else:
                grs_mask[max(0, pos - W + 1):] = True           # window end > site
        for c0 in range(0, n, CHUNK):
            starts = np.arange(c0, min(n, c0 + CHUNK))
            telo = (telo_cum[starts + W - 12 + 1] - telo_cum[starts]) > 0
            cls = np.where(site_mask[starts], 2, np.where(grs_mask[starts], 1, 0))  # 0 retained, 1 grs, 2 site
            per_strand = {}
            for st in "+-":
                S, cum, bad, win, per = score_windows(codes, starts, st)
                ks = np.stack([kmin(S, cum, T[t]) for t in tnames])
                ks[:, bad] = 99
                S = np.where(bad, -np.inf, S)
                per_strand[st] = (S, ks, win, per)
            Sp, kp = per_strand["+"][0], per_strand["+"][1]
            Sm, km = per_strand["-"][0], per_strand["-"][1]
            k = np.minimum(kp, km)
            for ti, t in enumerate(tnames):
                code = (cls.astype(np.int64) * 2 + telo) * 100 + k[ti]
                for v, cnt in zip(*np.unique(code, return_counts=True)):
                    dist[(int(v // 200), bool(v // 100 % 2), t, int(v % 100))] += int(cnt)
            nonsite = cls < 2
            # best raw scores (for the rank25 comparison)
            S_best = np.maximum(Sp, Sm)
            ok = np.isfinite(S_best)
            code = cls[ok].astype(np.int64) * 1000 + (np.floor(S_best[ok]).astype(np.int64) + 500)
            for v, cnt in zip(*np.unique(code, return_counts=True)):
                score_hist[(int(v // 1000), int(v % 1000) - 500)] += int(cnt)
            idx = np.flatnonzero(nonsite & (S_best > 8))
            top += [(float(S_best[i]), contig, int(starts[i]), "+" if Sp[i] >= Sm[i] else "-", int(cls[i]), bool(telo[i])) for i in idx]
            # listed windows and single mutations
            sel = np.flatnonzero(nonsite & (k.min(0) <= LIST_K))
            for i in sel:
                st = "+" if (kp[:, i].min(), -Sp[i]) <= (km[:, i].min(), -Sm[i]) else "-"
                S, ks, win, per = per_strand[st]
                wseq = "".join(ALPH[b] for b in win[i])
                listed.append({"contig": contig, "start1": int(starts[i]) + 1, "strand": st,
                               "class": ["retained", "grs"][cls[i]], "telo": bool(telo[i]),
                               "score": round(float(S[i]), 2), "window_plus": wseq,
                               **{f"k_{t}": int(ks[ti, i]) for ti, t in enumerate(tnames)}})
            for ti, t in enumerate(tnames):
                for st in "+-":
                    S, ks, win, per = per_strand[st]
                    m = mats[st]
                    for i in np.flatnonzero(nonsite & (ks[ti] == 1)):
                        need = T[t] - S[i]
                        gain = m - per[i][:, None]           # (W, 4): gain of each base at each position
                        for j, b in zip(*np.nonzero(gain >= need)):
                            muts[(t, int(cls[i]))].add((contig, int(starts[i]) + int(j) + 1, ALPH[b]))
        print(f"{contig}: {n} windows", file=sys.stderr)

    with open(f"{out}/kmin_distribution.tsv", "w") as fh:
        fh.write("class\ttelo\tthreshold\tk\twindow_starts\n")
        for (c, tl, t, kk), cnt in sorted(dist.items()):
            fh.write(f"{['retained', 'grs', 'site'][c]}\t{tl}\t{t}\t{kk}\t{cnt}\n")
    with open(f"{out}/score_histogram.tsv", "w") as fh:
        fh.write("class\tscore_bin_lo\twindow_starts\n")
        for (c, b), cnt in sorted(score_hist.items()):
            fh.write(f"{['retained', 'grs', 'site'][c]}\t{b}\t{cnt}\n")

    def merge(items, key):
        kept, seen = [], defaultdict(list)
        for it in sorted(items, key=key):
            c, s = it[0], it[1]
            if not any(abs(s - x) <= MERGE for x in seen[c]):
                kept.append(it)
                seen[c].append(s)
        return kept

    with open(f"{out}/listed_windows.tsv", "w") as fh:
        cols = ["contig", "start1", "strand", "class", "telo", "score", *[f"k_{t}" for t in tnames], "window_plus"]
        fh.write("\t".join(cols) + "\n")
        for r in listed:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    loci = merge([(r["contig"], r["start1"], r) for r in listed],
                 key=lambda x: (min(x[2][f"k_{t}"] for t in tnames), -x[2]["score"]))
    with open(f"{out}/nearest_loci.tsv", "w") as fh:
        cols = ["contig", "start1", "strand", "class", "telo", "score", *[f"k_{t}" for t in tnames], "window_plus"]
        fh.write("\t".join(cols) + "\n")
        for _, _, r in loci:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    tops = merge([(c, s, (sc, st, cl, tl)) for sc, c, s, st, cl, tl in top], key=lambda x: -x[2][0])[:50]
    with open(f"{out}/top_scores.tsv", "w") as fh:
        fh.write("rank\tcontig\tstart1\tstrand\tclass\ttelo\tscore\n")
        for r, (c, s, (sc, st, cl, tl)) in enumerate(tops, 1):
            fh.write(f"{r}\t{c}\t{s + 1}\t{st}\t{['retained', 'grs'][cl]}\t{tl}\t{sc:.2f}\n")
    with open(f"{out}/single_mutations.tsv", "w") as fh:
        fh.write("threshold\tclass\tcontig\tpos1\talt\n")
        for (t, c), ms in sorted(muts.items()):
            for contig, p, b in sorted(ms):
                fh.write(f"{t}\t{['retained', 'grs'][c]}\t{contig}\t{p}\t{b}\n")


if __name__ == "__main__":
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    main(*sys.argv[1:])
