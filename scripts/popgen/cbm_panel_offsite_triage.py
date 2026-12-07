#!/usr/bin/env python3
"""Triage of CEW1 cbmdiscovery calls not assigned to one of the 25 break sites (#98 analysis 1b).

Usage (Farm22, deployed checkout):
  cbm_panel_offsite_triage.py PANEL_DIR SITE_IDS_TSV MOTIF_MEME REF_FASTA ENDSEQ_PREFIX OUT_TSV

PANEL_DIR is results/UNFROZEN/popgen/break_motif_origin/cbmdiscovery_panel (queries.tsv, inputs/query_vs_1.2.relaxed.paf).
ENDSEQ_PREFIX is the 6b caller prefix ($SCRATCH/Oscheius_tipulae/popgen_6a/endseq/peaks/endseq_nxOscTipu1.2.):
<prefix>peaks.tsv (called set) and <prefix>candidates.tsv (all candidates).

Calls: CEW1 windows and low-coherence anchors whose relaxed placement is not on a site (queries.tsv relaxed_site
empty). Each top-set placement (as in cbm_panel_site_recovery.py: matches >= 0.8 x best, identity >= best - 0.02) is
one row. The window midpoint stands for the break: cbmdiscovery windows are centred on the junction (the windows on
known sites have their midpoint within 15 bp of an END-seq summit).

Per placement: best 33-mer score of the 1.2 PWM within the window +-100 bp (both strands; FIMO-style log-odds,
pseudocount 0.1; reproduces the 25 site scores within 0.13), distance to the nearest of the 25 sites, compartment
(eliminated = between the chromosome tip and the canonical site of that end), nearest called END-seq summit,
called summits and summed candidate weight within +-50 bp of the midpoint.

Class per call (best over its placements):
  known_site       called END-seq summit within 50 bp and a site within 150 bp (multi-copy window of a known family)
  endseq_outside   called END-seq summit within 50 bp, no site within 150 bp
  weak_endseq      no called summit; candidate weight within 50 bp >= 100
  no_endseq        neither
"""
import bisect
import csv
import math
import sys

panel, site_tsv, meme, ref_fa, endseq, out = sys.argv[1:7]
RATIO, SITE_SLACK, PEAK_WIN, WEAK_W, PWM_PAD = 0.8, 150, 50, 100.0, 100

# PWM: MEME letter-probability matrix, FIMO-style pseudocount
lines = open(meme).read().splitlines()
bg = dict(zip("ACGT", map(float, lines[[i for i, l in enumerate(lines) if l.startswith("Background")][0] + 1].split()[1::2])))
hdr = [i for i, l in enumerate(lines) if l.startswith("letter-probability")][0]
w, nsites = int(lines[hdr].split("w=")[1].split()[0]), int(lines[hdr].split("nsites=")[1].split()[0])
pwm = []
for l in lines[hdr + 1:hdr + 1 + w]:
    p = dict(zip("ACGT", map(float, l.split())))
    pwm.append({b: math.log2(((p[b] * nsites + 0.1 * bg[b]) / (nsites + 0.1)) / bg[b]) for b in "ACGT"})
COMP = str.maketrans("ACGTN", "TGCAN")


def best_score(seq):
    best = -1e9
    for s in (seq, seq.translate(COMP)[::-1]):
        for j in range(len(s) - w + 1):
            k = s[j:j + w]
            if "N" not in k:
                best = max(best, sum(pwm[t][c] for t, c in enumerate(k)))
    return round(best, 2)


ref, name, buf = {}, None, []
for line in open(ref_fa):
    if line[0] == ">":
        if name:
            ref[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip().upper())
ref[name] = "".join(buf)

sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
canon = {s["end"]: int(s["pos_nxOscTipu1.2"]) for s in sites if s["canonical"] == "True"}


def compartment(c, x):
    left, right = canon.get(f"{c}-L"), canon.get(f"{c}-R")
    return "eliminated" if (left and x < left) or (right and x > right) else "retained"


endseq_tab = {}
for kind in ("peaks", "candidates"):
    d = {}
    for r in csv.DictReader(open(f"{endseq}{kind}.tsv"), delimiter="\t"):
        d.setdefault(r["contig"], []).append((int(r["summit"]), float(r["peak_w"])))
    for c in d:
        d[c].sort()
    endseq_tab[kind] = d


def window(kind, c, a, b):
    L = endseq_tab[kind].get(c, [])
    xs = [x[0] for x in L]
    return L[bisect.bisect_left(xs, a):bisect.bisect_right(xs, b)]


def nearest(kind, c, m):
    L = endseq_tab[kind].get(c, [])
    xs = [x[0] for x in L]
    k = bisect.bisect_left(xs, m)
    near = [L[j] for j in (k - 1, k) if 0 <= j < len(L)]
    return min(near, key=lambda x: abs(x[0] - m)) if near else None


calls = [r for r in csv.DictReader(open(f"{panel}/queries.tsv"), delimiter="\t")
         if r["sample"].startswith("CEW1") and not r["relaxed_site"]]
want = {r["anchor"] for r in calls}
aln = {}
for line in open(f"{panel}/inputs/query_vs_1.2.relaxed.paf"):
    f = line.rstrip("\n").split("\t")
    s, a = f[0].split("|")
    if s.startswith("CEW1") and a in want:
        aln.setdefault(a, []).append((int(f[9]), int(f[10]), f[5], int(f[7]), int(f[8])))

RANK = {"known_site": 0, "endseq_outside": 1, "weak_endseq": 2, "no_endseq": 3}
cols = ["anchor", "class", "c_telo", "c_germ", "coherence", "n_placements", "chrom", "mid", "compartment",
        "dist_tip", "nearest_site", "nearest_site_bp", "best_pwm", "nearest_called_bp", "nearest_called_w",
        "called_within_50", "cand_w_within_50", "placement_class", "call_class"]
rows = []
for r in calls:
    al = sorted(aln.get(r["anchor"], []), reverse=True)
    top = [x for x in al if x[0] >= RATIO * al[0][0] and x[0] / x[1] >= al[0][0] / al[0][1] - 0.02] if al else []
    out_rows = []
    for nm, bl, c, s, e in top:
        m = (s + e) // 2
        ns = min(((abs(int(x["pos_nxOscTipu1.2"]) - m), x["site_id"]) for x in sites if x["contig"] == c), default=(None, ""))
        nc = nearest("peaks", c, m)
        called = window("peaks", c, m - PEAK_WIN, m + PEAK_WIN)
        cand_w = sum(x[1] for x in window("candidates", c, m - PEAK_WIN, m + PEAK_WIN))
        if called:
            pc = "known_site" if ns[0] is not None and ns[0] <= SITE_SLACK else "endseq_outside"
        else:
            pc = "weak_endseq" if cand_w >= WEAK_W else "no_endseq"
        out_rows.append({"anchor": r["anchor"], "class": r["class"], "c_telo": r["c_telo"], "c_germ": r["c_germ"],
                         "coherence": r["coherence"], "n_placements": len(top), "chrom": c, "mid": m,
                         "compartment": compartment(c, m), "dist_tip": min(m, len(ref[c]) - m),
                         "nearest_site": ns[1], "nearest_site_bp": ns[0],
                         "best_pwm": best_score(ref[c][max(0, s - PWM_PAD):e + PWM_PAD]),
                         "nearest_called_bp": (nc[0] - m) if nc else "", "nearest_called_w": nc[1] if nc else "",
                         "called_within_50": len(called), "cand_w_within_50": round(cand_w, 1), "placement_class": pc})
    cc = min((x["placement_class"] for x in out_rows), key=RANK.get, default="unplaced")
    for x in out_rows:
        x["call_class"] = cc
    rows += out_rows

with open(out, "w") as o:
    o.write("\t".join(cols) + "\n")
    for x in rows:
        o.write("\t".join(str(x[k]) for k in cols) + "\n")
