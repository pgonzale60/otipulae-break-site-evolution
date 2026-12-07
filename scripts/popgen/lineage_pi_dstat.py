#!/usr/bin/env python3
"""Lineage pi landscape, D-statistic and f4-ratio for the GRS-end panel (#318; tracker P1, P2e, P2f; #98).

Inputs (produced on Farm22 by lineage_map_panel.sh and lineage_call_panel.sh):
  --vcf-tsv   bcftools query of joint.vcf.gz: CHROM POS REF ALT GT[samples...] (variant sites only)
  --mindepth  mindepth.tsv.gz: CHROM POS MIN_DEPTH over all panel BAMs (MAPQ>=20, base q>=20)
  --fai       CEW1 .fai (chromosome lengths)
  --samples   sample-column order of the vcf-tsv (header line of bcftools query, one name per line)
Outputs (tsv, written to --outdir): window_pi.tsv, window_dstat.tsv, block_jackknife.tsv,
  end_block_summary.tsv, run_summary.json

Design (see MANIFEST.yaml): windows 50 kb; pi uses the unbiased diploid site estimator, denominator =
callable bp (min depth >= 5 across all panel BAMs). D(P1,P2;P3,O) and f4 use biallelic SNPs with a
genotype-complete call in every sampled population; ancestral allele = fixed state in the outgroup O.
Lineage/population sets below follow the P2a assignment in tracker #98 comment 7155446852.
"""
import argparse
import csv
import gzip
import json
import math
import os
from collections import defaultdict

WIN = 50_000
BLOCK = 1_000_000
MIN_DEPTH = 5

# Canonical CEW1 break sites (bp), tracker #98 / Key decisions
BREAKS = {
    "I": (27184, 8860880), "II": (25179, 8999760), "III": (16298, 9596329),
    "IV": (39782, 11179847), "V": (30663, 10783456), "X": (51845, 11175685),
}

POPS = {
    # P2a lineage membership (centre SNPs; Byeon 2026 lineage definitions)
    "NML": ["CEZ-010", "CEZ-047", "CEZ-061", "CEZ-077", "CEZ-083", "CEZ-107", "CEZ-119",
            "CEZ-144", "CEZ-156", "CEZ-166", "CEZ-224", "CEZ-253", "CEZ-263", "CEZ-274",
            "DF5103", "DF5110", "BC4783", "JU1094", "JU177", "JU178", "JU2551"],
    "LL": ["DF5062", "JU737", "JU1916", "JU170", "JU1881", "JU495", "JU1768", "JU1425", "JU1355",
           "JU149", "JU730", "PS320", "JU1642", "JU1796"],  # JU993 excluded (>=40% bacterial contamination, Byeon)
    "SML": ["CEW1", "DF5111", "DF5123", "JU1005", "JU136", "JU1431"],
    # Chornobyl split for D-statistics (P1 canonical, P2 derived end haplotype carriers)
    "P1": ["CEZ-010", "CEZ-061", "CEZ-077", "CEZ-119", "CEZ-166", "CEZ-253", "CEZ-274"],
    "P2": ["CEZ-047", "CEZ-083", "CEZ-107", "CEZ-144", "CEZ-156", "CEZ-224", "CEZ-263"],
    # Non-Chornobyl NML reference for the f4-ratio denominator
    "X": ["DF5103", "DF5110"],
    "O": ["JU75"],
}
P3 = "LL"


def load_depth(path, fai_len):
    mind = {c: bytearray(L + 1) for c, L in fai_len.items()}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, p, d = line.rstrip("\n").split("\t")
            if c in mind:
                mind[c][int(p)] = min(int(d), 255)
    return mind


def gt_alt(gt):
    if gt is None or "." in gt:
        return None
    alleles = gt.replace("|", "/").split("/")
    return sum(1 for a in alleles if a != "0")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf-tsv", required=True)
    ap.add_argument("--mindepth", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    fai_len = {}
    with open(a.fai) as fh:
        for line in fh:
            name, L = line.split("\t")[:2]
            fai_len[name] = int(L)
    chroms = [c for c in BREAKS if c in fai_len]

    samples = [s.strip() for s in open(a.samples) if s.strip()]
    col = {s: i for i, s in enumerate(samples)}
    for pop, members in POPS.items():
        missing = [m for m in members if m not in col]
        if missing:
            raise SystemExit(f"population {pop} members absent from VCF: {missing}")

    mind = load_depth(a.mindepth, {c: fai_len[c] for c in chroms})

    # per-window accumulators
    def win_key(c, p):
        return (c, (p - 1) // WIN)

    pi_all = defaultdict(float)       # all panel samples
    pi_pop = {k: defaultdict(float) for k in ("NML", "LL", "SML")}
    dnum = defaultdict(float)          # ABBA - BABA
    dden = defaultdict(float)          # ABBA + BABA
    f4_num = defaultdict(float)        # f4(O,P1;P2,P3)
    f4_den = defaultdict(float)        # f4(O,P1;X,P3)
    nsites = defaultdict(int)

    n_sites = n_used = 0
    with open(a.vcf_tsv) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            c, pos, ref, alt = f[0], int(f[1]), f[2], f[3]
            if c not in fai_len or len(ref) != 1 or len(alt) != 1:
                continue
            n_sites += 1
            if mind[c][pos] < MIN_DEPTH:
                continue
            gts = f[4:]
            alts = {s: gt_alt(gts[col[s]]) for s in samples}

            def freq(members):
                v = [alts[m] for m in members if alts[m] is not None]
                return v

            # outgroup must be fixed (0/0 or 1/1) to define the ancestral allele
            og = freq(POPS["O"])
            if not og or og[0] in (1,) or len(set(og)) != 1 or og[0] not in (0, 2):
                continue
            anc_is_alt = og[0] == 2
            # derived-allele dosage per individual
            def derived_freq(members):
                v = freq(members)
                if not v:
                    return None
                d = [(2 - x) if anc_is_alt else x for x in v]
                return sum(d) / (2 * len(d))

            panel = [s for s in samples if s not in POPS["O"] and s != "JU993" and alts[s] is not None]
            if len(panel) >= 2:
                d_all = [(2 - alts[s]) if anc_is_alt else alts[s] for s in panel]
                n = len(d_all)
                p = sum(d_all) / (2 * n)
                if 0 < p < 1:
                    pi_site = (2 * n) / (2 * n - 1) * 2 * p * (1 - p)
                    pi_all[win_key(c, pos)] += pi_site
            for pop in ("NML", "LL", "SML"):
                mem = [m for m in POPS[pop] if alts.get(m) is not None]
                if len(mem) >= 2:
                    d_p = [(2 - alts[m]) if anc_is_alt else alts[m] for m in mem]
                    n = len(d_p)
                    p = sum(d_p) / (2 * n)
                    if 0 < p < 1:
                        pi_pop[pop][win_key(c, pos)] += (2 * n) / (2 * n - 1) * 2 * p * (1 - p)

            p1 = derived_freq(POPS["P1"])
            p2 = derived_freq(POPS["P2"])
            p3 = derived_freq(POPS[P3])
            px = derived_freq(POPS["X"])
            if None in (p1, p2, p3, px):
                continue
            n_used += 1
            k = win_key(c, pos)
            nsites[k] += 1
            abba = (1 - p1) * p2 * p3
            baba = p1 * (1 - p2) * p3
            dnum[k] += abba - baba
            dden[k] += abba + baba
            # f4(O,P1;P2,P3) with pO = 0 by construction: (pO - p1)*(p2 - p3)
            f4_num[k] += (0 - p1) * (p2 - p3)
            f4_den[k] += (0 - p1) * (px - p3)

    # callable bp per window
    callable_bp = defaultdict(int)
    for c in chroms:
        arr = mind[c]
        for p in range(1, fai_len[c] + 1):
            if arr[p] >= MIN_DEPTH:
                callable_bp[win_key(c, p)] += 1

    # classify windows: end = distal to canonical break or the break window; arm = within 1 Mb inward; centre = rest
    def wclass(c, w):
        mid = w * WIN + WIN // 2
        bl, br = BREAKS[c]
        if mid <= bl or mid >= br or abs(mid - bl) <= WIN or abs(mid - br) <= WIN:
            return "end"
        if mid - bl < 1_000_000 or br - mid < 1_000_000:
            return "arm"
        return "centre"

    out = os.path.join(a.outdir, "window_pi.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "win_start", "win_end", "class", "callable_bp", "pi_panel", "pi_NML", "pi_LL", "pi_SML"])
        for c in chroms:
            for wi in range(fai_len[c] // WIN + 1):
                k = (c, wi)
                cb = callable_bp.get(k, 0)
                if cb == 0:
                    continue
                def rate(d):
                    return d.get(k, 0.0) / cb
                w.writerow([c, wi * WIN + 1, min((wi + 1) * WIN, fai_len[c]), wclass(c, wi), cb,
                            f"{rate(pi_all):.6f}", f"{rate(pi_pop['NML']):.6f}",
                            f"{rate(pi_pop['LL']):.6f}", f"{rate(pi_pop['SML']):.6f}"])

    # D and f4-ratio per window and per block
    keys = sorted(set(list(dden.keys()) + list(f4_den.keys())))
    out = os.path.join(a.outdir, "window_dstat.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "win_start", "class", "nsites", "ABBA_minus_BABA", "ABBA_plus_BABA", "D",
                    "f4_O_P1_P2_P3", "f4_O_P1_X_P3", "f4_ratio"])
        for k in keys:
            c, wi = k
            num, den = dnum.get(k, 0.0), dden.get(k, 0.0)
            fnum, fden = f4_num.get(k, 0.0), f4_den.get(k, 0.0)
            D = num / den if den else ""
            R = fnum / fden if fden else ""
            w.writerow([c, wi * WIN + 1, wclass(c, wi), nsites.get(k, 0), f"{num:.6f}", f"{den:.6f}",
                        f"{D:.6f}" if D != "" else "", f"{fnum:.6f}", f"{fden:.6f}",
                        f"{R:.6f}" if R != "" else ""])

    # block jackknife (1 Mb blocks) for end vs centre aggregates
    def block_of(k):
        c, wi = k
        return (c, (wi * WIN) // BLOCK)

    blocks = defaultdict(lambda: defaultdict(float))
    for k in keys:
        cls = wclass(*k)
        b = block_of(k)
        for name, arr in (("ABBA_minus_BABA", dnum), ("ABBA_plus_BABA", dden),
                          ("f4_num", f4_num), ("f4_den", f4_den)):
            blocks[(cls, b)][name] += arr.get(k, 0.0)

    def estimates(cls, exclude=None):
        s = defaultdict(float)
        for (c2, b), v in blocks.items():
            if c2 == cls and (b != exclude):
                for n, x in v.items():
                    s[n] += x
        D = s["ABBA_minus_BABA"] / s["ABBA_plus_BABA"] if s["ABBA_plus_BABA"] else float("nan")
        R = s["f4_num"] / s["f4_den"] if s["f4_den"] else float("nan")
        return D, R

    out = os.path.join(a.outdir, "block_jackknife.tsv")
    res = {}
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["class", "D", "D_se", "f4_ratio", "f4_ratio_se", "n_blocks"])
        for cls in ("end", "arm", "centre"):
            bl = [b for (c2, b) in blocks if c2 == cls]
            D, R = estimates(cls)
            dj, rj = [], []
            for b in bl:
                d, r = estimates(cls, exclude=b)
                if not math.isnan(d):
                    dj.append(d)
                if not math.isnan(r):
                    rj.append(r)
            n = len(bl)
            def se(x):
                if len(x) < 2:
                    return float("nan")
                m = sum(x) / len(x)
                return math.sqrt((len(x) - 1) / len(x) * sum((v - m) ** 2 for v in x))
            res[cls] = {"D": D, "D_se": se(dj), "f4_ratio": R, "f4_ratio_se": se(rj), "n_blocks": n}
            w.writerow([cls, f"{D:.6f}", f"{se(dj):.6f}", f"{R:.6f}", f"{se(rj):.6f}", n])

    # P2f: divergent block per end = contiguous distal windows with pi_panel above 3x the centre median
    centre_pi = []
    end_rows = defaultdict(list)
    with open(os.path.join(a.outdir, "window_pi.tsv")) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        rows = list(r)
    for row in rows:
        if row["class"] == "centre" and row["pi_panel"]:
            centre_pi.append(float(row["pi_panel"]))
    centre_pi.sort()
    med = centre_pi[len(centre_pi) // 2] if centre_pi else float("nan")
    thr = 3 * med
    with open(os.path.join(a.outdir, "end_block_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "end", "break_bp", "grs_side_bp", "pi_distal_window", "pi_break_window",
                    "divergent_windows_from_break", "divergent_block_bp_lower_bound", "centre_pi_median", "threshold_3x"])
        for c in chroms:
            bl, br = BREAKS[c]
            for label, brk, side in (("L", bl, "L"), ("R", br, "R")):
                rows_c = [x for x in rows if x["chrom"] == c and x["pi_panel"]]
                rows_c.sort(key=lambda x: int(x["win_start"]))
                if side == "L":
                    seq = [x for x in rows_c if int(x["win_start"]) <= brk + WIN]
                    seq.reverse()
                else:
                    seq = [x for x in rows_c if int(x["win_end"]) >= brk - WIN]
                count = 0
                for x in seq:
                    if float(x["pi_panel"]) > thr:
                        count += 1
                    else:
                        break
                pi_distal = seq[0]["pi_panel"] if seq else ""
                pi_break = next((x["pi_panel"] for x in seq if int(x["win_start"]) <= brk <= int(x["win_end"])), "")
                grs_side = brk if side == "L" else fai_len[c] - brk
                w.writerow([c, f"{c}-{side}", brk, grs_side, pi_distal, pi_break, count,
                            count * WIN, f"{med:.6f}", f"{thr:.6f}"])

    summary = {
        "sites_in_vcf": n_sites, "sites_used_for_D": n_used,
        "block_jackknife": res,
        "centre_pi_median_panel": med, "pi_threshold_3x_median": thr,
        "P3": P3, "outgroup": POPS["O"], "P1": POPS["P1"], "P2": POPS["P2"], "X": POPS["X"],
    }
    with open(os.path.join(a.outdir, "run_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
