#!/usr/bin/env python3
"""Test H0 (stable PDE) vs H1a (TE activity) vs H1b (arm dup / exchange) on aggregated tables."""
import csv
import os
import statistics
import sys
from collections import defaultdict


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    d = sys.argv[1]
    ends = read_tsv(os.path.join(d, "per_end_grs_flank_all.tsv"))
    svs = read_tsv(os.path.join(d, "discordant_sv_sample_summary.tsv"))
    arms = read_tsv(os.path.join(d, "arm_cnv_10kb_summary.tsv"))
    tes = read_tsv(os.path.join(d, "te_differential_summary.tsv"))
    fflanks = read_tsv(os.path.join(d, "f_cew1_flanks_all.tsv"))
    farms = read_tsv(os.path.join(d, "f_cew1_chrom_arm_summary.tsv"))

    print("=== 1. H0: GRS RETENTION & CLIPPED TELOMERES ===")
    # Group baseline for wt_cew1 (excluding wt_embryo_0min)
    wt_ends = defaultdict(list)
    wt_clips = defaultdict(list)
    for r in ends:
        if r["group"] in ("wt_cew1", "crispr_wt_ctrl"):
            wt_ends[r["end"]].append(float(r["grs_flank_ratio_q20"]))
            if r["clip_canon_per_100x"] != "NA":
                wt_clips[r["end"]].append(float(r["clip_canon_per_100x"]))

    print("WT/CRISPR-WT baseline per end (median grs_flank_ratio_q20 | median clip_canon_per_100x):")
    for e in sorted(wt_ends.keys()):
        print(f"  {e:6s}: ratio={statistics.median(wt_ends[e]):.4f} (max={max(wt_ends[e]):.4f}) | clip={statistics.median(wt_clips[e]):.1f}")

    print("\nAnomalous GRS retention (grs_flank_ratio_q20 > 0.20, excluding wt_embryo_0min):")
    for r in ends:
        if r["group"] == "wt_embryo_0min":
            continue
        rat = float(r["grs_flank_ratio_q20"])
        if rat > 0.20:
            print(f"  {r['sample']:38s} ({r['group']:14s}) {r['end']:5s}: ratio_q20={rat:.4f}, ratio_q0={r['grs_flank_ratio_q0']}, clip_canon/100x={r['clip_canon_per_100x']}, clip_distal/100x={r['clip_distal_per_100x']}")

    print("\nElevated ectopic telomere clips (clip_distal_per_100x > 5 or clip_flank_per_100x > 5, excl embryo_0min):")
    for r in ends:
        if r["group"] == "wt_embryo_0min" or r["clip_distal_per_100x"] == "NA":
            continue
        cd = float(r["clip_distal_per_100x"])
        cf = float(r["clip_flank_per_100x"])
        if cd > 5.0 or cf > 5.0:
            print(f"  {r['sample']:38s} ({r['group']:14s}) {r['end']:5s}: distal/100x={cd:.2f}, flank/100x={cf:.2f}, ratio_q20={r['grs_flank_ratio_q20']}")

    print("\n=== 2. H1a: TE COPY-NUMBER EXPANSION (total_bp >= 500) ===")
    tes_f = [r for r in tes if int(r["total_bp"]) >= 500]
    tes_by_mut = sorted(tes_f, key=lambda r: float(r["log2fc_mut_med_vs_wt"]), reverse=True)
    print("Top 10 TE families by mut_median vs WT:")
    for r in tes_by_mut[:10]:
        print(f"  {r['family']:25s} ({r['te_class']:18s}, bp={r['total_bp']:>6s}): wt={r['wt_median_rcn']}, mut_med={r['mut_median_rcn']} (log2FC={r['log2fc_mut_med_vs_wt']}), mut_max={r['mut_max_rcn']} ({r['mut_max_sample']})")

    tes_by_max = sorted(tes_f, key=lambda r: float(r["log2fc_mut_max_vs_wt"]), reverse=True)
    print("Top 10 TE families by mut_max vs WT:")
    for r in tes_by_max[:10]:
        print(f"  {r['family']:25s} ({r['te_class']:18s}, bp={r['total_bp']:>6s}): wt={r['wt_median_rcn']}, mut_max={r['mut_max_rcn']} (log2FC={r['log2fc_mut_max_vs_wt']}, {r['mut_max_sample']})")

    tes_by_pool = sorted(tes_f, key=lambda r: float(r["log2fc_pool_med_vs_wt"]), reverse=True)
    print("Top 10 TE families by pool_median vs WT:")
    for r in tes_by_pool[:10]:
        print(f"  {r['family']:25s} ({r['te_class']:18s}, bp={r['total_bp']:>6s}): wt={r['wt_median_rcn']}, pool_med={r['pool_median_rcn']} (log2FC={r['log2fc_pool_med_vs_wt']}), pool_max={r['pool_max_rcn']} ({r['pool_max_sample']})")

    print("\n=== 3. H1b: ARM CNV & DISCORDANT SVs ===")
    print("Arm/chrom CNV outliers (chrom_rel, L_2Mb_rel, or R_2Mb_rel outside [0.85, 1.15]):")
    for r in arms:
        vals = [float(r["chrom_rel"]), float(r["L_2Mb_rel"]), float(r["R_2Mb_rel"])]
        if any(v < 0.85 or v > 1.15 for v in vals):
            print(f"  {r['sample']:38s} ({r['group']:14s}) {r['chrom']:3s}: chr={r['chrom_rel']} L2M={r['L_2Mb_rel']} mid={r['mid_rel']} R2M={r['R_2Mb_rel']} [100kb min={r['win100kb_min_rel']}, max={r['win100kb_max_rel']}]")

    print("\nDiscordant SV outliers (inter_end_q20_per100x > 5 or grs_to_internal_q20_per100x > 5 or foldback_inv_q20_per100x > 100):")
    for r in svs:
        ie = float(r["inter_end_q20_per100x"])
        gi = float(r["grs_to_internal_q20_per100x"])
        fb = float(r["foldback_inv_q20_per100x"])
        oc = float(r["outward_circle_q20_per100x"])
        if ie > 5.0 or gi > 5.0 or fb > 100.0 or oc > 10.0:
            print(f"  {r['sample']:38s} ({r['group']:14s}) depth={r['median_flank_depth_q20']:>6s}: inter_end={ie:.2f}, grs_int={gi:.2f}, foldback={fb:.2f}, circle={oc:.2f}")

    print("\n=== 4. PHASE 1B: CEW1xJU170 POOLS f_cew1 AT 12 FLANKS ===")
    by_sample_f = defaultdict(dict)
    grp_map = {}
    for r in fflanks:
        by_sample_f[r["sample"]][r["end"]] = float(r["f_cew1"])
        grp_map[r["sample"]] = r["group"]

    end_order = ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]
    print("Sample                                 Group       " + " ".join(f"{e:>6s}" for e in end_order))
    for s in sorted(by_sample_f.keys()):
        vals = " ".join(f"{by_sample_f[s].get(e, float('nan')):6.3f}" for e in end_order)
        print(f"{s:38s} {grp_map[s]:11s} {vals}")


if __name__ == "__main__":
    main()
