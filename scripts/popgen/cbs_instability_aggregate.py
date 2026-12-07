#!/usr/bin/env python3
"""Aggregate Phase 1A & 1B outputs for the CEW1 CBS-mutant / WT / CEW1xJU170 panel
and test H0 (stable PDE) vs H1a (TE activity) vs H1b (arm duplication / exchange).

Run on Farm22 where $SCRATCH and $TOL are mounted.
"""
import csv
import glob
import math
import os
import statistics
import sys
from collections import defaultdict


def classify_sample(sample: str) -> str:
    if sample == "CEW1_WT_embryo_0min":
        return "wt_embryo_0min"
    if sample in ("CEW1", "CEW1_WT_2017", "CEW1_WT_larvae_L1"):
        return "wt_cew1"
    if sample == "JU170_WT_2017":
        return "wt_ju170"
    if sample == "CEZ-138":
        return "wt_cez138"
    if sample.startswith("CEW1_PdeSb29_WT"):
        return "crispr_wt_ctrl"
    if sample.startswith(("CEW1_pde", "CEW1_Pde")):
        return "cbs_mutant"
    if sample.startswith("CEW1xJU170_mf"):
        return "pool_mf"
    if sample.startswith("CEW1xJU170_sy"):
        return "pool_sy"
    return "other"


def read_tsv(path: str):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: str, fieldnames: list, rows: list):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    scratch_base = sys.argv[1]
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)

    p1a_dir = os.path.join(scratch_base, "phase1a", "per_sample")
    p1b_dir = os.path.join(scratch_base, "phase1b", "per_sample")

    samples = sorted(
        d for d in os.listdir(p1a_dir)
        if os.path.isdir(os.path.join(p1a_dir, d))
    )
    print(f"Found {len(samples)} Phase 1A samples")

    # 1. Aggregate per_end_grs_flank.tsv
    end_rows = []
    flank_depth_map = {}  # (sample, end) -> flank_depth_q20
    sample_med_depth = {}  # sample -> median flank_depth_q20 across 12 ends

    for s in samples:
        grp = classify_sample(s)
        rows = read_tsv(os.path.join(p1a_dir, s, "per_end_grs_flank.tsv"))
        fdepths = []
        for r in rows:
            fd = float(r["flank_depth_q20"])
            fdepths.append(fd)
            flank_depth_map[(s, r["end"])] = fd
            cc20 = int(r["clip_canon_q20"])
            cd0 = int(r["clip_distal_q0"])
            cf20 = int(r["clip_flank_q20"])
            r["group"] = grp
            r["clip_canon_per_100x"] = f"{(cc20 / fd * 100):.3f}" if fd > 0 else "NA"
            r["clip_distal_per_100x"] = f"{(cd0 / fd * 100):.3f}" if fd > 0 else "NA"
            r["clip_flank_per_100x"] = f"{(cf20 / fd * 100):.3f}" if fd > 0 else "NA"
            end_rows.append(r)
        sample_med_depth[s] = statistics.median(fdepths) if fdepths else 0.0

    end_fields = list(end_rows[0].keys())
    write_tsv(os.path.join(out_dir, "per_end_grs_flank_all.tsv"), end_fields, end_rows)

    # 2. Aggregate discordant_sv.tsv (normalized by flank_depth_q20)
    sv_rows = []
    sv_by_sample_class = defaultdict(lambda: defaultdict(int))
    for s in samples:
        grp = classify_sample(s)
        rows = read_tsv(os.path.join(p1a_dir, s, "discordant_sv.tsv"))
        for r in rows:
            fd = flank_depth_map.get((s, r["end"]), 0.0)
            cnt = int(r["count"])
            r["group"] = grp
            r["flank_depth_q20"] = f"{fd:.3f}"
            r["count_per_100x"] = f"{(cnt / fd * 100):.3f}" if fd > 0 else "NA"
            sv_rows.append(r)
            if r["mapq_ge20"] == "1":
                sv_by_sample_class[s][r["sv_class"]] += cnt

    if sv_rows:
        write_tsv(os.path.join(out_dir, "discordant_sv_all.tsv"), list(sv_rows[0].keys()), sv_rows)

    sv_classes = sorted({r["sv_class"] for r in sv_rows})
    sv_sum_rows = []
    for s in samples:
        grp = classify_sample(s)
        md = sample_med_depth[s]
        row = {"sample": s, "group": grp, "median_flank_depth_q20": f"{md:.2f}"}
        for cls in sv_classes:
            cnt = sv_by_sample_class[s][cls]
            row[f"{cls}_q20_cnt"] = cnt
            row[f"{cls}_q20_per100x"] = f"{(cnt / md * 100):.2f}" if md > 0 else "NA"
        sv_sum_rows.append(row)
    write_tsv(os.path.join(out_dir, "discordant_sv_sample_summary.tsv"), list(sv_sum_rows[0].keys()), sv_sum_rows)

    # 3. Aggregate genome_bins_10kb.tsv -> arm-level & chromosome-level CNV summary (H1b)
    arm_rows = []
    for s in samples:
        grp = classify_sample(s)
        bins_by_chr = defaultdict(list)
        with open(os.path.join(p1a_dir, s, "genome_bins_10kb.tsv")) as fh:
            hdr = fh.readline()
            for line in fh:
                _, c, st, en, d = line.rstrip("\n").split("\t")
                bins_by_chr[c].append((int(st), int(en), float(d)))
        all_d = [d for clist in bins_by_chr.values() for _, _, d in clist]
        med_all = statistics.median(all_d) if all_d else 0.0
        for c in sorted(bins_by_chr.keys()):
            clist = bins_by_chr[c]
            clen = clist[-1][1]
            if clen < 1_000_000:
                continue
            l_arm = [d for st, en, d in clist if en <= 2_000_000]
            mid = [d for st, en, d in clist if 2_000_000 < st and en < clen - 2_000_000]
            r_arm = [d for st, en, d in clist if st >= clen - 2_000_000]
            whole = [d for _, _, d in clist]
            # 100kb sliding windows (10 bins)
            win100 = [
                sum(whole[i:i + 10]) / 10.0
                for i in range(0, max(1, len(whole) - 9))
            ]
            arm_rows.append({
                "sample": s,
                "group": grp,
                "chrom": c,
                "genome_med_q20": f"{med_all:.2f}",
                "chrom_rel": f"{statistics.median(whole) / med_all:.4f}" if med_all > 0 else "NA",
                "L_2Mb_rel": f"{statistics.median(l_arm) / med_all:.4f}" if med_all > 0 and l_arm else "NA",
                "mid_rel": f"{statistics.median(mid) / med_all:.4f}" if med_all > 0 and mid else "NA",
                "R_2Mb_rel": f"{statistics.median(r_arm) / med_all:.4f}" if med_all > 0 and r_arm else "NA",
                "win100kb_min_rel": f"{min(win100) / med_all:.4f}" if med_all > 0 and win100 else "NA",
                "win100kb_max_rel": f"{max(win100) / med_all:.4f}" if med_all > 0 and win100 else "NA",
            })
    write_tsv(os.path.join(out_dir, "arm_cnv_10kb_summary.tsv"), list(arm_rows[0].keys()), arm_rows)

    # 4. Aggregate te_family_depth.tsv -> H1a TE differential copy-number screen
    te_data = defaultdict(dict)  # (fam, te_class) -> {sample: rel_copy_number}
    te_meta = {}
    for s in samples:
        for r in read_tsv(os.path.join(p1a_dir, s, "te_family_depth.tsv")):
            key = (r["family"], r["te_class"])
            te_meta[key] = (int(r["n_intervals"]), int(r["total_bp"]))
            try:
                te_data[key][s] = float(r["rel_copy_number"])
            except ValueError:
                pass

    wt_samples = [s for s in samples if classify_sample(s) in ("wt_cew1", "crispr_wt_ctrl")]
    mut_samples = [s for s in samples if classify_sample(s) == "cbs_mutant"]
    pool_samples = [s for s in samples if classify_sample(s) in ("pool_mf", "pool_sy")]

    te_sum_rows = []
    for key in sorted(te_data.keys()):
        fam, tcls = key
        n_int, tot_bp = te_meta[key]
        wt_vals = [te_data[key][s] for s in wt_samples if s in te_data[key] and not math.isnan(te_data[key][s])]
        mut_vals = [te_data[key][s] for s in mut_samples if s in te_data[key] and not math.isnan(te_data[key][s])]
        pool_vals = [te_data[key][s] for s in pool_samples if s in te_data[key] and not math.isnan(te_data[key][s])]
        if not wt_vals or not mut_vals:
            continue
        wt_med = statistics.median(wt_vals)
        mut_med = statistics.median(mut_vals)
        mut_max = max(mut_vals)
        mut_max_s = max(mut_samples, key=lambda s: te_data[key].get(s, -1))
        pool_med = statistics.median(pool_vals) if pool_vals else float("nan")
        pool_max = max(pool_vals) if pool_vals else float("nan")
        pool_max_s = max(pool_samples, key=lambda s: te_data[key].get(s, -1)) if pool_vals else "NA"
        log2_mut_wt = math.log2(mut_med / wt_med) if wt_med > 0 and mut_med > 0 else float("nan")
        log2_max_wt = math.log2(mut_max / wt_med) if wt_med > 0 and mut_max > 0 else float("nan")
        log2_pool_wt = math.log2(pool_med / wt_med) if wt_med > 0 and pool_med > 0 else float("nan")
        te_sum_rows.append({
            "family": fam,
            "te_class": tcls,
            "n_intervals": n_int,
            "total_bp": tot_bp,
            "wt_median_rcn": f"{wt_med:.4f}",
            "mut_median_rcn": f"{mut_med:.4f}",
            "mut_max_rcn": f"{mut_max:.4f}",
            "mut_max_sample": mut_max_s,
            "pool_median_rcn": f"{pool_med:.4f}",
            "pool_max_rcn": f"{pool_max:.4f}",
            "pool_max_sample": pool_max_s,
            "log2fc_mut_med_vs_wt": f"{log2_mut_wt:.4f}",
            "log2fc_mut_max_vs_wt": f"{log2_max_wt:.4f}",
            "log2fc_pool_med_vs_wt": f"{log2_pool_wt:.4f}",
        })
    write_tsv(os.path.join(out_dir, "te_differential_summary.tsv"), list(te_sum_rows[0].keys()), te_sum_rows)

    # 5. Aggregate Phase 1B f_cew1 flanks + 50kb bins
    flank_files = sorted(glob.glob(os.path.join(p1b_dir, "*.f_cew1_flanks.tsv")))
    f_flank_rows = []
    for fp in flank_files:
        s = os.path.basename(fp).replace(".f_cew1_flanks.tsv", "")
        grp = classify_sample(s)
        for r in read_tsv(fp):
            r["sample"] = s
            r["group"] = grp
            f_flank_rows.append(r)
    if f_flank_rows:
        cols = ["sample", "group", "end", "chrom", "start", "end_pos", "n_snps", "ref_reads", "alt_reads", "f_cew1"]
        write_tsv(os.path.join(out_dir, "f_cew1_flanks_all.tsv"), cols, f_flank_rows)

    bin50_files = sorted(glob.glob(os.path.join(p1b_dir, "*.f_cew1_50kb.tsv")))
    arm_f_rows = []
    for bp in bin50_files:
        s = os.path.basename(bp).replace(".f_cew1_50kb.tsv", "")
        grp = classify_sample(s)
        by_chr = defaultdict(list)
        for r in read_tsv(bp):
            if r["f_cew1"] != "NA" and int(r["ref_reads"]) + int(r["alt_reads"]) >= 20:
                by_chr[r["chrom"]].append((int(r["start"]), int(r["end"]), float(r["f_cew1"])))
        for c in sorted(by_chr.keys()):
            vals = [v for _, _, v in by_chr[c]]
            if not vals:
                continue
            clen = by_chr[c][-1][1]
            l_vals = [v for st, en, v in by_chr[c] if en <= 2_000_000]
            r_vals = [v for st, en, v in by_chr[c] if st >= clen - 2_000_000]
            arm_f_rows.append({
                "sample": s,
                "group": grp,
                "chrom": c,
                "n_bins": len(vals),
                "mean_f_cew1": f"{statistics.mean(vals):.4f}",
                "min_f_cew1": f"{min(vals):.4f}",
                "max_f_cew1": f"{max(vals):.4f}",
                "L_2Mb_mean_f": f"{statistics.mean(l_vals):.4f}" if l_vals else "NA",
                "R_2Mb_mean_f": f"{statistics.mean(r_vals):.4f}" if r_vals else "NA",
            })
    if arm_f_rows:
        write_tsv(os.path.join(out_dir, "f_cew1_chrom_arm_summary.tsv"), list(arm_f_rows[0].keys()), arm_f_rows)

    print(f"Wrote aggregated tables to {out_dir}")


if __name__ == "__main__":
    main()
