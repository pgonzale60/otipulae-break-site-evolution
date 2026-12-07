#!/usr/bin/env python3
"""Depth profiles across IV:30,000-45,000 and I:10,000-40,000 (nxOscTipu1.2) in 1-kb windows for the 42 isolates (#98).

Input: <dir>/<ISO>.windows.tsv (mean depth at MAPQ >= 20 per 1-kb window; reads of each isolate mapped to a region reference,
see site_usage matrix MANIFEST). Windows are divided by the isolate's chromosome mean depth (per_strain/<ISO>.depth.tsv,
samtools coverage -q 20). Writes depth_profile/ratio_matrix_<chrom>.tsv and low_depth_segments.tsv (runs of >= 2 windows below
LOW_RATIO of the chromosome mean).
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

BM = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = BM / "site_usage_matrix/depth_profile"
LOW_RATIO = 0.25
REGIONS = {"IV": (30001, 45000), "I": (10001, 40000)}
SITES = {"IV": {"IV-L.1": 39790, "IV-L.2": 33041, "IV-L.3": 26256}, "I": {"I-L.1": 27188, "I-L.2": 20976, "I-L.3": 15131}}


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    a = ap.parse_args()
    isolates = [l.strip() for l in open("scripts/popgen/break_matrix_strains42.txt") if l.strip()]
    chrom_mean = {}
    for iso in isolates:
        for r in read_tsv(BM / "break_matrix_illumina/per_strain" / f"{iso}.depth.tsv"):
            chrom_mean[(iso, r["chrom"])] = float(r["chrom_mean_depth"])
    prof = defaultdict(dict)  # (chrom, start) -> iso -> ratio
    raw = defaultdict(dict)
    isolates = [i for i in isolates if (Path(a.dir) / f"{i}.windows.tsv").exists()]
    for iso in isolates:
        for r in read_tsv(Path(a.dir) / f"{iso}.windows.tsv"):
            lo, hi = REGIONS[r["chrom"]]
            if not (lo <= int(r["start"]) and int(r["end"]) <= hi):
                continue
            m = chrom_mean[(iso, r["chrom"])]
            prof[(r["chrom"], int(r["start"]))][iso] = f"{float(r['mean_depth_q20']) / m:.2f}" if m else "NA"
            raw[(r["chrom"], int(r["start"]))][iso] = r["mean_depth_q20"]
    for chrom in REGIONS:
        rows = []
        for (c, st), d in sorted(prof.items()):
            if c != chrom:
                continue
            marks = ",".join(f"{s}@{p}" for s, p in SITES[chrom].items() if st <= p <= st + 999)
            rows.append({"window": f"{chrom}:{st}-{st + 999}", "sites_in_window": marks or "-", **{i: d.get(i, "NA") for i in isolates}})
        OUT.mkdir(parents=True, exist_ok=True)
        with open(OUT / f"ratio_matrix_{chrom}.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    segs = []
    for iso in isolates:
        for chrom in REGIONS:
            wins = sorted((st, float(d[iso])) for (c, st), d in prof.items() if c == chrom and iso in d and d[iso] != "NA")
            run = []
            for st, ratio in wins + [(10**9, 9.0)]:
                if ratio < LOW_RATIO:
                    run.append((st, ratio))
                else:
                    if len(run) >= 2:
                        s0, e0 = run[0][0], run[-1][0] + 999
                        segs.append({"isolate": iso, "chrom": chrom, "start": s0, "end": e0, "n_windows": len(run),
                                     "mean_ratio": f"{sum(r for _, r in run) / len(run):.2f}",
                                     "sites_covered": ",".join(s for s, p in SITES[chrom].items() if s0 <= p <= e0) or "-"})
                    run = []
    with open(OUT / "low_depth_segments.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["isolate", "chrom", "start", "end", "n_windows", "mean_ratio", "sites_covered"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(segs)
    # per-isolate summary at IV-L.1 (IV:39,790) and the I-L sites
    calls = {(r["isolate"], r["end"]): r for r in read_tsv(BM / "site_usage_matrix/somatic_end/somatic_end_calls.tsv")}
    def w(chrom, start, iso):
        return prof.get((chrom, start), {}).get(iso, "NA")
    summ = []
    for iso in isolates:
        c4, c1 = calls[(iso, "IV-L")], calls[(iso, "I-L")]
        summ.append({"isolate": iso, "IV_35-40k_mean_ratio": f"{sum(float(w('IV', s0, iso)) for s0 in range(35001, 40000, 1000)) / 5:.2f}",
                     "IV_33-35k_mean_ratio": f"{sum(float(w('IV', s0, iso)) for s0 in (33001, 34001)) / 2:.2f}",
                     "IV_39-40k_ratio_IV-L.1_window": w("IV", 39001, iso), "IV_40-41k_ratio": w("IV", 40001, iso),
                     "IV-L.1_local_to_chrom_depth_pm100": c4["local_to_chrom_depth_at_canonical"],
                     "IV-L.1_healed_reads_canonical_candidate": c4["canonical_count"], "IV-L_somatic_end": c4["somatic_end"],
                     "I_16-27k_mean_ratio": f"{sum(float(w('I', s0, iso)) for s0 in range(16001, 27000, 1000)) / 11:.2f}",
                     "I_20-21k_ratio_I-L.2_window": w("I", 20001, iso), "I_27-28k_ratio_I-L.1_window": w("I", 27001, iso),
                     "I-L_somatic_end": c1["somatic_end"]})
    with open(OUT / "iv_l1_and_i_l_depth_summary.tsv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(summ[0].keys()), delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(summ)
    print(len(segs), "low-depth segments")


if __name__ == "__main__":
    main()
