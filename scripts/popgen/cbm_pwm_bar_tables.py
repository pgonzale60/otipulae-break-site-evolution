#!/usr/bin/env python3
"""Summary tables for #98 pwm_bar from the Farm22 runs pulled into OUT_DIR/runs/<model>_w<width>/ (and runs/orig, runs/rep_*).

Writes OUT_DIR/tables/{kmin_by_bar.tsv, k_le1_windows.tsv, run_summary.tsv}; run_summary: weakest of the 25 sites, best non-site, margin, allele scores, k counts at the weakest-site bar.
kmin_by_bar: per run and bar, non-site windows (excluding the 25 sites +-50 bp) at k = 0, 1, 2 for the retained and GRS
classes and the median k over all non-site windows (k = 99 unreachable counted as unreachable, median over reachable+unreachable).
Usage: cbm_pwm_bar_tables.py OUT_DIR
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
tsv = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
(out / "tables").mkdir(exist_ok=True)
kb, k1, summ = [], [], []
for run in sorted(p for p in (out / "runs").iterdir() if p.is_dir()):
    thr = {r["threshold"]: float(r["score"]) for r in tsv(run / "thresholds.tsv")}
    dist = defaultdict(Counter)       # threshold -> (class,k) -> count
    for r in tsv(run / "kmin_distribution.tsv"):
        dist[r["threshold"]][(r["class"], int(r["k"]))] += int(r["window_starts"])
    top = tsv(run / "top_scores.tsv")
    best = float(top[0]["score"]) if top else float("nan")
    best_locus = f"{top[0]['contig']}:{top[0]['start1']}" if top else ""
    annot = tsv(run / "listed_windows_annot.tsv")
    for t, bar in thr.items():
        d = dist[t]
        ns = Counter()
        for (c, k), v in d.items():
            if c in ("retained", "grs"):
                ns[k] += v
        tot = sum(ns.values())
        cum, med = 0, None
        for k in sorted(ns):
            cum += ns[k]
            if cum >= tot / 2:
                med = k
                break
        row = {"run": run.name, "threshold": t, "bar": f"{bar:.2f}", "nonsite_windows": tot, "median_k": med, "best_nonsite": f"{best:.2f}", "best_nonsite_locus": best_locus}
        for c in ("retained", "grs"):
            for k in (0, 1, 2):
                row[f"{c}_k{k}"] = d[(c, k)]
        kb.append(row)
        if t == "weakest_site":
            ex = {r["name"]: r["score"] for r in tsv(run / "extra_sequences.tsv")}
            summ.append({"run": run.name, "weakest_site": f"{bar:.2f}", "best_nonsite": f"{best:.2f}", "margin": f"{bar - best:.2f}",
                         "allele_24.21": ex["DF5110_IV-L.1_clade"], "allele_26.79": ex["DF5062_FAM10_16G>A"],
                         "retained_k0": row["retained_k0"], "retained_k1": row["retained_k1"], "retained_k2": row["retained_k2"],
                         "grs_k1": row["grs_k1"], "grs_k2": row["grs_k2"], "median_k": med})
        for r in annot:
            if int(r[f"k_{t}"]) <= 1:
                k1.append({"run": run.name, "threshold": t, "bar": f"{bar:.2f}", **{c: r[c] for c in ("contig", "start1", "strand", "class", "telo", "score", "window_plus", "nearest_site", "nearest_family", "mismatches_to_site")}, "k": r[f"k_{t}"]})
with open(out / "tables/kmin_by_bar.tsv", "w") as fh:
    fh.write("\t".join(kb[0]) + "\n" + "".join("\t".join(map(str, r.values())) + "\n" for r in kb))
with open(out / "tables/k_le1_windows.tsv", "w") as fh:
    cols = ["run", "threshold", "bar", "k", "contig", "start1", "strand", "class", "telo", "score", "window_plus", "nearest_site", "nearest_family", "mismatches_to_site"]
    fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in k1))
with open(out / "tables/run_summary.tsv", "w") as fh:
    fh.write("\t".join(summ[0]) + "\n" + "".join("\t".join(map(str, r.values())) + "\n" for r in summ))
print(len(kb), "rows,", len(k1), "k<=1 window rows")
