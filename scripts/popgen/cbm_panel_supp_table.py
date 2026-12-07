#!/usr/bin/env python3
"""Supplementary table: cbmdiscovery against the 25 CEW1 END-seq break sites (analysis 1b, #98).

Usage: cbm_panel_supp_table.py <cbmdiscovery_panel dir> <site_ids.tsv> <outdir>

Writes
  sites.tsv    one row per END-seq site: what the CEW1 run (245x) recovered there, and in how
               many of the 43 panel samples each placement tier recovered it.
  offsite.tsv  one row per CEW1 call not placed uniquely on a site, with the END-seq and motif
               evidence from offsite_triage/offsite_triage.tsv (one row per call, best placement).

CEW1 status per site:
  unique      a window placed uniquely on the site (relaxed tier, low-coherence anchors included)
  multi_copy  a multi-copy window whose top set has a placement on the site that triage
              classed known_site (END-seq summit within 50 bp of the window midpoint)
  missed      neither
"""
import csv
import sys
from pathlib import Path

CEW1 = "CEW1_SRR21641100_wgs"


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(panel, site_ids, outdir):
    panel, outdir = Path(panel), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sites = read_tsv(site_ids)
    recovery = {r["site_id"]: r for r in read_tsv(panel / "site_recovery.tsv")}
    calls = [r for r in read_tsv(panel / "queries.tsv") if r["sample"] == CEW1]
    triage = read_tsv(panel / "offsite_triage" / "offsite_triage.tsv")

    unique = {}
    for c in calls:
        if c["relaxed"] == "unique" and c["relaxed_site"]:
            unique.setdefault(c["relaxed_site"], []).append(c)
    multi = {}
    for t in triage:
        if t["placement_class"] == "known_site":
            multi.setdefault(t["nearest_site"], []).append(t)

    site_cols = ["site_id", "canonical", "family", "copies_in_25", "pwm_score_1.2",
                 "cew1_status", "cew1_anchor", "cew1_class", "cew1_c_telo", "cew1_c_germ",
                 "panel_strict", "panel_relaxed", "panel_relaxed_lowcoh", "panel_own_frame"]
    n_status = {"unique": 0, "multi_copy": 0, "missed": 0}
    with open(outdir / "sites.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(site_cols)
        for s in sites:
            sid = s["site_id"]
            if sid in unique:
                status, hits = "unique", unique[sid]
                anchor = ",".join(h["anchor"] for h in hits)
                cls = ",".join(h["class"] for h in hits)
                ctelo = ",".join(h["c_telo"] for h in hits)
                cgerm = ",".join(h["c_germ"] for h in hits)
            elif sid in multi:
                status, hits = "multi_copy", multi[sid]
                anchor = ",".join(sorted({h["anchor"] for h in hits}))
                cls = ",".join(sorted({h["class"] for h in hits}))
                ctelo = ",".join(sorted({h["c_telo"] for h in hits}))
                cgerm = ",".join(sorted({h["c_germ"] for h in hits}))
            else:
                status, anchor, cls, ctelo, cgerm = "missed", "", "", "", ""
            n_status[status] += 1
            r = recovery[sid]
            w.writerow([sid, s["canonical"], s["family"], s["copies_in_25"], s["fimo_score_1.2"],
                        status, anchor, cls, ctelo, cgerm,
                        r["strict"], r["relaxed"], r["relaxed_lowcoh"], r["own_frame"]])

    by_anchor = {}
    for t in triage:
        by_anchor.setdefault(t["anchor"], []).append(t)
    off_cols = ["anchor", "class", "c_telo", "c_germ", "coherence", "n_placements", "call_class",
                "compartment", "nearest_site", "nearest_site_bp", "best_pwm",
                "max_called_within_50", "max_candidate_weight_within_50"]
    with open(outdir / "offsite.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(off_cols)
        for anchor, rows in by_anchor.items():
            near = min(rows, key=lambda r: int(r["nearest_site_bp"]))
            w.writerow([anchor, near["class"], near["c_telo"], near["c_germ"], near["coherence"],
                        near["n_placements"], near["call_class"], near["compartment"],
                        near["nearest_site"], near["nearest_site_bp"],
                        max(float(r["best_pwm"]) for r in rows),
                        max(int(r["called_within_50"]) for r in rows),
                        max(float(r["cand_w_within_50"]) for r in rows)])

    n_calls = len(calls)
    n_unique_calls = sum(len(v) for v in unique.values())
    print(f"CEW1 calls {n_calls}: {n_unique_calls} unique on a site, {len(by_anchor)} off-site")
    print("sites: " + ", ".join(f"{k} {v}" for k, v in n_status.items()))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
