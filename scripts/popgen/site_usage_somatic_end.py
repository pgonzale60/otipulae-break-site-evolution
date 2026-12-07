#!/usr/bin/env python3
"""Calibrated somatic-end call per isolate-end (#98, Fig 3).

The retained end is present in every somatic cell, so its healed-read count should match the isolate's own single-copy
canonical ends scaled by chromosome depth. Model: count(iso, end) ~ NB(mu = a_iso * y_site * depth_chrom, dispersion k).
  a_iso   per-isolate rate, sum(count) / sum(y*depth) over its calibration ends (I-R, II-L, II-R, III-L, III-R, IV-L, IV-R,
          V-R, X-R; V-L (tandem duplication), X-L and I-L (I-L.2/X-L.1 paralogue) never calibrate). Ends significantly
          below expectation (lower tail p < ALPHA) are dropped one at a time (max 3, keep >= 4) and a_iso is refit.
  y_site  site yield relative to the panel (median over isolates of count/(a_iso*depth) for the 12 canonical sites,
          geometric-mean normalised on calibration sites); non-canonical candidates use y = 1.
  k       pooled NB dispersion (var = mu + mu^2/k) from calibration-end residuals.
Walk the end's candidates innermost -> outermost (V-L.1 + V-L.3 merged as one candidate). Somatic end = innermost candidate with
count > 0 and lower-tail mid-p >= ALPHA. Candidates with count > 0 and p < ALPHA = minority healing; count 0 with p < ALPHA =
depleted; count 0 with p >= ALPHA (underpowered) are listed, never called. No consistent candidate = 'end not located'.
Non-site junction clusters (100-bp bins of reads in the `other` bin) are reported per end, not walked. Counts = reads with the candidate among their equal-best healed sites (ties included, so tie-set candidates share reads);
reads whose own assembly landing places them at another end are dropped, and I-L.2 reads with an X-L.1-like flank are dropped.
"""

from __future__ import annotations

import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import nbinom

ALPHA = 0.01
BM = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = BM / "site_usage_matrix"
ENDS = ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]
CAL_ENDS = ["I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-R", "X-R"]
MERGE = {"V-L.1": ["V-L.1", "V-L.3"]}  # identical tandem copies: one candidate, named by the innermost member
MERGED_AWAY = {"V-L.3"}
III_L_LACKING = {"JU1881", "DF5062", "JU495", "PS320", "JU1355", "BC4783", "JU1094"}  # relocation_iiil_shortreads.py LACKING (III-L short-read panel)


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(p, fields, rows):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def lower_p(c, mu, k):
    """Mid-p lower tail P(X <= c) - 0.5 P(X = c) under NB(mean mu, dispersion k)."""
    if mu <= 0:
        return 1.0
    n, p = k, k / (k + mu)
    return float(nbinom.cdf(c, n, p) - 0.5 * nbinom.pmf(c, n, p))


def main():
    isolates = [l.strip() for l in open("scripts/popgen/break_matrix_strains42.txt") if l.strip()]
    sites = read_tsv(BM / "site_ids/site_ids.tsv")
    spos = {s["site_id"]: int(s["pos_nxOscTipu1.2"]) for s in sites}
    canon = {s["end"]: s["site_id"] for s in sites if s["canonical"] == "True"}
    ssite = defaultdict(list)
    for s in sites:
        ssite[s["end"]].append(s["site_id"])
    junc = read_tsv(OUT / "remap_1p2/junctions_1p2.tsv")
    land = {(r["isolate"], r["read"]): r["own_class"] for r in read_tsv(OUT / "own_assembly/read_landing.tsv")}
    xlike = {(r["isolate"], r["read"]) for r in read_tsv(OUT / "i_l2/i_l2_x_l1_flank_score.tsv") if r["closer_to"] == "X-L.1"}
    depth = {}
    for iso in isolates:
        for r in read_tsv(BM / "break_matrix_illumina/per_strain" / f"{iso}.depth.tsv"):
            depth[(iso, r["end"])] = (float(r["chrom_mean_depth"]), float(r["local_to_chrom_depth"]))

    # candidate read sets
    reads_at = defaultdict(set)  # (iso, site) -> reads
    for j in junc:
        iso, rd = j["isolate"], j["read"]
        if land.get((iso, rd)) in ("own_anchor_other_site", "unanchored_other_end_region"):
            continue
        for c in set(j["candidate_sites"].split(",")):
            if c.endswith(".other"):
                continue
            if c == "I-L.2" and (iso, rd) in xlike:
                continue
            reads_at[(iso, c)].add(rd)
    tied = defaultdict(int)  # (iso, site): reads shared with another end
    for j in junc:
        cs = [c for c in set(j["candidate_sites"].split(",")) if not c.endswith(".other")]
        ends = {c.rsplit(".", 1)[0] for c in cs}
        if len(ends) > 1:
            for c in cs:
                tied[(j["isolate"], c)] += 1

    # round 5: healed reads on the DF5110 arrangement (telomere reads mapped to the DF5110 assembly): contig 4 1,570-1,600 = IV-L.1 junction with the
    # rearranged retained side; contig 5 start = the I-L.2-type segment at DF5110's V-L. Scaled by the pull efficiency measured at the contig-1 (I-L.1) end.
    EXTRA = {}
    extra_file = OUT / "somatic_end/ivl_round5/telo_df5110_counts.tsv"
    eff = 1.0
    if extra_file.exists():
        ex = {r["isolate"]: r for r in read_tsv(extra_file)}
        # efficiency from the carriers of the DF5110 arrangement (their haplotype is the one closest to the DF5110 assembly)
        car = [i for i in isolates if int(ex[i]["healed_c4_1570_1600"]) > 0 and int(ex[i]["healed_c1_start"]) > 0]
        num = sum(int(ex[i]["healed_c1_start"]) for i in car)
        den = sum(len(reads_at[(i, "I-L.1")]) for i in car)
        eff = num / den
        for i in isolates:
            EXTRA[(i, "IV-L.1")] = round(int(ex[i]["healed_c4_1570_1600"]) / eff)
            EXTRA[(i, "V-L.DF5110type")] = round(int(ex[i]["healed_c5_start"]) / eff)

    def cand_count(iso, cand):
        members = MERGE.get(cand, [cand])
        s = set()
        for m in members:
            s |= reads_at[(iso, m)]
        return len(s) + EXTRA.get((iso, cand), 0)

    # ---- calibration
    y = {e: 1.0 for e in ENDS}
    y_site = {canon[e]: 1.0 for e in ENDS}
    keep = {iso: list(CAL_ENDS) for iso in isolates}
    a = {}
    for _ in range(4):
        for iso in isolates:
            ends = keep[iso]
            num = sum(cand_count(iso, canon[e]) for e in ends)
            den = sum(y_site[canon[e]] * depth[(iso, e)][0] for e in ends)
            a[iso] = num / den if den else 0.0
        # yields from all isolates' canonical sites (median is robust to the minority of non-canonical ends)
        for e in ENDS:
            vals = [cand_count(i, canon[e]) / (a[i] * depth[(i, e)][0]) for i in isolates if a[i] > 0 and depth[(i, e)][0] > 0]
            vals.sort()
            y_site[canon[e]] = vals[len(vals) // 2] if vals else 1.0
        gm = math.exp(sum(math.log(y_site[canon[e]]) for e in CAL_ENDS if y_site[canon[e]] > 0) / len(CAL_ENDS))
        for e in ENDS:
            y_site[canon[e]] /= gm
        # dispersion
        kinv_num = kinv_den = 0.0
        for iso in isolates:
            for e in keep[iso]:
                mu = a[iso] * y_site[canon[e]] * depth[(iso, e)][0]
                c = cand_count(iso, canon[e])
                kinv_num += (c - mu) ** 2 - mu
                kinv_den += mu * mu
        k = 1 / max(kinv_num / kinv_den, 0.02)
        # trim significantly low calibration ends (one at a time, max 3, keep >= 4)
        for iso in isolates:
            keep[iso] = list(CAL_ENDS)
            for _ in range(3):
                num = sum(cand_count(iso, canon[e]) for e in keep[iso])
                den = sum(y_site[canon[e]] * depth[(iso, e)][0] for e in keep[iso])
                if not den or len(keep[iso]) <= 4:
                    break
                ps = {e: lower_p(cand_count(iso, canon[e]), num / den * y_site[canon[e]] * depth[(iso, e)][0], k) for e in keep[iso]}
                worst = min(ps, key=ps.get)
                if ps[worst] < ALPHA:
                    keep[iso].remove(worst)
                else:
                    break
    for iso in isolates:
        ends = keep[iso]
        num = sum(cand_count(iso, canon[e]) for e in ends)
        den = sum(y_site[canon[e]] * depth[(iso, e)][0] for e in ends)
        a[iso] = num / den if den else 0.0

    write_tsv(OUT / "somatic_end/site_yield.tsv", ["site_id", "relative_yield", "used_in_calibration"],
              [{"site_id": canon[e], "relative_yield": f"{y_site[canon[e]]:.3f}", "used_in_calibration": int(e in CAL_ENDS)} for e in ENDS])
    write_tsv(OUT / "somatic_end/calibration_by_isolate.tsv",
              ["isolate", "rate_a", "calibration_ends_used", "calibration_ends_dropped_as_low", "pooled_nb_k"],
              [{"isolate": i, "rate_a": f"{a[i]:.5f}", "calibration_ends_used": ",".join(keep[i]),
                "calibration_ends_dropped_as_low": ",".join(e for e in CAL_ENDS if e not in keep[i]) or "none", "pooled_nb_k": f"{k:.2f}"} for i in isolates])

    # ---- calls
    other = defaultdict(Counter)  # (iso, end) -> pos bin -> reads
    for j in junc:
        if j["site"].endswith(".other"):
            other[(j["isolate"], j["end"])][int(j["pos"]) // 100 * 100] += 1
    rows = []
    for iso in isolates:
        for end in ENDS:
            chrom_d, lr = depth[(iso, end)]
            order = sorted(ssite[end], key=lambda s: -spos[s] if end.endswith("L") else spos[s])
            order = [s for s in order if s not in MERGED_AWAY]
            if end == "V-L" and EXTRA:
                order.append("V-L.DF5110type")  # outermost: the end sits at the I-L.2-type segment's outer edge
            def evaluate(cand):
                c = cand_count(iso, cand)
                mu = a[iso] * y_site.get(cand, 1.0) * chrom_d
                return c, mu, lower_p(c, mu, k)
            res = {cand: evaluate(cand) for cand in order}
            somatic = next((cd for cd in order if res[cd][0] > 0 and res[cd][2] >= ALPHA), None)
            minority = [cd for cd in order if res[cd][0] > 0 and res[cd][2] < ALPHA]
            depleted = [cd for cd in order if res[cd][0] == 0 and res[cd][2] < ALPHA]
            underpowered = [cd for cd in order if res[cd][0] == 0 and res[cd][2] >= ALPHA]
            cs = canon[end]
            cc = res[cs]
            n_iv_df = EXTRA.get((iso, "IV-L.1"), 0) if end == "IV-L" else 0
            fmt = lambda cd: f"{cd}:{res[cd][0]}:{res[cd][1]:.1f}:{res[cd][2]:.2g}"
            inner_unp = [cd for cd in underpowered if somatic is None or order.index(cd) < order.index(somatic)]
            oc = other[(iso, end)].most_common(1)
            ocs = "NA"
            ocp = "NA"
            if oc:
                pos, n = oc[0]
                mu_o = a[iso] * chrom_d
                ocp = f"{lower_p(n, mu_o, k):.2g}"
                ocs = f"{end}:{pos}-{pos + 99}:n={n}:expected={mu_o:.1f}:p_lower={ocp}"
            row = {"isolate": iso, "end": end, "chrom_depth": f"{chrom_d:.1f}", "local_to_chrom_depth_at_canonical": f"{lr:.2f}",
                   "rate_a": f"{a[iso]:.5f}", "canonical_site": cs, "canonical_count": cc[0], "canonical_expected": f"{cc[1]:.1f}",
                   "canonical_p_lower": f"{cc[2]:.2g}",
                   "somatic_end": somatic or "not_located",
                   "somatic_count": res[somatic][0] if somatic else "NA", "somatic_expected": f"{res[somatic][1]:.1f}" if somatic else "NA",
                   "somatic_p_lower": f"{res[somatic][2]:.2g}" if somatic else "NA",
                   "somatic_is_canonical": int(somatic == cs), "status": "consistent" if somatic else "end_not_located",
                   "somatic_reads_shared_with_other_end": tied[(iso, somatic)] if somatic else "NA",
                   "minority_candidates": ";".join(fmt(c) for c in minority) or "none",
                   "depleted_candidates_count0": ",".join(depleted) or "none",
                   "inner_candidates_zero_reads_underpowered": ",".join(inner_unp) or "none",
                   "canonical_fraction_of_expected": f"{cc[0] / cc[1]:.2f}" if cc[1] else "NA",
                   "strongest_non_site_cluster_100bp": ocs,
                   "non_site_cluster_consistent_with_expectation": int(ocp != "NA" and float(ocp) >= ALPHA),
                   "iv_l1_reads_1p2": len(reads_at[(iso, "IV-L.1")]) if end == "IV-L" else "NA",
                   "iv_l1_reads_df5110_arrangement_scaled": n_iv_df if end == "IV-L" else "NA"}
            if not somatic:
                cls_ = "not_located"
            elif somatic == "V-L.DF5110type":
                cls_ = "non_canonical_DF5110_V-L_type_segment"
            elif somatic == cs and end == "IV-L" and n_iv_df and n_iv_df >= len(reads_at[(iso, "IV-L.1")]):
                cls_ = "canonical_site_rearranged_retained_side"
            elif somatic == cs:
                cls_ = "canonical"
            else:
                cls_ = "non_canonical_known_site"
            row["somatic_end_class"] = cls_
            rows.append(row)
    write_tsv(OUT / "somatic_end/somatic_end_calls.tsv", list(rows[0].keys()), rows)
    # reasons for ends that stay not located
    arr = {r["isolate"]: r["arrangement_call"] for r in read_tsv(BM / "relocation_tests/il_fam10/il_arrangement_by_isolate.tsv")}
    reloc = defaultdict(set)
    fb = OUT / "somatic_end/fam10_blocks_by_end.tsv"
    for r in read_tsv(fb):
        if r["placement"] == "relocated" and (int(r["illumina_healed_reads_landing"]) > 0 or r["ont_healed"] not in ("NA", "0")) and r["chromosome_end_of_side"] != "NA":
            reloc[r["isolate"]].add(r["chromosome_end_of_side"])
    for r in rows:
        if r["status"] != "end_not_located":
            r["not_located_reason"] = "NA"
            continue
        iso, end = r["isolate"], r["end"]
        if end in reloc[iso]:
            why = "FAM10 relocation (healed block at this end in the own assembly, section J)"
        elif end == "I-L" and not arr.get(iso, "").startswith("CEW1_continuous"):
            why = "I-L arrangement class (" + arr.get(iso, "NA").split("_I:")[0] + "); I-L.1 region deleted or replaced (#444)"
        elif str(r["non_site_cluster_consistent_with_expectation"]) == "1" and r["strongest_non_site_cluster_100bp"] != "NA" and int(r["strongest_non_site_cluster_100bp"].split("n=")[1].split(":")[0]) >= 0.5 * float(r["canonical_expected"]):
            why = "non-site junction cluster: " + r["strongest_non_site_cluster_100bp"].split(":expected")[0]
        elif end == "III-L" and iso in III_L_LACKING:
            why = "III-L-lacking isolate (iiil short-read panel; III-L region absent or replaced)"
        elif int(r["canonical_count"]) > 0:
            why = "canonical present but depleted (half-depth or mosaic end)"
        elif float(r["canonical_expected"]) < 15:
            why = "low expected count (< 15; descriptive, low power)"
        elif end == "I-L" and r["minority_candidates"] != "none":
            why = "I-L outer-site minority healing only"
        else:
            why = "unexplained"
        r["not_located_reason"] = why
    write_tsv(OUT / "somatic_end/somatic_end_calls.tsv", list(rows[0].keys()), rows)
    tot = Counter((r["end"], r["somatic_end_class"]) for r in rows)
    classes = ["canonical", "canonical_site_rearranged_retained_side", "non_canonical_known_site", "non_canonical_DF5110_V-L_type_segment", "not_located"]
    write_tsv(OUT / "somatic_end/somatic_end_totals_by_end.tsv", ["end"] + classes + ["total"],
              [{"end": e, **{c: tot[(e, c)] for c in classes}, "total": sum(tot[(e, c)] for c in classes)} for e in ENDS] +
              [{"end": "ALL", **{c: sum(tot[(e, c)] for e in ENDS) for c in classes}, "total": len(rows)}])
    nl = [r for r in rows if r["status"] == "end_not_located"]
    write_tsv(OUT / "somatic_end/not_located_ends_with_reason.tsv", ["isolate", "end", "canonical_count", "canonical_expected", "minority_candidates", "not_located_reason"],
              [{k: r[k] for k in ("isolate", "end", "canonical_count", "canonical_expected", "minority_candidates", "not_located_reason")} for r in nl])
    nc = [r for r in rows if r["somatic_is_canonical"] == 0]
    write_tsv(OUT / "somatic_end/non_canonical_somatic_ends.tsv", list(rows[0].keys()), nc)
    print(f"pull efficiency {eff:.3f}; k={k:.2f} alpha={ALPHA}; isolate-ends {len(rows)}; canonical {sum(r['somatic_is_canonical'] for r in rows)}; "
          f"non-canonical {len(nc)}; not located {sum(r['status'] == 'end_not_located' for r in rows)}")


if __name__ == "__main__":
    main()
