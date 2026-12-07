#!/usr/bin/env python3
"""Tables from the nxOscTipu1.2 remap and own-assembly landing of healed reads (local; no counts are thresholded).

Reads the Farm22 outputs copied under --raw (r1p2/<ISO>.junctions_1p2.tsv, r1p2/own/<ISO>.*.tsv, blast/windows_vs_1p2.tsv)
and writes into site_usage_matrix/: remap_1p2/, own_assembly/, i_l2/, cez274/, innermost_cut_1p2.tsv.
See site_usage_remap.py for the definitions (healed junction, equal-best, anchors, landing).
"""

from __future__ import annotations

import argparse
import csv
import statistics
from collections import Counter, defaultdict
from pathlib import Path

BM = Path("results/UNFROZEN/popgen/break_motif_origin")
ANCHOR_MIN_ID = 0.97  # blastn identity of a site's inner 1 kb flank in an own assembly; lower hits are paralogues
SCORE_GAP = 6  # ~1.5 mismatches of score; used only to label a flank as I-L.2-like / X-L.1-like
ENDS = ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(p, fields, rows):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def end_of_site(s):
    return s.rsplit(".", 1)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--out", default=str(BM / "site_usage_matrix"))
    ap.add_argument("--isolates", default="scripts/popgen/break_matrix_strains42.txt")
    a = ap.parse_args()
    raw, out = Path(a.raw), Path(a.out)
    isolates = [l.strip() for l in open(a.isolates) if l.strip()]
    sites = read_tsv(BM / "site_ids/site_ids.tsv")
    spos = {s["site_id"]: int(s["pos_nxOscTipu1.2"]) for s in sites}
    send = {s["site_id"]: s["end"] for s in sites}
    canon = {s["end"]: s["site_id"] for s in sites if s["canonical"] == "True"}
    fam = {s["site_id"]: s["family"] for s in sites}
    rows_def = []
    for e in ENDS:
        rows_def += [s["site_id"] for s in sites if s["end"] == e] + [f"{e}.other"]

    # ---------------------------------------------------------------- junctions (1.2)
    junc = []
    for iso in isolates:
        junc += read_tsv(raw / "r1p2" / f"{iso}.junctions_1p2.tsv")
    for j in junc:
        for k in ("pos", "mapq", "n_equal_best", "n_equal_best_healed", "unique", "flank_len", "AS", "primary_is_hit"):
            j[k] = int(j[k])
    jf = ["isolate", "read", "end", "chrom", "pos", "orientation", "mapq", "primary_is_hit", "site", "n_equal_best",
          "n_equal_best_healed", "unique", "candidate_sites", "alt_hits", "flank_len", "AS", "map_pass"]
    write_tsv(out / "remap_1p2/junctions_1p2.tsv", jf, junc)
    stats = []
    for iso in isolates:
        stats += read_tsv(raw / "r1p2" / f"{iso}.remap_stats.tsv")
    write_tsv(out / "remap_1p2/remap_stats.tsv", ["isolate", "telo_reads", "mapped_1p2", "healed_reads_1p2", "healed_from_pass2"], stats)

    cnt = defaultdict(lambda: Counter())
    for j in junc:
        c = cnt[(j["isolate"], j["site"])]
        c["all"] += 1
        c["mq20"] += j["mapq"] >= 20
        c["unique"] += j["unique"]
        c["ambiguous"] += 1 - j["unique"]
        for s in set(j["candidate_sites"].split(",")):
            c["in_candidates"] += 1
    sc_rows = []
    for iso in isolates:
        for r in rows_def:
            c = cnt[(iso, r)]
            sc_rows.append({"isolate": iso, "site_id": r, "n_all": c["all"], "n_mq20": c["mq20"], "n_unique_best": c["unique"],
                            "n_equal_best_ambiguous": c["ambiguous"], "n_reads_with_site_in_candidates": c["in_candidates"]})
    write_tsv(out / "remap_1p2/site_isolate_counts_1p2.tsv", list(sc_rows[0].keys()), sc_rows)

    # 1.1 vs 1.2
    old = defaultdict(lambda: [0, 0])
    for r in read_tsv(out / "site_usage_long.tsv"):
        k = (r["isolate"], r["site_id"] if r["site_id"] != "other" else f"{r['end']}.other")
        old[k][0] += int(r["n_all"])
        old[k][1] += int(r["n_mq20"])
    diff, tot_old, tot_new = [], Counter(), Counter()
    for iso in isolates:
        for r in rows_def:
            o = old[(iso, r)]
            n = cnt[(iso, r)]
            tot_old[r] += o[0]
            tot_new[r] += n["all"]
            if o[0] != n["all"] or o[1] != n["mq20"]:
                diff.append({"isolate": iso, "site_id": r, "n_all_1p1": o[0], "n_all_1p2": n["all"], "delta_all": n["all"] - o[0],
                             "n_mq20_1p1": o[1], "n_mq20_1p2": n["mq20"], "delta_mq20": n["mq20"] - o[1],
                             "n_unique_best_1p2": n["unique"], "n_equal_best_ambiguous_1p2": n["ambiguous"]})
    write_tsv(out / "remap_1p2/diff_1p1_vs_1p2.tsv", list(diff[0].keys()), diff)
    dsum = []
    for r in rows_def:
        d = [x for x in diff if x["site_id"] == r]
        dsum.append({"site_id": r, "n_all_1p1": tot_old[r], "n_all_1p2": tot_new[r], "delta_all": tot_new[r] - tot_old[r],
                     "n_mq20_1p1": sum(x["n_mq20_1p1"] for x in d) + sum(old[(i, r)][1] for i in isolates if not any(x["isolate"] == i for x in d)),
                     "n_mq20_1p2": sum(cnt[(i, r)]["mq20"] for i in isolates),
                     "n_isolates_changed_all": sum(x["delta_all"] != 0 for x in d), "n_isolates_changed_mq20": sum(x["delta_mq20"] != 0 for x in d)})
    write_tsv(out / "remap_1p2/diff_1p1_vs_1p2_by_site.tsv", list(dsum[0].keys()), dsum)

    # candidate sets
    cs = defaultdict(lambda: Counter())
    for j in junc:
        k = (j["candidate_sites"], j["isolate"])
        cs[k]["n"] += 1
        cs[k]["mq20"] += j["mapq"] >= 20
        cs[k]["nonunique"] += 1 - j["unique"]
    cs_rows = [{"candidate_sites": k[0], "n_candidates": len(k[0].split(",")), "isolate": k[1], "n_reads": v["n"], "n_mq20": v["mq20"],
                "n_not_unique_best": v["nonunique"]} for k, v in sorted(cs.items())]
    write_tsv(out / "remap_1p2/candidate_sets_by_isolate.tsv", list(cs_rows[0].keys()), cs_rows)
    pool = defaultdict(lambda: Counter())
    for r in cs_rows:
        p = pool[r["candidate_sites"]]
        p["n"] += r["n_reads"]
        p["mq20"] += r["n_mq20"]
        p["nonunique"] += r["n_not_unique_best"]
        p["iso"] += 1
    write_tsv(out / "remap_1p2/candidate_sets_pooled.tsv", ["candidate_sites", "n_candidates", "n_reads", "n_mq20", "n_not_unique_best", "n_isolates"],
              [{"candidate_sites": k, "n_candidates": len(k.split(",")), "n_reads": v["n"], "n_mq20": v["mq20"], "n_not_unique_best": v["nonunique"],
                "n_isolates": v["iso"]} for k, v in sorted(pool.items(), key=lambda x: (-len(x[0].split(",")), -x[1]["n"]))])

    # ---------------------------------------------------------------- own assembly
    own_iso = [i for i in isolates if (raw / "r1p2/own" / f"{i}.flank_landing.tsv").exists()]
    land = defaultdict(list)
    anc_rows, cmap = [], []
    for iso in own_iso:
        for r in read_tsv(raw / "r1p2/own" / f"{iso}.flank_landing.tsv"):
            land[(iso, r["read"])].append(r)
        anc_rows += [r for r in read_tsv(raw / "r1p2/own" / f"{iso}.site_anchors.tsv") if float(r["identity"]) >= ANCHOR_MIN_ID]
        cmap += read_tsv(raw / "r1p2/own" / f"{iso}.contig_map.tsv")
    write_tsv(out / "own_assembly/site_anchors_own.tsv", list(anc_rows[0].keys()), anc_rows)
    write_tsv(out / "own_assembly/contig_map_vs_1p2.tsv", list(cmap[0].keys()), cmap)
    anc_by_iso = defaultdict(lambda: defaultdict(list))
    for r in anc_rows:
        anc_by_iso[r["isolate"]][r["site_id"]].append(r)

    def relabel(iso, l):
        """Site labels of a landing from the blastn anchors (junction within 50 bp on the same contig)."""
        if l["contig"] == "unmapped":
            return []
        jp = int(l["junction_pos"])
        return sorted({s for s, rs in anc_by_iso[iso].items() for r in rs if r["contig"] == l["contig"] and abs(int(r["anchor_pos"]) - jp) <= 50})

    lrows, resolved = [], {}
    for j in junc:
        k = (j["isolate"], j["read"])
        if j["isolate"] not in own_iso:
            continue
        ls = land.get(k, [])
        cand = set(j["candidate_sites"].split(","))
        cand_ends = {end_of_site(c) for c in cand}
        labs = {s for l in ls for s in relabel(j["isolate"], l)}
        ends = {l["implied_end"] for l in ls}
        n_own = int(ls[0]["n_equal_best_own"]) if ls else 0
        if not ls or ls[0]["contig"] == "unmapped":
            cls, n_own = "flank_unmapped_in_own_assembly", 0
        elif labs & cand:
            cls = "own_anchor_in_candidates"
        elif labs:
            cls = "own_anchor_other_site"
        elif ends & cand_ends:
            cls = "unanchored_same_end_region"
        elif ends - {"NA"} and not all(e.endswith("internal") for e in ends - {"NA"}):
            cls = "unanchored_other_end_region"
        else:
            cls = "unanchored_noncollinear_or_internal"
        res = ""
        if j["unique"] == 0 and n_own == 1 and len(labs & cand) == 1:
            res = next(iter(labs & cand))
        resolved[k] = (cls, n_own, res, labs)
        l0 = ls[0] if ls else {}
        lrows.append({"isolate": j["isolate"], "read": j["read"], "site_1p2": j["site"], "candidate_sites_1p2": j["candidate_sites"],
                      "n_equal_best_1p2": j["n_equal_best"], "mapq_1p2": j["mapq"], "flank_len": j["flank_len"],
                      "n_equal_best_own": n_own, "own_class": cls, "own_anchor_sites": ",".join(sorted(labs)) or "none",
                      "own_landings": ";".join(f"{l['contig'].split('|')[-1]}:{l['junction_pos']}:{l['strand']}:{l['implied_end']}:{l['ref_equiv']}"
                                               for l in ls) if ls else "NA",
                      "own_dist_to_contig_end": ",".join(str(min(int(l["dist_to_contig_start"]), int(l["dist_to_contig_end"]))) for l in ls if l["contig"] != "unmapped"),
                      "resolved_site_by_assembly": res})
    write_tsv(out / "own_assembly/read_landing.tsv", list(lrows[0].keys()), lrows)
    ac = defaultdict(Counter)
    for r in lrows:
        ac[(r["isolate"], r["site_1p2"], r["own_class"])]["n"] += 1
    write_tsv(out / "own_assembly/landing_summary_by_isolate_site.tsv", ["isolate", "site_1p2", "own_class", "n_reads"],
              [{"isolate": k[0], "site_1p2": k[1], "own_class": k[2], "n_reads": v["n"]} for k, v in sorted(ac.items())])
    pool_ac = defaultdict(Counter)
    for r in lrows:
        pool_ac[r["site_1p2"]][r["own_class"]] += 1
    classes = ["own_anchor_in_candidates", "own_anchor_other_site", "unanchored_same_end_region", "unanchored_other_end_region",
               "unanchored_noncollinear_or_internal", "flank_unmapped_in_own_assembly"]
    write_tsv(out / "own_assembly/landing_summary_by_site.tsv", ["site_1p2", "n_reads"] + classes,
              [{"site_1p2": s, "n_reads": sum(c.values()), **{k: c[k] for k in classes}} for s, c in sorted(pool_ac.items(), key=lambda x: (ENDS.index(end_of_site(x[0])), x[0]))])

    cr = defaultdict(Counter)
    for r in lrows:
        if len(r["candidate_sites_1p2"].split(",")) < 2:
            continue
        c = cr[r["candidate_sites_1p2"]]
        c["n_reads_in_assembly_isolates"] += 1
        c["own_unique_landing"] += r["n_equal_best_own"] == 1
        c["resolved_to_one_candidate_site"] += bool(r["resolved_site_by_assembly"])
        c[r["own_class"]] += 1
        for sid in r["own_anchor_sites"].split(","):
            if sid != "none":
                c["anchor_" + sid] += 1
    cols = ["n_reads_in_assembly_isolates", "own_unique_landing", "resolved_to_one_candidate_site"] + classes
    write_tsv(out / "own_assembly/candidate_set_resolution.tsv", ["candidate_sites"] + cols + ["own_anchor_sites_hit"],
              [{"candidate_sites": k, **{c: v[c] for c in cols}, "own_anchor_sites_hit": ";".join(f"{a[7:]}:{n}" for a, n in sorted(v.items()) if a.startswith("anchor_"))}
               for k, v in sorted(cr.items(), key=lambda x: -x[1]["n_reads_in_assembly_isolates"])])

    # ---------------------------------------------------------------- innermost cut
    depth = {}
    for iso in isolates:
        for r in read_tsv(BM / "break_matrix_illumina/per_strain" / f"{iso}.depth.tsv"):
            depth[(iso, r["end"])] = r
    by_ie = defaultdict(list)  # a read belongs to every end that holds one of its candidate sites
    for j in junc:
        for e in {end_of_site(c) for c in j["candidate_sites"].split(",")}:
            by_ie[(j["isolate"], e)].append(j)
    inn_rows = []
    for iso in isolates:
        for end in ENDS:
            js = by_ie[(iso, end)]
            order = sorted([s for s in spos if end_of_site(s) == end], key=lambda s: -spos[s] if end.endswith("L") else spos[s])
            per = {}
            for s in order:
                uniq = resv = amb = disc = 0
                for j in js:
                    cand = set(j["candidate_sites"].split(","))
                    if s not in cand:
                        continue
                    info = resolved.get((iso, j["read"]))
                    if j["unique"]:
                        if info and info[0] in ("own_anchor_other_site", "unanchored_other_end_region"):
                            disc += 1
                        else:
                            uniq += 1
                    elif info and info[2] == s:
                        resv += 1
                    else:
                        amb += 1
                per[s] = (uniq, resv, amb, disc)
            inner = next((s for s in order if per[s][0] + per[s][1] > 0), None)
            inner_any = next((s for s in order if sum(per[s][:3]) > 0), None)
            any_sets = Counter(j["candidate_sites"] for j in js if inner_any and inner_any in j["candidate_sites"].split(","))
            cs_ = canon[end]
            d = depth[(iso, end)]
            c = cnt[(iso, cs_)]
            u = per[cs_]
            row = {"isolate": iso, "end": end, "canonical_site": cs_, "canon_n_primary_all": c["all"], "canon_n_primary_mq20": c["mq20"], "canon_n_reads_with_canon_in_candidates": c["in_candidates"],
                   "canon_n_uniquely_placed": u[0], "canon_n_resolved_by_assembly": u[1], "canon_n_ambiguous": u[2],
                   "local_depth_mean": d["local_depth_mean"], "chrom_mean_depth": d["chrom_mean_depth"],
                   "local_to_chrom_depth": d["local_to_chrom_depth"],
                   "innermost_unique_site": inner or "none", "innermost_n_unique": per[inner][0] if inner else 0,
                   "innermost_n_resolved_by_assembly": per[inner][1] if inner else 0,
                   "innermost_n_ambiguous_same_site": per[inner][2] if inner else 0,
                   "innermost_n_discordant_with_own_assembly": per[inner][3] if inner else 0,
                   "innermost_set": ("unique" if inner and per[inner][2] == 0 else "unique_plus_ambiguous") if inner else "NA",
                   "innermost_is_canonical": int(inner == cs_) if inner else 0,
                   "innermost_any_site_incl_ambiguous": inner_any or "none",
                   "innermost_any_n_reads": sum(per[inner_any][:3]) if inner_any else 0,
                   "innermost_any_candidate_sets": ";".join(f"{k}:{v}" for k, v in any_sets.most_common(3)) or "NA",
                   "has_assembly": int(iso in own_iso)}
            inn_rows.append(row)

    # ---------------------------------------------------------------- 1.1 -> 1.2 read fates
    tr, gained = [], []
    for iso in isolates:
        tr += read_tsv(raw / "r1p2/cmp" / f"{iso}.transitions_1p1_to_1p2.tsv")
        gained += read_tsv(raw / "r1p2/cmp" / f"{iso}.gained_in_1p2.tsv")
    write_tsv(out / "remap_1p2/read_transitions_1p1_to_1p2.tsv", list(tr[0].keys()), tr)
    write_tsv(out / "remap_1p2/reads_gained_in_1p2.tsv", list(gained[0].keys()) if gained else ["isolate"], gained)
    mat = Counter()
    for r in tr:
        dest = r["site_1p2"] if r["status_1p2"] == "healed_1p2" else r["status_1p2"]
        mat[(r["site_1p1"], dest)] += 1
    for r in gained:
        mat[("not_healed_in_1p1", r["site"])] += 1
    write_tsv(out / "remap_1p2/site_change_matrix_1p1_to_1p2.tsv", ["site_1p1", "site_or_status_1p2", "n_reads", "changed"],
              [{"site_1p1": k[0], "site_or_status_1p2": k[1], "n_reads": v, "changed": int(k[0] != k[1])} for k, v in sorted(mat.items(), key=lambda x: (x[0][0] == x[0][1], -x[1]))])
    chg = defaultdict(Counter)  # site x isolate: reads whose site changed
    for r in tr:
        dest = r["site_1p2"] if r["status_1p2"] == "healed_1p2" else r["status_1p2"]
        if dest != r["site_1p1"]:
            chg[(r["site_1p1"], r["isolate"])][dest] += 1
    write_tsv(out / "remap_1p2/site_x_isolate_reads_changing_site.tsv", ["site_1p1", "isolate", "n_reads_changed", "destinations"],
              [{"site_1p1": k[0], "isolate": k[1], "n_reads_changed": sum(v.values()), "destinations": ";".join(f"{d}:{n}" for d, n in v.most_common())}
               for k, v in sorted(chg.items(), key=lambda x: (x[0][0], x[0][1]))])

    # ---------------------------------------------------------------- I-L.2
    il = out / "i_l2"
    bl = [l.rstrip("\n").split("\t") for l in open(raw / "blast/windows_vs_1p2.tsv")]
    bl_rows = []
    contig = {s["site_id"]: s["contig"] for s in sites}
    for f in bl:
        q = f[0]
        if q not in ("I-L.2_pm300", "I-L.1_pm300", "X-L.1_pm300"):
            continue
        qs, qe, ss, se = int(f[6]), int(f[7]), int(f[8]), int(f[9])
        lo, hi = min(ss, se), max(ss, se)
        near = [s for s in spos if contig[s] == f[1] and lo - 400 <= spos[s] <= hi + 400]
        self_hit = f[1] == contig[q[:-6]] and lo - 400 <= spos[q[:-6]] <= hi + 400 and (lo <= spos[q[:-6]] + 300 and hi >= spos[q[:-6]] - 300)
        bl_rows.append({"query": q, "subject": f[1], "pident": f[2], "aln_len": f[3], "q_start": qs, "q_end": qe, "s_start": ss, "s_end": se,
                        "strand": "+" if se >= ss else "-", "evalue": f[10], "bitscore": f[11],
                        "covers_outer_half_q1_300": int(qs <= 300), "covers_inner_half_q301_600": int(qe > 300),
                        "overlaps_site": ",".join(near) or "none", "is_self_hit": int(self_hit and "-" not in near)})
    write_tsv(il / "blast_site_windows_vs_1p2.tsv", list(bl_rows[0].keys()), bl_rows)

    iso_cls = {r["isolate"]: r for r in read_tsv(BM / "relocation_tests/il_fam10/il_arrangement_by_isolate.tsv")}
    hits = [r for r in bl_rows if r["query"] == "I-L.2_pm300" and not (r["subject"] == "I" and r["is_self_hit"])]
    inner_sh = 0
    for r in hits:
        if "X-L.1" in r["overlaps_site"]:
            inner_sh = max(inner_sh, max(0, min(r["q_end"], 600) - max(r["q_start"], 301) + 1))
    # per isolate I-L.2 reads
    il_rows = []
    for iso in isolates:
        rs = [j for j in junc if j["isolate"] == iso and j["site"] == "I-L.2"]
        allr = [j for j in junc if j["isolate"] == iso and "I-L.2" in j["candidate_sites"].split(",")]
        xl1 = [j for j in allr if "X-L.1" in j["candidate_sites"].split(",")]
        disc = [j for j in rs if j["flank_len"] > inner_sh + 10]
        c = iso_cls.get(iso, {})
        il_rows.append({"isolate": iso, "lineage": c.get("lineage", "NA"), "I-L_arrangement_call": c.get("arrangement_call", "NA"),
                        "n_reads_primary_I-L.2": len(rs), "n_mq20": sum(j["mapq"] >= 20 for j in rs),
                        "n_reads_with_I-L.2_in_equal_best": len(allr), "n_also_X-L.1_equal_best": len(xl1),
                        "n_not_unique_best": sum(1 - j["unique"] for j in rs),
                        "median_flank_len": statistics.median([j["flank_len"] for j in rs]) if rs else "NA",
                        f"n_flank_longer_than_shared_{inner_sh}bp+10": len(disc),
                        "n_X-L.1_reads_primary": cnt[(iso, "X-L.1")]["all"], "n_X-L.1_reads_alt_I-L.2": sum(
                            1 for j in junc if j["isolate"] == iso and j["site"] == "X-L.1" and "I-L.2" in j["candidate_sites"].split(","))})
    write_tsv(il / "i_l2_reads_by_isolate.tsv", list(il_rows[0].keys()), il_rows)
    (il / "shared_inner_bp.txt").write_text(f"{inner_sh}\n")

    # direct test: is each retained-side flank closer (edit distance) to the I-L.2 or to the X-L.1 inner sequence?
    inner = {}
    nm = None
    for l in open(raw / "r1p2/site_inner_flanks.fa"):
        l = l.strip()
        if l.startswith(">"):
            nm = l[1:]
            inner[nm] = ""
        else:
            inner[nm] += l.upper()

    def ext_score(read, ref):
        """Best ungapped extension score (match +1, mismatch -3, X-drop) of a flank from the junction, junction shift +-4 bp.
        The far end of a flank can be an unrelated soft clip, so the best-scoring prefix is used, not the whole read."""
        best = -10**9
        for sh_ in range(-4, 5):
            sc, top = 0, 0
            for i, c in enumerate(read):
                j = i + sh_
                if j < 0 or j >= len(ref):
                    continue
                sc += 1 if c == ref[j] else -3
                top = max(top, sc)
                if sc < top - 12:
                    break
            best = max(best, top)
        return best

    ident_prefix = next(k for k in range(len(inner["I-L.2"])) if inner["I-L.2"][k] != inner["X-L.1"][k])
    (il / "identical_prefix_bp.txt").write_text(f"{ident_prefix}\n")
    dist_rows, flk = [], {}
    for iso in isolates:
        nm = None
        for l in open(raw / "r1p2" / f"{iso}.flanks.fa"):
            l = l.strip()
            if l.startswith(">"):
                nm = l[1:]
            else:
                flk[(iso, nm.split("|")[0], nm.split("|")[1])] = l.upper()
    for j in junc:
        cands = j["candidate_sites"].split(",")
        if "I-L.2" not in cands and "X-L.1" not in cands:
            continue
        seq = flk.get((j["isolate"], j["read"], "left"))
        if not seq:
            continue
        si, sx = ext_score(seq, inner["I-L.2"]), ext_score(seq, inner["X-L.1"])
        dist_rows.append({"isolate": j["isolate"], "read": j["read"], "site_1p2": j["site"], "candidate_sites": j["candidate_sites"],
                          "mapq": j["mapq"], "flank_len": len(seq), "informative_flank_gt_identical_prefix": int(len(seq) >= ident_prefix + 5),
                          "ext_score_I-L.2_inner": si, "ext_score_X-L.1_inner": sx,
                          "closer_to": "I-L.2" if si - sx >= SCORE_GAP else "X-L.1" if sx - si >= SCORE_GAP else "ambiguous_score_gap_lt6"})
    write_tsv(il / "i_l2_x_l1_flank_score.tsv", list(dist_rows[0].keys()), dist_rows)
    dr = defaultdict(Counter)
    for r in dist_rows:
        if r["site_1p2"] == "I-L.2":
            dr[r["isolate"]][r["closer_to"]] += 1
    for r in inn_rows:
        on = r["innermost_unique_site"] == "I-L.2"
        for k, lab in (("I-L.2", "I-L.2"), ("X-L.1", "X-L.1"), ("ambiguous_score_gap_lt6", "ambiguous")):
            r[f"innermost_flank_{lab}_like"] = dr[r["isolate"]][k] if on else "NA"
    write_tsv(out / "innermost_cut_1p2.tsv", list(inn_rows[0].keys()), inn_rows)
    cls_rows = []
    for iso in isolates:
        for site in ("I-L.2", "X-L.1"):
            d0 = [r for r in dist_rows if r["isolate"] == iso and r["site_1p2"] == site]
            d = [r for r in d0 if r["informative_flank_gt_identical_prefix"]]
            c = Counter(r["closer_to"] for r in d)
            cls_rows.append({"isolate": iso, "lineage": iso_cls.get(iso, {}).get("lineage", "NA"),
                             "I-L_arrangement_call": iso_cls.get(iso, {}).get("arrangement_call", "NA"), "primary_site": site,
                             "n_reads": len(d0), "n_uninformative_flank_le_identical_prefix": len(d0) - len(d),
                             "n_informative": len(d), "n_mq20": sum(r["mapq"] >= 20 for r in d0), "closer_to_I-L.2": c["I-L.2"],
                             "closer_to_X-L.1": c["X-L.1"], "ambiguous_score_gap_lt6": c["ambiguous_score_gap_lt6"]})
    write_tsv(il / "i_l2_flank_assignment_by_isolate.tsv", list(cls_rows[0].keys()), cls_rows)
    byc = defaultdict(Counter)
    for r in cls_rows:
        k = (r["lineage"], r["I-L_arrangement_call"], r["primary_site"])
        byc[k]["isolates"] += 1
        for f in ("n_reads", "n_uninformative_flank_le_identical_prefix", "n_informative", "n_mq20", "closer_to_I-L.2", "closer_to_X-L.1", "ambiguous_score_gap_lt6"):
            byc[k][f] += r[f]
    write_tsv(il / "i_l2_flank_assignment_by_class.tsv",
              ["lineage", "I-L_arrangement_call", "primary_site", "n_isolates", "n_reads", "n_uninformative_flank_le_identical_prefix", "n_informative", "n_mq20", "closer_to_I-L.2", "closer_to_X-L.1",
               "ambiguous_score_gap_lt6"],
              [{"lineage": k[0], "I-L_arrangement_call": k[1], "primary_site": k[2], "n_isolates": v["isolates"], "n_reads": v["n_reads"],
                "n_uninformative_flank_le_identical_prefix": v["n_uninformative_flank_le_identical_prefix"], "n_informative": v["n_informative"],
                "n_mq20": v["n_mq20"], "closer_to_I-L.2": v["closer_to_I-L.2"], "closer_to_X-L.1": v["closer_to_X-L.1"],
                "ambiguous_score_gap_lt6": v["ambiguous_score_gap_lt6"]} for k, v in sorted(byc.items())])

    # own-assembly landing of the reads assigned to I-L.2 (1.2 primary), per isolate
    ol = []
    for iso in own_iso:
        rs = [r for r in lrows if r["isolate"] == iso and r["site_1p2"] == "I-L.2"]
        c = Counter()
        for r in rs:
            ends = {l.split(":")[3] for l in r["own_landings"].split(";")} if r["own_landings"] != "NA" else {"NA"}
            c["land_I-L"] += ends == {"I-L"}
            c["land_X-L"] += ends == {"X-L"}
            c["land_both_I-L_and_X-L"] += ends == {"I-L", "X-L"}
            c["unmapped"] += ends == {"NA"}
            c["land_other"] += not (ends <= {"I-L", "X-L", "NA"})
            c["own_unique_landing"] += r["n_equal_best_own"] == 1
        ol.append({"isolate": iso, "lineage": iso_cls.get(iso, {}).get("lineage", "NA"),
                   "I-L_arrangement_call": iso_cls.get(iso, {}).get("arrangement_call", "NA"), "n_reads_I-L.2": len(rs),
                   "land_I-L_region": c["land_I-L"], "land_X-L_region": c["land_X-L"], "land_both_I-L_and_X-L": c["land_both_I-L_and_X-L"],
                   "land_other_end": c["land_other"], "flank_unmapped": c["unmapped"], "own_unique_landing": c["own_unique_landing"]})
    write_tsv(il / "i_l2_own_assembly_landing_by_isolate.tsv", list(ol[0].keys()), ol)

    # ---------------------------------------------------------------- CEZ-274
    cz = out / "cez274"
    if "CEZ-274" in own_iso:
        sel = [r for r in lrows if r["isolate"] == "CEZ-274"]
        write_tsv(cz / "reads_landing_all_sites.tsv", list(lrows[0].keys()), sel)
        write_tsv(cz / "reads_landing_V-L.tsv", list(lrows[0].keys()), [r for r in sel if r["site_1p2"].startswith("V-L.") or "V-L.4" in r["candidate_sites_1p2"]])
        ends_rows = []
        cm = [r for r in cmap if r["isolate"] == "CEZ-274"]
        for end in ENDS:
            ch = end.split("-")[0]
            cs = [r for r in cm if r["main_chrom"] == ch]
            if not cs:
                continue
            r = min(cs, key=lambda r: int(r["ref_span_start"])) if end.endswith("L") else max(cs, key=lambda r: int(r["ref_span_end"]))
            ends_rows.append({"end": end, "contig": r["contig"].split("|")[-1], "contig_len": r["contig_len"], "strand_vs_1p2": r["strand_main"],
                              "ref_span_start": r["ref_span_start"], "ref_span_end": r["ref_span_end"],
                              "canonical_site": canon[end], "canonical_pos_1p2": spos[canon[end]],
                              "outermost_aligned_ref_pos": r["ref_span_start"] if end.endswith("L") else r["ref_span_end"]})
        write_tsv(cz / "assembly_chromosome_ends_vs_1p2.tsv", list(ends_rows[0].keys()), ends_rows)
        paf = raw / "r1p2/own/CEZ-274.asm_vs_1p2.paf"
        if paf.exists():
            blk = []
            for l in open(paf):
                f = l.rstrip("\n").split("\t")
                cl, qs, qe = int(f[1]), int(f[2]), int(f[3])
                if int(f[10]) < 400 or not (qs < 60000 or qe > cl - 20000):
                    continue
                blk.append({"contig": f[0].split("|")[-1], "contig_len": cl, "contig_start": qs, "contig_end": qe, "strand": f[4], "chrom_1p2": f[5],
                            "ref_start": f[7], "ref_end": f[8], "aligned_bp": f[10], "mapq": f[11],
                            "region": "start_60kb" if qs < 60000 else "last_20kb"})
            blk.sort(key=lambda b: (b["contig"], b["contig_start"]))
            write_tsv(cz / "assembly_end_blocks_vs_1p2.tsv", list(blk[0].keys()), blk)
        write_tsv(cz / "site_anchors_CEZ-274.tsv", list(anc_rows[0].keys()), [r for r in anc_rows if r["isolate"] == "CEZ-274"])


if __name__ == "__main__":
    main()
