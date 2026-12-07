#!/usr/bin/env python3
"""Recovery of the 25 CEW1 break sites by cbmdiscovery across the 43-sample panel (#98 analysis 1).

Usage: cbm_panel_site_recovery.py INPUT_DIR SITE_IDS_TSV OUT_DIR
INPUT_DIR (from cbm_panel_map_windows.sh and cbm_panel_fastq_depth.lsf.sh): query.fa, query_vs_1.2.strict.paf,
query_vs_1.2.relaxed.paf, ownframe.tsv, sample_stats.tsv, depth.tsv.

Queries are the ~200 bp cbmdiscovery PDE_BREAK_SITE windows (class PDE) and the LOW_COHERENCE_JUNCTION anchors
(class LOWCOH, a candidate tier). Placement on nxOscTipu1.2 (CEW1 frame):
  strict   alignment >= 100 bp at >= 90% identity
  relaxed  alignment >= 80 bp at >= 75% identity
Per query the best alignments (matching bases >= RATIO x the best, identity >= that of the best - 0.02) are the
top set: one is `unique`, several `multi_copy`, none `unplaced`. A unique query recovers a site when its alignment
lies within SLACK bp of the site. Assembled isolates are also placed in their own frame (ownframe.tsv: window mapped
to the isolate's assembly, region lifted to CEW1 through the CIGAR). Multi-copy queries are assigned to the sequence
family of the sites they hit. V-L.1 shares a 374 bp block with V-L.3 and is not recoverable by unique placement.
"""
import collections
import csv
import json
import re
import sys

inp, site_tsv, out = sys.argv[1:4]
SLACK, RATIO = 150, 0.8
GENOME_BP = 61.0e6  # nominal haploid genome size for depth (nxOscTipu1.2 is 61.0 Mb)
sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
for s in sites:
    s["pos"] = int(s["pos_nxOscTipu1.2"])
ids = [s["site_id"] for s in sites]
fam = {s["site_id"]: s["family"] for s in sites}
placeable = [s["site_id"] for s in sites if s["canonical"] == "True" and not (s["end"] == "V-L" and s["site_id"] == "V-L.1")]
assert len(placeable) == 11, placeable

stats = {r["sample"]: r for r in csv.DictReader(open(f"{inp}/sample_stats.tsv"), delimiter="\t")}
depth = {r["sample"]: r for r in csv.DictReader(open(f"{inp}/depth.tsv"), delimiter="\t")}
queries = {}
for line in open(f"{inp}/query.fa"):
    if line[0] == ">":
        q = line[1:].split()[0]
        kv = dict(re.findall(r"(\w+)=(\S+)", line))
        queries[q] = {"sample": q.split("|")[0], "anchor": q.split("|")[1], "cls": "LOWCOH" if kv.get("class") == "LOW_COHERENCE_JUNCTION" else "PDE",
                      "c_telo": kv.get("c_telo"), "c_germ": kv.get("c_germ"), "coherence": kv.get("coherence", "")}


def load_paf(path, min_blk, min_id):
    aln = collections.defaultdict(list)
    for line in open(path):
        f = line.split("\t")
        blk = int(f[10])
        if blk >= min_blk and int(f[9]) / blk >= min_id:
            aln[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[9]), int(f[9]) / blk))
    return aln


def place(aln, ratio=RATIO, slack=SLACK):
    """query -> (placement, [site ids hit by unique or by any top alignment], best identity)"""
    res = {}
    for q in queries:
        v = aln.get(q)
        if not v:
            res[q] = ("unplaced", set(), set(), None)
            continue
        best = max(v, key=lambda x: x[3])
        top = [x for x in v if x[3] >= ratio * best[3] and x[4] >= best[4] - 0.02]
        hits = [{i["site_id"] for i in sites if i["contig"] == c and a - slack <= i["pos"] <= b + slack} for c, a, b, _, _ in top]
        res[q] = ("unique" if len(top) == 1 else "multi_copy", hits[0] if len(top) == 1 else set(), set().union(*hits), best[4])
    return res


strict = place(load_paf(f"{inp}/query_vs_1.2.strict.paf", 100, 0.9))
relaxed = place(load_paf(f"{inp}/query_vs_1.2.relaxed.paf", 80, 0.75))
own = {}
for r in csv.DictReader(open(f"{inp}/ownframe.tsv"), delimiter="\t"):
    hit = set()
    if r["own_status"] in ("lifted", "lifted_edge") and float(r["region_identity"]) >= 0.85:
        a, b = int(r["cew1_start"]), int(r["cew1_end"])
        hit = {i["site_id"] for i in sites if i["contig"] == r["cew1_contig"] and a - SLACK <= i["pos"] <= b + SLACK}
    own[r["query"]] = (r["own_status"], hit, r["own_identity"])

# per-query table
with open(f"{out}/queries.tsv", "w") as o:
    o.write("sample\tanchor\tclass\tc_telo\tc_germ\tcoherence\tstrict\tstrict_site\trelaxed\trelaxed_site\town_frame\town_site\tfamilies_any_top\n")
    for q, w in queries.items():
        s, r = strict[q], relaxed[q]
        ow = own.get(q)
        fams = sorted({fam[i] for i in r[2] | s[2]})
        o.write("\t".join([w["sample"], w["anchor"], w["cls"], str(w["c_telo"]), str(w["c_germ"]), w["coherence"], s[0], ";".join(sorted(s[1])), r[0], ";".join(sorted(r[1])),
                           ow[0] if ow else "", ";".join(sorted(ow[1])) if ow else "", ";".join(fams)]) + "\n")


def calls(sample, tier):
    """set of sites recovered by `sample` under a named definition"""
    h = set()
    for q, w in queries.items():
        if w["sample"] != sample:
            continue
        if tier == "strict" and w["cls"] == "PDE":
            h |= strict[q][1]
        elif tier == "relaxed" and w["cls"] == "PDE":
            h |= relaxed[q][1] if relaxed[q][0] == "unique" else set()
        elif tier == "relaxed_lowcoh":
            h |= relaxed[q][1] if relaxed[q][0] == "unique" else set()
        elif tier == "own" and q in own:
            h |= own[q][1]
    return h


def avg_rank(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2
        i = j + 1
    return r


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
    return num / den if den else float("nan")


def spearman(a, b):
    return pearson(avg_rank(a), avg_rank(b))


def partial_spearman(a, b, z):
    ra, rb, rz = avg_rank(a), avg_rank(b), avg_rank(z)
    xy, xz, yz = pearson(ra, rb), pearson(ra, rz), pearson(rb, rz)
    return (xy - xz * yz) / (((1 - xz ** 2) * (1 - yz ** 2)) ** 0.5)


samples = list(stats)
assembled = {s for s in samples if any(own.get(q) and w["sample"] == s for q, w in queries.items())}
div = {}
for s in samples:
    ident = [strict[q][3] if strict[q][3] else relaxed[q][3] for q, w in queries.items() if w["sample"] == s and w["cls"] == "PDE" and (strict[q][3] or relaxed[q][3])]
    div[s] = 1 - sorted(ident)[len(ident) // 2] if ident else float("nan")
rows = []
with open(f"{out}/isolate_recovery.tsv", "w") as o:
    o.write("sample\tisolate\tdepth_x\tn_breaks\tmedian_c_soma\tcanonical_strict\tcanonical_relaxed\tcanonical_relaxed_lowcoh\tcanonical_own_frame\tsites_of_25_relaxed_lowcoh\tmedian_window_divergence\tcanonical_missing_relaxed_lowcoh\n")
    for s in samples:
        dx = int(depth[s]["bases"]) / GENOME_BP
        c = {t: len([i for i in placeable if i in calls(s, t)]) for t in ("strict", "relaxed", "relaxed_lowcoh", "own")}
        rl = calls(s, "relaxed_lowcoh")
        rows.append((s, c["relaxed_lowcoh"], dx, div[s], c["relaxed"], c["strict"]))
        o.write("\t".join(map(str, [s, stats[s]["isolate"], round(dx, 2), stats[s]["n_breaks"], stats[s]["median_c_soma"], c["strict"], c["relaxed"], c["relaxed_lowcoh"],
                                    c["own"] if s in assembled else "NA", len(rl), round(div[s], 3), ",".join(i for i in placeable if i not in rl)])) + "\n")
with open(f"{out}/site_recovery.tsv", "w") as o:
    o.write("site_id\tcanonical\tfamily\tcopies_in_25\tstrict\trelaxed\trelaxed_lowcoh\town_frame\tfamily_level_any_top\n")
    fam_any = {}
    for f in {s["family"] for s in sites}:
        fam_any[f] = sum(any(fam_s in {fam[i] for i in relaxed[q][2] | strict[q][2]} for q, w in queries.items() if w["sample"] == sm and (relaxed[q][2] | strict[q][2]))
                         for sm in samples for fam_s in [f])
    for s in sites:
        i = s["site_id"]
        n = {t: sum(i in calls(sm, t) for sm in samples) for t in ("strict", "relaxed", "relaxed_lowcoh", "own")}
        o.write("\t".join(map(str, [i, s["canonical"], s["family"], s["copies_in_25"], n["strict"], n["relaxed"], n["relaxed_lowcoh"], n["own"], fam_any[s["family"]]])) + "\n")

# own-frame against CEW1-frame placement on the assembled isolates. A canonical site recovered in the CEW1 frame (relaxed,
# unique) is `both` if an own-frame lift confirms it; `own_conflict` if the same windows lift to a different CEW1 position
# (same junction sequence, different flank); `own_unavailable` if no window lifted (multi-copy or no homology in the region).
agree = collections.Counter()
for s in assembled:
    for i in placeable:
        qs = [q for q, w in queries.items() if w["sample"] == s and relaxed[q][0] == "unique" and i in relaxed[q][1] and q in own]
        if not qs:
            agree["neither" if i not in calls(s, "own") else "own_frame_only"] += 1
        elif any(i in own[q][1] for q in qs):
            agree["both"] += 1
        elif any(own[q][0] in ("lifted", "lifted_edge") for q in qs):
            agree["own_conflict"] += 1
        else:
            agree["own_unavailable"] += 1

# sensitivity of the headline (canonical recovered of 11, relaxed+lowcoh logic) to placement choices
with open(f"{out}/sensitivity.tsv", "w") as o:
    o.write("min_identity\tslack_bp\tratio\tmedian_canonical_of_11\tsamples_at_11\tspearman_vs_depth\n")
    for mi in (0.85, 0.9, 0.95):
        for sl in (50, 150, 300):
            for ra in (0.7, 0.8, 0.9):
                pl = place(load_paf(f"{inp}/query_vs_1.2.strict.paf", 100, mi), ra, sl)
                per = []
                for s in samples:
                    h = set()
                    for q, w in queries.items():
                        if w["sample"] == s and w["cls"] == "PDE":
                            h |= pl[q][1]
                    per.append(len([i for i in placeable if i in h]))
                o.write(f"{mi}\t{sl}\t{ra}\t{sorted(per)[len(per)//2]}\t{sum(p == 11 for p in per)}\t{spearman(per, [int(depth[s]['bases']) for s in samples]):.2f}\n")

nc = [r[1] for r in rows]
dep = [r[2] for r in rows]
dvv = [r[3] for r in rows]
cls = collections.Counter(w["cls"] for w in queries.values())
summary = {
    "samples": len(samples), "queries": dict(cls),
    "placement_strict": dict(collections.Counter(v[0] for v in strict.values())),
    "placement_relaxed": dict(collections.Counter(v[0] for v in relaxed.values())),
    "own_frame_samples": len(assembled), "own_frame_status": dict(collections.Counter(v[0] for v in own.values())),
    "canonical_placeable": placeable,
    "canonical_recovered_of_11": {t: {"median": sorted(x)[len(x) // 2], "min": min(x), "max": max(x), "samples_at_11": sum(v == 11 for v in x)}
                                  for t, x in {"strict": [r[5] for r in rows], "relaxed": [r[4] for r in rows], "relaxed_lowcoh": nc}.items()},
    "spearman_canonical_vs_depth": round(spearman(nc, dep), 3),
    "spearman_canonical_vs_fished_telomeric_reads": round(spearman(nc, [int(stats[r[0]]["fished_telomeric_reads"]) for r in rows]), 3),
    "partial_spearman_canonical_vs_depth_given_divergence": round(partial_spearman(nc, dep, dvv), 3),
    "spearman_canonical_vs_divergence": round(spearman(nc, dvv), 3),
    "depth_x_range": [round(min(dep), 1), round(max(dep), 1)],
    "own_frame_vs_cew1_frame_canonical_calls_on_assembled_isolates": dict(agree),
}
json.dump(summary, open(f"{out}/summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
