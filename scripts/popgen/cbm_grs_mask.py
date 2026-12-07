#!/usr/bin/env python3
"""Which (site, leaf) pairs can say anything about the distal side of a CEW1 break site (#98).

Usage: cbm_grs_mask.py SITE_IDS_TSV LIFT_SUMMARY_TSV END_PROFILES_JSON_GZ CONTIG_ALIASES_TSV ENDS_TSV OUT_DIR
Inputs: site_ids.tsv; hal_lift/lift_summary.tsv (cbm_hal_lift.py); the cactus-figure end_profiles.json.gz (per strain and
end: contig, distal tip, verified break, 250 bp ONT depth bins relative to the genome median, from the tip);
contig_aliases.tsv of the HAL run; t6_ont_validation/t6_all21_ends.tsv (assembled GRS length and anchoring per end).

A site's distal side is testable in a leaf only if the leaf assembly carries read-supported sequence distal of the
projected site. Per pair the script finds the site's distance to the leaf tip, then:
  not_testable_*           the distal side is not in the assembly or not read-supported (tip at or before the site,
                           depth under SUPPORT_REL, no placement, several loci), so nothing can be said
  testable_homologous      the +-250 bp window aligns on both sides in the HAL
  testable_nonhomologous   interior aligns, distal sequence is assembled and supported, but does not align
  testable_unaligned_proj  nothing aligns; the site is projected from the canonical site of that end by its CEW1
                           distance (a coarse position), and the projected distal sequence is assembled and supported
Support = median relative ONT depth over the SUPPORT_BP before the projected site >= SUPPORT_REL and at least
SUPPORT_FRAC of its 250 bp bins above zero.
"""
import csv
import gzip
import json
import statistics
import sys
from collections import Counter, defaultdict

site_tsv, lift_tsv, prof_gz, alias_tsv, ends_tsv, out = sys.argv[1:7]
MIN_DISTAL = 1000
SUPPORT_BP, SUPPORT_REL, SUPPORT_FRAC = 2000, 0.1, 0.8

sites = {r["site_id"]: r for r in csv.DictReader(open(site_tsv), delimiter="\t")}
for s in sites.values():
    s["pos"] = int(s["pos_nxOscTipu1.2"])
canon = {s["end"]: sid for sid, s in sites.items() if s["canonical"] == "True"}
prof = json.load(gzip.open(prof_gz))
clen = {(r["strain"], r["original_contig"]): int(r["length"]) for r in csv.DictReader(open(alias_tsv), delimiter="\t")}
t6 = {(r["strain"], r["end"]): r for r in csv.DictReader(open(ends_tsv), delimiter="\t")}
lift = {(r["feature"], r["leaf"]): r for r in csv.DictReader(open(lift_tsv), delimiter="\t") if r["kind"] == "site"}
leaves = sorted({k[1] for k in lift})


def supported(leaf, end, d):
    """depth support of the SUPPORT_BP before distance d from the tip (the distal side of a site at d)"""
    bins = prof[leaf]["ends"][end]["ont_rel_bins"]
    lo, hi = max(0, d - SUPPORT_BP) // 250, max(1, d // 250)
    seg = bins[lo:hi]
    if not seg:
        return False
    return statistics.median(seg) >= SUPPORT_REL and sum(b > 0 for b in seg) / len(seg) >= SUPPORT_FRAC


def tip_distance(leaf, sid):
    """projected distance of a lifted site from the leaf tip, or a reason string"""
    r = lift[(sid, leaf)]
    end = sites[sid]["end"]
    e = prof[leaf]["ends"][end]
    if r["state"] == "unaligned":
        return "unaligned"
    if r["target_contig"] != e["contig"]:
        return "other_contig"
    st, en, ln = int(r["start"]), int(r["end"]), clen[(leaf, e["contig"])]
    inner_only = r["state"].startswith("interior_only")
    if e["distal_tip"] == "START":
        return st if inner_only else (st + en) // 2
    return ln - en if inner_only else ln - (st + en) // 2


rows = []
for sid, s in sites.items():
    end = s["end"]
    for leaf in leaves:
        r = lift[(sid, leaf)]
        base = {"site": sid, "end": end, "canonical": s["canonical"], "leaf": leaf, "hal_state": r["state"].replace("_small_contig", ""),
                "leaf_grs_bp": t6[(leaf, end)]["grs_bp"], "leaf_grs_status": t6[(leaf, end)]["grs_status"]}
        d = tip_distance(leaf, sid)
        how, cls = "lifted", None
        if d in ("unaligned", "other_contig"):
            c = canon[end]
            dc = tip_distance(leaf, c) if c != sid else d
            if isinstance(dc, int):
                d = dc - abs(s["pos"] - sites[c]["pos"])
                how = "projected_from_" + c
            else:
                cls = "not_testable_unplaced" if d == "unaligned" else "not_testable_homology_on_other_contig"
        if cls is None and how == "lifted" and base["hal_state"] in ("multi_locus", "fragment"):
            cls = "not_testable_ambiguous_placement"
        if cls is None and how == "lifted" and base["hal_state"] == "both_sides":
            cls = "testable_homologous"  # aligned distal sequence is itself the evidence that it is assembled
        if cls is None:
            if d < MIN_DISTAL:
                cls = "not_testable_tip_at_or_before_site"
            elif not supported(leaf, end, d):
                cls = "not_testable_distal_unsupported"
            elif how == "lifted":
                cls = "testable_nonhomologous"
            else:
                cls = "testable_unaligned_proj"
        rows.append({**base, "tip_distance_bp": d if isinstance(d, int) else "", "position_from": how, "mask": cls})

cols = ["site", "end", "canonical", "leaf", "hal_state", "mask", "tip_distance_bp", "position_from", "leaf_grs_bp", "leaf_grs_status"]
with open(f"{out}/mask.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    fh.writelines("\t".join(str(r[c]) for c in cols) + "\n" for r in rows)
summ = defaultdict(Counter)
for r in rows:
    summ[r["site"]][r["mask"]] += 1
allc = sorted({r["mask"] for r in rows})
with open(f"{out}/mask_by_site.tsv", "w") as fh:
    fh.write("site\t" + "\t".join(allc) + "\n")
    for sid in sites:
        fh.write(sid + "\t" + "\t".join(str(summ[sid][c]) for c in allc) + "\n")
print(Counter(r["mask"] for r in rows))
