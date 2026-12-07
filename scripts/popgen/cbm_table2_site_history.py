#!/usr/bin/env python3
"""Table 2: history of the 25 CEW1 CBM sites across the 20 CEZ/DF isolates (#98, analysis 9b).

Usage: cbm_table2_site_history.py [BASE]
  BASE  results/UNFROZEN/popgen/break_motif_origin (default: from the repo root)

Reads
  site_ids/site_ids.tsv                       families, canonical flag, copies, 1.2 score
  cbm_isolate_sites/site_x_isolate.tsv        25 sites x 20 isolate codes (docstring of cbm_isolate_site_matrix.py)
  cbm_isolate_sites/isolate_alleles.tsv       variant alleles and their 1.2 scores
  cbm_isolate_sites/site_events.tsv           deletions and assembly alleles refuted by reads
  site_history/site_history.tsv               usage layer (use_call)
Writes site_history/table2_site_summary.tsv (one row per site) and table2_site_summary.md.

Cell classes from the matrix code:
  cew1       `=` CEW1 33-mer read
  cew1_cut   `h` CEW1 sequence up to the cut only (motif positions 1-17; the eliminated side is unseen)
  variant    a letter code (an allele that differs from CEW1); `-` suffix or score < WEAKEST: below cut strength
  deleted    `D` every spanning ONT read lacks the site +-40 bp
  unresolved `~` `o` `x` (read or assembly allele not settled)
  unknown    `>` `<` `.` (flank or nothing maps; not an absence)
Usage: `used` = use_call from site_history.tsv (any positive source; family-level at multi-copy sites).
"""

import csv
import os
import re
import sys
from collections import Counter, defaultdict

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WEAKEST = 28.06
TOL = 10  # bp, ONT deletion breakpoint grouping

# Caveats that no table column carries (all point to cbm_isolate_sites/REPORT.md).
NOTES = {
    "I-L.1": "8 isolates: ONT reads never reach the site (somatic chromosome I end is a FAM10 cut)",
    "V-L.3": "deletion endpoints vary between reads (repeat block V:21,220-26,143)",
    "IV-L.3": "CEZ-107 deleted in 2 ONT reads yet used by Illumina (top non-canonical)",
    "X-L.1": "CEZ-047 `x` is a 1-bp assembly deletion; reads give the CEW1 allele and the site is used",
    "X-R.1": "CEZ-119 variant: 3 changes past the cut, one uncut ONT read (open)",
}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def classify(code, score):
    if code == "=":
        return "cew1"
    if code == "h":
        return "cew1_cut"
    if code == "D":
        return "deleted"
    if code in "~ox":
        return "unresolved"
    if code in ">.<":
        return "unknown"
    if re.fullmatch(r"[a-z]-?", code):
        return "variant_below" if code.endswith("-") or score < WEAKEST else "variant"
    raise ValueError(code)


def top_intervals(events):
    """{(site): [(start, end, n_isolates, [isolates])]}: each isolate's most-supported ONT breakpoint, grouped."""
    per = defaultdict(list)
    for r in events:
        if r["event"] != "deletion":
            continue
        m = re.match(r"D:(\w+):(\d+)-(\d+):(\d+):x(\d+)", r["changes_1p2"].split(";")[0])
        per[r["site"]].append((r["isolate"], m.group(1), int(m.group(2)), int(m.group(3))))
    out = {}
    for site, rows in per.items():
        groups = []
        for iso, ctg, s, e in rows:
            for g in groups:
                if abs(g["s"] - s) <= TOL and abs(g["e"] - e) <= TOL:
                    g["iso"].append(iso)
                    break
            else:
                groups.append({"ctg": ctg, "s": s, "e": e, "iso": [iso]})
        out[site] = groups
    return out


def main(base):
    sites = read_tsv(f"{base}/site_ids/site_ids.tsv")
    matrix = {r["site"]: r for r in read_tsv(f"{base}/cbm_isolate_sites/site_x_isolate.tsv")}
    alleles = {
        (r["site"], r["code"].strip("-")): float(r["score"])
        for r in read_tsv(f"{base}/cbm_isolate_sites/isolate_alleles.tsv")
    }
    events = read_tsv(f"{base}/cbm_isolate_sites/site_events.tsv")
    hist = read_tsv(f"{base}/site_history/site_history.tsv")
    isolates = [k for k in next(iter(matrix.values())) if k != "site"]
    used = {(r["site_id"], r["isolate"]): r["use_call"] for r in hist if r["isolate"] in isolates}
    refuted = Counter()
    seen = set()
    for r in events:
        if r["event"].endswith("_allele_refuted_by_reads") and (r["site"], r["isolate"]) not in seen:
            seen.add((r["site"], r["isolate"]))
            refuted[r["site"]] += 1
    dels = top_intervals(events)

    rows = []
    for s in sites:
        sid = s["site_id"]
        cnt = Counter()
        variant_txt = []
        for iso in isolates:
            code = matrix[sid][iso]
            letter = code.rstrip("-")
            cls = classify(code, alleles.get((sid, letter), 99.0))
            cnt[cls] += 1
            if cls.startswith("variant"):
                variant_txt.append(f"{iso}:{code}({alleles[(sid, letter)]:.2f})")
        n_used = sum(used[(sid, i)] == "used" for i in isolates)
        del_txt = "; ".join(
            f"{g['ctg']}:{g['s']}-{g['e']} ({g['e'] - g['s'] + 1} bp; {','.join(g['iso'])})" for g in dels.get(sid, [])
        )
        rows.append(
            {
                "site_id": sid,
                "end": s["end"],
                "canonical": s["canonical"],
                "family": s["family"],
                "copies_in_25": s["copies_in_25"],
                "score_1p2": s["fimo_score_1.2"],
                "n_cew1": cnt["cew1"],
                "n_cew1_cut": cnt["cew1_cut"],
                "n_variant": cnt["variant"],
                "n_variant_below": cnt["variant_below"],
                "n_deleted": cnt["deleted"],
                "n_unresolved": cnt["unresolved"],
                "n_unknown": cnt["unknown"],
                "n_known": len(isolates) - cnt["unknown"],
                "n_used": n_used,
                "n_not_detected": len(isolates) - n_used,
                "n_asm_allele_refuted": refuted[sid],
                "variants": "; ".join(variant_txt),
                "deletions": del_txt,
                "note": NOTES.get(sid, ""),
            }
        )

    cols = list(rows[0])
    out = f"{base}/site_history/table2_site_summary.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    tot = Counter()
    for r in rows:
        for k in (
            "n_cew1",
            "n_cew1_cut",
            "n_variant",
            "n_variant_below",
            "n_deleted",
            "n_unresolved",
            "n_unknown",
            "n_known",
            "n_used",
            "n_asm_allele_refuted",
        ):
            tot[k] += r[k]
    md = [
        "| Site | Family (copies) | Score | CEW1 allele | Variant allele | Deleted | Unresolved | Unknown | Used | Events |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in rows:
        ev = []
        if r["n_variant_below"]:
            ev.append(f"{r['n_variant_below']} variant cell(s) below {WEAKEST}")
        if r["deletions"]:
            ev.append("del " + r["deletions"])
        if r["n_asm_allele_refuted"]:
            ev.append(f"{r['n_asm_allele_refuted']} assembly allele(s) refuted")
        if r["note"]:
            ev.append(r["note"])
        star = "*" if r["canonical"] == "True" else ""
        md.append(
            f"| {r['site_id']}{star} | {r['family']} ({r['copies_in_25']}) | {r['score_1p2']} | "
            f"{r['n_cew1'] + r['n_cew1_cut']} | {r['n_variant'] + r['n_variant_below']} | {r['n_deleted']} | "
            f"{r['n_unresolved']} | {r['n_unknown']} | {r['n_used']} | {'; '.join(ev)} |"
        )
    md.append(
        f"| **All 25** | | | **{tot['n_cew1'] + tot['n_cew1_cut']}** | **{tot['n_variant'] + tot['n_variant_below']}** | "
        f"**{tot['n_deleted']}** | **{tot['n_unresolved']}** | **{tot['n_unknown']}** | **{tot['n_used']}** | "
        f"{tot['n_known']} of {25 * len(isolates)} cells with sequence; {tot['n_asm_allele_refuted']} assembly alleles refuted |"
    )
    with open(f"{base}/site_history/table2_site_summary.md", "w") as fh:
        fh.write("\n".join(md) + "\n")
    print(f"wrote {out}", dict(tot))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else f"{REPO}/results/UNFROZEN/popgen/break_motif_origin")
