#!/usr/bin/env python3
"""Per-site break-usage matrix: telomere-healed reads per isolate x CEW1 break site (#98, Fig 3).

Subcommands
  extract  (Farm22, needs pysam) healed junctions (telomere clip on the distal side, same definition and
           windows as p2d_full_cew1_break_caller.py) from the per-isolate telomere-read BAMs vs CEW1
           nxOscTipu1.1, aggregated to (isolate, end, pos, mapq) counts -> junctions_raw.tsv.
  build    (local) lift the 25 site positions (nxOscTipu1.2) to nxOscTipu1.1, assign junctions to the nearest
           site within +-SITE_WINDOW bp (else 'other'), write the long / wide / end-total tables, verify the
           canonical counts against break_matrix_illumina/per_strain/<ISO>.calls.tsv, write site_summary.tsv.

Lift rule (1.2 -> 1.1): edits_nxOscTipu1.1_to_1.2.tsv lists edits on the 1.1 frame (contig, pos, ref, alt). An
edit moves everything downstream on the same contig by len(alt) - len(ref). A 1.1 position p maps to
p + sum(len(alt)-len(ref)) over edits with pos < p; the inverse walks the edits in 1.2 space (edit 1.2 position =
pos + cumulative delta of earlier edits) and subtracts the delta of edits that end up upstream of the target.
Forward lift is validated against frame_1p2/draft_coords_lifted.tsv.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

SITE_WINDOW = 50
CANON_WINDOW = 100  # caller's canonical window, used only for the reproduction check
LOW_DEPTH_N = 5
MQ_MIN = 20
ENDS = ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]

BM = Path("results/UNFROZEN/popgen/break_motif_origin")
DEF_SITES = BM / "site_ids/site_ids.tsv"
DEF_EDITS = BM / "frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv"
DEF_LIFTED = BM / "frame_1p2/draft_coords_lifted.tsv"
DEF_PER_STRAIN = BM / "break_matrix_illumina/per_strain"
DEF_BED = BM / "r1_itr_audit/cew1_itr_blacklist_pm200bp.bed"
DEF_ISOLATES = Path("scripts/popgen/break_matrix_strains42.txt")
DEF_OUT = BM / "site_usage_matrix"


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------- extract
def cmd_extract(args):
    sys.path.insert(0, str(Path(args.caller).parent))
    import pysam
    from p2d_full_cew1_break_caller import CEW1_CANONICAL_BREAKS, extract_end_hits_from_bam, is_masked, load_blacklist_bed

    bl = load_blacklist_bed(Path(args.blacklist_bed))
    rows = []
    for spec in args.bam_spec:
        iso, bam_path = spec.split("=", 1)
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for end, (chrom, side, _) in CEW1_CANONICAL_BREAKS.items():
                cnt = Counter()
                for h in extract_end_hits_from_bam(bam, chrom, side):
                    if h.distal_side:
                        cnt[(h.pos, h.mapq)] += 1
                for (pos, mapq), n in sorted(cnt.items()):
                    rows.append({"isolate": iso, "end": end, "chrom": chrom, "pos": pos, "mapq": mapq,
                                 "itr_masked": int(is_masked(chrom, pos, bl)), "n": n})
        print(iso, "done", file=sys.stderr)
    write_tsv(args.out, ["isolate", "end", "chrom", "pos", "mapq", "itr_masked", "n"], rows)


# ---------------------------------------------------------------- lift
def load_edits(path):
    ed = defaultdict(list)
    for r in read_tsv(path):
        ed[r["contig"]].append((int(r["pos"]), len(r["alt"]) - len(r["ref"])))
    for c in ed:
        ed[c].sort()
    return ed


def lift_1p1_to_1p2(ed, contig, p):
    return p + sum(d for e, d in ed.get(contig, ()) if e < p)


def lift_1p2_to_1p1(ed, contig, p2):
    cum = 0
    for e, d in ed.get(contig, ()):
        if e + cum < p2:
            cum += d
        else:
            break
    return p2 - cum


# ---------------------------------------------------------------- build
def cmd_build(args):
    out = Path(args.out_dir)
    isolates = [l.strip() for l in open(args.isolates) if l.strip()]
    edits = load_edits(args.edits)

    # validate forward lift against the draft coordinates table
    bad = [(r["label"], r["pos_1p1"], r["pos_1p2"], lift_1p1_to_1p2(edits, r["contig"], int(r["pos_1p1"])))
           for r in read_tsv(args.lifted)
           if lift_1p1_to_1p2(edits, r["contig"], int(r["pos_1p1"])) != int(r["pos_1p2"])]
    n_lifted_checked = len(read_tsv(args.lifted))

    sites = []
    for r in read_tsv(args.sites):
        p2 = int(r["pos_nxOscTipu1.2"])
        p1 = lift_1p2_to_1p1(edits, r["contig"], p2)
        assert lift_1p1_to_1p2(edits, r["contig"], p1) == p2, r["site_id"]
        sites.append({"site_id": r["site_id"], "end": r["end"], "contig": r["contig"], "pos_1p2": p2, "pos_1p1": p1,
                      "orient": r["end"].split("-")[1], "canonical": r["canonical"], "family": r["family"],
                      "copies_in_25": int(r["copies_in_25"])})
    by_end = defaultdict(list)
    for s in sites:
        by_end[s["end"]].append(s)

    # junctions -> long
    junc = read_tsv(args.junctions)
    for j in junc:
        j["pos"], j["mapq"], j["n"], j["itr_masked"] = int(j["pos"]), int(j["mapq"]), int(j["n"]), int(j["itr_masked"])
    long_c = defaultdict(lambda: [0, 0])  # (iso,end,site,pos) -> [n_mq20,n_all]
    masked_n = defaultdict(int)
    for j in junc:
        site_id, pos = "other", j["pos"]
        near = [s for s in by_end[j["end"]] if abs(s["pos_1p1"] - j["pos"]) <= SITE_WINDOW]
        if near:
            s = min(near, key=lambda s: abs(s["pos_1p1"] - j["pos"]))
            site_id, pos = s["site_id"], s["pos_1p1"]
        elif j["itr_masked"]:
            masked_n[(j["isolate"], j["end"])] += j["n"]
            continue
        c = long_c[(j["isolate"], j["end"], site_id, pos)]
        c[1] += j["n"]
        if j["mapq"] >= MQ_MIN:
            c[0] += j["n"]
    site_pos = {s["site_id"]: s["pos_1p1"] for s in sites}
    long_rows = []
    for (iso, end, sid, pos), (n20, nall) in sorted(long_c.items(), key=lambda x: (isolates.index(x[0][0]), ENDS.index(x[0][1]), x[0][2] == "other", x[0][3])):
        long_rows.append({"isolate": iso, "end": end, "site_id": sid, "pos_1p1": pos, "orientation": end.split("-")[1],
                          "n_mq20": n20, "n_all": nall})
    write_tsv(out / "site_usage_long.tsv", ["isolate", "end", "site_id", "pos_1p1", "orientation", "n_mq20", "n_all"], long_rows)

    # per isolate x site matrix
    cnt = defaultdict(lambda: [0, 0])  # (iso, site_or_other_end) -> [n20, nall]
    for r in long_rows:
        key = (r["isolate"], r["site_id"] if r["site_id"] != "other" else f"{r['end']}.other")
        cnt[key][0] += r["n_mq20"]
        cnt[key][1] += r["n_all"]
    rows_def = []  # (row_id, end, pos_1p1, canonical, family, copies)
    for end in ENDS:
        for s in by_end[end]:
            rows_def.append((s["site_id"], end, s["pos_1p1"], s["canonical"], s["family"], s["copies_in_25"]))
        rows_def.append((f"{end}.other", end, "", "", "", ""))

    # depth
    depth = {}
    for iso in isolates:
        for r in read_tsv(Path(args.per_strain) / f"{iso}.depth.tsv"):
            depth[(iso, r["end"])] = r

    tot = {}
    et_rows = []
    for iso in isolates:
        for end in ENDS:
            ids = [rd[0] for rd in rows_def if rd[1] == end]
            t20 = sum(cnt[(iso, i)][0] for i in ids)
            tall = sum(cnt[(iso, i)][1] for i in ids)
            tot[(iso, end)] = (t20, tall)
            d = depth[(iso, end)]
            oth = cnt[(iso, f"{end}.other")]
            et_rows.append({"isolate": iso, "end": end, "total_all": tall, "total_mq20": t20,
                            "n_at_sites_all": tall - oth[1], "n_at_sites_mq20": t20 - oth[0],
                            "n_other_all": oth[1], "n_other_mq20": oth[0],
                            "n_itr_masked_excluded": masked_n[(iso, end)],
                            "low_depth": int(tall < LOW_DEPTH_N),
                            "local_depth_mean": d["local_depth_mean"], "chrom_mean_depth": d["chrom_mean_depth"],
                            "local_to_chrom_depth": d["local_to_chrom_depth"]})
    write_tsv(out / "end_totals.tsv", list(et_rows[0].keys()), et_rows)

    def share(n, t):
        return f"{n / t:.4f}" if t else "NA"

    pre = ["row_id", "end", "pos_1p1", "canonical", "family", "copies_in_25"]
    sh_all, sh_20, ct = [], [], []
    for rid, end, pos, canon, fam, cop in rows_def:
        base = dict(zip(pre, (rid, end, pos, canon, fam, cop)))
        a, b = dict(base), dict(base)
        for iso in isolates:
            n20, nall = cnt[(iso, rid)]
            a[iso] = share(nall, tot[(iso, end)][1])
            b[iso] = share(n20, tot[(iso, end)][0])
        sh_all.append(a)
        sh_20.append(b)
        for metric, k in (("n_all", 1), ("n_mq20", 0)):
            ct.append({**base, "metric": metric, **{iso: cnt[(iso, rid)][k] for iso in isolates}})
    for rows in (sh_all, sh_20):
        for r in rows:
            r["site_id"] = r.pop("row_id")
    pre2 = ["site_id"] + pre[1:]
    write_tsv(out / "site_usage_share_wide.tsv", pre2 + isolates, sh_all)
    write_tsv(out / "site_usage_share_mq20_wide.tsv", pre2 + isolates, sh_20)
    for r in ct:
        r["site_id"] = r.pop("row_id")
    write_tsv(out / "site_usage_counts_wide.tsv", pre2[:1] + ["metric"] + pre2[1:] + isolates, ct)

    # site summary (multi-copy / MAPQ flag)
    canon_set = {s["site_id"] for s in sites if s["canonical"] == "True"}
    ss = []
    for s in sites:
        n20 = sum(cnt[(i, s["site_id"])][0] for i in isolates)
        nall = sum(cnt[(i, s["site_id"])][1] for i in isolates)
        frac = n20 / nall if nall else float("nan")
        ss.append({"site_id": s["site_id"], "end": s["end"], "pos_1p1": s["pos_1p1"], "pos_1p2": s["pos_1p2"], "canonical": s["canonical"],
                   "family": s["family"], "copies_in_25": s["copies_in_25"], "n_all_total": nall, "n_mq20_total": n20,
                   "frac_mq20": f"{frac:.3f}" if nall else "NA",
                   "n_isolates_with_reads_all": sum(cnt[(i, s["site_id"])][1] > 0 for i in isolates),
                   "mostly_mq_lt20": int(nall > 0 and frac < 0.5)})
    write_tsv(out / "site_summary.tsv", list(ss[0].keys()), ss)

    # reproduction vs per_strain calls (caller's canonical +-100 bp, all distal hits incl. ITR-masked)
    ca = defaultdict(lambda: [0, 0])
    calls = {}
    for iso in isolates:
        for r in read_tsv(Path(args.per_strain) / f"{iso}.calls.tsv"):
            calls[(iso, r["end"])] = r
    for j in junc:
        c = calls[(j["isolate"], j["end"])]
        if abs(j["pos"] - int(c["canon_pos"])) <= CANON_WINDOW:
            ca[(j["isolate"], j["end"])][1] += j["n"]
            if j["mapq"] >= MQ_MIN:
                ca[(j["isolate"], j["end"])][0] += j["n"]
    rep = []
    for (iso, end), c in calls.items():
        got = ca[(iso, end)]
        rep.append({"isolate": iso, "end": end, "canon_pos": c["canon_pos"], "at_canon_mq20_calls": c["at_canon_mq20"],
                    "at_canon_mq20_here": got[0], "at_canon_all_calls": c["at_canon_all"], "at_canon_all_here": got[1],
                    "match": int(got[0] == int(c["at_canon_mq20"]) and got[1] == int(c["at_canon_all"]))})
    write_tsv(out / "reproduction_check.tsv", list(rep[0].keys()), rep)
    mism = [r for r in rep if not r["match"]]
    # lifted canonical site vs caller canonical position (1.1)
    off = []
    for s in sites:
        if s["canonical"] == "True":
            c = calls[(isolates[0], s["end"])]
            off.append((s["site_id"], s["pos_1p1"] - int(c["canon_pos"])))
    print(f"lift check vs draft_coords_lifted: {n_lifted_checked - len(bad)}/{n_lifted_checked} agree; bad={bad}")
    print(f"reproduction: {len(rep) - len(mism)}/{len(rep)} isolate-end rows match; mismatches={len(mism)}")
    print("lifted canonical site minus caller canon_pos (1.1):", off)
    print("rows:", len(rows_def), "isolates:", len(isolates), "long rows:", len(long_rows))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--bam-spec", action="append", required=True, help="ISOLATE=PATH (repeatable)")
    e.add_argument("--caller", default="p2d_full_cew1_break_caller.py", help="path to the caller module")
    e.add_argument("--blacklist-bed", default=str(DEF_BED))
    e.add_argument("--out", required=True)
    e.set_defaults(fn=cmd_extract)
    b = sub.add_parser("build")
    b.add_argument("--junctions", default=str(DEF_OUT / "junctions_raw.tsv"))
    b.add_argument("--sites", default=str(DEF_SITES))
    b.add_argument("--edits", default=str(DEF_EDITS))
    b.add_argument("--lifted", default=str(DEF_LIFTED))
    b.add_argument("--per-strain", default=str(DEF_PER_STRAIN))
    b.add_argument("--isolates", default=str(DEF_ISOLATES))
    b.add_argument("--out-dir", default=str(DEF_OUT))
    b.set_defaults(fn=cmd_build)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
