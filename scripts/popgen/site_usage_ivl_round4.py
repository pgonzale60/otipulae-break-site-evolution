#!/usr/bin/env python3
"""Round 4 (#98): classify IV-L.3 healed reads by retained flank, IV-L depth step positions, IV-L.1 / IV-L.2 / IV-L.3 alleles.

  flank3   (local) each read with IV-L.3 among its equal-best sites: ungapped extension score of its retained flank (junction at
           the flank start) against the inner flank of IV-L.3, V-L.4 and V-L.2 on nxOscTipu1.2 and against the inner 400 bp of every
           FAM10 block in the own assemblies. Best candidate by a score gap >= GAP over the runner-up from a different sequence
           class; otherwise uninformative. Also the shared-block length between the three 1.2 FAM10 flanks.
  step     (local) depth-ratio step position per isolate in IV:20-55 kb windows versus IV-L.1/L.2/L.3.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

BM = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = BM / "site_usage_matrix/somatic_end/ivl_round4"
GAP = 6
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(p, fields, rows):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def ext_score(read, ref):
    best = -10**9
    for sh in range(-4, 5):
        sc = top = 0
        for i, c in enumerate(read):
            j = i + sh
            if j < 0 or j >= len(ref):
                continue
            sc += 1 if c == ref[j] else -3
            top = max(top, sc)
            if sc < top - 12:
                break
        best = max(best, top)
    return best


def cmd_flank3(a):
    raw = Path(a.raw)
    inner = {}
    nm = None
    for l in open(raw / "r1p2/site_inner_flanks.fa"):
        l = l.strip()
        if l.startswith(">"):
            nm = l[1:]
            inner[nm] = ""
        else:
            inner[nm] += l.upper()
    refs = {"IV-L.3 (CEW1 1.2)": inner["IV-L.3"], "V-L.4 (CEW1 1.2)": inner["V-L.4"], "V-L.2 (CEW1 1.2)": inner["V-L.2"]}
    for r in read_tsv(BM / "site_usage_matrix/somatic_end/fam10_block_inner.tsv"):
        refs[f"relocated {r['isolate']} {r['contig'].split('.')[0][-7:]}:{r['anchor_pos']}"] = r["inner_400bp"]
    # shared block between the three 1.2 flanks
    def first_diff(x, y):
        return next((i for i in range(min(len(x), len(y))) if x[i] != y[i]), min(len(x), len(y)))
    shared = {f"{p}-{q}": first_diff(inner[p], inner[q]) for p, q in (("IV-L.3", "V-L.4"), ("IV-L.3", "V-L.2"), ("V-L.4", "V-L.2"))}
    junc = [j for j in read_tsv(BM / "site_usage_matrix/remap_1p2/junctions_1p2.tsv") if "IV-L.3" in j["candidate_sites"].split(",")]
    flk = {}
    for iso in {j["isolate"] for j in junc}:
        nm = None
        for l in open(raw / "r1p2" / f"{iso}.flanks.fa"):
            l = l.strip()
            if l.startswith(">"):
                nm = l[1:].split("|")
            else:
                flk[(iso, nm[0])] = (l.upper(), nm[1])
    rows = []
    for j in junc:
        seq, side = flk[(j["isolate"], j["read"])]
        if side == "right":
            seq = rc(seq)
        sc = {k: ext_score(seq, v) for k, v in refs.items()}
        ranked = sorted(sc.items(), key=lambda x: -x[1])
        best, runner = ranked[0], None
        # runner-up from a different sequence (identical copies tie with each other and are one class)
        for k, v in ranked[1:]:
            if v < best[1]:
                runner = (k, v)
                break
        gap = best[1] - runner[1] if runner else best[1]
        tied = [k for k, v in ranked if v == best[1]]
        if gap < GAP:
            cls = "uninformative"
        elif refs[tied[0]] and tied[0].startswith("IV-L.3") and len(tied) == 1:
            cls = "IV-L.3-specific CEW1 flank"
        elif all(t.startswith("IV-L.3") for t in tied):
            cls = "IV-L.3-specific CEW1 flank"
        else:
            cls = "other FAM10 copy"
        rows.append({"isolate": j["isolate"], "read": j["read"], "mapq_1p2": j["mapq"], "flank_len": len(seq), "class": cls,
                     "best_reference": ";".join(tied[:3]) + ("..." if len(tied) > 3 else ""), "best_score": best[1],
                     "runner_up_score": runner[1] if runner else "NA", "score_IV-L.3": sc["IV-L.3 (CEW1 1.2)"],
                     "score_V-L.4": sc["V-L.4 (CEW1 1.2)"], "score_V-L.2": sc["V-L.2 (CEW1 1.2)"],
                     "n_references_tied_at_best": len(tied)})
    OUT.mkdir(parents=True, exist_ok=True)
    write_tsv(OUT / "ivl3_reads_flank_classes.tsv", list(rows[0].keys()), rows)
    summ = defaultdict(Counter)
    for r in rows:
        summ[r["isolate"]][r["class"]] += 1
    write_tsv(OUT / "ivl3_reads_flank_summary.tsv", ["isolate", "n_reads", "IV-L.3-specific CEW1 flank", "other FAM10 copy", "uninformative"],
              [{"isolate": i, "n_reads": sum(c.values()), "IV-L.3-specific CEW1 flank": c["IV-L.3-specific CEW1 flank"],
                "other FAM10 copy": c["other FAM10 copy"], "uninformative": c["uninformative"]} for i, c in sorted(summ.items())])
    (OUT / "shared_fam10_block_bp.txt").write_text("\n".join(f"{k}\t{v}" for k, v in shared.items()) + "\n")
    print(shared)
    for i, c in sorted(summ.items()):
        print(i, dict(c))


def cmd_step(a):
    isolates = [l.strip() for l in open("scripts/popgen/break_matrix_strains42.txt") if l.strip()]
    cm = {}
    for iso in isolates:
        for r in read_tsv(BM / "break_matrix_illumina/per_strain" / f"{iso}.depth.tsv"):
            if r["chrom"] == "IV":
                cm[iso] = float(r["chrom_mean_depth"])
    rows = []
    for iso in isolates:
        w = {}
        for r in read_tsv(Path(a.dir) / f"{iso}.windows.tsv"):
            if r["chrom"] == "IV" and 20001 <= int(r["start"]) <= 54001:
                w[int(r["start"])] = float(r["mean_depth_q20"]) / cm[iso]
        starts = sorted(w)
        # outermost window, scanning inward from IV:20 kb, whose ratio is >= 0.5 and stays >= 0.5 for the next window
        step = next((s for i, s in enumerate(starts[:-1]) if w[s] >= 0.5 and w[starts[i + 1]] >= 0.5), None)
        profile = ";".join(f"{s // 1000}:{w[s]:.2f}" for s in starts if s <= 41001)
        rows.append({"isolate": iso, "first_window_ge0.5_two_in_a_row_(IV)": f"{step}-{step + 999}" if step else "none",
                     "windows_IV_20-42kb_ratio": profile})
    write_tsv(OUT / "iv_depth_step_positions.tsv", list(rows[0].keys()), rows)


# CEW1 33-mers on 1.2 (frame_1p2/genome_loci_1p2.tsv); IV-L.1 is on the '-' strand there, so the forward string is the reverse complement
CEW1_KMER = {"IV-L.1": rc("ATATATAAGGGTTGGGCTAAGCCTATACCTAAA"), "IV-L.2": "TTTAATTAGGTTTGGGCTCGGCCTTAGCCTAAC",
             "IV-L.3": "ATATTTATGGTCTGGGCTTAGCCGAAACCCAAT"}
THRESH = {"weakest_site": 28.06, "weakest_canonical": 29.44, "median_canonical": 40.08}  # min_substitutions/thresholds.tsv


def cmd_alleles(a):
    import sys
    sys.path.insert(0, "scripts/popgen")
    from cbm_frame_1p2 import Scorer
    sc = Scorer("configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme")
    rows = []
    for f in sorted(Path(a.dir).glob("*.alleles.tsv")):
        for r in read_tsv(f):
            rows.append(r)
    tot = Counter()
    for r in rows:
        tot[(r["isolate"], r["site_id"])] += int(r["n_all"])
    out = []
    for r in rows:
        al, ref = r["allele"], CEW1_KMER[r["site_id"]]
        clean = al.isalpha() and al.isupper() and len(al) == 33
        best = sc.best(al) if clean else None
        subs = ";".join(f"{i + 1}:{ref[i]}>{al[i]}" for i in range(33) if al[i] != ref[i]) if clean else "indel_or_deletion"
        out.append({"isolate": r["isolate"], "site_id": r["site_id"], "allele": al, "n_all": r["n_all"], "n_mq20": r["n_mq20"],
                    "share_of_spanning_reads": f"{int(r['n_all']) / tot[(r['isolate'], r['site_id'])]:.3f}",
                    "pwm_score_best_strand": f"{best[0]:.2f}" if best else "NA", "strand": best[1] if best else "NA",
                    "n_substitutions_vs_cew1": sum(al[i] != ref[i] for i in range(33)) if clean else "NA", "substitutions_pos:cew1>allele": subs,
                    "ge_weakest_site_28.06": int(bool(best) and best[0] >= THRESH["weakest_site"]),
                    "ge_weakest_canonical_29.44": int(bool(best) and best[0] >= THRESH["weakest_canonical"])})
    order = {i: n for n, i in enumerate(["CEW1", "JU1796", "JU170", "JU1094", "JU178", "JU177", "JU2551", "JU993"])}
    out.sort(key=lambda r: (order.get(r["isolate"], 99), r["site_id"], -int(r["n_all"])))
    write_tsv(OUT / "iv_l_allele_counts.tsv", list(out[0].keys()), out)
    summ = []
    for i in sorted({r["isolate"] for r in out}, key=lambda x: order.get(x, 99)):
        for s in ("IV-L.1", "IV-L.2", "IV-L.3"):
            rs = [r for r in out if r["isolate"] == i and r["site_id"] == s]
            if not rs:
                summ.append({"isolate": i, "site_id": s, "n_spanning_reads": 0, "major_allele": "NA"})
                continue
            m = rs[0]
            summ.append({"isolate": i, "site_id": s, "n_spanning_reads": sum(int(r["n_all"]) for r in rs), "n_alleles": len(rs), "major_allele": m["allele"],
                         "major_share": m["share_of_spanning_reads"], "major_pwm_score": m["pwm_score_best_strand"],
                         "major_n_subs_vs_cew1": m["n_substitutions_vs_cew1"], "major_substitutions": m["substitutions_pos:cew1>allele"]})
    keys = ["isolate", "site_id", "n_spanning_reads", "n_alleles", "major_allele", "major_share", "major_pwm_score", "major_n_subs_vs_cew1", "major_substitutions"]
    write_tsv(OUT / "iv_l_allele_summary.tsv", keys, [{k: r.get(k, "NA") for k in keys} for r in summ])


def cmd_gw(a):
    import sys
    sys.path.insert(0, "scripts/popgen")
    from cbm_frame_1p2 import Scorer
    sc = Scorer("configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme")
    exp = {r["isolate"]: float(r["canonical_expected"]) for r in read_tsv(BM / "site_usage_matrix/somatic_end/somatic_end_calls.tsv") if r["end"] == "IV-L"}
    allr = read_tsv(a.gw)
    by_iso = defaultdict(list)
    for r in allr:
        r["pos"], r["n_all"], r["n_mq20"] = int(r["pos"]), int(r["n_all"]), int(r["n_mq20"])
        by_iso[r["isolate"]].append(r)
    index = defaultdict(set)  # (chrom, side, pos//10) -> isolates with n >= 2
    for r in allr:
        if r["n_all"] >= 2:
            for d in (-1, 0, 1):
                index[(r["chrom"], r["side"], r["pos"] // 10 + d)].add(r["isolate"])

    def motif(r):
        b = sc.best(r["ref_window_pm50"])
        if not b:
            return "NA", "NA", "NA"
        return f"{b[0]:.2f}", b[1], b[2] - 50 + 16  # offset of the window centre relative to the junction (window starts at pos-50)

    rows = []
    for iso in a.isolates.split(","):
        e = exp[iso]
        for r in by_iso[iso]:
            in_ivl = r["chrom"] == "IV" and r["pos"] <= 100_000
            others = {o for d in (-1, 0, 1) for o in index.get((r["chrom"], r["side"], r["pos"] // 10 + d), set())} - {iso}
            private = r["n_all"] >= 2 and not any(abs(o_r["pos"] - r["pos"]) <= 5 for o in others for o_r in by_iso[o] if o_r["chrom"] == r["chrom"] and o_r["side"] == r["side"] and o_r["n_all"] >= 2)
            if in_ivl or (private and r["n_all"] >= e / 3):
                sc_, st, off = motif(r)
                rows.append({"isolate": iso, "iv_l_expected_reads": f"{e:.1f}", "class": "IV:0-100kb" if in_ivl else "private_ge_expected_over_3", "chrom": r["chrom"],
                             "side": r["side"], "pos": r["pos"], "n_all": r["n_all"], "n_mq20": r["n_mq20"], "private_to_isolate": int(private),
                             "n_other_isolates_with_ge2": len(others), "best_pwm_score_pm50": sc_, "best_window_strand": st, "best_window_centre_offset_bp": off})
    rows.sort(key=lambda r: (r["isolate"], r["class"], -r["n_all"]))
    write_tsv(OUT / "genomewide_junctions_candidates.tsv", list(rows[0].keys()), rows)
    print(len(rows), "candidate rows")


def cmd_mates(a):
    """Mates of IV-L.3 healed reads, mapped to nxOscTipu1.2 (minimap2 -ax sr): classes by where the mate lands."""
    d = Path(a.dir)
    cls = defaultdict(Counter)
    seen = set()
    for l in open(d / "mates_mapped.tsv"):
        f = l.rstrip("\n").split("\t")
        iso, read, tag, _ = f[0].split("|")
        key = (iso, read, tag)
        if key in seen:
            continue
        seen.add(key)
        chrom, pos, mq = f[2], int(f[3]), int(f[4])
        if chrom == "*":
            c = "mate unmapped (telomere/low complexity or absent)"
        elif chrom == "IV" and 26000 <= pos <= 28500:
            c = "IV:26-28.5 kb (IV-L.3 locus), MAPQ>=20" if mq >= 20 else "IV:26-28.5 kb (IV-L.3 locus), MAPQ<20"
        elif chrom == "V" and (19000 <= pos <= 23600 or 26000 <= pos <= 28500):
            c = "V-L.4 / V-L.2 FAM10 block copy (MAPQ>=20)" if mq >= 20 else "V-L.4 / V-L.2 FAM10 block copy (MAPQ<20)"
        else:
            c = f"elsewhere ({chrom}:{pos // 1000} kb, MAPQ {'>=20' if mq >= 20 else '<20'})"
        cls[iso][c] += 1
    rows = [{"isolate": i, "mate_class": c, "n_mates": n} for i, cc in sorted(cls.items()) for c, n in cc.most_common()]
    write_tsv(OUT / "ivl3_mates_classes.tsv", ["isolate", "mate_class", "n_mates"], rows)
    for i, cc in sorted(cls.items()):
        print(i, sum(cc.values()), dict(cc.most_common(4)))


def cmd_clips(a):
    """Soft-clip clusters within IV:39,650-39,950 (IV-L.1 region) per isolate: telomeric (healed) vs non-telomeric, with partner mapping of the clip."""
    d = Path(a.dir)
    rows = []
    for iso in a.isolates.split(","):
        cl = read_tsv(d / f"{iso}.clips.tsv")
        hits = defaultdict(list)
        for l in open(d / f"{iso}.clip_hits.tsv"):
            f = l.rstrip("\n").split("\t")
            p = f[0].split("|")
            hits[(p[2], int(p[3]))].append(f"{f[1]}:{int(f[2]) // 1000}kb" if f[1] != "*" else "unmapped")
        c = Counter((r["side"], int(r["boundary_pos"]), r["telomeric_clip"]) for r in cl)
        tel = sum(n for (s_, p_, t), n in c.items() if t == "1" and 39780 <= p_ <= 39800)
        top = [(k, n) for k, n in c.most_common() if k[2] == "0" and n >= 3][:4]
        rows.append({"isolate": iso, "telomeric_clips_at_IV:39780-39800_(healed IV-L.1)": tel,
                     "non_telomeric_clusters_(side:pos:reads:partner)": "; ".join(
                         f"{k[0]}:{k[1]}:{n}:" + ",".join(f"{x}x{y}" for x, y in Counter(hits.get((k[0], k[1]), [])).most_common(2)) for k, n in top) or "none"})
    write_tsv(OUT / "iv_l1_clip_clusters.tsv", list(rows[0].keys()), rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("flank3")
    f.add_argument("--raw", required=True)
    f.set_defaults(fn=cmd_flank3)
    s = sub.add_parser("step")
    s.add_argument("--dir", required=True)
    s.set_defaults(fn=cmd_step)
    m = sub.add_parser("mates")
    m.add_argument("--dir", required=True)
    m.set_defaults(fn=cmd_mates)
    cp = sub.add_parser("clips")
    cp.add_argument("--dir", required=True)
    cp.add_argument("--isolates", default="JU1094,JU178,JU177,JU2551,JU993,JU1796,JU170")
    cp.set_defaults(fn=cmd_clips)
    al = sub.add_parser("alleles")
    al.add_argument("--dir", required=True)
    al.set_defaults(fn=cmd_alleles)
    g = sub.add_parser("gw")
    g.add_argument("--gw", required=True)
    g.add_argument("--isolates", default="JU1094,JU178,JU177,JU2551,JU993")
    g.set_defaults(fn=cmd_gw)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
