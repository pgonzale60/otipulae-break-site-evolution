#!/usr/bin/env python3
"""Catalogue of FAM10 blocks (V-L.4 / V-L.2 / IV-L.3-type, >= 1 kb) in the 20 own assemblies, with healed-read support (#98).

  anchors  (local) FAM10 blocks: contig alignment blocks (minimap2 asm20 vs nxOscTipu1.2, >= 1 kb) overlapping the 1.5 kb inward of
           V-L.4, V-L.2 or IV-L.3 by >= 1 kb; junction = the contig position of the CEW1 site; deduplicated per locus; placement (CEW1 position vs relocated) from the contig's alignment blocks to nxOscTipu1.2; chromosome
           end of the nearest contig side; Illumina healed flanks landing within 50 bp. Writes fam10_anchor_list.tsv for the ONT step.
  ont      (Farm22, pysam) healed and spanning ONT reads at each anchor (+-50 bp) on the isolate's own assembly; with --profile
           ISO CONTIG START END also a 200-bp healed-clip profile.
  merge    (local) fam10_blocks_by_end.tsv.
Healed ONT read = alignment boundary within 50 bp of the junction with a soft clip >= 20 bp whose first 60 bp contain (TTAGGC){3,} or
(GCCTAA){3,}, on the side the telomere is expected (strand + anchor: left clip; strand - anchor: right clip).
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

BM = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = BM / "site_usage_matrix"
FAM10 = ["V-L.4", "V-L.2", "IV-L.3"]
MIN_BLOCK, TYPE_SPAN = 1000, 1500  # block >= 1 kb overlapping the first 1.5 kb inward of a FAM10 site
TELO = re.compile(r"(TTAGGC){3,}|(GCCTAA){3,}")


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(p, fields, rows):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def short(c):
    return c.split("|")[-1]


def cmd_anchors(a):
    raw = Path(a.raw) / "r1p2/own"
    sites = {r["site_id"]: (r["contig"], int(r["pos_nxOscTipu1.2"])) for r in read_tsv(BM / "site_ids/site_ids.tsv")}
    types = {s: (sites[s][0], sites[s][1], sites[s][1] + TYPE_SPAN) for s in FAM10}  # inner side of each L-end site
    land = defaultdict(list)
    for r in read_tsv(OUT / "own_assembly/read_landing.tsv"):
        if r["own_landings"] == "NA":
            continue
        for l in r["own_landings"].split(";"):
            f = l.split(":")
            if f[1] == "NA":
                continue
            land[(r["isolate"], f[0])].append((int(f[1]), r["read"], r["n_equal_best_own"], r["site_1p2"]))
    cmap = {(r["isolate"], short(r["contig"])): r for r in read_tsv(OUT / "own_assembly/contig_map_vs_1p2.tsv")}
    rows, refl = [], {}
    for pf in sorted(raw.glob("*.asm_vs_1p2.paf")):
        iso = pf.name.split(".asm_vs")[0]
        bl = defaultdict(list)
        clen = {}
        for l in open(pf):
            f = l.rstrip("\n").split("\t")
            refl[f[5]] = int(f[6])
            clen[short(f[0])] = int(f[1])
            if int(f[10]) >= 300:
                bl[short(f[0])].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[10])))
        found = defaultdict(list)  # contig -> [(junction_pos, type, block, spans)]
        for contig, blocks in bl.items():
            for b in blocks:
                if b[6] < MIN_BLOCK:
                    continue
                for t, (chrom, lo, hi) in types.items():
                    if b[3] != chrom or min(b[5], hi) - max(b[4], lo) < MIN_BLOCK:
                        continue
                    sp = sites[t][1]
                    spans = b[4] <= sp <= b[5]
                    f_ = (min(max(sp, b[4]), b[5]) - b[4]) / max(1, b[5] - b[4])
                    q = b[0] + f_ * (b[1] - b[0]) if b[2] == "+" else b[1] - f_ * (b[1] - b[0])
                    found[contig].append((int(q), t, b, spans))
        for contig, items in found.items():
            items.sort(key=lambda x: x[0])
            grp = []
            for it in items:
                if grp and it[0] - grp[0][0] > 150:
                    rows.append((iso, contig, grp, clen, bl, cmap, land, refl))
                    grp = []
                grp.append(it)
            if grp:
                rows.append((iso, contig, grp, clen, bl, cmap, land, refl))
    out = []
    for iso, contig, grp, clen, bl, cmap, land, refl in rows:
        pos = grp[0][0]
        types_ = sorted({g[1] for g in grp})
        ub = max((g[2] for g in grp), key=lambda b: b[6])
        strand = ub[2]
        spans = any(g[3] for g in grp)
        cl = clen[contig]
        rpos_chrom = ub[3]
        at_cew1 = any(abs(((ub[4] + ub[5]) / 2) - sites[t][1]) <= 3000 + (ub[5] - ub[4]) / 2 and ub[3] == sites[t][0] for t in FAM10)
        ctx = sum(1 for b in bl[contig] if b is not ub and b[6] >= 1000 and b[0] - 15000 <= pos <= b[1] + 15000 and b[3] == ub[3] and abs(b[4] - ub[4]) < 100_000)
        big = ub[1] - ub[0] >= 10_000
        placement = "cew1_position" if (at_cew1 and (big or ctx > 0)) else "relocated"
        side = "start" if pos < cl - pos else "end"
        cm = cmap.get((iso, contig))
        end = "NA"
        if cm:
            chrom, mstr = cm["main_chrom"], cm["strand_main"]
            if (side == "start") == (mstr == "+"):
                end = f"{chrom}-L" if int(cm["ref_span_start"]) < 300_000 else f"internal({chrom})"
            else:
                end = f"{chrom}-R" if int(cm["ref_span_end"]) > refl.get(chrom, 10**12) - 300_000 else f"internal({chrom})"
        ill = [x for x in land[(iso, contig)] if abs(x[0] - pos) <= 75]
        out.append({"isolate": iso, "contig": contig, "anchor_pos": pos, "strand": strand, "contig_len": cl,
                    "fam10_types_matching": ",".join(types_), "block_len": ub[6], "block_spans_cew1_junction": int(spans),
                    "block_maps_to_1p2": f"{ub[3]}:{ub[4]}-{ub[5]}", "collinear_context_blocks": ctx, "placement": placement,
                    "nearest_contig_side": side, "dist_to_contig_side": min(pos, cl - pos), "chromosome_end_of_side": end,
                    "illumina_healed_reads_landing": len({x[1] for x in ill}),
                    "illumina_healed_reads_unique_landing": len({x[1] for x in ill if x[2] == "1"}),
                    "illumina_reads_1p2_sites": ",".join(sorted({x[3] for x in ill})) or "none"})
    out.sort(key=lambda r: (r["isolate"], r["contig"], r["anchor_pos"]))
    write_tsv(OUT / "somatic_end/fam10_anchor_list.tsv", list(out[0].keys()), out)
    print(len(out), "blocks", Counter(r["placement"] for r in out))


def clip_hit(aln, seq, side):
    ct = aln.cigartuples
    if side == "left":
        if ct[0][0] != 4 or ct[0][1] < 20:
            return False
        return bool(TELO.search(seq[: ct[0][1]][-60:]))
    if ct[-1][0] != 4 or ct[-1][1] < 20:
        return False
    return bool(TELO.search(seq[-ct[-1][1]:][:60]))


def cmd_ont(a):
    import pysam
    rows = read_tsv(a.anchor_list)
    by_iso = defaultdict(list)
    for r in rows:
        by_iso[r["isolate"]].append(r)
    out = []
    for iso, rs in by_iso.items():
        if not Path(f"{a.bam_dir}/{iso}.ont.sorted.bam").exists():
            continue  # CEW1 has no ONT BAM on its own (1.1) assembly in this directory
        bam = pysam.AlignmentFile(f"{a.bam_dir}/{iso}.ont.sorted.bam", "rb")
        names = {short(n): n for n in bam.references}
        for r in rs:
            ref = names[r["contig"]]
            pos, side = int(r["anchor_pos"]), "left" if r["strand"] == "+" else "right"
            healed = span = other_clip = 0
            for al in bam.fetch(ref, max(0, pos - 100), pos + 100):
                if al.is_unmapped or al.is_secondary or al.is_supplementary or not al.cigartuples:
                    continue
                s, e = al.reference_start, al.reference_end
                b = s if side == "left" else e
                if abs(b - pos) <= 50:
                    if clip_hit(al, al.query_sequence or "", side):
                        healed += 1
                    else:
                        other_clip += 1
                elif s < pos - 50 and e > pos + 50:
                    span += 1
            out.append({"isolate": iso, "contig": r["contig"], "anchor_pos": pos, "ont_healed": healed, "ont_spanning_uncut": span,
                        "ont_boundary_without_telomere_clip": other_clip})
    with open(a.out, "w") as fh:
        fh.write("isolate\tcontig\tanchor_pos\tont_healed\tont_spanning_uncut\tont_boundary_without_telomere_clip\n")
        for r in out:
            fh.write("\t".join(str(r[k]) for k in ("isolate", "contig", "anchor_pos", "ont_healed", "ont_spanning_uncut", "ont_boundary_without_telomere_clip")) + "\n")
    if a.profile:
        iso, contig, st, en = a.profile
        bam = pysam.AlignmentFile(f"{a.bam_dir}/{iso}.ont.sorted.bam", "rb")
        ref = {short(n): n for n in bam.references}[contig]
        st, en = int(st), int(en)
        prof = defaultdict(Counter)
        for al in bam.fetch(ref, st, en):
            if al.is_unmapped or al.is_secondary or al.is_supplementary or not al.cigartuples:
                continue
            seq = al.query_sequence or ""
            for side, b in (("left", al.reference_start), ("right", al.reference_end)):
                if st <= b < en:
                    prof[b // 200 * 200]["healed_" + side] += clip_hit(al, seq, side)
            m = max(al.reference_start, st) // 200 * 200
            while m < min(al.reference_end, en):
                prof[m]["reads_overlapping"] += 1
                m += 200
        with open(a.out + ".profile.tsv", "w") as fh:
            fh.write("isolate\tcontig\tbin_start\treads_overlapping\thealed_left_clip_start\thealed_right_clip_end\n")
            for b in sorted(prof):
                fh.write(f"{iso}\t{contig}\t{b}\t{prof[b]['reads_overlapping']}\t{prof[b]['healed_left']}\t{prof[b]['healed_right']}\n")


def cmd_merge(a):
    rows = read_tsv(OUT / "somatic_end/fam10_anchor_list.tsv")
    ont = {(r["isolate"], r["contig"], r["anchor_pos"]): r for r in read_tsv(a.ont_counts)} if a.ont_counts else {}
    for r in rows:
        o = ont.get((r["isolate"], r["contig"], r["anchor_pos"]))
        r["ont_healed"] = o["ont_healed"] if o else "NA"
        r["ont_spanning_uncut"] = o["ont_spanning_uncut"] if o else "NA"
        r["ont_boundary_without_telomere_clip"] = o["ont_boundary_without_telomere_clip"] if o else "NA"
    write_tsv(OUT / "somatic_end/fam10_blocks_by_end.tsv", list(rows[0].keys()), rows)


def cmd_cez274(a):
    """CEZ-274 IV-L: IV-L.1 junction vs the FAM10 copy on contig 4 (Illumina landing, ONT healed/spanning, calibrated call)."""
    import math
    calls = {r["end"]: r for r in read_tsv(OUT / "somatic_end/somatic_end_calls.tsv") if r["isolate"] == "CEZ-274"}
    c = calls["IV-L"]
    prof = {int(r["bin_start"]): r for r in read_tsv(OUT / "somatic_end/CEZ-274_contig4_ont_healed_profile_200bp.tsv")}
    land = [r for r in read_tsv(OUT / "own_assembly/read_landing.tsv") if r["isolate"] == "CEZ-274" and r["site_1p2"] == "IV-L.1"]
    pos_ivl1 = Counter(int(r["own_landings"].split(";")[0].split(":")[1]) for r in land)
    jp = pos_ivl1.most_common(1)[0][0]
    ont = {(int(r["anchor_pos"])): r for r in read_tsv(a.ont_counts) if r["isolate"] == "CEZ-274" and r["contig"] == "JASJZD010000004.1"}
    fam = next(r for r in read_tsv(OUT / "somatic_end/fam10_blocks_by_end.tsv") if r["isolate"] == "CEZ-274" and r["contig"] == "JASJZD010000004.1" and int(r["anchor_pos"]) < 100000)
    rows = [
        {"locus": "IV-L.1 junction", "contig4_pos": jp, "relation": "inward of the FAM10 copy" if jp > int(fam["anchor_pos"]) else "outward of the FAM10 copy", "illumina_healed_reads": len(land),
         "ont_reads_starting_within_50bp": a.ivl1_boundary, "ont_spanning_uncut": a.ivl1_span, "ont_healed_clip_starts_in_200bp_bin": prof[jp // 200 * 200]["healed_left_clip_start"],
         "calibrated_expected_reads": c["canonical_expected"], "calibrated_p_lower": c["canonical_p_lower"]},
        {"locus": "FAM10 copy (V-L.4 type)", "contig4_pos": fam["anchor_pos"], "relation": "outward of IV-L.1" if int(fam["anchor_pos"]) < jp else "inward of IV-L.1", "illumina_healed_reads": fam["illumina_healed_reads_landing"],
         "ont_reads_starting_within_50bp": int(ont[int(fam["anchor_pos"])]["ont_healed"]) + int(ont[int(fam["anchor_pos"])]["ont_boundary_without_telomere_clip"]),
         "ont_spanning_uncut": ont[int(fam["anchor_pos"])]["ont_spanning_uncut"],
         "ont_healed_clip_starts_in_200bp_bin": prof[int(fam["anchor_pos"]) // 200 * 200]["healed_left_clip_start"],
         "calibrated_expected_reads": c["canonical_expected"], "calibrated_p_lower": "Illumina reads shared by 2-3 identical copies (IV-L, IV-R, V-R)"}]
    write_tsv(OUT / "somatic_end/CEZ-274_IV-L_evidence.tsv", list(rows[0].keys()), rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    x = sub.add_parser("anchors")
    x.add_argument("--raw", required=True)
    x.set_defaults(fn=cmd_anchors)
    o = sub.add_parser("ont")
    o.add_argument("--anchor-list", required=True)
    o.add_argument("--bam-dir", required=True)
    o.add_argument("--out", required=True)
    o.add_argument("--profile", nargs=4, metavar=("ISO", "CONTIG", "START", "END"))
    o.set_defaults(fn=cmd_ont)
    m = sub.add_parser("merge")
    m.add_argument("--ont-counts")
    m.set_defaults(fn=cmd_merge)
    z = sub.add_parser("cez274")
    z.add_argument("--ont-counts", required=True)
    z.add_argument("--ivl1-boundary", type=int, required=True, help="ONT reads starting within 50 bp of the IV-L.1 junction (pysam, contig 4)")
    z.add_argument("--ivl1-span", type=int, required=True, help="ONT reads spanning the IV-L.1 junction uncut (pysam, contig 4)")
    z.set_defaults(fn=cmd_cez274)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
