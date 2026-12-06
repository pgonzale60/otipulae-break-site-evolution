#!/usr/bin/env python3
"""Figure 5 hand-over tables: FAM10 per-copy list (5A), FAM03 units (5A), tandem units (5B).

Run from the repo root. Inputs: the post-fix cassette_a_hits.tsv copied from Farm22
(part_b_rebuild/out/grs_character/cassettes/, path passed as argv[1]), fam10_blocks_by_end.tsv,
site_relations/{selfdup,unit_hits}.tsv and fam03/*, site_ids.tsv.
"""
import sys
import pandas as pd

R = "results/UNFROZEN/popgen/break_motif_origin/"
OUT = R + "figure_inputs/handover/"
hits_path = sys.argv[1]
HITS_SRC = "Farm22 part_b_rebuild/out/grs_character/cassettes/cassette_a_hits.tsv (post-#294; summary.tsv 58/53/53)"

# ---------------- 5A: FAM10 copies ----------------
h = pd.read_csv(hits_path, sep="\t")
b = pd.read_csv(R + "site_usage_matrix/somatic_end/fam10_blocks_by_end.tsv", sep="\t")
b["contig_s"] = b.contig.astype(str)
rows = []
for strain, g in h.groupby("strain", sort=False):
    for i, r in enumerate(g.itertuples(index=False), 1):
        contig = r.contig.split("|")[-1] if "|" in r.contig else r.contig
        placed = r.chrom_end != "unplaced"
        bb = b[(b.isolate == strain) & (b.contig_s == contig) & (b.anchor_pos >= r.start - 10) & (b.anchor_pos <= r.end + 10)]
        blk = bb.block_len.max() if len(bb) else None
        rows.append(dict(
            assembly=strain, copy_id=f"{strain}_{i:02d}", contig=contig, start=r.start, end=r.end,
            length_bp=r.end - r.start + 1,
            chromosome_end=r.chrom_end if placed else "NA",
            placed="yes" if placed else "no",
            orientation_to_telomere=r.orientation.lower() if placed else "NA",
            distance_to_tip_bp=r.d_from_tip,
            in_block_ge1kb="yes" if len(bb) else "no",
            source=HITS_SRC + "; block join: fam10_blocks_by_end.tsv anchor_pos within hit +-10 bp",
            blast_aln_length=r.length, pident=r.pident, strand=r.strand, compartment=r.compartment,
            block_len=blk if blk is not None else "NA",
            block_placement=";".join(sorted(set(bb.placement))) if len(bb) else "NA",
            block_anchor_types=";".join(sorted(set(bb.fam10_types_matching))) if len(bb) else "NA"))
o = pd.DataFrame(rows)
o.to_csv(OUT + "fig5a_fam10_copies.tsv", sep="\t", index=False)
pl = o[o.placed == "yes"]
print("copies", len(o), "placed", len(pl), "outward", (pl.orientation_to_telomere == "outward").sum(),
      "ends", pl.chromosome_end.nunique(), sorted(pl.chromosome_end.unique()))
print(o.in_block_ge1kb.value_counts().to_dict(), "len min/med/max", o.length_bp.min(), o.length_bp.median(), o.length_bp.max(),
      "aln", o.blast_aln_length.min(), o.blast_aln_length.median(), o.blast_aln_length.max())
used = set()
for _, r in o[o.in_block_ge1kb == "yes"].iterrows():
    pass
# blocks not matched to any copy
cnt = 0
for _, r in b.iterrows():
    m = o[(o.assembly == r.isolate) & (o.contig == r.contig_s) & (o.start - 10 <= r.anchor_pos) & (o.end + 10 >= r.anchor_pos)]
    if not len(m):
        cnt += 1
        print("block anchor without copy:", r.isolate, r.contig_s, r.anchor_pos, r.fam10_types_matching, r.block_len)
print("unmatched anchors", cnt, "of", len(b))
print(pl.groupby("chromosome_end").size().to_dict())

# ---------------- 5A: FAM03 units ----------------
S = R + "site_relations/fam03/"
hh = pd.read_csv(S + "flank_blast_hits.tsv", sep="\t")
qq = pd.read_csv(S + "flank_blast_queries.tsv", sep="\t")
cc = pd.read_csv(S + "flank_blast_calls.tsv", sep="\t")
us = qq[qq.segment == "unit"].set_index("copy")
uh = pd.read_csv(R + "site_relations/unit_hits.tsv", sep="\t")
ul = pd.read_csv(S + "flank_blast_unit_loci.tsv", sep="\t")
five = ["CEZ-083", "CEZ-138", "DF5062", "DF5110", "DF5111"]
rows = []
for g in five:
    x = cc[(cc.genome == g) & (cc.call == "unit_one_flank")]
    contig = x.best_contig.value_counts().index[0]
    x = x[x.best_contig == contig]
    d = hh[(hh.genome == g) & (hh.sseqid == contig)].copy()
    d["lo"] = d[["sstart", "send"]].min(axis=1)
    d["hi"] = d[["sstart", "send"]].max(axis=1)
    slen = int(d.slen.iloc[0])
    # keep hits overlapping the unit segment of their query copy by >=500 bp
    keep = []
    for r in d.itertuples():
        a, z = us.loc[r.qseqid, ["q_start", "q_end"]]
        keep.append(min(r.qend, z) - max(r.qstart, a) >= 500 and r.length >= 1000)
    d = d[keep]
    near = min(d.lo.min(), slen - d.hi.max())
    d = d[(d.lo - 0 <= near + 25000) | (slen - d.hi <= near + 25000)]
    side = "L" if d.lo.min() < slen - d.hi.max() else "R"
    d = d[(d.lo < 25000 + near)] if side == "L" else d[(slen - d.hi < 25000 + near)]
    lo, hi = int(d.lo.min()), int(d.hi.max())
    tip = lo if side == "L" else slen - hi
    best = x.sort_values("unit_cov", ascending=False).iloc[0]
    u = uh[(uh.unit == "FAM03_unit") & (uh.genome == g) & (uh.target == contig)]
    rows.append(dict(assembly=g, end=f"{contig}-{side}",
                     contig=contig, start=lo, end_coord=hi, length_bp=hi - lo, distance_to_tip_bp=tip,
                     unit_loci_cov=";".join(f"{a}:{c_}@{int(bs)}" for a, c_, bs in zip(ul[ul.genome == g].contig, ul[ul.genome == g].unit_cov, ul[ul.genome == g].bin_start)),
                     best_copy_unit_cov=best.unit_cov, best_copy_distal_cov=best.distal_cov, best_copy=best["copy"],
                     unit_hits_span=";".join(f"{int(a)}-{int(z)}({int(bp)}bp,{idt:.4f})" for a, z, bp, idt in zip(u.t_start, u.t_end, u.block_bp, u.identity)),
                     source="site_relations/fam03/flank_blast_hits.tsv (hits >=1 kb overlapping a copy's 5.1-kb unit segment by >=500 bp, within 25 kb of the nearest contig end; span = min start..max end of those hits, all 6 CEW1 copies pooled); flank_blast_calls.tsv; unit_hits.tsv"))
f3 = pd.DataFrame(rows)
f3.to_csv(OUT + "fig5a_fam03_units.tsv", sep="\t", index=False)
print(f3.drop(columns=["source", "unit_hits_span"]).to_string())

# ---------------- 5B: tandem units ----------------
sid = pd.read_csv(R + "site_ids/site_ids.tsv", sep="\t")
sd = pd.read_csv(R + "site_relations/selfdup.tsv", sep="\t")
rows = []
for end, uname, pat in [("V-L", "V_unit", None), ("X-L", "X_unit", None)]:
    e = sd[(sd.end == end) & sd.sites_covered.notna()].sort_values("block_bp", ascending=False)
    top = e.iloc[0]
    for k, (s, t) in enumerate([(top.A_start, top.A_end), (top.B_start, top.B_end)], 1):
        ident = top.identity * 100 if k == 2 else float("nan")
        for r in sid[(sid.end == end) & (sid["pos_nxOscTipu1.2"] >= s) & (sid["pos_nxOscTipu1.2"] <= t)].itertuples():
            pass
        inside = sid[(sid.end == end) & (sid["pos_nxOscTipu1.2"] >= s) & (sid["pos_nxOscTipu1.2"] <= t)]
        if not len(inside):
            rows.append(dict(end=end, unit=k, unit_start=s, unit_end=t, length_bp=t - s, identity_pct=top.identity * 100,
                             site_id="NA", site_pos="NA", offset_in_unit="NA", family="NA", source=""))
        for r in inside.itertuples():
            rows.append(dict(end=end, unit=k, unit_start=s, unit_end=t, length_bp=t - s, identity_pct=round(top.identity * 100, 2),
                             site_id=r.site_id, site_pos=getattr(r, "_4") if False else sid.loc[r.Index, "pos_nxOscTipu1.2"],
                             offset_in_unit=sid.loc[r.Index, "pos_nxOscTipu1.2"] - s, family=r.family,
                             source="site_relations/selfdup.tsv (longest within-end duplication, A=unit 1, B=unit 2; PAF start convention) + site_ids.tsv pos_nxOscTipu1.2"))
    outside = sid[(sid.end == end)]
    for r in outside.itertuples():
        p = sid.loc[r.Index, "pos_nxOscTipu1.2"]
        if not ((top.A_start <= p <= top.A_end) or (top.B_start <= p <= top.B_end)):
            rows.append(dict(end=end, unit="outside", unit_start="NA", unit_end="NA", length_bp="NA", identity_pct="NA",
                             site_id=r.site_id, site_pos=p, offset_in_unit="NA", family=r.family,
                             source="site_ids.tsv; position outside both unit intervals of selfdup.tsv"))
t = pd.DataFrame(rows)
t.to_csv(OUT + "fig5b_tandem_units.tsv", sep="\t", index=False)
print(t.to_string())
