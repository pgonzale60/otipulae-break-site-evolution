#!/usr/bin/env python3
"""Figure 3A cell-state matrix (25 sites x CEW1 + 20 assemblies) with the DF5110 IV-L.1 and CEZ-119 X-R.1 corrections.

Writes results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig3a_cell_states.tsv.
Run from the repo root.
"""
import collections
import pandas as pd

R = "results/UNFROZEN/popgen/break_motif_origin/"
OUT = R + "figure_inputs/handover/fig3a_cell_states.tsv"
THR = 24.21
VAR_GE, VAR_LT = "variant_ge_24.21", "variant_lt_24.21"

sx = pd.read_csv(R + "cbm_isolate_sites/site_x_isolate.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("site")
al = pd.read_csv(R + "cbm_isolate_sites/isolate_alleles.tsv", sep="\t", dtype=str)
al = {(r.site, r.code): float(r.score) for r in al.itertuples()}
lg = pd.read_csv(R + "cbm_isolate_sites/site_isolate_long.tsv", sep="\t", dtype=str, keep_default_na=False).set_index(["site", "isolate"])
ids = pd.read_csv(R + "site_ids/site_ids.tsv", sep="\t", dtype=str)
vt = pd.read_csv(R + "cbm_isolate_sites/variant_table.tsv", sep="\t", comment="#", dtype=str).set_index("site")
se = pd.read_csv(R + "site_usage_matrix/somatic_end/somatic_end_calls.tsv", sep="\t", dtype=str, keep_default_na=False)
bound = {(r.isolate, r.end): r.somatic_end for r in se.itertuples()}

NOTE = {
    "=": "CEW1 allele read across all 33 positions",
    "h": "CEW1 at the positions read (>=12), germline consensus up to the cut; remainder unseen",
    ">": "only the retained-side flank maps; no sequence call", "<": "only the other flank maps; no sequence call",
    ".": "no flank maps; no sequence call", "~": "ONT consensus within edit distance of CEW1; variant not separable from read error",
    "o": "ONT consensus farther from CEW1; variant or read error", "x": "assembly 33-mer far from CEW1 or low-scoring; no read layer confirms a motif",
    "D": "ONT reads carry a deletion covering the site",
}


def row(site, iso):
    end = ids.set_index("site_id").loc[site, "end"]
    flag = bound.get((iso, end)) == site
    if iso == "CEW1":
        return [site, iso, "cew1", float(vt.loc[site, "score"]), flag, "reference"]
    code = sx.loc[site, iso]
    if (site, iso) == ("IV-L.1", "DF5110"):
        # corrected: native rearranged allele (see .md); matrix code h read CEW1 up to the cut only
        return [site, iso, VAR_GE, 24.21, flag,
                "rearranged allele: CEW1 for 30 bp, then IV:39,803 breakpoint; ivl_round5/df5110_33mer_allele.tsv; matrix code h (CEW1 to the cut) superseded"]
    if (site, iso) == ("V-L.1", "CEZ-047"):
        return [site, iso, "both", "NA", flag, "deleted and intact alleles (2 of 6 spanning ONT reads deleted); matrix code ~"]
    if (site, iso) == ("X-R.1", "CEZ-119"):
        # one uncut R9.4.1 read gives the eliminated-side bases; allele not separable from read error (#457)
        return [site, iso, "unresolved", al[(site, code.rstrip("-"))], flag,
                f"matrix code {code}: 21.83-bit allele from a single uncut ONT read; treated as unresolved (#457)"]
    c = code.rstrip("-")
    if c == "=":
        st, sc = "cew1", float(vt.loc[site, "score"])
    elif c == "h":
        st, sc = "cew1", "NA"
    elif c == "D":
        st, sc = "deleted", "NA"
    elif c in "~ox":
        st, sc = "unresolved", "NA"
    elif c in "<>.":
        st, sc = "unscored", "NA"
    else:
        sc = al[(site, c)]
        st = VAR_GE if sc >= THR else VAR_LT
    return [site, iso, st, sc, flag, f"matrix code {code}: " + NOTE.get(c, f"variant allele {c} (isolate_alleles.tsv)")]


isos = ["CEW1"] + list(sx.columns)
assert len(isos) == 21
out = pd.DataFrame([row(s, i) for s in ids.site_id for i in isos],
                   columns=["site_id", "isolate", "state", "score", "boundary_flag", "note"])
out.to_csv(OUT, sep="\t", index=False)
ne = out[out.isolate != "CEW1"]
print(len(out), len(ne), dict(collections.Counter(ne.state)))
print("variants >=thr", (ne.state == VAR_GE).sum(), "of", ne.state.isin([VAR_GE, VAR_LT]).sum())
print("boundary flags", out.boundary_flag.sum(), ne.boundary_flag.sum())
print(ne[ne.state == VAR_LT])
