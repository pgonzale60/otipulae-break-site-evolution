#!/usr/bin/env python3
"""Fig 6A(i): map each scored TE-indel instance (te_svs_1p2.tsv) to its polymorphic TE locus.

te_svs.fa / te_svs_1p2.tsv carry only sv_id and length; instance coordinates were never
written by te_polymorphism_control.py. `positions` (Farm22) re-runs that script's own
extraction (same minimap2 call, same filters, same sequential sv_id numbering) and the
BLAST aggregation from the saved svs_vs_te.tsv, and writes sv_id, chrom, ref_pos (nxOscTipu1.1),
sv_type, sv_len, best_family, te_class for the 17,337 TE-mediated SVs.
`map` (local) re-applies the locus clustering rule of te_polymorphism_control.py
(chrom, sv_type, best_family; ref_pos within 50 bp of previous cluster member; length ratio >= 0.8
to cluster median), checks it reproduces polymorphic_te_loci.tsv, lifts positions to 1.2,
and writes figure_inputs/handover/fig6a_te_instances.tsv.

  farm22: python3 te_instance_locus_map.py positions WORKDIR  (WORKDIR holds te_polymorphism_control.py,
          genomes21.tsv, out/svs_vs_te.tsv, out/te_svs.fa)
  local : python te_instance_locus_map.py map
"""
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

R = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = R / "figure_inputs/handover"
MIN_TE_COV = 0.70


def positions(work):
    work = Path(work)
    sys.path.insert(0, str(work))
    import te_polymorphism_control as m
    SIF = ("/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/minimap2/2.28--he4a0461_1/"
           "quay.io-biocontainers-minimap2-2.28--he4a0461_1-sha256:c97a8030f7ef3112e4dac6ace59af9931aec0386725e3c3f3ec30abcda804bd9.sif")
    cmd = ["singularity", "exec", "-B", "/lustre:/lustre", SIF, "minimap2"]
    genomes, cew1 = [], None
    for r in csv.DictReader(open(work / "genomes21.tsv"), delimiter="\t"):
        if r["isolate"] == "CEW1":
            cew1 = Path(r["genome_fa"])
        else:
            genomes.append((r["isolate"], Path(r["genome_fa"])))
    seqs = m.load_fasta(cew1)
    allsv = []
    for iso, fa in genomes:
        s = m.extract_svs_from_isolate(iso, fa, cew1, seqs, cmd, 8)
        print(iso, len(s), flush=True)
        for x in s:
            x.pop("seq")
        allsv.extend(s)
    by_all, by_fam = defaultdict(list), defaultdict(lambda: defaultdict(list))
    for line in open(work / "out/svs_vs_te.tsv"):
        f = line.rstrip("\n").split("\t")
        qs, qe = int(f[4]), int(f[5])
        lo, hi = (qs - 1, qe) if qs <= qe else (qe - 1, qs)
        by_all[f[0]].append((lo, hi))
        by_fam[f[0]][f[1]].append((lo, hi))
    rows = []
    for s in allsv:
        best, bc = "", 0.0
        for fam, iv in by_fam.get(s["sv_id"], {}).items():
            c = m.merge_intervals(iv) / s["sv_len"]
            if c > bc:
                best, bc = fam, c
        if bc >= MIN_TE_COV:
            s["best_family"], s["te_class"], s["best_fam_cov"] = best, m.parse_te_class(best), round(bc, 4)
            rows.append(s)
    with open(work / "out/te_sv_instances_positions.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=["sv_id", "isolate", "chrom", "ref_pos", "sv_type", "sv_len",
                                           "best_family", "te_class", "best_fam_cov", "mapq"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("TE SVs", len(rows))


def cluster(te_svs):
    by_key = defaultdict(list)
    for s in te_svs:
        by_key[(s["chrom"], s["sv_type"], s["best_family"])].append(s)
    loci, idx = [], 0
    for key, items in sorted(by_key.items()):
        items.sort(key=lambda x: x["ref_pos"])   # stable: same order as the original script
        cls = []
        for it in items:
            placed = False
            for cl in reversed(cls):
                if it["ref_pos"] - cl[-1]["ref_pos"] <= 50:
                    med = statistics.median(x["sv_len"] for x in cl)
                    if min(it["sv_len"], med) / max(it["sv_len"], med) >= 0.8:
                        cl.append(it)
                        placed = True
                        break
                else:
                    break
            if not placed:
                cls.append([it])
        for cl in cls:
            idx += 1
            for x in cl:
                x["locus_id"] = f"TE_POLY_{idx:05d}"
            loci.append(cl)
    return loci


def local_map(pos_tsv):
    sys.path.insert(0, "scripts/popgen")
    import cbm_frame_1p2 as fr
    lift = fr.Lifter(R / "frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv")
    rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
    inst = rd(pos_tsv)
    for s in inst:
        s["ref_pos"], s["sv_len"] = int(s["ref_pos"]), int(s["sv_len"])
    cluster(inst)
    ctrl = {r["locus_id"]: r for r in rd("results/UNFROZEN/popgen/te_polymorphism_control/polymorphic_te_loci.tsv")}
    l12 = {r["locus_id"]: r for r in rd(R / "site_history/analysis9d/te_loci_1p2.tsv")}
    sc = {r["sv_id"]: r for r in rd(R / "frame_1p2/te_svs_1p2.tsv")}
    # reconcile clustering with published loci
    bad = defaultdict(set)
    for s in inst:
        bad[s["locus_id"]].add(s["isolate"])
    nmis = sum(1 for k, v in ctrl.items() if ";".join(sorted(v_ := bad.get(k, set()))) != v["isolates"])
    print("loci reproduced:", len(bad), "of", len(ctrl), "; isolate-set mismatches:", nmis)
    comp_map = {"GRS": "GRS", "subtelo_200kb": "subtelo_200kb"}
    out = []
    for s in inst:
        r = sc.get(s["sv_id"])
        if r is None:
            continue
        L = l12[s["locus_id"]]
        comp = comp_map.get(L["compartment_1p2"], "interior")
        out.append(dict(
            sv_id=s["sv_id"], isolate=s["isolate"], chrom=s["chrom"], pos_1p1=s["ref_pos"],
            pos_1p2=lift(s["chrom"], s["ref_pos"]), sv_type=s["sv_type"], length_bp=s["sv_len"],
            best_family=s["best_family"], te_class=s["te_class"], best_33mer_score=r["best_score_1p2"],
            **{"k_to_28.06": r["k_to_weakest_site"]}, locus_id=s["locus_id"], compartment=comp,
            near_end="yes" if comp != "interior" else "no"))
    out.sort(key=lambda r: (r["locus_id"], r["isolate"], r["sv_id"]))
    f = list(out[0])
    with open(OUT / "fig6a_te_instances.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=f, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print("rows", len(out))


if __name__ == "__main__":
    if sys.argv[1] == "positions":
        positions(sys.argv[2])
    else:
        local_map(sys.argv[2])
