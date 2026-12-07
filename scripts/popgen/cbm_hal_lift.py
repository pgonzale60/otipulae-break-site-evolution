#!/usr/bin/env python3
"""Lift the 25 CEW1 break sites and the V-L / X-L duplicated units to every leaf of the cohort HAL (#98). Farm22 host python3.

Usage: [HAL_TARGETS=Inner1,Inner2,...] cbm_hal_lift.py SITE_IDS_TSV OUT_DIR
Needs on Farm22: singularity; the python/minimap2/samtools image and the Cactus 3.1.2 image (halLiftover). Paths below.

The HAL's CEW1 leaf is the 1.1-based verified assembly, so each nxOscTipu1.2 position is first placed on it through a
whole-assembly minimap2 alignment (asm5, blocks >= 20 kb; walking the CIGAR keeps the copies of a tandem duplication
apart). Sites become +-FLANK bp windows, units their two ends.
halLiftover then maps CEW1 -> each other leaf (default coalescence limit = MRCA, duplications kept).
Outputs: features_hal_cew1.bed (what was lifted), lifted/<leaf>.psl (raw halLiftover, PSL with BED name),
lift_summary.tsv (feature x leaf: state, interior / distal coverage of a site window or mapped fraction of a unit,
clusters, contig, contig length, distance to contig end). Interior = the side of a site that stays in the chromosome
after the break; site states: both_sides, interior_only (homology stops at the site), distal_only, fragment, unaligned.
"""
import csv
import os
import re
import subprocess
import sys
from collections import defaultdict

site_tsv, out = sys.argv[1:3]
S = os.environ["SCRATCH"]
PG17 = os.environ["PG17"]
RUN = f"{os.environ['TOL']}/Oscheius_tipulae/analysis/popgen_cactus/run_20261120T132620Z_tipulae_cactus_retry2"
HAL = f"{RUN}/cohort.hal"
REF12 = f"{S}/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa"
PYIMG = f"{PG17}/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img"
CACTUS = subprocess.run("ls /software/treeoflife/shpc/0.1.26/container_base/quay.io/comparative-genomics-toolkit/cactus/v3.1.2/*.sif",
                        shell=True, capture_output=True, text=True).stdout.split()[0]
FLANK = 250
UNITS = {"V_unit": ("V", 21163, 26001), "X_unit": ("X", 8230, 29800)}
CLUSTER_GAP = 5000
SMALL_CONTIG = 1_000_000


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


def py(cmd):
    return sh(f"singularity exec -B /lustre {PYIMG} {cmd}")


aliases = list(csv.DictReader(open(f"{RUN}/contig_aliases.tsv"), delimiter="\t"))
clen = {(r["strain"], r["cactus_contig"]): int(r["length"]) for r in aliases}
orig = {(r["strain"], r["cactus_contig"]): r["original_contig"] for r in aliases}
leaves = [l.strip() for l in open(f"{RUN}/hal_leaves.txt").read().split() if l.strip()]
if os.environ.get("HAL_TARGETS"):  # other genomes (internal nodes, e.g. Inner3,Anc00); output file names get the suffix NODES
    leaves = ["CEW1"] + os.environ["HAL_TARGETS"].split(",")
cew1_fa = [l.split("\t")[1] for l in open(f"{RUN}/inputs.tsv").read().splitlines() if l.startswith("CEW1\t")][0]

sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))

# ---- 1.2 -> HAL CEW1 coordinates, through the whole-assembly alignment so that tandem copies are not confused
queries = []  # (name, kind, contig, pos list 1-based in 1.2)
for s in sites:
    queries.append((s["site_id"], "site", s["contig"], [int(s["pos_nxOscTipu1.2"])]))
for n, (c, a, b) in UNITS.items():
    queries.append((n, "unit", c, [a, b]))
paf = [l.split("\t") for l in py(f"minimap2 -x asm5 -c --secondary=no {cew1_fa} {REF12} 2>/dev/null").splitlines()]
paf = [f for f in paf if int(f[10]) >= 20000]


def walk(f, qpos):
    """1.2 coordinate (0-based) -> HAL CEW1 coordinate (0-based) through cg; None inside an insertion of the 1.2 assembly"""
    q, t = int(f[2]), int(f[7])
    cg = [x for x in f if x.startswith("cg:Z:")][0][5:]
    for n, op in re.findall(r"(\d+)([MID=X])", cg):
        n = int(n)
        if op in "M=X":
            if q <= qpos < q + n:
                return t + (qpos - q)
            q += n
            t += n
        elif op == "I":
            if q <= qpos < q + n:
                return None
            q += n
        else:
            t += n
    return None


def lift(contig, pos):
    cand = [f for f in paf if f[0] == contig and int(f[2]) <= pos - 1 < int(f[3]) and f[4] == "+"]
    for f in sorted(cand, key=lambda x: -int(x[10])):
        tp = walk(f, pos - 1)
        if tp is not None:
            return f[5], tp
    return None


feat = []
with open(f"{out}/features_hal_cew1.bed", "w") as fh:
    for n, kind, c, pts in queries:
        ps = [lift(c, p) for p in pts]
        if any(x is None for x in ps) or len({x[0] for x in ps}) > 1:
            feat.append((n, kind, "NA", 0, 0, "no_cew1_hal_placement"))
            continue
        if kind == "site":
            lo, hi = max(0, ps[0][1] - FLANK), ps[0][1] + FLANK + 1
        else:
            lo, hi = ps[0][1], ps[1][1] + 1
        feat.append((n, kind, ps[0][0], lo, hi, "ok"))
        fh.write(f"{ps[0][0]}\t{lo}\t{hi}\t{n}\n")

# ---- halLiftover to every other leaf (PSL with the BED name: source blocks tell which side of a site aligns)
os.makedirs(f"{out}/lifted", exist_ok=True)
end_of = {s["site_id"]: s["end"] for s in sites}
rows = []
for lf in leaves:
    if lf == "CEW1":
        continue
    o = f"{out}/lifted/{lf}.psl"
    sh(f"singularity exec -B /lustre {CACTUS} halLiftover --outPSLWithName {HAL} CEW1 {out}/features_hal_cew1.bed {lf} {o}")
    seg = defaultdict(list)  # name -> [(target contig, tstart, tend, [(source start, end)...])]
    for l in open(o):
        f = l.rstrip("\n").split("\t")
        name, p = f[0], f[1:]
        sz = [int(x) for x in p[18].strip(",").split(",")]
        qs = [int(x) for x in p[19].strip(",").split(",")]
        ts = [int(x) for x in p[20].strip(",").split(",")]
        for n, a_, b_ in zip(sz, qs, ts):
            seg[name].append((p[13], b_, b_ + n, (a_, a_ + n)))
    for n, kind, c, lo, hi, st in feat:
        if st != "ok":
            rows.append([n, kind, lf, st, "", "", 0, "", "", "", "", ""])
            continue
        flen = hi - lo
        sg = sorted(seg.get(n, []))
        if not sg:
            rows.append([n, kind, lf, "unaligned", 0, 0, 0, "", "", "", "", ""])
            continue
        cl = []
        for ct, a_, b_, src in sg:
            if cl and cl[-1][0] == ct and a_ - cl[-1][2] <= CLUSTER_GAP:
                cl[-1][2] = max(cl[-1][2], b_)
                cl[-1][3] += b_ - a_
                cl[-1][4].append(src)
            else:
                cl.append([ct, a_, b_, b_ - a_, [src]])
        cl.sort(key=lambda x: -x[3])
        top = cl[0]
        ln = clen.get((lf, top[0]), 0)
        name_o = orig.get((lf, top[0]), top[0])
        to_end = min(top[1], ln - top[2]) if ln else ""
        if kind == "site":
            site0 = lo + FLANK
            left = sum(max(0, min(b_, site0) - max(a_, lo)) for a_, b_ in top[4]) / FLANK
            right = sum(max(0, min(b_, hi) - max(a_, site0)) for a_, b_ in top[4]) / FLANK
            inner, dist = (right, left) if end_of[n].endswith("-L") else (left, right)
            if len(cl) > 1 and cl[1][3] >= 0.5 * cl[0][3]:
                state = "multi_locus"
            elif inner >= 0.5 and dist >= 0.5:
                state = "both_sides"
            elif inner >= 0.5:
                state = "interior_only"
            elif dist >= 0.5:
                state = "distal_only"
            else:
                state = "fragment"
            side = f"{round(inner, 2)}\t{round(dist, 2)}"
        else:
            frac = top[3] / flen
            state = "multi_locus" if len(cl) > 1 and cl[1][3] >= 0.5 * cl[0][3] else ("placed" if frac >= 0.5 else "fragment")
            side = f"{round(frac, 3)}\t"
        rows.append([n, kind, lf, state + ("_small_contig" if 0 < ln < SMALL_CONTIG and state != "multi_locus" else ""), side.split("\t")[0],
                     side.split("\t")[1], len(cl), name_o, ln, top[1], top[2], to_end])
with open(f"{out}/lift_summary.tsv", "w") as fh:
    fh.write("feature\tkind\tleaf\tstate\tinterior_cov_or_unit_frac\tdistal_cov\tn_clusters\ttarget_contig\tcontig_len\tstart\tend\tdist_to_contig_end\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
with open(f"{out}/features_in_hal_cew1.tsv", "w") as fh:
    fh.write("feature\tkind\tcew1_hal_contig\tstart\tend\tstatus\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in feat)
print(len(rows), "feature x leaf rows")
