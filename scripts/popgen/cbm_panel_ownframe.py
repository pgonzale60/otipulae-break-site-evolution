#!/usr/bin/env python3
"""Own-frame placement of cbmdiscovery windows for the assembled isolates (#98 analysis 1). Runs on Farm22.

Usage: cbm_panel_ownframe.py QUERY_FA GENOMES_TSV MINIMAP2_CMD REF_FA OUT_TSV
For every sample whose isolate has an assembly (GENOMES_TSV: isolate, genome_fa), map its windows to that
assembly (relaxed settings), keep one placement per window, cut the assembly +-FLANK bp around it, map that
region to the CEW1 reference and lift the window to CEW1 coordinates through the CIGAR. The region carries
the retained flank, which stays alignable when the window's own sequence is divergent from CEW1.
A window with no overlapping alignment is lifted at the nearest alignment edge within MAXGAP bp (status lifted_edge).
MINIMAP2_CMD is the full command prefix (e.g. "singularity exec -B /lustre SIF minimap2").
"""
import csv
import os
import re
import subprocess
import sys
import tempfile

qfa, gtsv, mm, ref, out = sys.argv[1:6]
FLANK = 2000
MAXGAP = 300
genomes = {r["isolate"]: r["genome_fa"] for r in csv.DictReader(open(gtsv), delimiter="\t")}


def read_fa(path):
    d, n, b = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if n:
                d[n] = "".join(b)
            n, b = line[1:].split()[0], []
        else:
            b.append(line.strip())
    if n:
        d[n] = "".join(b)
    return d


def run(args):
    return subprocess.run(mm.split() + args, capture_output=True, text=True, check=True).stdout


def best_aln(lines):
    """Alignments per query -> (best, n_top): top = matches >= 0.8 x best and identity >= best - 0.02."""
    by = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        by.setdefault(f[0], []).append(f)
    res = {}
    for q, v in by.items():
        best = max(v, key=lambda f: int(f[9]))
        bi = int(best[9]) / int(best[10])
        top = [f for f in v if int(f[9]) >= 0.8 * int(best[9]) and int(f[9]) / int(f[10]) >= bi - 0.02]
        res[q] = (best, len(top))
    return res


def lift(aln, qpos):
    """Target coordinate of query coordinate qpos (forward strand of the query) through the CIGAR of one paf row."""
    cg = next(t[5:] for t in aln[12:] if t.startswith("cg:Z:"))
    strand = aln[4]
    qs, qe, ts = int(aln[2]), int(aln[3]), int(aln[7])
    q = qs if strand == "+" else qe
    t = ts
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cg):
        n = int(n)
        if op in "M=X":
            lo, hi = (q, q + n) if strand == "+" else (q - n, q)
            if lo <= qpos < hi or (strand == "-" and lo < qpos <= hi):
                off = qpos - q if strand == "+" else q - qpos
                return t + off
            q, t = (q + n, t + n) if strand == "+" else (q - n, t + n)
        elif op == "I":
            q = q + n if strand == "+" else q - n
        elif op in "DN":
            t += n
    return None


queries = read_fa(qfa)
rows = []
with tempfile.TemporaryDirectory() as tmp:
    for iso, gfa in genomes.items():
        qs = {k: v for k, v in queries.items() if k.split("_")[0] == iso or k.split("|")[0].split("_")[0] == iso}
        if not qs or iso == "CEW1":
            continue
        qpath = f"{tmp}/q.fa"
        with open(qpath, "w") as o:
            for k, v in qs.items():
                o.write(f">{k}\n{v}\n")
        own = best_aln(run(["-x", "sr", "--secondary=yes", "-k", "11", "-w", "4", "-m", "20", "-s", "20", "-N", "50", "-c", "-t", "4", gfa, qpath]).splitlines())
        genome = read_fa(gfa)
        regions = {}
        for q, (a, ntop) in own.items():
            if ntop > 1:
                rows.append([q, iso, "multi_copy_own", "", "", "", "", "", "", "", ""])
                continue
            c, ts, te = a[5], int(a[7]), int(a[8])
            r0 = max(0, ts - FLANK)
            r1 = min(len(genome[c]), te + FLANK)
            regions[q] = (c, ts, te, r0, r1, int(a[9]) / int(a[10]), a[4])
        with open(f"{tmp}/r.fa", "w") as o:
            for q, (c, ts, te, r0, r1, ident, st) in regions.items():
                o.write(f">{q}\n{genome[c][r0:r1]}\n")
        lifted = {}
        for line in run(["-x", "asm10", "-c", "--secondary=no", "-t", "4", ref, f"{tmp}/r.fa"]).splitlines():
            f = line.split("\t")
            lifted.setdefault(f[0], []).append(f)
        for q, (c, ts, te, r0, r1, ident, st) in regions.items():
            hits = sorted(lifted.get(q, []), key=lambda f: -int(f[9]))
            # keep the alignment that spans the window's query offsets
            w0, w1 = ts - r0, te - r0
            pick = next((f for f in hits if int(f[2]) <= w0 + 20 and int(f[3]) >= w1 - 20), None)
            if pick is None:
                pick = next((f for f in hits if int(f[2]) < w1 and int(f[3]) > w0), None)
            status = "lifted"
            if pick is None:
                # no alignment overlaps the window: homology ends before it. Use the nearest alignment edge
                # (the break is where homology ends) if it lies within MAXGAP bp of the window.
                gap = lambda f: max(int(f[2]) - w1, w0 - int(f[3]), 0)
                near = sorted(hits, key=gap)
                if near and gap(near[0]) <= MAXGAP:
                    pick, status = near[0], "lifted_edge"
            if pick is None:
                rows.append([q, iso, "own_unlifted", c, ts, te, round(ident, 3), "", "", "", ""])
                continue
            t0 = lift(pick, min(max(w0, int(pick[2])), int(pick[3]) - 1))
            t1 = lift(pick, min(max(w1 - 1, int(pick[2])), int(pick[3]) - 1))
            if t0 is None or t1 is None:
                rows.append([q, iso, "own_unlifted", c, ts, te, round(ident, 3), "", "", "", ""])
                continue
            rows.append([q, iso, status, c, ts, te, round(ident, 3), pick[5], min(t0, t1), max(t0, t1), round(int(pick[9]) / int(pick[10]), 3)])
with open(out, "w") as o:
    o.write("query\tisolate\town_status\town_contig\town_start\town_end\town_identity\tcew1_contig\tcew1_start\tcew1_end\tregion_identity\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
print(len(rows), "own-frame rows")
