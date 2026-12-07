#!/usr/bin/env python3
"""Per-isolate alleles of the 25 CEW1 CBM sites (Hamilton et al. 2016 Fig. 4 analogue, #98).

For each CEW1 site (33-mer on nxOscTipu1.2, motif strand), the 1.5 kb reference flanks on either side were
mapped to each isolate assembly (minimap2 PAF, given). The site is projected through the best hit of each
flank. With both flanks on one contig in a consistent orientation, the isolate segment between them (+-20 bp)
is scanned on the CEW1 motif strand with the 1.2 PWM and the best 33-mer is reported. With one flank only,
the scan runs over 80 bp beyond that flank, or the site is called contig_end if the contig stops first.

Usage: cbm_isolate_sites.py MEME CEW1_FA SITES_TSV GENOMES_TSV PAF_DIR THRESHOLD OUT_TSV
SITES_TSV: variant_table.tsv (site, end, canonical, family, strand, start1, score, seq, subs; '#' lines skipped)
"""
import csv
import re
import sys

import numpy as np

A = "ACGT"
RC = str.maketrans("ACGTN", "TGCAN")
FLANK = 1500
PAD = 20
REACH = 80


def rc(s):
    return s.translate(RC)[::-1]


def meme(p):
    L = open(p).read().splitlines()
    for i, l in enumerate(L):
        if l.startswith("Background letter"):
            f = L[i + 1].split()
            bg = np.array([float(f[f.index(a) + 1]) for a in A])
        if l.startswith("letter-probability"):
            n = float(re.search(r"nsites=\s*(\S+)", l).group(1))
            w = int(re.search(r"w=\s*(\d+)", l).group(1))
            P = np.array([list(map(float, L[j].split())) for j in range(i + 1, i + 1 + w)])
            break
    P = (P * n + 0.1 * bg) / (n + 0.1)
    return np.log2(P / bg)


def fasta(p):
    s, n, b = {}, None, []
    for l in open(p):
        if l[0] == ">":
            if n:
                s[n] = "".join(b).upper()
            n, b = l[1:].split()[0], []
        else:
            b.append(l.strip())
    s[n] = "".join(b).upper()
    return s


LO = meme(sys.argv[1])
W = len(LO)


def score(k):
    return sum(LO[i, A.index(c)] for i, c in enumerate(k)) if len(k) == W and set(k) <= set(A) else float("-inf")


def best_window(seg):
    best = (float("-inf"), -1, "")
    for i in range(len(seg) - W + 1):
        v = score(seg[i:i + W])
        if v > best[0]:
            best = (v, i, seg[i:i + W])
    return best


def paf_hits(path):
    hits = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        tags = dict(t.split(":", 2)[::2] for t in f[12:])
        h = dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5], tlen=int(f[6]),
                 ts=int(f[7]), te=int(f[8]), mapq=int(f[11]), AS=int(tags.get("AS", 0)), nm=int(tags.get("NM", 0)),
                 alen=int(f[10]))
        hits.setdefault(f[0], []).append(h)
    for q in hits:
        hits[q].sort(key=lambda h: -h["AS"])
    return hits


def project(h, side):
    """Isolate coordinate (0-based, on the isolate + strand) of the site boundary next to this flank,
    and the isolate strand of the reference + strand."""
    gapq = h["qlen"] - h["qe"] if side == "L" else h["qs"]   # unaligned flank bases next to the site
    if side == "L":
        return (h["te"] + gapq if h["st"] == "+" else h["ts"] - gapq), h["st"]
    return (h["ts"] - gapq if h["st"] == "+" else h["te"] + gapq), h["st"]


def main(meme_p, cew1_fa, sites_p, genomes_p, paf_dir, thr, out_p):
    thr = float(thr)
    sites = [r for r in csv.DictReader((l for l in open(sites_p) if not l.startswith("#")), delimiter="\t")]
    genomes = list(csv.DictReader(open(genomes_p), delimiter="\t"))
    cols = ["isolate", "site", "end", "canonical", "family", "status", "contig", "pos1", "iso_strand", "seg_len",
            "mapq_L", "mapq_R", "ident_L", "ident_R", "ambig_L", "ambig_R", "allele", "score", "ge_thr",
            "mm_vs_cew1", "subs_vs_cew1"]
    out = open(out_p, "w")
    out.write("\t".join(cols) + "\n")
    for g in genomes:
        iso = g["isolate"]
        if iso == "CEW1":
            for s in sites:
                out.write("\t".join(map(str, [iso, s["site"], s["end"], s["canonical"], s["family"], "reference", "",
                                              s["start1"], s["strand"], W, "", "", "", "", "", "", s["seq"],
                                              s["score"], float(s["score"]) >= thr, 0, ""])) + "\n")
            continue
        G = fasta(g["genome_fa"])
        hits = paf_hits(f"{paf_dir}/{iso}.paf")
        for s in sites:
            ref = s["seq"]
            rec = dict(isolate=iso, site=s["site"], end=s["end"], canonical=s["canonical"], family=s["family"])
            fl = {}
            for side in "LR":
                hs = hits.get(f"{s['site']}|{side}", [])
                if hs:
                    h = hs[0]
                    fl[side] = h
                    rec[f"mapq_{side}"] = h["mapq"]
                    rec[f"ident_{side}"] = round(1 - h["nm"] / h["alen"], 3)
                    rec[f"ambig_{side}"] = len(hs) > 1 and hs[1]["AS"] >= 0.95 * h["AS"]
            seg, status = None, "no_flank"
            if "L" in fl and "R" in fl and fl["L"]["t"] == fl["R"]["t"] and fl["L"]["st"] == fl["R"]["st"]:
                pL, st = project(fl["L"], "L")
                pR, _ = project(fl["R"], "R")
                span = (pR - pL) if st == "+" else (pL - pR)
                if -PAD <= span <= 300 + W:
                    a, b = sorted((pL, pR))
                    a, b = max(0, a - PAD), b + PAD
                    seg = G[fl["L"]["t"]][a:b]
                    seg = seg if st == "+" else rc(seg)
                    status, contig, pos, rec["seg_len"] = "both_flanks", fl["L"]["t"], a, span
                else:
                    status = "flanks_discordant"
            if seg is None and status != "flanks_discordant" and fl:
                side = "L" if "L" in fl else "R"
                h = fl[side]
                p, st = project(h, side)
                contig, clen = h["t"], h["tlen"]
                # direction (on the isolate + strand) from the flank into the site
                into = +1 if (side == "L") == (st == "+") else -1
                a, b = (p - PAD, p + REACH) if into > 0 else (p - REACH, p + PAD)
                a, b = max(0, a), min(clen, b)
                avail = (clen - p) if into > 0 else p
                if avail < W:
                    status = f"contig_end_{side}only"
                    rec["seg_len"] = avail
                else:
                    seg = G[contig][a:b]
                    seg = seg if st == "+" else rc(seg)
                    status, pos = f"{side}_flank_only", a
            rec["status"] = status
            if seg is not None:
                motif_seg = seg if s["strand"] == "+" else rc(seg)
                v, i, k = best_window(motif_seg)
                rec.update(contig=contig, pos1=pos + 1, iso_strand=st, allele=k, score=round(v, 2), ge_thr=v >= thr)
                if len(k) == W:
                    subs = [f"{j + 1}{ref[j]}>{c}" for j, c in enumerate(k) if c != ref[j]]
                    rec.update(mm_vs_cew1=len(subs), subs_vs_cew1=",".join(subs))
            out.write("\t".join(str(rec.get(c, "")) for c in cols) + "\n")
    out.close()


if __name__ == "__main__":
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    main(*sys.argv[1:])
