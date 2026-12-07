#!/usr/bin/env python3
"""Locate each canonical CEW1 CBM site in an isolate's own assembly, for the own-frame read check (#98 analysis 9b).

Why: at canonical ends the isolate's haplotype often differs from CEW1 next to the site (divergent or inserted
sequence between the motif and the retained flank), so ONT reads mapped to nxOscTipu1.2 stop or soft-clip short of
the motif and the CEW1-frame layers leave the cell empty. In the isolate's own assembly those reads align through.

Flank anchor: for each canonical site, the best MAPQ >= 20 hit of the retained-side 1.5 kb CEW1 flank (else the other
flank) in inputs/paf/<isolate>.paf is projected to the site boundary (as in cbm_isolate_sites.py). The isolate
sequence from BACK bp behind that boundary to REACH bp into the site is scanned on both strands for the 33-mer whose
retained side (motif positions 1-RET, the part a somatic assembly keeps up to the healed cut) best matches the CEW1
site: fewest mismatches there, then most of it on the contig (a window may run off the contig end), then fewest
mismatches over all 33, then nearest the boundary. With at most MAX_RET_MM retained-side mismatches it is the target
(`motif`, or `motif_partial` when it runs off the contig); otherwise the 33 bp next to the boundary are (`expected`),
or the contig end when fewer than 33 bp remain (`contig_end`). t_start/t_end may lie outside the contig for
motif_partial; mm counts mismatches over the bases on the contig.

Contig-end anchor: when the flank anchor gives no motif (no hit, or a hit on a paralogous copy of the flank, as for
I-L.1), the site is placed from the isolate's contig ends instead. `ends` writes the outer END_LEN bp of every contig;
the LSF script aligns them to nxOscTipu1.2 (minimap2 asm20) as ENDS_PAF. Every MAPQ >= 20 end hit on the site's CEW1
chromosome within MAX_END_DIST bp of the site is a candidate: the CEW1 site start is projected into the contig through
it, and the contig from REACH bp outside the nearer of the projection and the hit edge to REACH bp beyond the other
is scanned as above (N-padded off the contig end), with the motif strand set by the hit strand. The best
retained-side match over all candidates replaces the flank result if it is `motif` or `motif_partial` (flank_side
`end`, flank_mapq the end hit's MAPQ, boundary the projection).

Output (TSV, one row per site): site, contig, contig_len, flank_side, flank_mapq, boundary (1-based), strand
(isolate strand of the CEW1 motif strand), kind, t_start, t_end (1-based, inclusive), mm, score, kmer (motif strand),
win_lo, win_hi (1-based region for the reads).

Usage: cbm_own_frame.py ends GENOME_FA OUT_FA
       cbm_own_frame.py locate MEME VARIANT_TABLE PAF ENDS_PAF GENOME_FA OUT_TSV
"""
import csv
import re
import sys

import numpy as np

A = "ACGT"
RC = str.maketrans("ACGTN", "TGCAN")
W = 33
BACK = 200
REACH = 3000
RET = 17          # motif-strand positions 1-17: the retained side of the cut (telomere is added after ~17-18)
MAX_RET_MM = 3
MIN_RET = 8       # retained-side bases that must lie on the contig
MIN_MAPQ = 20
PAD_READS = 500
END_LEN = 50000   # contig-end anchor: outer bp of each contig aligned to nxOscTipu1.2
MAX_END_DIST = 20000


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


def fasta(p, keep=None):
    s, n, b = {}, None, []
    for l in open(p):
        if l[0] == ">":
            if n is not None and (keep is None or n in keep):
                s[n] = "".join(b).upper()
            n, b = l[1:].split()[0], []
        elif keep is None or n in keep:
            b.append(l.strip())
    if n is not None and (keep is None or n in keep):
        s[n] = "".join(b).upper()
    return s


def ends(fa_p, out_p):
    """Outer END_LEN bp of each contig, named `<contig>|<0-based offset>`."""
    with open(out_p, "w") as fh:
        for n, s in fasta(fa_p).items():
            fh.write(f">{n}|0\n{s[:END_LEN]}\n")
            if len(s) > END_LEN:
                fh.write(f">{n}|{len(s) - END_LEN}\n{s[-END_LEN:]}\n")


def paf_hits(path):
    hits = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        hits.setdefault(f[0], []).append(dict(qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5],
                                              tlen=int(f[6]), ts=int(f[7]), te=int(f[8]), mapq=int(f[11])))
    return hits


def project(h, side):
    """0-based isolate + strand coordinate of the site boundary next to this flank (cbm_isolate_sites.py)."""
    gapq = h["qlen"] - h["qe"] if side == "L" else h["qs"]
    if side == "L":
        return h["te"] + gapq if h["st"] == "+" else h["ts"] - gapq
    return h["ts"] - gapq if h["st"] == "+" else h["te"] + gapq


def scan(seq, clen, a, b, motif_iso_strand, site_seq, p):
    """Best retained-side 33-mer starting in seq[a-W:b+W] (N-padded off the contig): (key, 0-based start, kmer)."""
    # windows may run off the contig end (N): a somatic assembly can stop at the healed cut
    lo0, hi0 = a - W, b + W
    ext = "N" * max(0, -lo0) + seq[max(0, lo0):min(clen, hi0)] + "N" * max(0, hi0 - clen)
    best = None
    for i in range(len(ext) - W + 1):
        k = ext[i:i + W]
        k = k if motif_iso_strand == "+" else rc(k)
        ret = [(x, y) for x, y in zip(k[:RET], site_seq) if x != "N"]
        if len(ret) < MIN_RET:
            continue
        key = (sum(x != y for x, y in ret), -len(ret),
               sum(x != y for x, y in zip(k, site_seq) if x != "N"), abs(lo0 + i - p))
        if best is None or key < best[0]:
            best = (key, lo0 + i, k)
    return best


def end_candidates(ends_p, s):
    """Contig-end hits near the CEW1 site: (contig, mapq, projected 0-based site start, scan a, scan b, strand)."""
    chrom, p = s["end"].split("-")[0], int(s["start1"]) - 1
    out = []
    for l in open(ends_p):
        f = l.rstrip("\n").split("\t")
        if f[5] != chrom or int(f[11]) < MIN_MAPQ:
            continue
        ts, te = int(f[7]), int(f[8])
        if max(ts - p, p - te, 0) > MAX_END_DIST:
            continue
        contig, off = f[0].rsplit("|", 1)
        qs, qe = int(f[2]) + int(off), int(f[3]) + int(off)
        if f[4] == "+":
            proj = qs + (p - ts)
            edge = qs if p < ts else qe if p > te else proj
        else:
            proj = qe - (p - ts) - W
            edge = qe if p < ts else qs if p > te else proj
        strand = "+" if (s["strand"] == "+") == (f[4] == "+") else "-"
        out.append((contig, int(f[11]), proj, min(proj, edge) - REACH, max(proj, edge) + REACH, strand))
    return out


def locate(meme_p, sites_p, paf_p, ends_p, fa_p, out_p):
    lo = meme(meme_p)

    def score(k):
        return float(sum(lo[i, A.index(c)] for i, c in enumerate(k))) if set(k) <= set(A) else float("-inf")

    sites = [r for r in csv.DictReader((l for l in open(sites_p) if not l.startswith("#")), delimiter="\t")
             if r["canonical"] == "True"]
    hits = paf_hits(paf_p)
    anchors = {}
    for s in sites:
        ret = "R" if s["site"].split(".")[0].endswith("L") else "L"
        for side in (ret, "L" if ret == "R" else "R"):
            hs = [h for h in hits.get(f"{s['site']}|{side}", []) if h["mapq"] >= MIN_MAPQ]
            if hs:
                anchors[s["site"]] = (side, max(hs, key=lambda h: h["qe"] - h["qs"]))
                break
    G = fasta(fa_p)
    cols = ["site", "contig", "contig_len", "flank_side", "flank_mapq", "boundary", "strand", "kind", "t_start",
            "t_end", "mm", "score", "kmer", "win_lo", "win_hi"]
    with open(out_p, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in sites:
            row = None
            if s["site"] in anchors:
                side, h = anchors[s["site"]]
                seq, clen, p = G[h["t"]], h["tlen"], project(h, side)
                into = +1 if (side == "L") == (h["st"] == "+") else -1  # direction from the flank into the site
                a, b = (p - BACK, p + REACH) if into > 0 else (p - REACH, p + BACK)
                a, b = max(0, a), min(clen, b)
                strand = "+" if (s["strand"] == "+") == (h["st"] == "+") else "-"
                best = scan(seq, clen, a, b, strand, s["seq"], p)
                if best and best[0][0] <= MAX_RET_MM:
                    t0, k = best[1], best[2]
                    kind = "motif" if "N" not in k else "motif_partial"
                else:
                    t0 = p if into > 0 else p - W
                    kind = "expected" if 0 <= t0 and t0 + W <= clen else "contig_end"
                    t0 = min(max(0, t0), clen - W)
                    k = seq[t0:t0 + W]
                    k = k if strand == "+" else rc(k)
                row = [h["t"], clen, side, h["mapq"], p, strand, kind, t0, k, a, b]
            if row is None or row[6] not in ("motif", "motif_partial"):
                ebest = None
                for contig, mapq, p, a, b, strand in end_candidates(ends_p, s):
                    clen = len(G[contig])
                    a, b = max(0, a), min(clen, b)
                    best = scan(G[contig], clen, a, b, strand, s["seq"], p) if a < b else None
                    if best and best[0][0] <= MAX_RET_MM and (ebest is None or best[0] < ebest[0]):
                        kind = "motif" if "N" not in best[2] else "motif_partial"
                        ebest = (best[0], [contig, clen, "end", mapq, p, strand, kind, best[1], best[2], a, b])
                if ebest:
                    row = ebest[1]
            if row is None:
                continue
            contig, clen, side, mapq, p, strand, kind, t0, k, a, b = row
            m = sum(x != y for x, y in zip(k, s["seq"]) if x != "N")
            out = [s["site"], contig, clen, side, mapq, p + 1, strand, kind, t0 + 1, t0 + W, m,
                   round(score(k), 2), k, max(1, a + 1 - PAD_READS), min(clen, b + PAD_READS)]
            fh.write("\t".join(map(str, out)) + "\n")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "ends":
        ends(*sys.argv[2:])
    elif len(sys.argv) == 8 and sys.argv[1] == "locate":
        locate(*sys.argv[2:])
    else:
        sys.exit(__doc__)
