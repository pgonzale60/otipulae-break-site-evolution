#!/usr/bin/env python3
"""Assemble the non-CEW1 sequence beyond a chromosome-end junction and scan it with the CBM PWM (#98 analysis 9b).

cbm_end_junction.py finds, for a site no layer places, the junction where an isolate's reads leave CEW1 sequence
with an outer soft clip. This module collects those reads, and scans the assembly of them (Flye, in
cbm_clip_assembly.lsf.sh) and the reads themselves for CBMs.

  names ENDS_TSV OUT_TXT      SAM on stdin (primary and supplementary alignments around the site). Writes the
                              names of reads whose outer clip (soft or hard, >= MIN_CLIP bp; left clip for an -L
                              end, right for -R) starts within CLUSTER bp of the junction with the most reads,
                              longest clip first (the racon backbone when Flye assembles nothing).
  fetch NAMES_TXT OUT_FA FQ.. writes those reads from the isolate's ONT fastq files.
  scan MEME VARIANT_TABLE SITE SEQS_FA PAF OUT_TSV
                              per sequence (contig or read): telomere tracts (>= 3 tandem TTAGGC/GCCTAA units
                              starting within END_BP of an end), the sequence's alignment to the site's chromosome
                              near the site (PAF, minimap2 asm20 to nxOscTipu1.2; /dev/null for reads), and PWM
                              hits. Rows:
                                contig   length, telomere tract per end (length; inner boundary, 1-based), the
                                         longest alignment to the site's chromosome within NEAR bp of the site
                                hit      every 33-mer at or above the weakest CEW1 site's score, either strand
                                telo     per telomere tract, two rows, one per half of the motif that a healed cut
                                         keeps: the k-mer scoring highest under the PWM rows of that half, read on
                                         the strand that puts the cut side next to the telomere, from OVERLAP bp
                                         inside the tract to TELO_WIN bp inward. Half 1-17: the canonical CEW1
                                         orientation (telomere after ~17). Half 18-33: a site in the opposite
                                         orientation to its chromosome end, e.g. FAM10 at V-L.2/V-L.4/IV-L.3, whose
                                         kept side is positions 18-33 (telomere before ~18).
                              Rows give the distance from the nearest telomere tract inner boundary (telo rows:
                              from the k-mer's telomere-side end, negative inside the tract) and the CEW1 sites
                              (variant table, any; ties comma-joined) the k-mer matches best: on the kept half for
                              telo rows (half_mm), on positions 1-17 and all 33 for hit rows (half_mm, mm). For telo
                              rows mm is the mismatches to telomere repeat in its closest frame: half 18-33 of
                              several families (FAM09 most) is itself telomere-like, so a telomere run alone can
                              match it. The header gives the weakest CEW1 site score and, per half, the weakest
                              canonical site's score there.
  tally ISO SCAN_TSV          header and one line per read scan: reads, reads with a telomere tract, and per motif
                              family (tied families comma-joined; entries ;-separated; per tract the half with fewer
                              mismatches, then the higher score) the reads whose telomere tract
                              boundary is within MAX_OFF bp of a kept half with <= MAX_MM mismatches and fewer than to
                              telomere repeat (healed_1_17, healed_18_33), and the reads carrying an intact site with
                              <= MAX_MM mismatches.

Usage: cbm_clip_assembly.py names ENDS_TSV OUT_TXT < SAM
       cbm_clip_assembly.py fetch NAMES_TXT OUT_FA FQ [FQ ...]
       cbm_clip_assembly.py scan MEME VARIANT_TABLE SITE SEQS_FA PAF OUT_TSV
       cbm_clip_assembly.py tally ISO SCAN_TSV
"""
import csv
import gzip
import re
import sys
from collections import Counter

import numpy as np

from cbm_own_frame import A, RET, W, fasta, meme, rc

MIN_CLIP = 100
CLUSTER = 20
END_BP = 200
TELO_WIN = 300
OVERLAP = 6
NEAR = 100000
MAX_MM = 3
MAX_OFF = 10
TELO = re.compile(r"(?:TTAGGC|GCCTAA){3,}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
GAP = 20
HALVES = {"1-17": (0, RET), "18-33": (RET, W)}
COLS = ["contig", "kind", "pos", "strand", "score", "kmer", "telo_dist", "best_site", "family", "half_mm", "mm",
        "note"]
TALLY = ["isolate", "reads", "telo_reads", "healed_1_17", "healed_18_33", "intact"]
CODE = np.full(256, -1, dtype=np.int64)
for _i, _c in enumerate(A):
    CODE[ord(_c)] = _i


def names(ends_p, out_p):
    rows = [r for r in csv.DictReader(open(ends_p), delimiter="\t") if r["kind"] == "junction"]
    j = max(rows, key=lambda r: int(r["n_reads"]))
    end, pos = j["site"].split(".")[0][-1], int(j["pos"])
    keep = {}
    for line in sys.stdin:
        f = line.split("\t", 6)
        if int(f[1]) & 0x104:
            continue
        ops = [(int(n), op) for n, op in CIG.findall(f[5])]
        if end == "L":
            clip, junction = ops[0], int(f[3])
        else:
            clip, junction = ops[-1], int(f[3]) - 1 + sum(n for n, op in ops if op in "MDN=X")
        if clip[1] in "SH" and clip[0] >= MIN_CLIP and abs(junction - pos) <= CLUSTER:
            keep[f[0]] = max(keep.get(f[0], 0), clip[0])
    with open(out_p, "w") as fh:
        fh.writelines(n + "\n" for n in sorted(keep, key=lambda n: (-keep[n], n)))


def fetch(names_p, out_p, fqs):
    want = {l.strip() for l in open(names_p) if l.strip()}
    with open(out_p, "w") as out:
        for fq in fqs:
            with gzip.open(fq, "rt") as fh:
                for head in fh:
                    seq = next(fh)
                    next(fh)
                    next(fh)
                    n = head[1:].split()[0]
                    if n in want:
                        out.write(f">{n}\n{seq}")


def telomeres(s):
    """{'start'|'end': (tract length, inner boundary 0-based)} for tracts reaching within END_BP of a contig end.

    Telomere runs separated by <= GAP bp (read errors left in the assembly) count as one tract."""
    runs = []
    for m in TELO.finditer(s):
        if runs and m.start() - runs[-1][1] <= GAP:
            runs[-1][1] = m.end()
        else:
            runs.append([m.start(), m.end()])
    out = {}
    if runs and runs[0][0] <= END_BP:
        out["start"] = (runs[0][1], runs[0][1])
    if runs and len(s) - runs[-1][1] <= END_BP:
        out["end"] = (len(s) - runs[-1][0], runs[-1][0])
    return out


def pwm_scores(s, rows):
    """Scores of every window of len(rows) on the + strand of s (k = s[i:i+L]); -inf where a base is not ACGT."""
    x = CODE[np.frombuffer(s.encode(), dtype=np.uint8)]
    L, n = len(rows), len(s) - len(rows) + 1
    if n <= 0:
        return np.empty(0)
    out = np.zeros(n)
    bad = np.zeros(n, dtype=bool)
    for j in range(L):
        xj = x[j:j + n]
        bad |= xj < 0
        out += rows[j][np.where(xj < 0, 0, xj)]
    out[bad] = -np.inf
    return out


def scan(meme_p, sites_p, site, fa_p, paf_p, out_p):
    lo = meme(meme_p)
    sites = [r for r in csv.DictReader((l for l in open(sites_p) if not l.startswith("#")), delimiter="\t")]
    floor = min(float(r["score"]) for r in sites)
    canon = [r for r in sites if r["canonical"] == "True"]
    s0 = next(r for r in sites if r["site"] == site)
    chrom, p0 = s0["end"].split("-")[0], int(s0["start1"])

    def score(k, a=0):
        return float(sum(lo[a + i, A.index(c)] for i, c in enumerate(k)))

    half_floor = {h: min(score(r["seq"][a:b], a) for r in canon) for h, (a, b) in HALVES.items()}

    def best(k, a, b):
        """Sites (comma list, all tied), their families, and mismatches for the CEW1 sites whose positions a+1..b
        the k-mer (motif strand) matches best; the first tied site's row last."""
        mm = {r["site"]: mismatches(k, r["seq"][a:b]) for r in sites}
        top = [r for r in sites if mm[r["site"]] == min(mm.values())]
        return (",".join(r["site"] for r in top), ",".join(sorted({r["family"] for r in top})), mm[top[0]["site"]],
                top[0])

    aln = {}
    for l in open(paf_p):
        f = l.rstrip("\n").split("\t")
        if f[5] == chrom and (abs(int(f[7]) - p0) <= NEAR or abs(int(f[8]) - p0) <= NEAR):
            if f[0] not in aln or int(f[3]) - int(f[2]) > aln[f[0]][0]:
                aln[f[0]] = (int(f[3]) - int(f[2]), f"{f[0]}:{int(f[2]) + 1}-{f[3]}{f[4]}{f[5]}:{int(f[7]) + 1}-{f[8]}"
                                                    f" mapq{f[11]}")
    rows = []
    for name, s in fasta(fa_p).items():
        tel = telomeres(s)
        bounds = [b for _, b in tel.values()]
        tel_txt = ";".join(f"{e}:{n}bp@{b + 1}" for e, (n, b) in sorted(tel.items())) or "none"
        rows.append([name, "contig", len(s), ".", ".", ".", ".", ".", ".", ".", ".",
                     f"telomere {tel_txt}; {aln[name][1] if name in aln else 'no alignment near ' + site}"])
        fwd, rev, hits = pwm_scores(s, lo), pwm_scores(rc(s), lo), []
        for i in np.flatnonzero(fwd >= floor):
            hits.append((int(i), "+", float(fwd[i])))
        for j in np.flatnonzero(rev >= floor):
            hits.append((len(s) - W - int(j), "-", float(rev[j])))
        for i, st, sc in sorted(hits):
            k = s[i:i + W] if st == "+" else rc(s[i:i + W])
            dist = min((i - b if i >= b else b - (i + W) for b in bounds), default=".")
            names_, fams, mm, r = best(k, 0, W)
            rows.append([name, "hit", i + 1, st, round(sc, 2), k, dist, names_, fams,
                         mismatches(k[:RET], r["seq"][:RET]), mm, ""])
        for e, (_, b) in sorted(tel.items()):
            for h, (a, z) in HALVES.items():
                L = z - a
                # the motif strand runs away from the telomere for 18-33 at a start tract and 1-17 at an end tract
                st = "+" if (e == "start") == (h == "18-33") else "-"
                lo_i = max(0, b - OVERLAP) if e == "start" else max(0, b - TELO_WIN)
                hi_i = min(len(s), b + TELO_WIN) if e == "start" else min(len(s), b + OVERLAP)
                seg = s[lo_i:hi_i]
                sc = pwm_scores(seg if st == "+" else rc(seg), lo[a:z])
                if not len(sc) or not np.isfinite(sc.max()):
                    continue
                j = int(np.argmax(sc))
                i = lo_i + j if st == "+" else lo_i + len(seg) - L - j
                k = s[i:i + L] if st == "+" else rc(s[i:i + L])
                off = i - b if e == "start" else b - (i + L)
                names_, fams, mm, _ = best(k, a, z)
                rows.append([name, "telo", i + 1, st, round(float(sc[j]), 2), k, off, names_, fams, mm,
                             telomere_mm(k), f"{e} tract; kept half {h}"])
    with open(out_p, "w") as fh:
        fh.write(f"# weakest CEW1 site score {floor}; weakest canonical site per half "
                 f"{ {h: round(v, 2) for h, v in half_floor.items()} }; kinds: {dict(Counter(r[1] for r in rows))}\n")
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def mismatches(x, y):
    return sum(a != b for a, b in zip(x, y))


def telomere_mm(k):
    return min(mismatches(k, (u * (len(k) // 6 + 2))[f:f + len(k)]) for u in ("TTAGGC", "GCCTAA") for f in range(6))


def read_scan(scan_p):
    return list(csv.DictReader((l for l in open(scan_p) if not l.startswith("#")), delimiter="\t"))


def healed_calls(rows):
    """Telo rows called as a healed join: per tract the half with fewer mismatches, then the higher PWM score (the
    two halves can read the same junction: a FAM10 18-33 join also matches I-L.1 1-17 at 3 mismatches on the other
    strand), kept if within MAX_OFF bp of the tract boundary with <= MAX_MM mismatches and fewer than to telomere."""
    tracts = {}
    for r in rows:
        if r["kind"] == "telo":
            key = (r["contig"], r["note"].split(";")[0])
            if key not in tracts or (int(r["half_mm"]), -float(r["score"])) < \
                    (int(tracts[key]["half_mm"]), -float(tracts[key]["score"])):
                tracts[key] = r
    return [r for r in tracts.values() if abs(int(r["telo_dist"])) <= MAX_OFF and int(r["half_mm"]) <= MAX_MM
            and int(r["half_mm"]) < int(r["mm"])]


def tally(iso, scan_p):
    rows = read_scan(scan_p)
    reads = {r["contig"] for r in rows if r["kind"] == "contig"}
    telo = {r["contig"] for r in rows if r["kind"] == "contig" and not r["note"].startswith("telomere none")}

    def per_family(pick):
        fam = Counter()
        for read in {(r["contig"], r["family"]) for r in rows if pick(r)}:
            fam[read[1]] += 1
        return ";".join(f"{f}:{n}" for f, n in sorted(fam.items())) or "0"

    chosen = {id(r) for r in healed_calls(rows)}

    def healed(h):
        return lambda r: id(r) in chosen and r["note"].endswith(h)

    print("\t".join(TALLY))
    out = [iso, len(reads), len(telo), per_family(healed("1-17")), per_family(healed("18-33")),
           per_family(lambda r: r["kind"] == "hit" and int(r["mm"]) <= MAX_MM)]
    print("\t".join(map(str, out)))


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == "names":
        names(*a[1:])
    elif len(a) >= 4 and a[0] == "fetch":
        fetch(a[1], a[2], a[3:])
    elif len(a) == 7 and a[0] == "scan":
        scan(*a[1:])
    elif len(a) == 3 and a[0] == "tally":
        tally(*a[1:])
    else:
        sys.exit(__doc__)
