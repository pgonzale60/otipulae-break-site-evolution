#!/usr/bin/env python3
"""Junction homeology and junction-position tests for copied chromosome-end blocks (I-L, III-L, FAM10 units).

Questions
  1. Junction position: where does the recipient chromosome sequence stop, relative to the
     CEW1 somatic healing position of the resident break site (I-L.1, III-L.1)?
  2. Homeology: is there shared sequence at the switch between recipient and donor
     (exact microhomology, and parental homeology over +-150 bp scored against random genomic windows)?
  3. Relocated FAM10 blocks: what bounds them? Donor homology is extended past the minimap2 inner edge
     by local alignment to CEW1; its end is compared with the nearest CEW1 interstitial telomeric repeat
     (ITS, (GCCTAA)>=2). The carrier sequence beyond the end of donor homology is clustered across blocks
     (distinct flanks = distinct junction contexts) and placed by BLAST.

Subcommands
  run OUTDIR      all tests; writes junctions.tsv, junction_alignments.txt, fam10_block_edges.tsv
Inputs (OUTDIR/inputs; see MANIFEST.yaml)
  nxOscTipu1.2.primary.fa (+ blast db), clip/<isolate>/I-L.1.clip_contigs.fa,
  fam10_block_windows.fa.gz (scripts/popgen/junction_homeology_fetch.py on Farm22)
  ../iiil/inputs/extract/<isolate>.iiil_end.fa.gz
Requires blastn, minimap2, biopython, pandas, numpy, regex.
Coordinates: nxOscTipu1.2, 1-based. Carrier sequences are oriented telomere-left (outward = left).
"""
import gzip
import os
import random
import subprocess
import sys

import numpy as np
import pandas as pd
import regex
from Bio import Align, SeqIO

HERE = os.path.dirname(os.path.abspath(__file__))
BMO = os.path.join(HERE, "..", "..", "results", "UNFROZEN", "popgen", "break_motif_origin")
COMP = str.maketrans("ACGTN", "TGCAN")
COLS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore".split()
# CEW1 somatic healing positions (modal healed-read position, site_usage_matrix/junctions_raw.tsv)
HEAL = {"I": 27184, "III": 16298}
K = 150  # half-width of parental homeology windows
N_NULL = 400

ALIGNER = Align.PairwiseAligner()
ALIGNER.mode = "local"
ALIGNER.match_score, ALIGNER.mismatch_score = 2, -3
ALIGNER.open_gap_score, ALIGNER.extend_gap_score = -5, -2


def rc(s):
    return s.translate(COMP)[::-1]


class Ctx:
    def __init__(self, outdir):
        self.out = outdir
        self.inp = os.path.join(outdir, "inputs")
        self.work = os.path.join(outdir, "work")
        os.makedirs(self.work, exist_ok=True)
        self.refpath = os.path.join(self.inp, "nxOscTipu1.2.primary.fa")
        self.ref = {r.id: str(r.seq).upper() for r in SeqIO.parse(self.refpath, "fasta")}
        if not os.path.exists(self.refpath + ".ndb"):
            subprocess.run(["makeblastdb", "-in", self.refpath, "-dbtype", "nucl"], check=True, capture_output=True)
        s = pd.read_csv(os.path.join(BMO, "site_ids", "site_ids.tsv"), sep="\t").drop_duplicates("site_id")
        self.sites = [(r.contig, int(r["pos_nxOscTipu1.2"]), r.site_id) for _, r in s.iterrows()]

    def blast(self, q, subject=None, ws=11, ev=1e-3):
        qf = os.path.join(self.work, "q.fa")
        open(qf, "w").write(">q\n" + q + "\n")
        cmd = ["blastn", "-query", qf, "-outfmt", "6 " + " ".join(COLS), "-word_size", str(ws), "-evalue", str(ev),
               "-dust", "no", "-max_target_seqs", "50", "-max_hsps", "50"]
        if subject is None:
            cmd += ["-db", self.refpath]
        else:
            sf = os.path.join(self.work, "s.fa")
            open(sf, "w").write(">s\n" + subject + "\n")
            cmd += ["-subject", sf]
        out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
        df = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l], columns=COLS)
        for c in COLS[2:]:
            df[c] = pd.to_numeric(df[c])
        return df

    def oriented(self, chrom, start0, end0, strand):
        s = self.ref[chrom][max(0, start0):end0]
        return s if strand == "+" else rc(s)

    def nearest_site(self, chrom, pos):
        d = [(abs(pos - p), sid) for c, p, sid in self.sites if c == chrom]
        return min(d) if d else (None, None)


# --------------------------------------------------------------------------- carriers
def load_carriers(ctx):
    seqs = {}
    clip_strand = {"CEZ-047": "+", "CEZ-138": "-", "CEZ-156": "-", "CEZ-263": "-",
                   "DF5062": "-", "DF5103": "-", "DF5111": "-", "DF5123": "-"}
    for iso, st in clip_strand.items():
        s = str(next(SeqIO.parse(os.path.join(ctx.inp, "clip", iso, "I-L.1.clip_contigs.fa"), "fasta")).seq).upper()
        seqs[iso] = s if st == "+" else rc(s)
    ext = os.path.join(BMO, "relocation_tests", "iiil", "inputs", "extract")
    for iso in ["CEZ-107", "DF5062", "DF5111"]:
        with gzip.open(os.path.join(ext, f"{iso}.iiil_end.fa.gz"), "rt") as fh:
            seqs[iso + "_III"] = str(next(SeqIO.parse(fh, "fasta")).seq).upper()
    return seqs


# Junction specifications. side: 'inner' = recipient lies inward (right) of the junction.
# rec: recipient chromosome and the CEW1 coordinate of the recipient base at the switch.
# donor: (chrom, coordinate of the donor base adjacent to the switch, strand of the donor copy in carrier orientation).
# rec_allele: None = CEW1; 'nonCEW1_IL' = CEW1 I:...27253 + 20-bp linker + I:32199... (allele of every non-CEW1 assembly).
JUNCTIONS = [
    # name, carrier, arrangement, side, rec_chrom, rec_pos, donor_chrom, donor_pos, donor_strand, rec_allele, note
    ("CEZ-047 I-L", "CEZ-047", "I-L FAM10 (CEZ type)", "inner", "I", 27196, "IV", 7414621, "+", None, "donor is a ~160-bp dispersed repeat (>=6 copies at >=96%)"),
    ("CEZ-138 I-L", "CEZ-138", "I-L FAM10 (CEZ type)", "inner", "I", 27196, "IV", 7414621, "+", None, "as CEZ-047"),
    ("CEZ-156 I-L", "CEZ-156", "I-L FAM10 (CEZ type)", "inner", "I", 27196, "IV", 7414621, "+", None, "as CEZ-047"),
    ("CEZ-263 I-L", "CEZ-263", "I-L FAM10 (CEZ type)", "inner", "I", 27196, "IV", 7414621, "+", None, "as CEZ-047"),
    ("DF5062 I-L", "DF5062", "I-L FAM10 (DF5062)", "inner", "I", 27317, "V", 8237614, "+", None, "donor block V:8,235,454-8,237,614 internal"),
    ("DF5103 I-L", "DF5103", "I-L FAM10 (DF5103)", "inner", "I", 27927, "IV", 28148, "+", None, "donor = IV-L.3-type FAM10 unit IV:26,256-28,148 ending in its ITS"),
    ("DF5111 I-L inner", "DF5111", "I-L FAM10 (SML insert)", "inner", "I", 27246, "X", 11142099, "-", "nonCEW1_IL", "donor X internal (180 kb from X-R)"),
    ("DF5123 I-L inner", "DF5123", "I-L FAM10 (SML insert)", "inner", "I", 27246, "X", 11142099, "-", "nonCEW1_IL", "as DF5111"),
    ("DF5111 I-L outer", "DF5111", "I-L FAM10 (SML insert)", "outer", "I", 27015, "X", 11145964, "-", None, "outer side of the 2.35-kb insert"),
    ("DF5123 I-L outer", "DF5123", "I-L FAM10 (SML insert)", "outer", "I", 27015, "X", 11145964, "-", None, "as DF5111"),
    ("CEZ-107 III-L", "CEZ-107_III", "III-L A (FAM10)", "inner", "III", 16943, "V", 1301506, "-", None, "donor ~200-bp repeat (>=2 copies)"),
    ("DF5062 III-L", "DF5062_III", "III-L B (FAM03)", "inner", "III", 18611, "III", 212584, "-", None, "weak donor hit (81%)"),
    ("DF5111 III-L", "DF5111_III", "III-L C (FAM03)", "inner", "III", 19366, "III", 21159, "+", None, "donor = III 1.8 kb inward, same orientation (local duplication)"),
]
LINKER = "TTCAAAAGTCAAGGAAGCGA"
# Carrier search ranges where the recipient anchor also matches elsewhere in the carrier.
# DF5103: I:27,927-27,994 also lies in an I-L internal repeat (I:31,368-31,435) present at carrier ~5,860.
SEARCH = {"DF5103 I-L": (2000, 3600)}


def recipient_allele(ctx, chrom, pos, allele):
    """Return (sequence, index of `pos` in it), telomere-left orientation."""
    if allele == "nonCEW1_IL":
        s = ctx.ref["I"][27253 - 1000:27253] + LINKER + ctx.ref["I"][32198:32198 + 1000]
        return s, 1000 - (27253 - pos) - 1
    return ctx.ref[chrom][pos - 1 - 1000:pos - 1 + 1000], 1000


def donor_window(ctx, chrom, pos, strand):
    """Donor sequence in carrier orientation and index of `pos` in it."""
    p0 = pos - 1
    if strand == "+":
        return ctx.ref[chrom][p0 - 1000:p0 + 1001], 1000
    return rc(ctx.ref[chrom][p0 - 1000:p0 + 1001]), 1000


def find_edge(ctx, carrier, rseq, ridx, side, search=None):
    """Carrier index of the recipient base `ridx` (the switch base on the recipient side)."""
    anchor = rseq[ridx:ridx + 120] if side == "inner" else rseq[ridx - 119:ridx + 1]
    lo, hi = search or (0, len(carrier))
    d = ctx.blast(anchor, carrier[lo:hi], ws=11, ev=1e-5)
    d = d[d.send > d.sstart].sort_values("bitscore", ascending=False)
    r = d.iloc[0]
    if side == "inner":
        return lo + int(r.sstart - 1 - (r.qstart - 1))
    return lo + int(r.send - 1 + (120 - r.qend))


def find_donor_edge(ctx, carrier, edge, dseq, didx, side):
    """Carrier index of the donor base `didx` adjacent to the junction."""
    anchor = dseq[didx - 119:didx + 1] if side == "inner" else dseq[didx:didx + 120]
    lo, hi = (edge - 1500, edge + 50) if side == "inner" else (edge - 50, edge + 1500)
    lo = max(0, lo)
    d = ctx.blast(anchor, carrier[lo:hi], ws=7, ev=1e-3)
    d = d[(d.send > d.sstart) & (d.length >= 40)].copy()
    # the copy adjacent to the junction, not the best-scoring repeat copy further away
    d["dist"] = (edge - (lo + d.send)).abs() if side == "inner" else (lo + d.sstart - edge).abs()
    r = d.sort_values(["dist", "bitscore"], ascending=[True, False]).iloc[0]
    if side == "inner":
        return lo + int(r.send - 1 + (120 - r.qend))
    return lo + int(r.sstart - 1 - (r.qstart - 1))


def switch_microhomology(carrier, edge, rseq, ridx, dedge, dseq, didx, side, pad=30):
    """Classic microhomology: carrier bases at the switch identical to both parents (diagonal extrapolation)."""
    lo, hi = min(edge, dedge) - pad, max(edge, dedge) + pad
    ps = list(range(lo, hi + 1))
    c = [carrier[p] for p in ps]

    def get(seq, i):
        return seq[i] if 0 <= i < len(seq) else "N"
    r = [get(rseq, ridx + p - edge) for p in ps]
    d = [get(dseq, didx + p - dedge) for p in ps]
    first, second = (d, r) if side == "inner" else (r, d)

    def score(k):
        return sum(c[i] == first[i] for i in range(k)) + sum(c[i] == second[i] for i in range(k, len(c)))
    k = max(range(len(c) + 1), key=score)
    mh = 0
    i = k - 1
    while i >= 0 and c[i] == r[i] == d[i]:
        mh += 1
        i -= 1
    i = k
    while i < len(c) and c[i] == r[i] == d[i]:
        mh += 1
        i += 1
    lines = ["".join(x[:k]) + "|" + "".join(x[k:]) for x in (c, r, d)]
    return mh, lines


def null_windows(ctx, n, length, seed=1):
    rng = random.Random(seed)
    chroms = sorted(ctx.ref)
    w = [len(ctx.ref[c]) for c in chroms]
    out = []
    while len(out) < n:
        c = rng.choices(chroms, weights=w)[0]
        p = rng.randrange(0, len(ctx.ref[c]) - length)
        s = ctx.ref[c][p:p + length]
        if "N" not in s:
            out.append(s if rng.random() < 0.5 else rc(s))
    return out


def telomeric_counts(s, i, w=80):
    sub = s[max(0, i - w):i + w]
    return len(regex.findall("GCCTAA", sub)), len(regex.findall("TTAGGC", sub))


def run_junctions(ctx, carriers):
    null = null_windows(ctx, N_NULL, 2 * K + 1)
    rows, aln = [], []
    for name, iso, arr, side, rch, rpos, dch, dpos, dstr, allele, note in JUNCTIONS:
        carrier = carriers[iso]
        rseq, ridx = recipient_allele(ctx, rch, rpos, allele)
        dseq, didx = donor_window(ctx, dch, dpos, dstr)
        edge = find_edge(ctx, carrier, rseq, ridx, side, SEARCH.get(name))
        dedge = find_donor_edge(ctx, carrier, edge, dseq, didx, side)
        gap = (edge - dedge - 1) if side == "inner" else (dedge - edge - 1)
        mh, lines = switch_microhomology(carrier, edge, rseq, ridx, dedge, dseq, didx, side)
        rw, dw = rseq[ridx - K:ridx + K + 1], dseq[didx - K:didx + K + 1]
        sc = ALIGNER.score(rw, dw)
        nul = np.array([ALIGNER.score(rw, x) for x in null])
        best = ALIGNER.align(rw, dw)[0].aligned
        # parental homology usable at the switch must pair recipient index K with donor index K (+-20)
        spans = any(r0 <= K + 20 and r1 >= K - 20 and d0 <= K + 20 and d1 >= K - 20
                    for (r0, r1), (d0, d1) in zip(best[0], best[1]))
        gc, gg = telomeric_counts(carrier, edge)
        heal_dist = (rpos - (HEAL[rch] + 1)) if rch in HEAL else None
        rows.append(dict(junction=name, carrier=iso.replace("_III", ""), arrangement=arr, side=side,
                         recipient=f"{rch}:{rpos}", recipient_allele=allele or "CEW1",
                         recipient_dist_from_cew1_heal_bp=heal_dist,
                         donor=f"{dch}:{dpos}({dstr})", donor_nearest_site=str(ctx.nearest_site(dch, dpos)),
                         carrier_edge0=edge, nontemplated_bp=max(gap, 0), overlap_bp=max(-gap - 1, 0),
                         microhomology_bp=mh, homeology_score=sc, null_median=float(np.median(nul)),
                         null_p=float((nul >= sc).mean()), best_local_aln_spans_switch=spans,
                         GCCTAA_pm80=gc, TTAGGC_pm80=gg, note=note))
        aln.append(f"## {name}  recipient {rch}:{rpos}  donor {dch}:{dpos}({dstr})  side {side}\n"
                   f"carrier   {lines[0]}\nrecipient {lines[1]}\ndonor     {lines[2]}\n")
        print(name, "done", file=sys.stderr)
    pd.DataFrame(rows).to_csv(os.path.join(ctx.out, "junctions.tsv"), sep="\t", index=False)
    open(os.path.join(ctx.out, "junction_alignments.txt"), "w").write("\n".join(aln))


# --------------------------------------------------------------------------- FAM10 blocks
DONOR_REGIONS = {"V": (17000, 31000), "IV": (24500, 29500)}
EXT_PAD, EXT_LEN = 30, 600  # homology extension: carrier and CEW1 from 30 bp before the edge to 600 bp past it
ITS_TOL = 15  # donor homology "ends at the ITS" if its last base is within this of the ITS's last base
FLANK = 300  # carrier sequence beyond the end of donor homology
FLANK_MIN, FLANK_SAME = 150, 120  # min flank length to cluster; local score (first 250 bp) to join a cluster

# extension anchored at the edge: global alignment with free right-end gaps, trimmed where the cumulative score
# peaks (X-drop). Match +1 / mismatch -2 keeps a positive drift at ~80% identity and a negative one on unrelated sequence.
# Gap -3/-1 bridges the 15-28-bp indel just past V:23,293; -4/-2 does not (REPORT §4).
EXT_MATCH, EXT_MM, EXT_GO, EXT_GE = 1, -2, -3, -1
EXT_ALN = Align.PairwiseAligner()
EXT_ALN.mode = "global"
EXT_ALN.match_score, EXT_ALN.mismatch_score = EXT_MATCH, EXT_MM
EXT_ALN.open_gap_score, EXT_ALN.extend_gap_score = EXT_GO, EXT_GE
EXT_ALN.open_right_insertion_score = EXT_ALN.extend_right_insertion_score = 0
EXT_ALN.open_right_deletion_score = EXT_ALN.extend_right_deletion_score = 0
# stricter local aligner for flank identity
FLANK_ALN = Align.PairwiseAligner()
FLANK_ALN.mode = "local"
FLANK_ALN.match_score, FLANK_ALN.mismatch_score = 1, -2
FLANK_ALN.open_gap_score, FLANK_ALN.extend_gap_score = -3, -1


def extend_homology(ctx, so, qe, tch, te):
    """Last CEW1 base (1-based) and carrier index (0-based, exclusive) of donor homology continuing from the edge.

    Both sequences start EXT_PAD bp before the minimap2 edge, where they are already aligned.
    """
    c = so[qe - EXT_PAD:qe + EXT_LEN]
    t0 = te - EXT_PAD
    d = ctx.ref[tch][t0:te + EXT_LEN]
    qa, ta = EXT_ALN.align(c, d)[0].aligned
    # cumulative score counted from the edge (the first EXT_PAD bp are the minimap2-aligned anchor)
    score, best, best_q, best_t, prev = 0, 0, EXT_PAD, EXT_PAD, None
    for (q1, q2), (t1, t2) in zip(qa, ta):
        if prev is not None and q1 >= EXT_PAD:
            for g in (q1 - prev[0], t1 - prev[1]):
                if g:
                    score += EXT_GO + EXT_GE * (g - 1)
        for k in range(max(0, EXT_PAD - q1), q2 - q1):
            score += EXT_MATCH if c[q1 + k] == d[t1 + k] else EXT_MM
            if score > best:
                best, best_q, best_t = score, q1 + k + 1, t1 + k + 1
        prev = (q2, t2)
    return max(te, t0 + best_t), max(qe, qe - EXT_PAD + best_q)


def nearest_its_end(ctx, tch, pos):
    """Signed distance from pos to the last base of the nearest CEW1 (GCCTAA)>=2 run within 1 kb, and that base."""
    lo = max(0, pos - 1000)
    ends = [lo + m.end() for m in regex.finditer("(?:GCCTAA){2,}", ctx.ref[tch][lo:pos + 1000])]
    if not ends:
        return None, None
    e = min(ends, key=lambda x: abs(pos - x))
    return pos - e, e


def run_blocks(ctx):
    wins = {r.id: str(r.seq).upper() for r in SeqIO.parse(gzip.open(os.path.join(ctx.inp, "fam10_block_windows.fa.gz"), "rt"), "fasta")}
    dfa, wfa = os.path.join(ctx.work, "donor.fa"), os.path.join(ctx.work, "wins.fa")
    with open(dfa, "w") as f:
        for ch, (a, b) in DONOR_REGIONS.items():
            f.write(f">{ch}_{a}\n{ctx.ref[ch][a:b]}\n")
    with open(wfa, "w") as f:
        for i, s in wins.items():
            f.write(f">{i}\n{s}\n")
    paf = subprocess.run(["minimap2", "-x", "asm20", "-c", "--secondary=yes", "-N", "20", "-p", "0.1", dfa, wfa],
                         capture_output=True, text=True, check=True).stdout
    P = pd.DataFrame([l.split("\t")[:12] for l in paf.strip().split("\n")],
                     columns="q ql qs qe st t tl ts te nm al mq".split())
    for c in "ql qs qe tl ts te nm al mq".split():
        P[c] = P[c].astype(int)
    P["tch"] = P.t.str.split("_").str[0]
    P["Ts"] = P.ts + P.t.str.split("_").str[1].astype(int)
    P["Te"] = P.te + P.t.str.split("_").str[1].astype(int)
    meta = {}
    for i in wins:
        iso, ctg, anc, strand, a, b = i.split("|")
        meta[i] = dict(isolate=iso, contig=ctg, anchor_pos=int(anc), aidx=int(anc) - int(a))
    P["aidx"] = P.q.map(lambda x: meta[x]["aidx"])
    P = P[(P.qs <= P.aidx + 50) & (P.qe >= P.aidx - 50)]
    sel = P.sort_values("al", ascending=False).groupby("q").head(1)
    fb = pd.read_csv(os.path.join(BMO, "site_usage_matrix", "somatic_end", "fam10_blocks_by_end.tsv"), sep="\t")
    rows = []
    for _, r in sel.iterrows():
        s = wins[r.q]
        so = s if r.st == "+" else rc(s)
        L = len(s)
        qs, qe = (r.qs, r.qe) if r.st == "+" else (L - r.qe, L - r.qs)
        inner_its = [(m.start() - 50, (m.end() - m.start()) // 6) for m in regex.finditer("(?:GCCTAA){2,}", so[max(0, qe - 50):qe + 350])]
        outer_its = [(m.start() - 350, (m.end() - m.start()) // 6) for m in regex.finditer("(?:GCCTAA){2,}", so[max(0, qs - 350):qs + 50])]
        hom_end, hom_q = extend_homology(ctx, so, qe, r.tch, r.Te)
        its_dist, its_end = nearest_its_end(ctx, r.tch, hom_end)
        beyond = so[hom_q:hom_q + FLANK]
        hit, site = "", ""
        if len(beyond) >= 100:
            d = ctx.blast(beyond, ws=11, ev=1e-10)
            d = d[d.length >= 80].sort_values("bitscore", ascending=False)
            if not d.empty:
                t = d.iloc[0]
                hit = f"{t.sseqid}:{int(t.sstart)}"
                site = ctx.nearest_site(t.sseqid, int(t.sstart))
        m = meta[r.q]
        f = fb[(fb.isolate == m["isolate"]) & (fb.contig == m["contig"]) & (fb.anchor_pos == m["anchor_pos"])]
        rows.append(dict(isolate=m["isolate"], contig=m["contig"], anchor_pos=m["anchor_pos"],
                         placement=f.placement.iloc[0] if len(f) else "", end=f.chromosome_end_of_side.iloc[0] if len(f) else "",
                         cew1_unit=f"{r.tch}:{r.Ts + 1}-{r.Te}", inner_edge_at_contig_end=qe >= L - 50,
                         outer_edge_at_contig_end=qs <= 50, inner_ITS_offsets=str(inner_its), outer_ITS_offsets=str(outer_its),
                         inner_has_ITS=bool(inner_its), outer_has_ITS=bool(outer_its),
                         hom_end_cew1=f"{r.tch}:{hom_end}", hom_extended_bp=hom_end - r.Te,
                         nearest_cew1_ITS_end=f"{r.tch}:{its_end}" if its_end else "", hom_end_minus_ITS_end=its_dist,
                         ends_at_ITS=its_dist is not None and abs(its_dist) <= ITS_TOL,
                         flank_len=len(beyond), flank=beyond,
                         beyond_inner_top_hit=hit, beyond_inner_nearest_site=str(site)))
    E = pd.DataFrame(rows).drop_duplicates(["isolate", "contig", "cew1_unit"]).reset_index(drop=True)
    # cluster flanks beyond the end of donor homology (greedy, first 250 bp)
    reps, cl = [], []
    for f in E.flank:
        if len(f) < FLANK_MIN:
            cl.append("")
            continue
        k = next((i for i, g in enumerate(reps) if FLANK_ALN.score(f[:250], g[:250]) >= FLANK_SAME), None)
        if k is None:
            reps.append(f)
            k = len(reps) - 1
        cl.append(f"F{k}")
    E["flank_cluster"] = cl
    E.drop(columns="flank").to_csv(os.path.join(ctx.out, "fam10_block_edges.tsv"), sep="\t", index=False)
    inner = E[~E.inner_edge_at_contig_end]
    at = inner[inner.ends_at_ITS]
    ctx_n = at.flank_cluster[at.flank_cluster != ""]
    print(f"blocks {len(E)}; donor homology ends within {ITS_TOL} bp of a CEW1 ITS: {len(at)}/{len(inner)}; "
          f"distinct flanks beyond it: {ctx_n.nunique()} of {len(ctx_n)} with >= {FLANK_MIN} bp", file=sys.stderr)


def main():
    if len(sys.argv) != 3 or sys.argv[1] != "run":
        sys.exit(__doc__)
    ctx = Ctx(sys.argv[2])
    carriers = load_carriers(ctx)
    run_junctions(ctx, carriers)
    run_blocks(ctx)


if __name__ == "__main__":
    main()
