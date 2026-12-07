#!/usr/bin/env python3
"""Analysis 9d (#98): per-copy turnover of TEs and CBM sites across 20 isolate assemblies, nxOscTipu1.2 frame.

Subcommands:
  paf ISOLATE OUT_PREFIX     (Farm22, stdin = minimap2 PAF with cg:Z) keep primary, MAPQ >= 20, aligned_len >= 5 kb
                             alignments as OUT_PREFIX.aln.tsv and deletion gaps >= GAP_MIN as OUT_PREFIX.gaps.tsv
  analyse OUT_DIR            (local) callability, per-copy and per-isolate tables, rates, MANIFEST inputs
                             OUT_DIR/inputs holds the staged inputs listed in INPUTS below

Callability rule (identical for TEs and CBM sites; isolate x locus pair):
  1. one kept 1.2 alignment (primary, MAPQ >= 20, aligned_len >= 5 kb) covers the locus plus >= 1 kb each side, or
  2. the locus is a called deletion: a TE DEL call of the same family (TE control, 1.1 alignments), or, for a CBM
     site, a deleted cell whose two 1 kb flanks lie in kept 1.2 alignments of one isolate contig.
Absent: TE = overlapping same-family DEL call; CBM = deleted cell (site_events.tsv D rows, 9c).
"""
import csv
import gzip
import hashlib
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import beta as beta_dist
from scipy.stats import chi2

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_frame_1p2 import Lifter  # noqa: E402
from te_polymorphism_control import parse_te_class  # noqa: E402

MIN_MAPQ = 20
MIN_ALN = 5_000
GAP_MIN = 50
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def cmd_paf(isolate, prefix):
    with open(f"{prefix}.aln.tsv", "w") as fa, open(f"{prefix}.gaps.tsv", "w") as fg:
        fa.write("isolate\tqname\tqlen\tqs\tqe\tstrand\ttname\ttlen\tts\tte\tmapq\taln_len\n")
        fg.write("isolate\ttname\tgap_start\tgap_end\tqname\n")
        for line in sys.stdin:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or int(f[11]) < MIN_MAPQ or int(f[10]) < MIN_ALN:
                continue
            tags = {t[:5]: t[5:] for t in f[12:]}
            if tags.get("tp:A:") != "P" or "cg:Z:" not in tags:
                continue
            fa.write("\t".join([isolate, f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8], f[11], f[10]]) + "\n")
            t = int(f[7])
            for m in CIGAR.finditer(tags["cg:Z:"]):
                n, op = int(m.group(1)), m.group(2)
                if op in "M=X":
                    t += n
                elif op in "DN":
                    if op == "D" and n >= GAP_MIN:
                        fg.write(f"{isolate}\t{f[5]}\t{t}\t{t + n}\t{f[0]}\n")
                    t += n



MARGIN = 1_000
MIN_COPY, MAX_COPY = 200, 20_000
OVERLAP_FRAC = 0.5          # DEL call (or alignment gap) must cover >= this fraction of the copy
MERGE_GAP = 200             # sensitivity: same-family fragments closer than this are one unit
NEAR_END_TIP = 200_000
STRUCTURAL = [("II", 20_624), ("II", 22_671), ("X", 11_279_634)]   # 1.1 positions of the three SV-size corrections
STRUCT_PAD = 200
COMP_NAMES = ["GRS", "subtelo_200kb", "arm_1Mb", "centre"]
NEAR = (0, 1)               # GRS + <= 200 kb inward of the GRS boundary (compartment labels of the TE control)
B_BOOT = 2000
SEED = 9

INPUT_FILES = {
    "edits": "edits_nxOscTipu1.1_to_1.2.tsv",
    "fai": "nxOscTipu1.2.primary.fa.fai",
    "genomes": "genomes21.tsv",
    "earlgrey": "earlgrey.filteredRepeats.gff3",
    "te_loci": "polymorphic_te_loci.tsv",
    "site_ids": "site_ids.tsv",
    "site_x_isolate": "site_x_isolate.tsv",
    "site_events": "site_events.tsv",
    "grs": "grs_intervals_1p2.bed",
    "tree": "core.nwk",
}

# CBM deletions (9b REPORT section 3, 9c): site, isolate, tier, flank-check deletion (1.2 coordinates, first listed in site_events.tsv)
# tier: primary, or provisional (counted only in the "+provisional" sensitivity)
CBM_DELS = [
    ("IV-L.1", "DF5123", "primary", ("IV", 34872, 42666)),
    ("IV-L.3", "CEZ-077", "primary", ("IV", 25933, 26710)),
    ("IV-L.3", "CEZ-107", "primary", ("IV", 25933, 26710)),
    ("IV-L.3", "CEZ-144", "primary", ("IV", 25933, 26710)),
    ("IV-L.3", "CEZ-166", "primary", ("IV", 25934, 30732)),
    ("IV-L.3", "CEZ-138", "provisional", ("IV", 25933, 26710)),
    ("V-L.1", "CEZ-061", "primary", ("V", 30364, 30779)),
    ("V-L.1", "CEZ-047", "provisional", ("V", 30364, 30779)),
    ("V-L.3", "DF5062", "primary", ("V", 24378, 26052)),
    ("V-L.3", "CEZ-047", "primary", ("V", 24376, 26053)),
    ("V-L.3", "CEZ-156", "primary", ("V", 24376, 26053)),
]

# CBM new positions relative to CEW1 (paper Table 3 and section 5; 9b REPORT section 4).
# event = distinct junction/unit (minimal count); one row per isolate occurrence (maximal count).
# anchor = nxOscTipu1.2 coordinate used for the callability test (+-1 kb in one kept alignment).
GRS_EDGE = {"I-L": ("I", 27185), "IV-L": ("IV", 39787), "III-L": ("III", 16301), "I-R": ("I", 8861019)}
CBM_GAINS = (
    [("a_I-L_FAM10", "I:32199", iso, "I", 32_199) for iso in ["CEZ-047", "CEZ-138", "CEZ-156", "CEZ-263", "DF5111", "DF5123"]]
    + [("a_I-L_FAM10", "I:31293", "DF5062", "I", 31_293), ("a_I-L_FAM10", "I:28205", "DF5103", "I", 28_205)]
    + [("b_V-L_to_IV:11180783", "IV:11180783", "CEZ-083", "IV", 11_180_783)]
    + [("c_FAM03_" + end, end, iso, *GRS_EDGE[end]) for iso, end in
       [("CEZ-083", "IV-L"), ("CEZ-138", "I-L"), ("DF5062", "III-L"), ("DF5110", "III-L"), ("DF5111", "I-R")]]
)
UNKNOWN_9B = set(">.<")     # site_x_isolate codes with no site sequence read (flank only / nothing)


def newick_patristic(path, ref, leaves):
    """Patristic distance from leaf `ref` to each of `leaves` in a Newick tree (branch lengths; labels on tips only matter)."""
    text = open(path).read().strip().rstrip(";")
    pos = 0
    parent, blen, name = {}, {}, {}

    def parse(par):
        nonlocal pos
        node = len(parent)
        parent[node] = par
        if text[pos] == "(":
            pos += 1
            while True:
                parse(node)
                if text[pos] == ",":
                    pos += 1
                    continue
                assert text[pos] == ")"
                pos += 1
                break
        m = re.compile(r"([^:,();]*)(?::([0-9.eE+-]+))?").match(text, pos)
        name[node] = m.group(1)
        blen[node] = float(m.group(2) or 0.0)
        pos = m.end()
        return node

    parse(None)
    tip = {v: k for k, v in name.items() if v}

    def path_up(n):
        out, acc = {}, 0.0
        while n is not None:
            out[n] = acc
            acc += blen[n]
            n = parent[n]
        return out

    up_ref = path_up(tip[ref])
    res = {}
    for g in leaves:
        a, n, acc = up_ref, tip[g], 0.0
        while n not in a:
            acc += blen[n]
            n = parent[n]
        res[g] = acc + a[n]
    return res


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Frame:
    """nxOscTipu1.2 contig lengths, per-base compartment codes, structural-edit proximity."""

    def __init__(self, fai, grs_bed):
        self.length = {}
        for line in open(fai):
            f = line.split("\t")
            self.length[f[0]] = int(f[1])
        grs = defaultdict(list)
        for line in open(grs_bed):
            c, s, e = line.split()[:3]
            grs[c].append((int(s), int(e)))
        self.comp, self.tip = {}, {}
        for c, L in self.length.items():
            pos = np.arange(1, L + 1)
            ing = np.zeros(L, bool)
            d = np.full(L, 10**9)
            for s, e in grs[c]:
                ing |= (pos > s) & (pos <= e)
                # distance inward of the GRS edge facing the chromosome interior
                d = np.minimum(d, pos - e if s == 0 else s - pos)
            tipd = np.minimum(pos, L - pos + 1)
            comp = np.full(L, 3, np.int8)
            comp[(d <= 1_000_000) | (tipd <= 1_000_000)] = 2
            comp[d <= 200_000] = 1
            comp[ing] = 0
            self.comp[c] = comp
            self.tip[c] = tipd <= NEAR_END_TIP

    def comp_at(self, c, p):
        p = min(max(p, 1), self.length[c])
        return int(self.comp[c][p - 1])

    def tip_at(self, c, p):
        p = min(max(p, 1), self.length[c])
        return bool(self.tip[c][p - 1])


class Alignments:
    """Kept 1.2 alignments and deletion gaps per isolate."""

    def __init__(self, aln_dir, isolates, length):
        self.length = length
        self.aln, self.gaps = {}, {}
        for iso in isolates:
            by = defaultdict(list)
            for r in read_tsv(f"{aln_dir}/{iso}.aln.tsv"):
                by[r["tname"]].append((int(r["ts"]), int(r["te"]), r["qname"]))
            self.aln[iso] = {c: (np.array([a for a, _, _ in v]), np.array([b for _, b, _ in v]), [q for _, _, q in v])
                             for c, v in by.items()}
            gb = defaultdict(list)
            for r in read_tsv(f"{aln_dir}/{iso}.gaps.tsv"):
                gb[r["tname"]].append((int(r["gap_start"]), int(r["gap_end"])))
            self.gaps[iso] = gb

    def covered(self, iso, c, a, b, margin=MARGIN):
        """1-based inclusive loci [a, b] (arrays): covered with margin on both sides by one kept alignment."""
        a, b = np.asarray(a), np.asarray(b)
        if c not in self.aln[iso]:
            return np.zeros(len(a), bool)
        ts, te, _ = self.aln[iso][c]
        return ((ts[None, :] <= (a - 1 - margin)[:, None]) & (te[None, :] >= (b + margin)[:, None])).any(1)

    def flank_anchored(self, iso, c, a, b, margin=MARGIN):
        """Both margin-bp flanks of the deleted span [a, b] lie in kept alignments of one isolate contig."""
        if c not in self.aln[iso]:
            return False
        ts, te, q = self.aln[iso][c]
        left = {q[i] for i in range(len(q)) if ts[i] <= a - 1 - margin and te[i] >= a - 1}
        right = {q[i] for i in range(len(q)) if ts[i] <= b and te[i] >= b + margin}
        return bool(left & right)

    def gap_fractions(self, iso, c, a, b):
        """Fraction of each 1-based [a, b] inside deletion gaps of one isolate's alignments (union)."""
        L = self.length[c]
        diff = np.zeros(L + 2, np.int32)
        for s, e in self.gaps[iso].get(c, []):
            diff[s + 1] += 1
            diff[e + 1] -= 1
        cum = np.concatenate([[0], np.cumsum(np.cumsum(diff)[1:L + 1] > 0)])
        a, b = np.asarray(a), np.asarray(b)
        return (cum[b] - cum[a - 1]) / (b - a + 1)

    def callable_mb(self, iso, frame):
        """Callable bases (alignment interiors, MARGIN trimmed) per compartment and within 200 kb of a tip."""
        comp, tip = np.zeros(4), 0
        for c, L in frame.length.items():
            if c not in self.aln[iso]:
                continue
            ts, te, _ = self.aln[iso][c]
            diff = np.zeros(L + 2, np.int32)
            for s, e in zip(ts + 1 + MARGIN, te - MARGIN):
                if e >= s:
                    diff[s] += 1
                    diff[e + 1] -= 1
            m = np.cumsum(diff)[1:L + 1] > 0
            comp += np.bincount(frame.comp[c][m], minlength=4)
            tip += int((m & frame.tip[c]).sum())
        return comp, tip


def lift_interval(lift, c, s, e):
    return lift(c, s), lift(c, e)


def struct_flag(c, s, e):
    return any(c == sc and s - STRUCT_PAD <= p <= e + STRUCT_PAD for sc, p in STRUCTURAL)


def load_te_copies(gff, lift, frame, merge):
    """CEW1 Earl Grey copies 200 bp - 20 kb (1.1 length), lifted. merge: join same-ID fragments closer than MERGE_GAP."""
    rows = []
    for line in open(gff):
        f = line.rstrip("\n").split("\t")
        if f[2].startswith("ARTEFACT"):
            continue
        a = dict(x.split("=", 1) for x in f[8].split(";"))
        rows.append(dict(chrom=f[0], s=int(f[3]), e=int(f[4]), cls_raw=f[2], fam=a["ID"].upper(), tegroup=a.get("TEGROUP", ""), n_frag=1))
    if merge:
        by = defaultdict(list)
        for r in rows:
            by[(r["chrom"], r["fam"])].append(r)
        rows = []
        for v in by.values():
            v.sort(key=lambda r: r["s"])
            cur = dict(v[0])
            for r in v[1:]:
                if r["s"] - cur["e"] <= MERGE_GAP:
                    cur["e"] = max(cur["e"], r["e"])
                    cur["n_frag"] += 1
                else:
                    rows.append(cur)
                    cur = dict(r)
            rows.append(cur)
    out = []
    for r in sorted(rows, key=lambda r: (r["chrom"], r["s"])):
        L = r["e"] - r["s"] + 1
        if not MIN_COPY <= L <= MAX_COPY:
            continue
        s2, e2 = lift_interval(lift, r["chrom"], r["s"], r["e"])
        cls = parse_te_class(f"x#{r['cls_raw']}")
        cls = "RC_Helitron" if cls == "RC/Helitron" else cls
        mid = (s2 + e2) // 2
        out.append(dict(r, copy_id=f"{r['chrom']}:{r['s']}-{r['e']}", s2=s2, e2=e2, cls=cls,
                        group="Unknown" if cls == "Unknown" else "named",
                        comp=frame.comp_at(r["chrom"], mid), tip200=frame.tip_at(r["chrom"], mid),
                        struct=struct_flag(r["chrom"], r["s"], r["e"])))
    return out


def load_te_loci(path, lift, frame):
    loci = []
    for r in read_tsv(path):
        pos, ln = int(r["ref_pos"]), int(r["median_len"])
        s, e = (pos + 1, pos + ln) if r["sv_type"] == "DEL" else (pos, pos)
        s2, e2 = lift_interval(lift, r["chrom"], s, e)
        mid = (s2 + e2) // 2
        loci.append(dict(locus_id=r["locus_id"], chrom=r["chrom"], s=s, e=e, s2=s2, e2=e2, type=r["sv_type"],
                         fam=r["best_family"].split("#")[0].upper(), te_class=r["te_class"],
                         isolates=set(r["isolates"].split(";")), old_comp=r["compartment"],
                         comp=frame.comp_at(r["chrom"], mid), tip200=frame.tip_at(r["chrom"], mid),
                         struct=struct_flag(r["chrom"], s, e)))
    return loci


def te_pairs(copies, dels, isolates, aln):
    """Per copy x isolate: callable, absent (DEL call), absent_gap (alignment gap, any family), basis."""
    n = len(copies)
    C = np.zeros((n, len(isolates)), bool)
    A = np.zeros_like(C)
    G = np.zeros_like(C)
    by_chrom = defaultdict(list)
    for i, c in enumerate(copies):
        by_chrom[c["chrom"]].append(i)
    dels_by = defaultdict(list)
    for d in dels:
        dels_by[(d["chrom"], d["fam"])].append(d)
    for j, iso in enumerate(isolates):
        for chrom, idx in by_chrom.items():
            a = np.array([copies[i]["s2"] for i in idx])
            b = np.array([copies[i]["e2"] for i in idx])
            cov = aln.covered(iso, chrom, a, b)
            gapf = aln.gap_fractions(iso, chrom, a, b)
            for k, i in enumerate(idx):
                c = copies[i]
                lost = False
                for d in dels_by.get((c["chrom"], c["fam"]), []):
                    if iso in d["isolates"]:
                        ov = min(c["e"], d["e"]) - max(c["s"], d["s"]) + 1
                        if ov >= OVERLAP_FRAC * (c["e"] - c["s"] + 1):
                            lost = True
                            break
                C[i, j] = cov[k] or lost
                A[i, j] = lost
                G[i, j] = cov[k] and not lost and gapf[k] >= OVERLAP_FRAC
    return C, A, G


def cbm_cells(sites, site_x, isolates, aln, dels):
    """Per site x isolate: alignment callability, 9b known, deleted tier."""
    del_by = {(s, i): (t, span) for s, i, t, span in dels}
    rows = []
    for st in sites:
        c, p = st["contig"], int(st["pos_nxOscTipu1.2"])
        for iso in isolates:
            code = site_x[st["site_id"]][iso]
            tier, span = del_by.get((st["site_id"], iso), (None, None))
            cov = bool(aln.covered(iso, c, [p - 16], [p + 16])[0])
            flank = aln.flank_anchored(iso, *span) if span else False
            rows.append(dict(site=st["site_id"], isolate=iso, code=code, known_9b=code not in UNKNOWN_9B,
                             covered=cov, del_tier=tier or "", del_flank_anchored=flank))
    return rows


def pois_ci(k):
    return (0.0 if k == 0 else chi2.ppf(0.025, 2 * k) / 2, chi2.ppf(0.975, 2 * k + 2) / 2)


def ratio_ci(xc, ec, xt, et):
    """Rate ratio (xc/ec)/(xt/et) with exact conditional-binomial 95% CI."""
    n = xc + xt
    if n == 0:
        return (float("nan"),) * 3
    k = xc
    lo = beta_dist.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = beta_dist.ppf(0.975, k + 1, n - k) if k < n else 1.0
    def f(p):
        if p <= 0:
            return 0.0
        if p >= 1:
            return float("inf")
        return p / (1 - p) * (et / ec)
    return f(k / n), f(lo), f(hi)


def boot_ratio(feat_c, feat_t, d, rng, weighted):
    """Bootstrap isolates (all) and copies (within feature); statistic = ratio of pooled diff rates."""
    nc, nt = feat_c["C"].shape[0], feat_t["C"].shape[0]
    out = []
    for _ in range(B_BOOT):
        ii = rng.integers(0, len(d), len(d))
        r = []
        for ft, n in ((feat_c, nc), (feat_t, nt)):
            ci = rng.integers(0, n, n)
            Cs = ft["C"][np.ix_(ci, ii)]
            diff = ft["A"][np.ix_(ci, ii)].sum() + ft["g"][ii].sum()
            exp = (Cs.sum(0) * (d[ii] if weighted else 1)).sum()
            r.append(diff / exp if exp > 0 else np.nan)
        out.append(r[0] / r[1] if r[1] and r[1] > 0 else np.nan)
    out = np.array(out)
    ok = out[np.isfinite(out)]
    return (np.percentile(ok, 2.5), np.percentile(ok, 97.5), len(ok)) if len(ok) else (np.nan, np.nan, 0)


def feat_stats(f, d):
    C, A, g = f["C"], f["A"], f["g"]
    pairs, loss, gain = int(C.sum()), int(A.sum()), float(g.sum())
    expo = float((C.sum(0) * d).sum())
    anyc = C.any(1)
    return dict(n_copies=C.shape[0], n_copies_callable=int(anyc.sum()), pairs=pairs, loss=loss, gain=gain, expo=expo,
                copies_lost=int((A.any(1)).sum()), loss_frac=loss / pairs if pairs else np.nan)


def fmt(x, nd=4):
    return "NA" if x is None or (isinstance(x, float) and not np.isfinite(x)) else (f"{x:.{nd}g}" if isinstance(x, float) else str(x))


def write_tsv(path, rows, fields):
    with open(path, "w") as f:
        f.write("\t".join(fields) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r.get(k, "")) if isinstance(r.get(k, ""), float) else str(r.get(k, "")) for k in fields) + "\n")


FARM22_DIR = "$SCRATCH/Oscheius_tipulae/te_per_copy_9d"
SRC = {"edits": "results/UNFROZEN/popgen/break_motif_origin/frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv",
       "fai": "$SCRATCH/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa.fai (copy: inputs/nxOscTipu1.2.primary.fa.fai)",
       "genomes": "results/UNFROZEN/popgen/break_motif_origin/cbm_hunt/inputs/genomes21.tsv",
       "earlgrey": "$TOL/Oscheius_tipulae/analysis/popgen_break_motif_origin/grs_character/te/inputs/earlgrey.filteredRepeats.gff3",
       "te_loci": "results/UNFROZEN/popgen/te_polymorphism_control/polymorphic_te_loci.tsv",
       "site_ids": "results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv",
       "site_x_isolate": "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/site_x_isolate.tsv",
       "site_events": "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/site_events.tsv",
       "grs": "results/UNFROZEN/popgen/break_motif_origin/frame_1p2/grs_intervals_1p2.bed",
       "tree": "results/UNFROZEN/popgen/break_motif_origin/site_history/analysis9/core.nwk"}


def write_manifest(out, P, genomes, res, cnt):
    pr = {(r["scenario"], r["cbm_gain_count"], r["exposure"]): r for r in res}
    lines = [
        "analysis: analysis9d per-copy turnover of TEs and CBM sites vs CEW1, nxOscTipu1.2 frame (#98)",
        'issue: "pgonzale60/PDE_origin#98"',
        "scripts:",
        "  - {path: scripts/popgen/cbm_te_per_copy_turnover.py, role: 'paf (Farm22) and analyse (local) subcommands; imports Lifter from cbm_frame_1p2.py'}",
        "  - {path: scripts/popgen/cbm_te_per_copy_turnover.lsf.sh, role: 'minimap2 array, Farm22 job 549764 (queue yesterday, 1 thread, array limit 7)'}",
        f'farm22_work_dir: "{FARM22_DIR}"',
        "farm22_job_id: 549764   # 548294 (normal queue, 8 threads) was killed while pending and resubmitted as 549764",
        "alignment_step: >",
        "  minimap2 2.28 (shpc container quay.io/biocontainers/minimap2/2.28--he4a0461_1) -x asm20 -c --eqx --secondary=no, each of the 20",
        "  isolate assemblies against nxOscTipu1.2; kept primary, MAPQ >= 20, aligned_len >= 5 kb (aln/<isolate>.aln.tsv, aln/<isolate>.gaps.tsv on Farm22).",
        "  Tabulation (analyse) ran locally on copies of those files (not committed); sha256 of each below.",
        "inputs:",
    ]
    for k, v in INPUT_FILES.items():
        lines.append(f"  {k}: {{path: \"{SRC[k]}\", sha256: {sha256(P[k])}}}")
    lines.append("  genome_1p2: {path: \"$SCRATCH/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa\", sha256: 7bbc821bde65e346c533361382d3a2c56b316f23beb7e6a363bf37758c1a2f09}")
    lines.append("alignment_files_sha256:")
    ad = os.path.dirname(P["genomes"]) + "/alignments"
    for g in genomes:
        for t in ("aln", "gaps"):
            lines.append("  %s.%s.tsv: %s" % (g, t, sha256("%s/%s.%s.tsv" % (ad, g, t))))
    lines += [
        "parameters:",
        f"  callability: 'one kept 1.2 alignment covers locus +- {MARGIN} bp, or called deletion (TE DEL call; CBM deleted cell with both {MARGIN} bp flanks anchored on one isolate contig)'",
        f"  te_copy_size: '{MIN_COPY}-{MAX_COPY} bp (1.1 length)'",
        f"  te_absent: 'same-family DEL locus (TE control) overlapping >= {OVERLAP_FRAC:.0%} of the copy'",
        f"  merge_sensitivity: 'same contig + family fragments <= {MERGE_GAP} bp apart (TEGROUP values are unique per row in the filtered GFF3, so TEGROUP merging changes nothing)'",
        "  near_end: 'GRS + <= 200 kb inward of the GRS boundary (compartment labels of te_polymorphism_control), recomputed on 1.2 from grs_intervals_1p2.bed'",
        f"  bootstrap: 'B={B_BOOT}, seed {SEED}; isolates and copies/sites resampled with replacement; percentile CI'",
        "  ci: 'exact Poisson (Garwood) per rate; rate ratio by exact conditional binomial (Clopper-Pearson)'",
        "  python: 'tabulation run locally with .venv python (numpy, scipy 1.18.1); script is Python 3.8 compatible'",
        "results_summary:",
        f"  te_copies_200bp_20kb: {cnt['copies_unmerged']}   # {cnt['copies_by_compartment']}; tip200 {cnt['copies_tip200']}",
        f"  te_units_merged_gap200: {cnt['units_merged_gap200']}",
    ]
    for key in (("P_primary", "minimal", "copy_isolate_pairs"), ("P_primary", "maximal", "copy_isolate_pairs"),
                ("P_primary", "minimal", "copy_isolate_pairs_x_distance")):
        r = pr[key]
        lines.append(f"  primary_{key[1]}_{'per_pair' if key[2].endswith('pairs') else 'per_pair_x_dist'}: "
                     f"'TE {r['te_loss']}+{r['te_gain']:.0f} diff over {r['te_pairs']} callable pairs ({r['te_copies']} copies); "
                     f"CBM {r['cbm_loss']}+{r['cbm_gain']:.2f} over {r['cbm_pairs']} pairs ({r['cbm_sites']} sites); "
                     f"ratio {float(r['ratio']):.3g} (exact 95% CI {float(r['ratio_lo']):.3g}-{float(r['ratio_hi']):.3g}; bootstrap {float(r['boot_lo']):.3g}-{float(r['boot_hi']):.3g})'")
    lines += [
        "outputs:",
        "  - summary_results.tsv   # every scenario: counts, rates with Poisson CIs, CBM/TE ratio with exact and bootstrap CIs",
        "  - callability_pairs.tsv.gz   # per isolate x copy (TE) / site (CBM) callability, basis, absent",
        "  - te_copies.tsv, cbm_sites_turnover.tsv, te_loss_by_stratum.tsv, isolate_summary.tsv, cbm_gains.tsv",
        "  - te_loci_1p2.tsv, compartment_label_concordance.tsv, structural_edit_flags.tsv, locus_level_counts.tsv",
        "  - REPORT.md",
    ]
    open(f"{out}/MANIFEST.yaml", "w").write("\n".join(lines) + "\n")


def cmd_analyse(out):
    inp = f"{out}/inputs"
    P = {k: f"{inp}/{v}" for k, v in INPUT_FILES.items()}
    genomes = [r["isolate"] for r in read_tsv(P["genomes"]) if r["isolate"] != "CEW1"]
    lift = Lifter(P["edits"])
    frame = Frame(P["fai"], P["grs"])
    aln = Alignments(f"{inp}/alignments", genomes, frame.length)
    sites = read_tsv(P["site_ids"])
    sx = {r["site"]: r for r in read_tsv(P["site_x_isolate"])}
    dist = newick_patristic(P["tree"], "CEW1", genomes)
    d = np.array([dist[g] for g in genomes])
    assert (d > 0).all()

    copies = load_te_copies(P["earlgrey"], lift, frame, merge=False)
    units = load_te_copies(P["earlgrey"], lift, frame, merge=True)
    loci = load_te_loci(P["te_loci"], lift, frame)
    dels = [l for l in loci if l["type"] == "DEL"]
    ins = [l for l in loci if l["type"] == "INS"]
    C, A, G = te_pairs(copies, dels, genomes, aln)
    Cu, Au, Gu = te_pairs(units, dels, genomes, aln)

    # per-pair table (TE copies and CBM cells)
    with gzip.open(f"{out}/callability_pairs.tsv.gz", "wt") as f:
        f.write("feature\tcopy_id\tisolate\tcallable\tbasis\tabsent\tabsent_alignment_gap\tknown_9b\n")
        for i, c in enumerate(copies):
            for j, iso in enumerate(genomes):
                basis = "del_call" if A[i, j] else ("aligned_flank" if C[i, j] else "not_callable")
                f.write(f"TE\t{c['copy_id']}\t{iso}\t{int(C[i, j])}\t{basis}\t{int(A[i, j])}\t{int(G[i, j])}\t\n")
    cells = cbm_cells(sites, sx, genomes, aln, CBM_DELS)
    cb_idx = {(r["site"], r["isolate"]): r for r in cells}
    # feature matrices
    s_comp = [frame.comp_at(s["contig"], int(s["pos_nxOscTipu1.2"])) for s in sites]
    s_tip = [frame.tip_at(s["contig"], int(s["pos_nxOscTipu1.2"])) for s in sites]
    site_ids = [s["site_id"] for s in sites]

    def cbm_matrices(drop_vl3=False, provisional=False, known9b=False):
        n, m = len(sites), len(genomes)
        Cc, Ac = np.zeros((n, m), bool), np.zeros((n, m), bool)
        for a, sid in enumerate(site_ids):
            for b, iso in enumerate(genomes):
                r = cb_idx[(sid, iso)]
                dtier = r["del_tier"]
                is_del = dtier == "primary" or (provisional and dtier == "provisional")
                if drop_vl3 and sid == "V-L.3" and dtier:
                    continue
                if known9b:
                    Cc[a, b] = r["known_9b"] or is_del
                else:
                    Cc[a, b] = (is_del and r["del_flank_anchored"]) or (not dtier and r["covered"]) or (
                        provisional and dtier == "provisional" and r["del_flank_anchored"])
                Ac[a, b] = Cc[a, b] and is_del
        return Cc, Ac

    # gains
    gain_rows = []
    for ev, junction, iso, c, p in CBM_GAINS:
        cov = bool(aln.covered(iso, c, [p], [p])[0])
        gain_rows.append(dict(event=ev, junction=junction, isolate=iso, chrom=c, anchor=p, callable=cov,
                              comp=COMP_NAMES[frame.comp_at(c, p)]))
    ev_n = Counter(r["junction"] if r["event"].startswith(("a", "b")) else r["event"] + "|" + r["isolate"] for r in gain_rows)
    for r in gain_rows:
        key = r["junction"] if r["event"].startswith(("a", "b")) else r["event"] + "|" + r["isolate"]
        r["share"] = 1.0 / ev_n[key]
    write_tsv(f"{out}/cbm_gains.tsv", gain_rows, ["event", "junction", "isolate", "chrom", "anchor", "comp", "callable", "share"])

    def cbm_gain_vec(minimal, restricted, subset=None, comps=None):
        g = np.zeros(len(genomes))
        for r in gain_rows:
            if subset and r["event"][0] not in subset:
                continue
            if restricted and not r["callable"]:
                continue
            if comps is not None and r["comp"] not in comps:
                continue
            g[genomes.index(r["isolate"])] += r["share"] if minimal else 1.0
        return g

    def te_gain_vec(sel):
        g = np.zeros(len(genomes))
        for l in ins:
            if sel(l):
                for iso in l["isolates"]:
                    g[genomes.index(iso)] += 1
        return g

    def near_te(c):
        return c["comp"] in NEAR

    def near_ins(l):
        return l["comp"] in NEAR

    def tip_te(c):
        return c["tip200"]

    def tip_ins(l):
        return l["tip200"]

    def te_feat(CC, AA, units_=copies, sel=near_te, gsel=near_ins, extra=None, use_gap=None):
        idx = [i for i, c in enumerate(units_) if sel(c) and (extra is None or extra(c))]
        A_ = AA | use_gap if use_gap is not None else AA
        C_ = CC | A_
        return dict(C=C_[idx], A=A_[idx], g=te_gain_vec(gsel), idx=idx)

    def cbm_feat(sel, Cc, Ac, g):
        idx = [i for i in range(len(sites)) if sel(i)]
        return dict(C=Cc[idx], A=Ac[idx], g=g, idx=idx)

    def near_cbm(i):
        return s_comp[i] in NEAR

    def tip_cbm(i):
        return s_tip[i]

    scen = []
    Cc0, Ac0 = cbm_matrices()
    with gzip.open(f"{out}/callability_pairs.tsv.gz", "at") as f:
        for a, sid in enumerate(site_ids):
            for b, iso in enumerate(genomes):
                r = cb_idx[(sid, iso)]
                basis = ("del_flank_anchored" if r["del_tier"] and r["del_flank_anchored"] else
                         "del_flank_not_anchored" if r["del_tier"] else "aligned_flank" if r["covered"] else "not_callable")
                f.write(f"CBM\t{sid}\t{iso}\t{int(Cc0[a, b])}\t{basis}\t{int(Ac0[a, b])}\t0\t{int(r['known_9b'])}\n")
    Cc_nv, Ac_nv = cbm_matrices(drop_vl3=True)
    Cc_pv, Ac_pv = cbm_matrices(provisional=True)
    Cc_9b, Ac_9b = cbm_matrices(known9b=True)
    TE0 = te_feat(C, A)

    def add(name, desc, te, cbm_pairs, gmode):
        """cbm_pairs: (Cc, Ac, sel); gmode: dict gain vectors keyed min/max."""
        for var in ("minimal", "maximal"):
            cf = cbm_feat(cbm_pairs[2], cbm_pairs[0], cbm_pairs[1], gmode[var])
            scen.append((name, var, desc, te, cf))

    def gv(restricted, subset=None):
        return {"minimal": cbm_gain_vec(True, restricted, subset), "maximal": cbm_gain_vec(False, restricted, subset)}
    add("P_primary", "near-end (GRS + <=200 kb inward), callable-matched, CBM deletions incl. V-L.3, gains callable-restricted",
        TE0, (Cc0, Ac0, near_cbm), gv(True))
    add("S1_without_VL3", "primary; V-L.3 deleted cells treated as unresolved (dropped from numerator and denominator)",
        TE0, (Cc_nv, Ac_nv, near_cbm), gv(True))
    add("S2_provisional_deletions", "primary plus provisional deletions (CEZ-138 IV-L.3, CEZ-047 V-L.1)",
        TE0, (Cc_pv, Ac_pv, near_cbm), gv(True))
    add("S3_gains_unrestricted", "primary losses; CBM gains counted without the callability test (TE gains are called inside alignments)",
        TE0, (Cc0, Ac0, near_cbm), gv(False))
    add("S4_loss_only", "primary, losses only (no gains)",
        dict(TE0, g=np.zeros(len(genomes))), (Cc0, Ac0, near_cbm), {"minimal": np.zeros(len(genomes)), "maximal": np.zeros(len(genomes))})
    add("S5_cbm_callable_by_9b", "primary losses; CBM callability from 9b states (site_x_isolate known; D cells known) instead of alignments; gains unrestricted (read-based, so observed by construction)",
        TE0, (Cc_9b, Ac_9b, near_cbm), gv(False))
    add("S5b_cbm_9b_gains_restricted", "as S5 but CBM gains restricted to the alignment callability test",
        TE0, (Cc_9b, Ac_9b, near_cbm), gv(True))
    add("S6_te_merged_units", "primary; TE copies = same-family fragments <=200 bp apart merged",
        te_feat(Cu, Au, units), (Cc0, Ac0, near_cbm), gv(True))
    add("S7_te_gap_absent", "primary; TE also absent where an alignment gap covers >=50% of the copy (any family)",
        te_feat(C, A, use_gap=G), (Cc0, Ac0, near_cbm), gv(True))
    add("S8_tip200", "near-end = within 200 kb of a contig tip (instead of GRS + 200 kb inward)",
        te_feat(C, A, sel=tip_te, gsel=tip_ins), (Cc0, Ac0, tip_cbm), gv(True))
    add("S9_te_no_structural_edits", "primary; TE copies/loci within 200 bp of the three structural corrections removed",
        te_feat(C, A, extra=lambda c: not c["struct"], gsel=lambda l: near_ins(l) and not l["struct"]), (Cc0, Ac0, near_cbm), gv(True))
    add("S10_te_named_only", "primary; TE named classes only (not Unknown)",
        te_feat(C, A, extra=lambda c: c["group"] == "named", gsel=lambda l: near_ins(l) and l["te_class"] != "Unknown"),
        (Cc0, Ac0, near_cbm), gv(True))
    add("S11_te_unknown_only", "primary; TE Unknown class only",
        te_feat(C, A, extra=lambda c: c["group"] == "Unknown", gsel=lambda l: near_ins(l) and l["te_class"] == "Unknown"),
        (Cc0, Ac0, near_cbm), gv(True))
    add("S12_not_callable_matched", "no callability matching: every isolate x copy pair counted (callable and not)",
        dict(TE0, C=np.ones_like(TE0["C"])), (np.ones_like(Cc0), Ac0, near_cbm), gv(False))
    for nm, ks in (("S14_GRS_only", (0,)), ("S15_subtelo_only", (1,))):
        cn = [COMP_NAMES[k] for k in ks]
        add(nm, "primary restricted to the %s compartment (TE copies, TE INS loci, CBM sites and CBM gain anchors)" % cn[0],
            te_feat(C, A, sel=lambda c, ks=ks: c["comp"] in ks, gsel=lambda l, ks=ks: l["comp"] in ks),
            (Cc0, Ac0, lambda i, ks=ks: s_comp[i] in ks),
            {"minimal": cbm_gain_vec(True, True, None, cn), "maximal": cbm_gain_vec(False, True, None, cn)})
        add(nm + "_gains_unrestricted", "as %s with CBM gains not callability-restricted" % nm,
            te_feat(C, A, sel=lambda c, ks=ks: c["comp"] in ks, gsel=lambda l, ks=ks: l["comp"] in ks),
            (Cc0, Ac0, lambda i, ks=ks: s_comp[i] in ks),
            {"minimal": cbm_gain_vec(True, False, None, cn), "maximal": cbm_gain_vec(False, False, None, cn)})
    add("S13_cbm_gains_a_only", "primary; CBM gains limited to the I-L FAM10 junctions (a)",
        TE0, (Cc0, Ac0, near_cbm), {"minimal": cbm_gain_vec(True, False, "a"), "maximal": cbm_gain_vec(False, False, "a")})

    res = []
    for name, var, desc, te, cf in scen:
        for expo in ("copy_isolate_pairs", "copy_isolate_pairs_x_distance"):
            w = expo.endswith("distance")
            ts_, cs_ = feat_stats(te, d), feat_stats(cf, d)
            dt, dc = ts_["loss"] + ts_["gain"], cs_["loss"] + cs_["gain"]
            Et, Ec = (ts_["expo"], cs_["expo"]) if w else (ts_["pairs"], cs_["pairs"])
            kt, kc = int(round(dt)), int(round(dc))
            r, lo, hi = ratio_ci(kc, Ec, kt, Et)
            blo, bhi, bn = boot_ratio(cf, te, d, np.random.default_rng(SEED), w)
            tl, th = pois_ci(kt)
            cl, ch = pois_ci(kc)
            res.append(dict(scenario=name, cbm_gain_count=var, exposure=expo, description=desc,
                            te_copies=ts_["n_copies"], te_pairs=ts_["pairs"], te_loss=ts_["loss"], te_gain=ts_["gain"],
                            te_copies_lost_ge1=ts_["copies_lost"], te_copies_callable_ge1=ts_["n_copies_callable"],
                            te_rate=dt / Et if Et else np.nan, te_lo=tl / Et if Et else np.nan, te_hi=th / Et if Et else np.nan,
                            cbm_sites=cs_["n_copies"], cbm_pairs=cs_["pairs"], cbm_loss=cs_["loss"], cbm_gain=cs_["gain"],
                            cbm_sites_lost_ge1=cs_["copies_lost"], cbm_sites_callable_ge1=cs_["n_copies_callable"],
                            cbm_rate=dc / Ec if Ec else np.nan, cbm_lo=cl / Ec if Ec else np.nan, cbm_hi=ch / Ec if Ec else np.nan,
                            ratio=r, ratio_lo=lo, ratio_hi=hi, boot_lo=blo, boot_hi=bhi, boot_n=bn))
    fields = list(res[0].keys())
    write_tsv(f"{out}/summary_results.tsv", res, fields)

    # ---- per-copy tables
    write_tsv(f"{out}/te_copies.tsv", [
        dict(copy_id=c["copy_id"], chrom=c["chrom"], start_1p1=c["s"], end_1p1=c["e"], start_1p2=c["s2"], end_1p2=c["e2"],
             family=c["fam"], gff_class=c["cls_raw"], te_class=c["cls"], class_group=c["group"],
             compartment=COMP_NAMES[c["comp"]], tip200=c["tip200"], structural_edit_within_200bp=c["struct"],
             n_callable=int(C[i].sum()), n_absent_del_call=int(A[i].sum()), n_absent_alignment_gap=int(G[i].sum()))
        for i, c in enumerate(copies)],
        ["copy_id", "chrom", "start_1p1", "end_1p1", "start_1p2", "end_1p2", "family", "gff_class", "te_class", "class_group",
         "compartment", "tip200", "structural_edit_within_200bp", "n_callable", "n_absent_del_call", "n_absent_alignment_gap"])
    write_tsv(f"{out}/cbm_sites_turnover.tsv", [
        dict(site=sid, chrom=sites[a]["contig"], pos_1p2=sites[a]["pos_nxOscTipu1.2"], compartment=COMP_NAMES[s_comp[a]],
             tip200=s_tip[a], n_callable_alignment=int(Cc0[a].sum()), n_deleted_callable=int(Ac0[a].sum()),
             n_known_9b=sum(cb_idx[(sid, iso)]["known_9b"] for iso in genomes),
             deleted_in=";".join(g for g, ok in zip(genomes, Ac0[a]) if ok),
             deleted_not_callable=";".join(r[1] for r in CBM_DELS if r[0] == sid and r[2] == "primary" and not cb_idx[(sid, r[1])]["del_flank_anchored"]))
        for a, sid in enumerate(site_ids)],
        ["site", "chrom", "pos_1p2", "compartment", "tip200", "n_callable_alignment", "n_deleted_callable", "n_known_9b",
         "deleted_in", "deleted_not_callable"])
    # ---- loss by stratum
    strata = []

    def stratum(name, val, idx, cbm_idx=None):
        row = dict(stratum=name, value=val, n_copies=len(idx))
        if idx:
            sub_c, sub_a = C[idx], A[idx]
            row.update(callable_pairs=int(sub_c.sum()), absent_pairs=int(sub_a.sum()),
                       loss_per_callable_pair=sub_a.sum() / sub_c.sum() if sub_c.sum() else np.nan,
                       copies_callable_ge1=int(sub_c.any(1).sum()), copies_absent_ge1=int(sub_a.any(1).sum()),
                       frac_copies_absent_ge1=sub_a.any(1).sum() / sub_c.any(1).sum() if sub_c.any(1).sum() else np.nan)
        strata.append(row)

    comps = [(COMP_NAMES[k], lambda c, k=k: c["comp"] == k) for k in range(4)] + [
        ("near_end(GRS+subtelo)", lambda c: c["comp"] in NEAR), ("tip200", lambda c: c["tip200"]), ("all", lambda c: True)]
    for cn, cf in comps:
        base = [i for i, c in enumerate(copies) if cf(c)]
        stratum("compartment", cn, base)
        for gname in ("named", "Unknown"):
            stratum("compartment x class_group", f"{cn}|{gname}", [i for i in base if copies[i]["group"] == gname])
        for cls in sorted({c["cls"] for c in copies}):
            stratum("compartment x class", f"{cn}|{cls}", [i for i in base if copies[i]["cls"] == cls])
    write_tsv(f"{out}/te_loss_by_stratum.tsv", strata,
              ["stratum", "value", "n_copies", "callable_pairs", "absent_pairs", "loss_per_callable_pair", "copies_callable_ge1",
               "copies_absent_ge1", "frac_copies_absent_ge1"])
    # ---- per isolate
    iso_rows = []
    gmin_r, gmax_r, gmax_u, gmin_u = (cbm_gain_vec(True, True), cbm_gain_vec(False, True), cbm_gain_vec(False, False), cbm_gain_vec(True, False))
    nearTE = TE0["idx"]
    nearCB = [a for a in range(len(sites)) if s_comp[a] in NEAR]
    gT = TE0["g"]
    for j, iso in enumerate(genomes):
        cmb, tipb = aln.callable_mb(iso, frame)
        Nt = int(C[nearTE, j].sum())
        lt = int(A[nearTE, j].sum())
        Nc = int(Cc0[nearCB, j].sum())
        lc = int(Ac0[nearCB, j].sum())
        near_mb = (cmb[0] + cmb[1]) / 1e6
        iso_rows.append(dict(
            isolate=iso, patristic_to_CEW1=d[j], callable_Mb_GRS=cmb[0] / 1e6, callable_Mb_subtelo=cmb[1] / 1e6,
            callable_Mb_near_end=near_mb, callable_Mb_arm=cmb[2] / 1e6, callable_Mb_centre=cmb[3] / 1e6, callable_Mb_tip200=tipb / 1e6,
            te_callable_copies_near_end=Nt, te_loss=lt, te_gain=gT[j], te_diff=lt + gT[j],
            te_diff_per_copy=(lt + gT[j]) / Nt if Nt else np.nan, te_diff_per_copy_per_dist=(lt + gT[j]) / Nt / d[j] if Nt else np.nan,
            te_gain_per_cew1_copy=gT[j] / len(nearTE), te_gain_per_callable_Mb=gT[j] / near_mb if near_mb else np.nan,
            cbm_callable_sites=Nc, cbm_loss=lc,
            cbm_gain_max_restricted=gmax_r[j], cbm_gain_max_unrestricted=gmax_u[j],
            cbm_gain_min_restricted=gmin_r[j], cbm_gain_min_unrestricted=gmin_u[j],
            cbm_diff_max_restricted=lc + gmax_r[j], cbm_diff_max_unrestricted=lc + gmax_u[j],
            cbm_diff_per_site_max_unrestricted=(lc + gmax_u[j]) / Nc if Nc else np.nan,
            cbm_diff_per_site_per_dist_max_unrestricted=(lc + gmax_u[j]) / Nc / d[j] if Nc else np.nan,
            cbm_gain_per_cew1_site_max_unrestricted=gmax_u[j] / len(nearCB),
            cbm_gain_per_callable_Mb_max_unrestricted=gmax_u[j] / near_mb if near_mb else np.nan,
            cbm_gain_per_callable_Mb_max_restricted=gmax_r[j] / near_mb if near_mb else np.nan))
    write_tsv(f"{out}/isolate_summary.tsv", iso_rows, list(iso_rows[0].keys()))
    # ---- loci lifted, label concordance, structural flags
    write_tsv(f"{out}/te_loci_1p2.tsv", [
        dict(locus_id=l["locus_id"], chrom=l["chrom"], type=l["type"], family=l["fam"], te_class=l["te_class"], start_1p1=l["s"],
             start_1p2=l["s2"], end_1p2=l["e2"], n_isolates=len(l["isolates"]), compartment_control_label=l["old_comp"],
             compartment_1p2=COMP_NAMES[l["comp"]], tip200=l["tip200"], structural_edit_within_200bp=l["struct"]) for l in loci],
        ["locus_id", "chrom", "type", "family", "te_class", "start_1p1", "start_1p2", "end_1p2", "n_isolates",
         "compartment_control_label", "compartment_1p2", "tip200", "structural_edit_within_200bp"])
    conc = Counter((l["old_comp"], COMP_NAMES[l["comp"]]) for l in loci)
    write_tsv(f"{out}/compartment_label_concordance.tsv",
              [dict(control_label=a, label_1p2=b, n_loci=n) for (a, b), n in sorted(conc.items())], ["control_label", "label_1p2", "n_loci"])
    flags = [dict(kind="copy", id=c["copy_id"], chrom=c["chrom"], start_1p1=c["s"], end_1p1=c["e"], family=c["fam"]) for c in copies if c["struct"]]
    flags += [dict(kind="locus_" + l["type"], id=l["locus_id"], chrom=l["chrom"], start_1p1=l["s"], end_1p1=l["e"], family=l["fam"]) for l in loci if l["struct"]]
    write_tsv(f"{out}/structural_edit_flags.tsv", flags, ["kind", "id", "chrom", "start_1p1", "end_1p1", "family"])
    # ---- locus-level (naive) comparison and counts
    nl = []
    for scope, sel_c, sel_l, sel_s in (("near_end", near_te, near_ins, near_cbm), ("tip200", tip_te, tip_ins, tip_cbm)):
        ci = [i for i, c in enumerate(copies) if sel_c(c)]
        lost_loci = {l["locus_id"] for l in dels if sel_l(l)}
        ins_loci = [l for l in ins if sel_l(l)]
        sc = [a for a in range(len(sites)) if sel_s(a)]
        nl.append(dict(scope=scope, te_copies=len(ci), te_del_loci=len(lost_loci), te_ins_loci=len(ins_loci),
                       te_copies_absent_ge1_callable=int(A[ci].any(1).sum()), cbm_sites=len(sc),
                       cbm_sites_with_deletion=int(Ac0[sc].any(1).sum()),
                       cbm_new_positions_minimal=int(round(sum(r["share"] for r in gain_rows))),
                       cbm_new_positions_maximal=len(gain_rows)))
    write_tsv(f"{out}/locus_level_counts.tsv", nl, list(nl[0].keys()))
    # merged-unit counts
    cnt = dict(copies_unmerged=len(copies), units_merged_gap200=len(units),
               tegroup_values=len({c["tegroup"] for c in copies if c["tegroup"]}),
               tegroup_rows=sum(1 for c in copies if c["tegroup"]),
               copies_by_compartment={COMP_NAMES[k]: sum(1 for c in copies if c["comp"] == k) for k in range(4)},
               copies_tip200=sum(c["tip200"] for c in copies))
    write_manifest(out, P, genomes, res, cnt)
    return dict(counts=cnt, res=res, iso_rows=iso_rows, P=P, genomes=genomes, d=d)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "paf":
        cmd_paf(sys.argv[2], sys.argv[3])
    elif cmd == "analyse":
        r = cmd_analyse(sys.argv[2])
        print(r["counts"])
    else:
        raise SystemExit(f"unknown subcommand {cmd}")
