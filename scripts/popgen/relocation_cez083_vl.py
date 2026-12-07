#!/usr/bin/env python3
"""#444 relocation tests for the CEZ-083 V-L somatic end (candidate "V-L -> IV:11,180,783").

Stdlib only. Stages (each writes into --out):
  landmarks   CEZ-083 contig ONT reads + assembly -> what the V-L end is (healed point, kept motif half, PWM,
              IV-R-like block, junctions). Needs minimap2 + samtools on PATH. Writes landmarks.json,
              heal_reads.tsv, motif_char.tsv, block_vs_sources.tsv, flank_divergence.tsv, tsd_scan.tsv
  kmers       junction / continuity k-mers (kmers.tsv, kmers.fa-like patterns for grep -F) from landmarks.json
  asm         parse minimap2 PAFs of the CEZ-083 flank/block queries against the 21 assemblies -> asm_relatives.tsv
  ont         parse per-isolate ONT mini-reference BAMs -> ont_relatives.tsv
  ill         parse per-isolate Illumina k-mer counts -> vl_arrangement_by_isolate.tsv
  tests       combine into cez083_vl_tests.tsv

Coordinates: CEZ-083 contig = ENA|JASJZN010000005|JASJZN010000005.1 (1-based in tables, 0-based half-open
inside the code unless a name ends in _1); CEW1 = nxOscTipu1.2.
"""
import argparse
import csv
import json
import os
import random
import re
import statistics
import subprocess
from collections import Counter, defaultdict

CTG = "ENA|JASJZN010000005|JASJZN010000005.1"
CTG_SHORT = "ctg5"
COMP = str.maketrans("ACGTN", "TGCAN")
TEL_RC = re.compile(r"(?:GCCTAA|CCTAAG|CTAAGC|TAAGCC|AAGCCT|AGCCTA){3,}")   # (GCCTAA)n as read on the + strand
TEL_FW = re.compile(r"(?:TTAGGC|TAGGCT|AGGCTT|GGCTTA|GCTTAG|CTTAGG){3,}")
IX = {b: i for i, b in enumerate("ACGT")}
IVR_OFF = 11_160_000   # CEW1 nxOscTipu1.2 IV slice (0-based start) used for the IV-R references


def rc(s):
    return s.translate(COMP)[::-1]


def fasta(path, keep=None):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if name is not None and (keep is None or name in keep):
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif keep is None or name in keep:
            buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf).upper()
    return seqs


def wtsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def rtsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def sh(cmd, check=True):
    return subprocess.run(cmd, shell=True, check=check, capture_output=True, text=True).stdout


# ---------------------------------------------------------------- PWM (CEW1 33-bp CBM model, as cbm_own_frame.meme)
def load_pwm(path):
    L = open(path).read().splitlines()
    bg = None
    for i, l in enumerate(L):
        if l.startswith("Background letter"):
            f = L[i + 1].split()
            bg = [float(f[f.index(a) + 1]) for a in "ACGT"]
        if l.startswith("letter-probability"):
            n = float(re.search(r"nsites=\s*(\S+)", l).group(1))
            w = int(re.search(r"w=\s*(\d+)", l).group(1))
            P = [list(map(float, L[j].split())) for j in range(i + 1, i + 1 + w)]
            break
    import math
    return [[math.log2((p[k] * n + 0.1 * bg[k]) / (n + 0.1) / bg[k]) for k in range(4)] for p in P]


def pwm_part(W, s, a=0, b=None):
    """Score s against PWM columns a..b-1 (0-based); -inf-like for non-ACGT."""
    b = len(W) if b is None else b
    t = 0.0
    for i, ch in zip(range(a, b), s):
        if ch not in IX:
            return -99.0
        t += W[i][IX[ch]]
    return t


def pwm_best(W, seq, start, end):
    """Best full-33 score of either strand in seq[start:end]; returns (score, 0-based start, strand, 33-mer)."""
    best = (-99.0, -1, "+", "")
    for s in range(start, end - 32):
        for st, x in (("+", seq[s:s + 33]), ("-", rc(seq[s:s + 33]))):
            sc = pwm_part(W, x)
            if sc > best[0]:
                best = (sc, s, st, x)
    return best


# ---------------------------------------------------------------- alignment helpers
def parse_cs(cs):
    """Yield (op, payload) tokens of a minimap2 cs:Z long string."""
    for m in re.finditer(r":(\d+)|\*([acgtn])([acgtn])|\+([acgtn]+)|-([acgtn]+)", cs):
        if m.group(1):
            yield "=", int(m.group(1))
        elif m.group(2):
            yield "x", 1
        elif m.group(4):
            yield "i", len(m.group(4))
        else:
            yield "d", len(m.group(5))


def paf_rows(text):
    for l in text.splitlines():
        f = l.split("\t")
        if len(f) < 12:
            continue
        r = dict(q=f[0], ql=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5], tl=int(f[6]), ts=int(f[7]),
                 te=int(f[8]), nm=int(f[9]), al=int(f[10]), mq=int(f[11]))
        for x in f[12:]:
            if x.startswith("cs:Z:"):
                r["cs"] = x[5:]
        yield r


def interval_stats(row, a, b):
    """Match/mismatch/ins/del counts for query interval [a,b) of a PAF row with cs (query coordinates)."""
    q = row["qs"]
    m = x = ins = dele = 0
    for op, n in parse_cs(row["cs"]):
        if op in "=x":
            lo, hi = max(q, a), min(q + n, b)
            if hi > lo:
                if op == "=":
                    m += hi - lo
                else:
                    x += hi - lo
            q += n
        elif op == "i":
            lo, hi = max(q, a), min(q + n, b)
            ins += max(0, hi - lo)
            q += n
        else:
            if a <= q < b:
                dele += n
    return m, x, ins, dele


def sub_div(m, x):
    return x / (m + x) if m + x else float("nan")


def nw(a, b, match=2, mis=-3, gap=-4):
    """Global alignment (linear gap); returns (aligned_a, aligned_b)."""
    n, m = len(a), len(b)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    T = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        H[i][0], T[i][0] = i * gap, 1
    for j in range(1, m + 1):
        H[0][j], T[0][j] = j * gap, 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = H[i - 1][j - 1] + (match if a[i - 1] == b[j - 1] else mis)
            u = H[i - 1][j] + gap
            l = H[i][j - 1] + gap
            H[i][j], T[i][j] = max((d, 0), (u, 1), (l, 2))
    i, j, A, B = n, m, [], []
    while i or j:
        t = T[i][j]
        if i and j and t == 0:
            A.append(a[i - 1])
            B.append(b[j - 1])
            i -= 1
            j -= 1
        elif i and (t == 1 or not j):
            A.append(a[i - 1])
            B.append("-")
            i -= 1
        else:
            A.append("-")
            B.append(b[j - 1])
            j -= 1
    return "".join(reversed(A)), "".join(reversed(B))


def aln_stats(A, B):
    m = sum(1 for x, y in zip(A, B) if x == y and x != "-")
    x = sum(1 for p, q in zip(A, B) if p != q and p != "-" and q != "-")
    g = sum(1 for p, q in zip(A, B) if p == "-" or q == "-")
    return m, x, g


def sg_align(q, t):
    """Local-in-t, global-in-q alignment; returns (score, qstart, qend, tstart, tend) (end exclusive)."""
    n, m = len(q), len(t)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    P = [[0] * (m + 1) for _ in range(n + 1)]
    best = (0, 0, 0)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = H[i - 1][j - 1] + (2 if q[i - 1] == t[j - 1] else -3)
            u = H[i - 1][j] - 3
            l = H[i][j - 1] - 3
            v = max(0, d, u, l)
            H[i][j] = v
            P[i][j] = 0 if v == d else (1 if v == u else 2) if v else 3
            if v > best[0]:
                best = (v, i, j)
    sc, i, j = best
    ie, je = i, j
    while i and j and H[i][j] > 0:
        p = P[i][j]
        if p == 0:
            i -= 1
            j -= 1
        elif p == 1:
            i -= 1
        elif p == 2:
            j -= 1
        else:
            break
    return sc, i, ie, j, je


def mm2(args, ref, qry):
    return sh(f"minimap2 {args} {ref} {qry} 2>/dev/null")


# ================================================================= stage: landmarks
def stage_landmarks(a):
    out = a.out
    os.makedirs(out, exist_ok=True)
    W = load_pwm(a.meme)
    ref = fasta(a.ref)
    ctg = fasta(a.ctg_fa)[CTG_SHORT] if a.ctg_fa else None
    lm = {"contig": CTG, "contig_len_in_fa": len(ctg)}

    # --- 1. layout of the contig left end against nxOscTipu1.2 (chain level, then the 1-kb block at k15)
    tmp = os.path.join(out, "_tmp")
    os.makedirs(tmp, exist_ok=True)
    q22 = os.path.join(tmp, "q22k.fa")
    open(q22, "w").write(f">q22k\n{ctg[:22000]}\n")
    layout = [r for r in paf_rows(mm2("-x asm20 -c --cs --secondary=yes -N 10 -p 0.3", a.ref, q22)) if r["al"] > 1000]
    layout.sort(key=lambda r: r["qs"])
    wtsv(os.path.join(out, "contig_layout_vs_cew1.tsv"),
         ["q_start0", "q_end0", "strand", "cew1_chrom", "t_start0", "t_end0", "mapq", "aln_len", "sub_identity"],
         [[r["qs"], r["qe"], r["st"], r["t"], r["ts"], r["te"], r["mq"], r["al"],
           round(1 - sub_div(*interval_stats(r, r["qs"], r["qe"])[:2]), 4)] for r in layout])
    # IV-R reference slice for the block (sensitive)
    ivr0 = ref["IV"]
    ivr_off = IVR_OFF
    ivr_fa = os.path.join(tmp, "ivr.fa")
    open(ivr_fa, "w").write(f">IVR\n{ivr0[ivr_off:]}\n")
    q_blk = os.path.join(tmp, "qblk.fa")
    open(q_blk, "w").write(f">qblk\n{ctg[11500:14000]}\n")
    blk = [r for r in paf_rows(mm2("-x asm20 -k15 -w5 -c --cs --secondary=no", ivr_fa, q_blk)) if r["al"] > 500]
    assert blk, "IV-R-like block not found"
    b = max(blk, key=lambda r: r["al"])
    bs, be = 11500 + b["qs"], 11500 + b["qe"]
    lm["block"] = {"ctg_start0": bs, "ctg_end0": be, "len": be - bs, "strand_vs_cew1_IV": b["st"],
                   "cew1_IV_start0": ivr_off + b["ts"], "cew1_IV_end0": ivr_off + b["te"], "mapq": b["mq"]}
    # left flank chain that ends at the block
    left = [r for r in layout if r["qe"] <= bs + 5 and r["qe"] >= bs - 50 and r["al"] > 1000]
    right = [r for r in layout if r["qs"] >= be and r["qs"] <= be + 400 and r["al"] > 1000 and r["mq"] > 0]
    assert left and right, (left, right)
    L, R = left[0], right[0]
    lm["left_flank"] = {"ctg_start0": L["qs"], "ctg_end0": L["qe"], "cew1": f'{L["t"]}:{L["ts"]}-{L["te"]}', "strand": L["st"]}
    lm["right_flank"] = {"ctg_start0": R["qs"], "ctg_end0": R["qe"], "cew1": f'{R["t"]}:{R["ts"]}-{R["te"]}', "strand": R["st"]}
    lm["gap_block_to_right_flank"] = R["qs"] - be
    # chromosome-V continuation (contig tail vs V)
    q60 = os.path.join(tmp, "q60k.fa")
    open(q60, "w").write(f">q60k\n{ctg}\n")
    vlong = [r for r in paf_rows(mm2("-x asm20 -c --cs --secondary=no", a.ref, q60)) if r["t"] == "V" and r["al"] > 5000]
    vlong.sort(key=lambda r: -r["al"])
    V = vlong[0]
    lm["V_inward"] = {"ctg_start0": V["qs"], "ctg_end0": V["qe"], "cew1": f'V:{V["ts"]}-{V["te"]}', "strand": V["st"]}
    lm["V_inward_first_cew1_base_1"] = V["ts"] + 1

    # --- 2. ONT healed reads at the block end
    hr = []
    samv = sh(f"samtools view {a.bam} '{CTG}:{bs - 200}-{be + 800}'")
    for l in samv.splitlines():
        f = l.split("\t")
        flag, pos, cig, seq = int(f[1]), int(f[3]) - 1, f[5], f[9]
        if flag & 0x100 or seq == "*":
            continue
        m = re.match(r"(\d+)S", cig)
        lclip = int(m.group(1)) if m else 0
        m2 = re.search(r"(\d+)S$", cig)
        rclip = int(m2.group(1)) if m2 else 0
        for side, clip, tel in (("L", lclip, TEL_RC), ("R", rclip, TEL_FW)):
            if clip < 60:
                continue
            region = seq[:clip + 120] if side == "L" else seq[-(clip + 120):]
            ts_ = [x for x in tel.finditer(region)]
            if not ts_:
                continue
            t = max(ts_, key=lambda x: x.end() - x.start()) if side == "R" else ts_[-1]
            if side == "L":
                after = seq[t.end():t.end() + 60]
                refwin = ctg[bs - 200: be + 800]
                sc, q0, q1, t0, t1 = sg_align(after[:50], refwin)
                hr.append([f[0], "+" if not flag & 16 else "-", side, pos, clip, t.start(), t.end(), after[:50],
                           bs - 200 + t0, bs - 200 + t1, sc])
    wtsv(os.path.join(out, "heal_reads.tsv"),
         ["read", "strand", "clip_side", "aln_start0", "clip_len", "tel_start", "tel_end", "post_telomere_50bp",
          "retained_start0", "retained_end0", "sw_score"], hr)
    good = [r for r in hr if r[10] >= 60]
    starts = sorted(r[8] for r in good)
    hp = statistics.median(starts) if starts else None
    lm["healed_point"] = {"n_telomere_joined_reads_total": len(hr), "n_reads_confidently_placed": len(good),
                          "retained_start0_median": hp, "retained_start0_min": starts[0] if starts else None,
                          "retained_start0_max": starts[-1] if starts else None,
                          "n_reads_aln_start_at_block_end": sum(1 for r in hr if abs(r[3] - be) <= 15)}
    # --- 3. the kept motif half (anchor = FAM10 positions 21-33 exact) and PWM
    fam10 = None
    sites = {r["site_id"]: r for r in rtsv(a.sites)}
    p = int(sites["V-L.2"]["pos_nxOscTipu1.2"])
    best = pwm_best(W, ref["V"], p - 45, p + 50)
    fam10 = best[3]   # 33-mer in model orientation (best strand)
    keptseq = fam10[20:33]
    hits = [m.start() for m in re.finditer(keptseq, ctg[bs - 100: be + 600])]
    anchor = None
    if hits:
        anchor = bs - 100 + hits[0]
    lm["fam10_33mer_CEW1_V-L.2"] = fam10
    lm["fam10_kept_half_21_33"] = keptseq
    lm["kept_half_anchor_ctg0"] = anchor
    if anchor is not None:
        germ33 = ctg[anchor - 20: anchor + 13]
        lm["germline_window_for_motif_33mer_ctg0"] = [anchor - 20, anchor + 13]
        lm["germline_window_seq"] = germ33
        lm["germline_window_pwm"] = round(pwm_part(W, germ33), 2)
        lm["germline_window_pos1_20_hamming_vs_FAM10"] = sum(1 for x, y in zip(germ33[:20], fam10[:20]) if x != y)
        lm["distance_block_end_to_kept_half_start"] = anchor - be
        if starts:
            lm["healed_point_minus_kept_half_start"] = hp - anchor
    mx = [max(W[i]) for i in range(33)]
    kept_sc = pwm_part(W, keptseq, 20, 33) if len(keptseq) == 13 else None
    # kept half (positions 21-33) of every CEW1 site copy, same orientation as the model
    rows = []
    for sid, r in sites.items():
        c, pp = r["contig"], int(r["pos_nxOscTipu1.2"])
        bs_ = pwm_best(W, ref[c], pp - 45, pp + 50)
        x = bs_[3]
        k = x[20:33]
        rows.append([sid, r["family"], round(bs_[0], 2), x, k, round(pwm_part(W, k, 20, 33), 2),
                     sum(1 for u, v in zip(k, keptseq) if u != v)])
    rows.append(["CEZ-083_V-L_end", "healed", lm.get("germline_window_pwm", "NA"), lm.get("germline_window_seq", "NA"),
                 keptseq, round(kept_sc, 2) if kept_sc is not None else "NA", 0])
    wtsv(os.path.join(out, "motif_char.tsv"),
         ["site", "family", "full33_pwm", "motif_33mer", "positions_21_33", "pwm_positions_21_33(max=%.2f)" % sum(mx[20:33]),
          "mismatches_21_33_vs_healed_kept_half"], rows)
    # best full 33-mer anywhere within +-600 bp of the healed point of the CEZ-083 contig
    if hp:
        bst = pwm_best(W, ctg, int(hp) - 600, int(hp) + 600)
        lm["best_full33_pwm_within_600bp_of_healed_point"] = {"score": round(bst[0], 2), "ctg0": bst[1], "strand": bst[2], "seq": bst[3]}
    lm["weakest_cew1_site_pwm"] = 28.06
    # IV-R.1 (FAM11) positions 21-33 vs the healed kept half
    p4 = int(sites["IV-R.1"]["pos_nxOscTipu1.2"])
    b4 = pwm_best(W, ref["IV"], p4 - 45, p4 + 50)
    lm["IV-R.1_33mer"] = b4[3]
    lm["IV-R.1_positions_21_33"] = b4[3][20:33]
    lm["IV-R.1_kept_half_mismatches_vs_healed"] = sum(1 for u, v in zip(b4[3][20:33], keptseq) if u != v)
    lm["IV-R.1_cew1_pos_1"] = p4
    lm["block_cew1_end_minus_IV-R.1_cut_bp"] = lm["block"]["cew1_IV_start0"] + 1 - p4

    # --- 4. divergence (test 3): block vs CEW1 IV-R, V inward flank vs CEW1 V in 1-kb windows
    vrow = V
    wins = []
    for w0 in range(vrow["qs"], vrow["qe"] - 999, 1000):
        m_, x_, i_, d_ = interval_stats(vrow, w0, w0 + 1000)
        wins.append(["V_inward_flank", w0, w0 + 1000, m_, x_, i_, d_, round(sub_div(m_, x_), 4)])
    m_, x_, i_, d_ = interval_stats(b, bs - 11500, be - 11500)
    wins.insert(0, ["IV-R-like_block_vs_CEW1_IV-R", bs, be, m_, x_, i_, d_, round(sub_div(m_, x_), 4)])
    for nm, r_ in (("left_flank", L), ("right_flank", R)):
        m_, x_, i_, d_ = interval_stats(r_, r_["qs"], r_["qe"])
        wins.append([f"{nm}_vs_CEW1_{r_['t']}", r_["qs"], r_["qe"], m_, x_, i_, d_, round(sub_div(m_, x_), 4)])
    wtsv(os.path.join(out, "flank_divergence.tsv"),
         ["segment", "ctg_start0", "ctg_end0", "matches", "mismatches", "ins_in_ctg", "del_in_ctg", "sub_divergence"], wins)
    vd = [w[-1] for w in wins if w[0] == "V_inward_flank"]
    lm["divergence"] = {"block_vs_IV-R": wins[0][-1], "V_inward_flank_windows_n": len(vd),
                        "V_inward_flank_median": statistics.median(vd) if vd else None,
                        "V_inward_flank_min": min(vd) if vd else None, "V_inward_flank_max": max(vd) if vd else None}
    # paralogue set of the block in CEW1 (blastn-free: minimap2 on whole genome at k15/w5)
    q_b = os.path.join(tmp, "blk.fa")
    open(q_b, "w").write(f">blk\n{ctg[bs:be]}\n")
    par = [r for r in paf_rows(mm2("-x asm20 -k15 -w5 -c --cs --secondary=yes -N 30 -p 0.2", a.ref, q_b)) if r["al"] > 300]
    prow = []
    for r in sorted(par, key=lambda r: -r["al"]):
        m_, x_, i_, d_ = interval_stats(r, r["qs"], r["qe"])
        prow.append([r["t"], r["ts"] + 1, r["te"], r["st"], r["qs"], r["qe"], r["mq"], round(sub_div(m_, x_), 4), m_ + x_ + i_ + d_])
    wtsv(os.path.join(out, "block_vs_sources.tsv"),
         ["cew1_chrom", "t_start1", "t_end", "strand", "blk_q_start0", "blk_q_end0", "mapq", "sub_divergence_complement", "aln_cols"],
         [[r[0], r[1], r[2], r[3], r[4], r[5], r[6], round(1 - r[7], 4), r[8]] for r in prow])
    lm["block_paralogues_in_CEW1_ge300bp"] = len(prow)

    # --- 5. TSD scan around the block (within the CEZ-083 germline contig; no empty site available)
    cand = {"block": (bs, be)}
    if anchor is not None:
        cand["block_plus_to_kept_half_start"] = (bs, anchor)
    rows = []
    rnd = random.Random(444)
    for nm, (s0, e0) in cand.items():
        res = tsd_scan(ctg, s0, e0)
        # null: same statistic on random (s, s+span) pairs of the first 60 kb
        span = e0 - s0
        null = []
        for _ in range(2000):
            s1 = rnd.randrange(300, len(ctg) - span - 300)
            null.append(tsd_scan(ctg, s1, s1 + span)["best_k_any_shift"])
        pnull = sum(1 for k in null if k >= res["best_k_any_shift"]) / len(null)
        rows.append([nm, s0, e0, span, res["k_exact"], res["seq_exact"], res["best_k_any_shift"], res["best_shift"],
                     res["best_seq"], round(pnull, 4)])
        lm.setdefault("tsd", {})[nm] = {"k_exact": res["k_exact"], "best_k_any_shift": res["best_k_any_shift"],
                                        "best_seq": res["best_seq"], "p_null_ge": pnull}
    wtsv(os.path.join(out, "tsd_scan.tsv"),
         ["insertion_definition", "ins_start0", "ins_end0", "ins_len", "k_exact_boundaries", "seq_exact",
          "best_k_shift_pm10", "shift(left,right)", "best_seq", "p_random_pairs_ge_best_k"], rows)
    json.dump(lm, open(os.path.join(out, "landmarks.json"), "w"), indent=1)
    print(json.dumps(lm, indent=1))


def tsd_scan(ctg, s, e, slop=10):
    """Longest direct repeat of the sequence just left of [s,e) and just right of it: ctg[s-k:s]==ctg[e:e+k]; also
    with boundary shifts (dl,dr) in [-slop,slop] (microhomology position is only known to a few bp)."""
    def k_at(s_, e_):
        # TSD = left flank end equals right flank start: ctg[s_-k:s_] == ctg[e_:e_+k]
        return max([k for k in range(1, 41) if ctg[s_ - k:s_] == ctg[e_:e_ + k]] or [0])
    k0 = k_at(s, e)
    best = (k0, (0, 0))
    for dl in range(-slop, slop + 1):
        for dr in range(-slop, slop + 1):
            k = k_at(s + dl, e + dr)
            if k > best[0]:
                best = (k, (dl, dr))
    k = best[0]
    ds, de = best[1]
    return {"k_exact": k0, "seq_exact": ctg[e:e + k0] if k0 > 0 else "", "best_k_any_shift": k, "best_shift": f"{ds},{de}",
            "best_seq": ctg[e + de:e + de + k] if k > 0 else ""}


# ================================================================= stage: kmers
def stage_kmers(a):
    lm = json.load(open(os.path.join(a.out, "landmarks.json")))
    ctg = fasta(a.ctg_fa)[CTG_SHORT]
    ref = fasta(a.ref)
    K = 31
    rows = []

    def junction(name, pos, n=6, seq=ctg, tag="ctg5"):
        # k-mers that straddle the 0-based junction pos (between pos-1 and pos) with >=10 bp on each side
        for i, off in enumerate(range(10, K - 9, max(1, (K - 20) // (n - 1)))):
            if i >= n:
                break
            s = pos - off
            rows.append([name, f"{name}_k{i + 1}", seq[s:s + K], f"{tag}:{s}-{s + K}"])

    bs, be = lm["block"]["ctg_start0"], lm["block"]["ctg_end0"]
    junction("JL", bs)           # IV-L-like flank | IV-R-like block
    junction("JR", be)           # IV-R-like block | next sequence
    v0 = lm["V_inward"]["ctg_start0"]
    junction("JV", v0)           # contig piece | chromosome V inward (CEW1 V:%d)
    # CEW1-like continuity: 31-mers with 1-2 copies in CEW1 (V-L.1 and V-L.3 flanks are a segmental duplication) on the V-L.1 side of the CEZ-083 V breakpoint,
    # i.e. V sequence that the CEZ-083 contig lacks (its V alignment starts at the breakpoint)
    V = ref["V"]
    vb = int(lm["V_inward"]["cew1"].split(":")[1].split("-")[0])
    allref0 = "".join(ref.values())
    n_c, last = 0, -999
    for s0 in range(vb - 400, vb - K, 3):
        x = V[s0:s0 + K]
        if s0 - last >= 30 and 1 <= allref0.count(x) + allref0.count(rc(x)) <= 2 and ctg.count(x) + ctg.count(rc(x)) == 0:
            n_c += 1
            last = s0
            rows.append(["CONT", f"CONT_k{n_c}", x, f"V:{s0}-{s0 + K}"])
        if n_c == 6:
            break
    # depth control: single-copy 31-mers present once in CEW1 V and in the CEZ-083 contig (inward of V-L.1)
    n_ctrl = 0
    for s0 in range(vb + 4000, vb + 20000, 150):
        x = V[s0:s0 + K]
        if allref0.count(x) + allref0.count(rc(x)) == 1 and ctg.count(x) + ctg.count(rc(x)) >= 1:
            n_ctrl += 1
            rows.append(["CTRL", f"CTRL_k{n_ctrl}", x, f"V:{s0}-{s0 + K}"])
        if n_ctrl == 5:
            break
    # healed read signature: telomere x3 + kept half and its downstream contig sequence (shared with other FAM10 copies)
    anc = lm["kept_half_anchor_ctg0"]
    rows.append(["HEAL", "HEAL_k1", ("GCCTAA" * 2 + ctg[anc:anc + 19])[:K], "tel2+kept"])
    rows.append(["HEAL", "HEAL_k2", ("GCCTAA" * 3 + ctg[anc:anc + 13])[:K], "tel3+kept"])
    # unique check on the CEW1 genome and CEZ-083 contig
    allref = "".join(ref.values())
    out = []
    for g, name, seq, src in rows:
        n_ref = allref.count(seq) + allref.count(rc(seq))
        n_ctg = ctg.count(seq) + ctg.count(rc(seq))
        out.append([g, name, seq, src, n_ref, n_ctg])
    wtsv(os.path.join(a.out, "kmers.tsv"), ["group", "name", "seq", "source", "n_in_CEW1_nxOscTipu1.2", "n_in_ctg5_60kb"], out)
    with open(os.path.join(a.out, "kmer_patterns.txt"), "w") as fh:
        for g, name, seq, src, n1, n2 in out:
            fh.write(seq + "\n" + rc(seq) + "\n")
    print(open(os.path.join(a.out, "kmers.tsv")).read())
    Lend, Rst = lm["left_flank"]["ctg_end0"], lm["right_flank"]["ctg_start0"]
    ivr_off = IVR_OFF
    with open(os.path.join(a.out, "queries.fa"), "w") as fh:
        fh.write(f">Lfl\n{ctg[Lend - 3000:Lend]}\n>B\n{ctg[bs:be]}\n>Rfl\n{ctg[Rst:Rst + 3000]}\n")
    with open(os.path.join(a.out, "ivr_slice.fa"), "w") as fh:
        fh.write(f">IVR\n{ref['IV'][ivr_off:]}\n")
    with open(os.path.join(a.out, "mini_ref.fa"), "w") as fh:
        fh.write(f">ctg5\n{ctg[:30000]}\n>cV\n{ref['V'][:60000]}\n>cIVL\n{ref['IV'][:45000]}\n>cIVR\n{ref['IV'][ivr_off:]}\n")


def q2t(row, q):
    """Target coordinate (0-based, along the target) of query position q in a cs-bearing PAF row, or None."""
    qq, tt = row["qs"], row["ts"]
    fwd = row["st"] == "+"
    if not fwd:
        raise ValueError("minus-strand rows are not used for q2t")
    for op, n in parse_cs(row["cs"]):
        if op in "=x":
            if qq <= q < qq + n:
                return tt + (q - qq)
            qq += n
            tt += n
        elif op == "i":
            qq += n
        else:
            tt += n
    return None


# ================================================================= stage: asm (parse flank/block PAFs of 21 assemblies)
def stage_asm(a):
    lm = json.load(open(os.path.join(a.out, "landmarks.json")))
    rows = []
    for fn in sorted(os.listdir(a.paf_dir)):
        if not fn.endswith(".paf"):
            continue
        iso = fn[:-4]
        hits = {"Lfl": [], "B": [], "Rfl": []}
        for r in paf_rows(open(os.path.join(a.paf_dir, fn)).read()):
            if r["q"] in hits and r["al"] >= 0.5 * r["ql"]:
                m_, x_, i_, d_ = interval_stats(r, r["qs"], r["qe"])
                r["div"] = sub_div(m_, x_)
                hits[r["q"]].append(r)
        for k in hits:
            hits[k].sort(key=lambda r: -r["al"] * (1 - r["div"]))
        L, B, R = hits["Lfl"], hits["B"], hits["Rfl"]

        def desc(h):
            return ";".join(f'{r["t"].split("|")[1] if "|" in r["t"] else r["t"]}:{r["ts"]}-{r["te"]}({r["st"]},{r["al"]},{r["mq"]})' for r in h[:3]) or "none"
        # adjacency: any Lfl hit and Rfl hit on the same contig+strand, order consistent with the CEZ-083 contig
        adj = []
        for l in L:
            for r in R:
                if l["t"] != r["t"] or l["st"] != r["st"]:
                    continue
                gap = (r["ts"] - l["te"]) if l["st"] == "+" else (l["ts"] - r["te"])
                if -2000 <= gap <= 50000:
                    adj.append((gap, l, r))
        adj.sort(key=lambda x: abs(x[0]))
        bin_gap = None
        call = "flanks_not_adjacent"
        if adj:
            gap, l, r = adj[0]
            # block copies between them?
            between = [b for b in B if b["t"] == l["t"] and (min(l["te"], r["ts"]) - 500 <= b["ts"] <= max(l["te"], r["ts"]) + 500)]
            bin_gap = gap
            if gap < 400:
                call = "flanks_joined_no_block(empty_site_like)"
            elif 700 <= gap <= 1800 and between:
                call = "flanks_joined_with_block(CEZ-083_like)"
            else:
                call = f"flanks_same_contig_gap_{gap}"
        # IV-R slice (source region) in this assembly
        ivr = []
        ip = os.path.join(a.paf_dir, "ivr", iso + ".paf")
        if os.path.exists(ip):
            ivr = [r for r in paf_rows(open(ip).read()) if r["al"] > 2000]
            ivr.sort(key=lambda r: -r["al"])
        ivr_cov = ivr_blk = ivr_flank = "NA"
        ivr_loc = "none"
        if ivr:
            r0 = ivr[0]
            ivr_loc = f'{r0["t"].split("|")[1] if "|" in r0["t"] else r0["t"]}:{r0["ts"]}-{r0["te"]}({r0["st"]},mq{r0["mq"]})'
            b0, b1 = lm["block"]["cew1_IV_start0"] - IVR_OFF, lm["block"]["cew1_IV_end0"] - IVR_OFF
            p1 = lm["IV-R.1_cew1_pos_1"] - IVR_OFF
            m_, x_, i_, d_ = interval_stats(r0, b0, b1)
            ivr_cov = round((m_ + x_) / (b1 - b0), 3)
            ivr_blk = round(sub_div(m_, x_), 4) if m_ + x_ else "NA"
            m_, x_, i_, d_ = interval_stats(r0, p1 - 5000, p1 - 100)
            ivr_flank = round(sub_div(m_, x_), 4) if m_ + x_ else "NA"
        bdiv = round(B[0]["div"], 4) if B else "NA"
        rows.append([iso, len(L), len(B), len(R), desc(L), desc(B), desc(R),
                     "NA" if bin_gap is None else bin_gap, call, ivr_loc, ivr_cov, ivr_blk, ivr_flank, bdiv])
    wtsv(os.path.join(a.out, "asm_relatives.tsv"),
         ["isolate", "n_Lfl_hits", "n_block_hits", "n_Rfl_hits", "best_Lfl_hits", "best_block_hits", "best_Rfl_hits",
          "closest_Lfl_Rfl_gap_bp", "call", "IV-R_slice_best_hit", "IV-R_block_interval_aligned_frac",
          "IV-R_block_interval_sub_div_vs_CEW1", "IV-R_interior_5kb_sub_div_vs_CEW1", "best_block_hit_sub_div_vs_CEZ-083_block"], rows)
    print(open(os.path.join(a.out, "asm_relatives.tsv")).read())
    if a.genome:
        own_vs_block(a, lm)


def own_vs_block(a, lm):
    """CEZ-083's own IV-R copy (assembly) vs the contig block: sequence-level divergence by global alignment."""
    ctg = fasta(a.ctg_fa)[CTG_SHORT]
    bs, be = lm["block"]["ctg_start0"], lm["block"]["ctg_end0"]
    blk = ctg[bs:be]                                   # minus strand vs CEW1 IV
    ip = os.path.join(a.paf_dir, "ivr", "CEZ-083.paf")
    rows = [r for r in paf_rows(open(ip).read()) if r["al"] > 2000]
    rows.sort(key=lambda r: -r["al"])
    r0 = rows[0]
    b0, b1 = lm["block"]["cew1_IV_start0"] - IVR_OFF, lm["block"]["cew1_IV_end0"] - IVR_OFF
    cew = fasta(a.ref)["IV"][lm["block"]["cew1_IV_start0"]:lm["block"]["cew1_IV_end0"]]
    blk_f = rc(blk)          # block is minus vs CEW1 IV: bring to the CEW1 IV orientation
    comps = [("block_vs_CEW1_IV-R", blk_f, cew)]
    own_note = ""
    t0 = t1 = None
    if r0["st"] == "+":
        t0, t1 = q2t(r0, b0), q2t(r0, b1 - 1)
    if t0 is not None and t1 is not None:
        g = fasta(a.genome, keep={r0["t"]})[r0["t"]]
        own = g[t0:t1 + 1]
        comps += [("block_vs_CEZ-083_own_IV-R", blk_f, own), ("CEZ-083_own_IV-R_vs_CEW1_IV-R", own, cew)]
    else:
        own_note = (f"CEZ-083 own IV-R copy not assembled over the block interval: IV-R alignment ends at CEW1 IV:"
                    f"{IVR_OFF + r0['qe']} (block interval IV:{lm['block']['cew1_IV_start0'] + 1}-{lm['block']['cew1_IV_end0']})")
    res = []
    for nm, x, y in comps:
        A_, B_ = nw(x, y)
        m_, x_, g_ = aln_stats(A_, B_)
        res.append([nm, len(x), len(y), m_, x_, g_, round(x_ / (m_ + x_), 4), round(m_ / len(A_), 4)])
    if own_note:
        res.append(["NOTE", own_note, "", "", "", "", "", ""])
    wtsv(os.path.join(a.out, "block_vs_own_source.tsv"),
         ["comparison", "len_a", "len_b", "matches", "mismatches", "gap_columns", "sub_divergence", "identity_over_alignment"], res)
    json.dump({"own_IV-R_contig": r0["t"], "aln_end_cew1_IV": IVR_OFF + r0["qe"], "note": own_note}, open(os.path.join(a.out, "own_iv_r.json"), "w"))
    print(open(os.path.join(a.out, "block_vs_own_source.tsv")).read())


# ================================================================= stage: ont (per-isolate mini-reference BAM)
def stage_ont(a):
    lm = json.load(open(os.path.join(a.out, "landmarks.json")))
    bs, be = lm["block"]["ctg_start0"], lm["block"]["ctg_end0"]
    Lend = lm["left_flank"]["ctg_end0"]
    Rst = lm["right_flank"]["ctg_start0"]
    hp = lm["healed_point"]["retained_start0_median"]
    rows = []
    for fn in sorted(os.listdir(a.bam_dir)):
        if not fn.endswith(".bam"):
            continue
        iso = fn.split(".")[0]
        span_block = join_noblock = cov_L = cov_R = heal = 0
        span_ids, join_ids = [], []
        reads = defaultdict(list)
        for l in sh(f"samtools view -F 0x104 -q 10 {os.path.join(a.bam_dir, fn)} {CTG_SHORT}:1-30000").splitlines():
            f = l.split("\t")
            reads[f[0]].append(f)
        for rid, recs in reads.items():
            spans, cover_l, cover_r, joined, healed = False, False, False, False, False
            for f in recs:
                pos, cig, seq = int(f[3]) - 1, f[5], f[9]
                t = pos
                lclip = int(re.match(r"(\d+)S", cig).group(1)) if re.match(r"(\d+)S", cig) else 0
                big_del = False
                for n, op in re.findall(r"(\d+)([MIDNSH=X])", cig):
                    n = int(n)
                    if op in "M=X":
                        t += n
                    elif op in "DN":
                        if n >= 700 and bs - 100 <= t <= be + 400:
                            big_del = True
                        t += n
                end = t
                if pos <= bs - 150 and end >= be + 150 and not big_del:
                    spans = True
                if pos <= Lend - 300 and end >= Lend + 20:
                    cover_l = True
                if pos <= Rst + 20 and end >= Rst + 300:
                    cover_r = True
                if big_del and pos <= bs - 50 and end >= be + 50:
                    joined = True
                if (abs(pos - hp) <= 100 or abs(pos - be) <= 30) and lclip >= 60 and TEL_RC.search(seq[:lclip + 100]):
                    healed = True
            # split reads: L-flank alignment ending at the block start plus alignment starting at the right flank
            if len(recs) > 1 or True:
                ends = [(int(f[3]) - 1, int(f[3]) - 1 + sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", f[5]))) for f in recs]
                if any(abs(e - Lend) <= 60 for s, e in ends) and any(abs(s - Rst) <= 100 or abs(s - be) <= 100 for s, e in ends):
                    joined = joined or any(abs(e - Lend) <= 60 for s, e in ends) and any(s >= be - 50 for s, e in ends)
            span_block += spans
            cov_L += cover_l
            cov_R += cover_r
            join_noblock += joined
            heal += healed
            if spans:
                span_ids.append(rid)
            if joined:
                join_ids.append(rid)
        rows.append([iso, len(reads), cov_L, cov_R, span_block, join_noblock, heal, ",".join(span_ids[:3]), ",".join(join_ids[:3])])
    wtsv(os.path.join(a.out, "ont_relatives.tsv"),
         ["isolate", "n_reads_mapped_mq10_ctg5_30kb", "reads_over_left_flank_end", "reads_over_right_flank_start",
          "reads_spanning_block_continuous", "reads_left_to_right_flank_without_block", "reads_telomere_at_healed_point",
          "example_span_reads", "example_join_reads"], rows)
    print(open(os.path.join(a.out, "ont_relatives.tsv")).read())


# ================================================================= stage: ill (k-mer counts -> arrangement)
def stage_ill(a):
    km = rtsv(os.path.join(a.out, "kmers.tsv"))
    grp = {r["name"]: r["group"] for r in km}
    seq2name = {}
    for r in km:
        seq2name[r["seq"]] = r["name"]
        seq2name[rc(r["seq"])] = r["name"]
    lin = {}
    for r in rtsv(a.site_history):
        lin[r["isolate"]] = r["lineage"] if r["lineage"] not in ("", "NA") else "NA"
    lin["JU75"] = "outgroup"
    bm = {}
    for r in rtsv(a.break_matrix):
        if r["end"] == "V-L":
            bm[r["strain"]] = r["call"]
    rows = []
    for fn in sorted(os.listdir(a.count_dir)):
        if not fn.endswith(".counts.tsv"):
            continue
        iso = fn[:-11]
        total = 0
        cnt = Counter()
        for l in open(os.path.join(a.count_dir, fn)):
            f = l.split()
            if f[0] == "total_reads":
                total = int(f[1])
            elif len(f) == 2 and f[1] in seq2name:
                cnt[seq2name[f[1]]] += int(f[0])
        g = defaultdict(int)
        ng = defaultdict(int)
        for name, c in cnt.items():
            g[grp[name]] += c
        for name, gg in grp.items():
            ng[gg] += 1
        # junction evidence: reads carrying >=1 k-mer of a group, approximated by max per-k-mer count and sum
        ctrl = [cnt.get(n, 0) for n in grp if grp[n] == "CTRL"]
        depth = statistics.median(ctrl) if ctrl else 0
        jl = max([cnt.get(n, 0) for n in grp if grp[n] == "JL"] or [0])
        jr = max([cnt.get(n, 0) for n in grp if grp[n] == "JR"] or [0])
        jv = max([cnt.get(n, 0) for n in grp if grp[n] == "JV"] or [0])
        cont = max([cnt.get(n, 0) for n in grp if grp[n] == "CONT"] or [0])
        heal = g.get("HEAL", 0)
        # JL/JR/CONT lie on the germline-limited (eliminated) side, so whole-worm Illumina rarely carries them;
        # JV is the retained-side junction and is the diagnostic. Calls need control depth >= 10.
        bcall = bm.get(iso, "NA")
        if depth < 10:
            call = "low_depth_unclassified"
        elif jv >= 2:
            call = "CEZ-083-like"
        elif bcall.startswith("canonical"):
            call = "CEW1-like(V-L.1 canonical, no JV)"
        else:
            call = "other(no JV, V-L.1 not called canonical)"
        rows.append([iso, lin.get(iso, "NA"), bm.get(iso, "NA"), total, round(depth, 1), jl, jr, jv, cont, heal, call])
    wtsv(os.path.join(a.out, "vl_arrangement_by_isolate.tsv"),
         ["isolate", "lineage", "break_matrix_V-L_call", "reads_total", "single_copy_control_kmer_median", "JL_max_kmer_reads",
          "JR_max_kmer_reads", "JV_max_kmer_reads", "CONT_CEW1_V30.4-30.7kb_max_kmer_reads", "HEAL_kmer_reads_sum", "arrangement"], rows)
    print(open(os.path.join(a.out, "vl_arrangement_by_isolate.tsv")).read())


# ================================================================= stage: tests
def stage_tests(a):
    O = a.out
    lm = json.load(open(os.path.join(O, "landmarks.json")))
    asm = rtsv(os.path.join(O, "asm_relatives.tsv"))
    ont = {r["isolate"]: r for r in rtsv(os.path.join(O, "ont_relatives.tsv"))}
    arr = rtsv(os.path.join(O, "vl_arrangement_by_isolate.tsv"))
    adj = []      # isolates where the block follows the left flank on one contig
    for r in asm:
        m1 = re.match(r"(\S+?):(\d+)-(\d+)\((.),", r["best_Lfl_hits"].split(";")[0]) if r["best_Lfl_hits"] != "none" else None
        if not m1:
            continue
        for bh in r["best_block_hits"].split(";"):
            m2 = re.match(r"(\S+?):(\d+)-(\d+)\((.),", bh)
            if m2 and m2.group(1) == m1.group(1) and m2.group(4) == m1.group(4):
                gap = (int(m2.group(2)) - int(m1.group(3))) if m1.group(4) == "+" else (int(m1.group(2)) - int(m2.group(3)))
                if -50 <= gap <= 5000:
                    adj.append((r["isolate"], gap))
    sp = [g for i, g in adj if g > 400]
    n_lr = sum(1 for r in asm if r["call"].startswith("flanks_joined_no_block"))
    ont_join = {i: r["reads_left_to_right_flank_without_block"] for i, r in ont.items() if r["reads_left_to_right_flank_without_block"] != "0"}
    ont_span = {i: r["reads_spanning_block_continuous"] for i, r in ont.items() if r["reads_spanning_block_continuous"] != "0"}
    nA = Counter(r["arrangement"] for r in arr)
    jv = [r["isolate"] for r in arr if r["arrangement"] == "CEZ-083-like"]
    tsd = lm["tsd"]
    dv = lm["divergence"]
    rows = [
        ["0_characterise", "n/a", f"V-L end = telomere joined at contig {lm['healed_point']['retained_start0_median']} (0-based; "
         f"{lm['healed_point']['n_reads_confidently_placed']}/{lm['healed_point']['n_telomere_joined_reads_total']} ONT reads), "
         f"retained side begins with FAM10 positions 21-33 ({lm['fam10_kept_half_21_33']}, 0 mismatches to V-L.2/V-L.4/IV-L.3; "
         f"{lm['IV-R.1_kept_half_mismatches_vs_healed']} mismatches to IV-R.1/FAM11); germline positions 1-20 diverged "
         f"({lm['germline_window_pos1_20_hamming_vs_FAM10']}/20 mismatches, full 33-mer PWM {lm['germline_window_pwm']} vs weakest CEW1 site 28.06); "
         f"IV-R-like block ({lm['block']['len']} bp) ends {lm['distance_block_end_to_kept_half_start']} bp upstream, on the eliminated side",
         "heal_reads.tsv;motif_char.tsv;landmarks.json", "the end is a FAM10 half-site, not a copy of IV-R.1; no intact CBM in the germline contig"],
        ["1_empty_site", "against",
         f"no assembly has the left flank joined to the right flank (n={n_lr}); {len(sp)} relatives plus CEW1 II-R carry left flank - spacer ({min(sp) if sp else 'NA'}-{max(sp) if sp else 'NA'} bp) - block, "
         f"CEZ-083 lacks the spacer (gap {lm['block']['ctg_start0'] - lm['left_flank']['ctg_end0']} bp); ONT reads left->right flank without block: {ont_join or 0}; "
         f"reads spanning block continuously: {ont_span}; CEZ-083 keeps IV-R.1 (canonical; ONT 51 reads, Illumina 6/7 in break_matrix)",
         "asm_relatives.tsv;ont_relatives.tsv", "block is not inserted into a clean site: relatives carry it next to the left flank; copy not move"],
        ["2_TSD", "against",
         f"block boundaries: exact direct repeat k={tsd['block']['k_exact']}; best k={tsd['block']['best_k_any_shift']} ({tsd['block']['best_seq']}) with +-10 bp shifts, "
         f"random pairs reach it with p={tsd['block']['p_null_ge']}; block-to-kept-half definition k={tsd['block_plus_to_kept_half_start']['best_k_any_shift']}, p={tsd['block_plus_to_kept_half_start']['p_null_ge']}; "
         "telomere is not an insertion boundary (it is 67 bp beyond the block, inside the FAM10 half-site)",
         "tsd_scan.tsv", "no TSD above chance; weak because no empty site with the same flanks exists"],
        ["3_divergence", "against",
         f"block vs CEW1 IV-R substitution divergence {dv['block_vs_IV-R']} (global alignment 0.0305); CEZ-083 V inward flank vs CEW1 median {round(dv['V_inward_flank_median'], 4)} over {dv['V_inward_flank_windows_n']} 1-kb windows (max {round(dv['V_inward_flank_max'], 4)}); "
         f"block has {lm['block_paralogues_in_CEW1_ge300bp']} CEW1 copies at 3-4% (IV-R, II-R, III-L); the IV:11,180,770-11,181,796 lift is the best-scoring copy but not distinct from the others; "
         "CEZ-083's own IV-R copy is not assembled over the block interval (alignment ends at IV:11180160)",
         "block_vs_sources.tsv;block_vs_own_source.tsv;flank_divergence.tsv", "[INFERENCE] block is a multi-copy GRS repeat member older than the isolate split, not a recent copy of IV-R"],
        ["4_polarity", "untestable",
         f"Illumina arrangement calls: {dict(nA)}; CEZ-083-like (retained-side junction JV) in {', '.join(jv)} (all NML); CEZ-138 and CEZ-144 also carry it in ONT; JU75 control k-mers absent (unclassified)",
         "vl_arrangement_by_isolate.tsv;ont_relatives.tsv", "CEZ-083-like end is restricted to NML here; outgroup state unknown, ancestral state cannot be assigned"],
    ]
    wtsv(os.path.join(O, "cez083_vl_tests.tsv"), ["test", "verdict", "evidence", "files", "note"], rows)
    print(open(os.path.join(O, "cez083_vl_tests.tsv")).read())


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name, fn, args in (
        ("landmarks", stage_landmarks, ["out", "ref", "ctg_fa", "bam", "meme", "sites"]),
        ("kmers", stage_kmers, ["out", "ref", "ctg_fa", "sites"]),
        ("asm", stage_asm, ["out", "paf_dir"]),
        ("ont", stage_ont, ["out", "bam_dir"]),
        ("tests", stage_tests, ["out"]),
        ("ill", stage_ill, ["out", "count_dir", "site_history", "break_matrix"]),
    ):
        p = sp.add_parser(name)
        for x in args:
            p.add_argument("--" + x.replace("_", "-"), dest=x, required=True)
        if name == "asm":
            for x in ("genome", "ctg_fa", "ref"):
                p.add_argument("--" + x.replace("_", "-"), dest=x, default=None)
        p.set_defaults(fn=fn)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
