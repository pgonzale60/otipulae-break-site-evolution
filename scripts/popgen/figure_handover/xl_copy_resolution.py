#!/usr/bin/env python3
"""Resolve which X-L outer site (X-L.2 or X-L.3) breaks in pdeDf106[sfe-XL] (nxOscTipu1.2).

X-L.3 (X:25,124) and X-L.2 (X:46,702) sit at matching offsets in a 21.6-kb tandem duplication
(unit 1 X:8,229-29,800; unit 2 X:29,798-51,375), so telomere-healed reads map there with MAPQ 0.
Alignment-free allele calling: each unit-specific difference (SNP/indel between the units, plus the
two tail junctions) is turned into a 21-bp haplotype context per unit; a read "carries" an allele
when it contains that context exactly (either strand). Used for (1) assigning healed read pairs
and (2) unit-specific depth of non-healed reads vs unique flank, wild type vs mutant.

Run inside a container with pysam + minimap2 (Farm22):
  xl_copy_resolution.py --ref nxOscTipu1.2.primary.fa --mut CEW1_pdeDf106=<bam> \
      --wt CEW1_WT_2017=<bam> --wt CEW1_WT_embryo_0min=<bam> --outdir <dir>
Outputs: variants.tsv, healed_pairs.tsv (final TSV layout), allele_counts_<lib>.tsv,
depth_classes.tsv, summary.json
"""
import argparse, json, os, re, subprocess, sys, tempfile
from collections import defaultdict
import numpy as np
try:
    import pysam
except ImportError:  # analyze mode runs without pysam
    pysam = None

CHR = "X"
U1 = (8229, 29800)      # 1-based inclusive
U2 = (29798, 51375)
SITE_X3, SITE_X2 = 25124, 46702
OFF_X3 = SITE_X3 - U1[0]   # 16895 (0-based unit offset)
OFF_X2 = SITE_X2 - U2[0]   # 16904
K = 10                     # flank each side of the variant in the context
TOL = 30
TEL = "GCCTAA"
TELREP = TEL * 40
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def tel_suffix_len(clip):
    """longest suffix of `clip` that is a substring of (GCCTAA)n (any phase)."""
    for n in range(len(clip), 0, -1):
        if clip[-n:] in TELREP:
            return n
    return 0


def get_units(fa):
    u1 = fa.fetch(CHR, U1[0] - 1, U1[1]).upper()
    u2 = fa.fetch(CHR, U2[0] - 1, U2[1]).upper()
    return u1, u2


def call_variants(fa):
    u1, u2 = get_units(fa)
    with tempfile.TemporaryDirectory() as td:
        a, b = os.path.join(td, "u1.fa"), os.path.join(td, "u2.fa")
        open(a, "w").write(">u1\n" + u1 + "\n")
        open(b, "w").write(">u2\n" + u2 + "\n")
        paf = subprocess.run(["minimap2", "-cx", "asm5", "--cs", a, b], capture_output=True, text=True, check=True).stdout
    line = [l for l in paf.splitlines() if l][0].split("\t")
    qs, ts = int(line[2]), int(line[7])
    cs = [f for f in line if f.startswith("cs:Z:")][0][5:]
    t, q = ts, qs
    out = []
    for m in re.finditer(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)", cs):
        if m.group(1):
            n = int(m.group(1)); t += n; q += n
        elif m.group(2):
            out.append(("snp", t, q, m.group(2).upper(), m.group(3).upper())); t += 1; q += 1
        elif m.group(4):
            s = m.group(4).upper(); out.append(("ins_u2", t, q, "-", s)); q += len(s)
        else:
            s = m.group(5).upper(); out.append(("del_u2", t, q, s, "-")); t += len(s)
    rows = []
    for typ, t, q, a1, a2 in out:
        l1 = 0 if a1 == "-" else len(a1)
        l2 = 0 if a2 == "-" else len(a2)
        c1 = u1[max(0, t - K): t + l1 + K]
        c2 = u2[max(0, q - K): q + l2 + K]
        rows.append(dict(type=typ, u1_off=t, u2_off=q, u1_pos=U1[0] + t, u2_pos=U2[0] + q,
                         u1_allele=a1, u2_allele=a2, ctx1=c1, ctx2=c2))
    # tail junctions: u1 tail -> u2 front (X:29,791-29,810); u2 tail -> unique (X:51,366-51,385)
    j1 = fa.fetch(CHR, 29790, 29810).upper()
    j2 = fa.fetch(CHR, 51365, 51385).upper()
    return rows, u1, u2, (j1, j2), (len(u1), len(u2), line)


def seq_count_in(reads, pat):
    p, r = pat, rc(pat)
    return sum(1 for s in reads if p in s or r in s)


def contains(seq, pat):
    return pat in seq or rc(pat) in seq


def load_reads(bam, lo, hi):
    """primary alignments (any MAPQ) in X:lo-hi -> list of sequences."""
    seqs = []
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b.fetch(CHR, lo - 1, hi):
            if r.is_secondary or r.is_supplementary or r.query_sequence is None:
                continue
            seqs.append(r.query_sequence.upper())
    return seqs


def windows(fa, lo, hi, step, w=21, ref90=None):
    """unique (within X:1-90k, both strands) 21-mers every `step` bp in X:lo-hi."""
    out = []
    for p in range(lo, hi - w, step):
        s = fa.fetch(CHR, p - 1, p - 1 + w).upper()
        if "N" in s:
            continue
        if ref90.count(s) + ref90.count(rc(s)) == 1:
            out.append((p, s))
    return out


def find_healed(bam, variants, fa):
    """telomere-clipped reads joined within +-TOL of either copy of each site; assign by alleles."""
    def near(pos):
        # offset in either unit within TOL of the site offsets (both copies of both sites)
        if U1[0] <= pos <= U1[1] and abs((pos - U1[0]) - OFF_X3) <= TOL:
            return "u1"
        if U2[0] <= pos <= U2[1] and abs((pos - U2[0]) - OFF_X2) <= TOL:
            return "u2"
        return None

    recs = defaultdict(list)
    cand = {}
    n_unmapped_tel = 0
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b.fetch(CHR, 5000, 55000):
            if r.query_sequence is None:
                continue
            recs[r.query_name].append(r)
            if r.is_unmapped:
                if tel_suffix_len(r.query_sequence.upper()[:12][::-1][::-1]) >= 12 or r.query_sequence.upper().startswith(TEL * 2):
                    n_unmapped_tel += 1
                continue
            lc = r.cigartuples[0][1] if r.cigartuples and r.cigartuples[0][0] in (4, 5) else 0
            if lc < 6 or r.cigartuples[0][0] != 4:
                continue
            clip = r.query_sequence.upper()[:lc]
            tl = tel_suffix_len(clip)
            if tl < 6:
                continue
            pos = r.reference_start + 1
            if near(pos) is None:
                continue
            rank = 0 if not (r.is_secondary or r.is_supplementary) else (1 if r.is_supplementary else 2)
            key = (r.query_name, r.is_read1)
            if key not in cand or rank < cand[key][0]:
                cand[key] = (rank, r, tl, pos)
        rows = []
        for (name, is1), (rank, r, tl, pos) in cand.items():
            seqs = {}
            for x in recs[name]:
                if x.is_secondary or x.is_supplementary or x.is_unmapped and False:
                    continue
                seqs[x.is_read1] = x.query_sequence.upper()
            if (not is1) in seqs and False:
                pass
            if (not is1) not in seqs:
                try:
                    m = b.mate(r)
                    if m.query_sequence:
                        seqs[not is1] = m.query_sequence.upper()
                except Exception:
                    pass
            if is1 not in seqs:
                seqs[is1] = r.query_sequence.upper()
            hs, ms = seqs.get(is1), seqs.get(not is1)
            calls = []
            for v in variants:
                for who, s in (("r", hs), ("m", ms)):
                    if not s:
                        continue
                    h1, h2 = contains(s, v["ctx1"]), contains(s, v["ctx2"])
                    if h1 != h2:
                        calls.append((v["u1_off"], who, "u1" if h1 else "u2", v["type"]))
            u1c = {c[0] for c in calls if c[2] == "u1"}
            u2c = {c[0] for c in calls if c[2] == "u2"}
            if u1c and not u2c:
                asg = "X-L.3(unit1)"
            elif u2c and not u1c:
                asg = "X-L.2(unit2)"
            elif u1c and u2c:
                asg = "undetermined(conflict)"
            else:
                asg = "undetermined(no_diagnostic)"
            rows.append(dict(read=name + ("/1" if is1 else "/2"), clip_pos=pos, mapq=r.mapping_quality,
                             covered=",".join(f"{o}({w})" for o, w, _, _ in calls) or "none",
                             alleles=";".join(f"{o}:{a}" for o, _, a, _ in calls) or "none",
                             assignment=asg, tel_len=tl, aln_rank=rank, mate_seq=bool(ms)))
    return rows, n_unmapped_tel


def poisson_ratio_ci(num, den, nsim=20000, rng=None):
    rng = rng or np.random.default_rng(1)
    a = rng.poisson(max(num, 1e-9), nsim); b = rng.poisson(max(den, 1e-9), nsim)
    r = a / np.maximum(b, 1)
    return float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


def classify(variants, off1=OFF_X3, off2=OFF_X2):
    for v in variants:
        v["u1_front"] = v["u1_off"] < off1
        v["u2_front"] = v["u2_off"] < off2


def depth_for_lib(label, bam, fa, variants, u1, u2, junc, ref90, outdir):
    reads = load_reads(bam, 1, 74000)
    flank = windows(fa, 52000, 72000, 100, ref90=ref90)
    left = windows(fa, 1, 8200, 100, ref90=ref90)
    sh = []
    for i in range(0, len(u1) - 21, 100):
        s = u1[i:i + 21]
        if u1.count(s) + u2.count(s) + u1.count(rc(s)) + u2.count(rc(s)) == 2 and s in u2:
            sh.append((i, s))
    cnt = lambda s: seq_count_in(reads, s)
    res = {"flank": [cnt(s) for _, s in flank], "left": [cnt(s) for _, s in left],
           "shared_front": [cnt(s) for i, s in sh if i < OFF_X3 - 20],
           "shared_tail": [cnt(s) for i, s in sh if i > OFF_X2 + 20]}
    with open(os.path.join(outdir, f"profile_{label}.tsv"), "w") as fh:
        fh.write("u1_off\tcount\n")
        for i, s in sh:
            fh.write(f"{i}\t{cnt(s)}\n")
    cls = defaultdict(list)
    with open(os.path.join(outdir, f"allele_counts_{label}.tsv"), "w") as fh:
        fh.write("type\tu1_off\tu2_off\tu1_allele\tu2_allele\tn_u1_ctx\tn_u2_ctx\n")
        for v in variants:
            n1, n2 = cnt(v["ctx1"]), cnt(v["ctx2"])
            fh.write(f"{v['type']}\t{v['u1_off']}\t{v['u2_off']}\t{v['u1_allele']}\t{v['u2_allele']}\t{n1}\t{n2}\n")
            cls["u1_front_allele" if v["u1_front"] else "u1_tail_allele"].append(n1)
            cls["u2_front_allele" if v["u2_front"] else "u2_tail_allele"].append(n2)
    res.update(cls)
    res["J1_u1tail_to_u2front"] = [cnt(junc[0])]
    res["J2_u2tail_to_unique"] = [cnt(junc[1])]
    res["n_reads"] = len(reads)
    return res


def analyze(outdir, grs_tsv, mut="CEW1_pdeDf106", pre="CEW1_WT_embryo_0min", post="CEW1_WT_larvae_L1", nboot=5000):
    """Mixture test from the depth outputs (local, numpy only).

    b  = fraction of pre-elimination depth the mutant library keeps at ends eliminated in every
         hypothesis (all other chromosome ends, Q0 GRS/flank ratio, mutant / pre-elimination WT).
    c  = retained copies per X after the break; relative depth = b + (1-b)*c/c_max.
      X-L.3 break: front (offsets < site) 1 of 2 copies, tail 2 of 2, J1 junction 1 of 1.
      X-L.2 break: front 0 of 2, tail 1 of 2, J1 0 of 1.
    pi = fraction of broken X-L ends at X-L.2; solved per observable, bootstrap over windows and ends.
    """
    import csv
    rng = np.random.default_rng(7)
    rows = list(csv.DictReader(open(grs_tsv), delimiter="\t"))
    q0 = lambda lib: {r["end"]: float(r["grs_flank_ratio_q0"]) for r in rows if r["sample"] == lib}
    m, p, L = q0(mut), q0(pre), q0(post)
    ends = [e for e in m if e not in ("X-L", "X-R", "I-R")]
    bi = np.array([m[e] / p[e] for e in ends]); li = np.array([L[e] / p[e] for e in ends])
    prof = {lab: np.loadtxt(os.path.join(outdir, f"profile_{lab}.tsv"), skiprows=1) for lab in (mut, pre, post)}
    raw = json.load(open(os.path.join(outdir, "raw_counts.json")))
    fm = {lab: np.mean(raw[lab]["flank"]) for lab in raw}
    off = prof[mut][:, 0]
    wm, wp = prof[mut][:, 1] / fm[mut], prof[pre][:, 1] / fm[pre]
    j1 = {lab: raw[lab]["J1_u1tail_to_u2front"][0] for lab in (mut, pre)}
    res = {"b_ends": dict(zip(ends, bi.round(3).tolist())), "b_median": float(np.median(bi)), "b_min": float(bi.min()),
           "b_max": float(bi.max()), "L1_over_pre_median": float(np.median(li))}
    fi = np.where(off < OFF_X3 - 20)[0]
    ti = np.where(off > OFF_X2 + 20)[0]
    obs = {"front": wm[fi].sum() / wp[fi].sum(), "tail": wm[ti].sum() / wp[ti].sum(),
           "J1": (j1[mut] / fm[mut]) / (j1[pre] / fm[pre])}
    def pis(b, f, t, j):
        return {"front": 1 - 2 * (f - b) / (1 - b), "tail": 2 * (1 - t) / (1 - b), "J1": 1 - (j - b) / (1 - b)}
    b0 = float(np.median(bi))
    res["obs"] = {k: float(v) for k, v in obs.items()}
    res["expected"] = {"X-L.3": {"front": (b0 + 1) / 2, "tail": 1.0, "J1": 1.0},
                       "X-L.2": {"front": b0, "tail": (b0 + 1) / 2, "J1": b0}}
    res["pi_point"] = {k: float(v) for k, v in pis(b0, obs["front"], obs["tail"], obs["J1"]).items()}
    boots = defaultdict(list)
    for _ in range(nboot):
        b = float(np.median(rng.choice(bi, len(bi))))
        fb, tb = rng.choice(fi, len(fi)), rng.choice(ti, len(ti))
        f, t = wm[fb].sum() / wp[fb].sum(), wm[tb].sum() / wp[tb].sum()
        j = (rng.poisson(j1[mut]) / fm[mut]) / (max(rng.poisson(j1[pre]), 1) / fm[pre])
        for k, v in pis(b, f, t, j).items():
            boots[k].append(v)
        boots["front_obs"].append(f); boots["tail_obs"].append(t); boots["J1_obs"].append(j)
    res["boot_95"] = {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in boots.items()}
    res["profile_1kb"] = {}
    for b in range(0, 22000, 1000):
        s = (off >= b) & (off < b + 1000)
        if s.any():
            res["profile_1kb"][b] = [round(float(wm[s].sum() / wp[s].sum()), 3), int(s.sum())]
    json.dump(res, open(os.path.join(outdir, "mixture.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--mut", required=True, help="label=bam")
    ap.add_argument("--wt", action="append", default=[], help="label=bam (post-elimination wild type)")
    ap.add_argument("--pre", required=True, help="label=bam, pre-elimination wild type (embryo 0 min)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    fa = pysam.FastaFile(a.ref)
    variants, u1, u2, junc, info = call_variants(fa)
    classify(variants)
    ref90 = fa.fetch(CHR, 0, 90000).upper()
    # a variant is diagnostic only if its context is unique in X:1-90k AND both unit alleles are
    # observed (>=5 reads each) in the pre-elimination wild type, i.e. both alleles exist in the real genome
    prereads = load_reads(a.pre.split("=", 1)[1], 1, 74000)
    with open(os.path.join(a.outdir, "variants.tsv"), "w") as fh:
        fh.write("type\tu1_off\tu2_off\tu1_pos\tu2_pos\tu1_allele\tu2_allele\tctx1\tctx2\tctx1_in_X1-90k\tctx2_in_X1-90k\tpre_n_u1\tpre_n_u2\tvalid\n")
        for v in variants:
            c1 = ref90.count(v["ctx1"]) + ref90.count(rc(v["ctx1"]))
            c2 = ref90.count(v["ctx2"]) + ref90.count(rc(v["ctx2"]))
            v["n1_ref"], v["n2_ref"] = c1, c2
            v["pre_n1"], v["pre_n2"] = seq_count_in(prereads, v["ctx1"]), seq_count_in(prereads, v["ctx2"])
            v["valid"] = c1 == 1 and c2 == 1 and v["pre_n1"] >= 5 and v["pre_n2"] >= 5
            fh.write("\t".join(str(v[k]) for k in ["type", "u1_off", "u2_off", "u1_pos", "u2_pos", "u1_allele", "u2_allele", "ctx1", "ctx2", "n1_ref", "n2_ref", "pre_n1", "pre_n2", "valid"]) + "\n")
    summary = {"unit_lens": [info[0], info[1]], "paf": info[2][:12], "n_variants": len(variants),
               "n_snp": sum(v["type"] == "snp" for v in variants), "unit1_tail_junction": junc[0], "unit2_tail_junction": junc[1]}

    mlabel, mbam = a.mut.split("=", 1)
    rows, nun = find_healed(mbam, [v for v in variants if v["valid"]], fa)
    summary["unmapped_telomere_reads_in_region"] = nun
    with open(os.path.join(a.outdir, "healed_pairs.tsv"), "w") as fh:
        fh.write("read\tclip_pos\tmapq\tdiagnostic_offsets_covered\talleles\tassignment\tsource_bam\n")
        for r in rows:
            fh.write(f"{r['read']}\t{r['clip_pos']}\t{r['mapq']}\t{r['covered']}\t{r['alleles']}\t{r['assignment']}\t{mbam}\n")
    summary["healed_n"] = len(rows)
    summary["healed_assign"] = {k: sum(r["assignment"] == k for r in rows) for k in {r["assignment"] for r in rows}}
    summary["healed_detail"] = rows

    libs = [(mlabel, mbam)] + [tuple(w.split("=", 1)) for w in a.wt] + [tuple(a.pre.split("=", 1))]
    out = {}
    for lab, bam in libs:
        out[lab] = depth_for_lib(lab, bam, fa, [v for v in variants if v["valid"]], u1, u2, junc, ref90, a.outdir)
    # class table: ratio to unique-flank per-window mean (own library) and double-normalised to the
    # pre-elimination wild type (embryo 0 min), which absorbs window-specific capture/GC bias
    rng = np.random.default_rng(1)
    pre = out[a.pre.split("=", 1)[0]]
    def cls_ratio(d, cname):
        F = np.array(d["flank"], float)
        x = np.array(d.get(cname, []), float)
        return (x.sum() / len(x)) / (F.sum() / len(F)) if len(x) else float("nan")
    with open(os.path.join(a.outdir, "depth_classes.tsv"), "w") as fh:
        fh.write("library\tclass\tn_windows\tsum_count\tmean_count\tratio_to_flank\tci_lo\tci_hi\tratio_vs_pre\n")
        for lab, d in out.items():
            F = np.array(d["flank"], float); fs, fn = F.sum(), len(F)
            for cname in ["flank", "left", "u1_front_allele", "u2_front_allele", "u1_tail_allele", "u2_tail_allele",
                          "shared_front", "shared_tail", "J1_u1tail_to_u2front", "J2_u2tail_to_unique"]:
                x = np.array(d.get(cname, []), float); n = len(x)
                if n == 0:
                    continue
                ratio = (x.sum() / n) / (fs / fn)
                lo, hi = poisson_ratio_ci(x.sum() / n * 1000, fs / fn * 1000, rng=rng)
                pr = ratio / cls_ratio(pre, cname) if cls_ratio(pre, cname) > 0 else float("nan")
                fh.write(f"{lab}\t{cname}\t{n}\t{int(x.sum())}\t{x.mean():.2f}\t{ratio:.4f}\t{lo:.4f}\t{hi:.4f}\t{pr:.4f}\n")
    summary["n_reads_scanned"] = {k: v["n_reads"] for k, v in out.items()}
    json.dump(summary, open(os.path.join(a.outdir, "summary.json"), "w"), indent=1, default=str)
    json.dump({k: {c: v[c] for c in v if c != "n_reads"} for k, v in out.items()}, open(os.path.join(a.outdir, "raw_counts.json"), "w"))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "analyze":
        analyze(*sys.argv[2:])
    else:
        main()
