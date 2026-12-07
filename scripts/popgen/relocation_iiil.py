#!/usr/bin/env python3
"""#98 III-L relocation tests: how chromosome III's left end (III-L) is built in 20 non-CEW1 germline assemblies, and whether III-L.1 moved.

Usage: relocation_iiil.py analyze OUTDIR     (local; numpy, blastn, minimap2 on PATH)
OUTDIR = results/UNFROZEN/popgen/break_motif_origin/relocation_tests/iiil, with inputs/ filled by the Farm22 steps
(relocation_iiil_extract.lsf.sh -> inputs/extract/, relocation_iiil_wholeref.lsf.sh -> inputs/ends_vs_wholeref.paf.gz).

Steps (all coordinates nxOscTipu1.2 for CEW1 and ORIENTED 1-based for an assembly end contig: base 1 = the III-L tip side):
  1. per isolate: collinear chain with CEW1 III (outer start), III-L.1 presence by BLASTN of III:16104-16504, what lies distal.
  2. telomere-healed ONT reads (inputs/extract/<iso>.healed.tsv) clustered into junctions; best 33-mer CBM PWM score within +-50 bp,
     minimum substitutions to the weakest real site (28.06), BLASTN family call against the 25 CEW1 sites.
  3. derived junctions: tests empty site, copy vs move, TSD, divergence, polarity (iiil_tests.tsv).
  4. probes for counting Illumina reads (inputs/probes.fa, probes.tsv).
Writes: iiil_assemblies.tsv, iiil_tests.tsv, iiil_distal_blocks.tsv, iiil_healed_clusters.tsv, iiil_polarity.tsv, iiil_divergence.tsv,
        iiil_source_copy_vs_move.tsv, inputs/probes.fa, inputs/probes.tsv
"""
import csv
import gzip
import os
import re
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_min_substitutions import ALPH, encode, kmin, read_meme  # noqa: E402

B = "results/UNFROZEN/popgen/break_motif_origin"
MEME = "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme"
SITE_IDS = f"{B}/site_ids/site_ids.tsv"
SITE_HISTORY = f"{B}/site_history/site_history.tsv"
MATRIX = f"{B}/break_matrix_illumina/matrix_42x12.tsv"
GENOMES = f"{B}/cbm_hunt/inputs/genomes21.tsv"
SITE = 16304                      # III-L.1 on nxOscTipu1.2
CHR_LEN = {"I": 8916737, "II": 9030100, "III": 9635587, "IV": 11185225, "V": 10817728, "X": 11323655}
WEAKEST = 28.06                   # weakest real site, exact log-odds
W = 33
PRIORITY = ["DF5062", "DF5111", "CEZ-107", "CEZ-047", "CEZ-061"]
TELO = re.compile(r"(?:TTAGGC){2,}|(?:GCCTAA){2,}")
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, parts, out = None, [], {}
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name:
        out[name] = "".join(parts)
    return out


def read_paf(path):
    op = gzip.open if path.endswith(".gz") else open
    rows = []
    with op(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
            rows.append({"q": f[0], "qlen": int(f[1]), "qs": int(f[2]), "qe": int(f[3]), "strand": f[4], "t": f[5], "cs": cs,
                         "tlen": int(f[6]), "ts": int(f[7]), "te": int(f[8]), "nm": int(f[9]), "al": int(f[10]), "mq": int(f[11])})
    return rows


class Pwm:
    def __init__(self):
        L = np.asarray(read_meme(MEME), dtype=np.float64)
        self.mats = {"+": L, "-": L[::-1, ::-1].copy()}
        self.colmax = {s: m.max(1) for s, m in self.mats.items()}
        self.rows = np.arange(W)

    def best(self, seq, lo=0, hi=None):
        """Best 33-mer (both strands) with start in [lo, hi-W]; returns (score, strand, start0, kmin_to_weakest)."""
        seq = seq.upper()
        hi = len(seq) if hi is None else hi
        sub = seq[lo:hi]
        if len(sub) < W:
            return None
        codes = encode(sub)
        starts = np.arange(len(codes) - W + 1)
        win = np.lib.stride_tricks.sliding_window_view(codes, W)[starts]
        bad = (win == 4).any(1)
        win = np.where(win == 4, 0, win)
        res = None
        for st in "+-":
            per = self.mats[st][self.rows, win]
            S = np.where(bad, -np.inf, per.sum(1))
            i = int(S.argmax())
            cum = np.cumsum(-np.sort(-(self.colmax[st] - per[i:i + 1]), axis=1), axis=1)
            k = int(kmin(S[i:i + 1], cum, WEAKEST)[0])
            cand = (float(S[i]), st, lo + i, k)
            if res is None or cand[0] > res[0]:
                res = cand
        return res


def blast(query_fa_text, subject_path, extra=()):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        q.write(query_fa_text)
    try:
        out = subprocess.run(
            ["blastn", "-query", q.name, "-subject", subject_path, "-task", "blastn", "-dust", "no", "-soft_masking", "false",
             "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore qseq sseq", *extra],
            capture_output=True, text=True, check=True).stdout
    finally:
        os.unlink(q.name)
    hs = []
    for line in out.splitlines():
        f = line.split("\t")
        hs.append({"q": f[0], "s": f[1], "pid": float(f[2]), "len": int(f[3]), "qs": int(f[4]), "qe": int(f[5]), "ss": int(f[6]),
                   "se": int(f[7]), "bits": float(f[8]), "qseq": f[9], "sseq": f[10]})
    return hs


def map_query_pos(h, qpos):
    """Subject coordinate (1-based) aligned to query position qpos (1-based) in a + strand HSP, or None."""
    if h["ss"] > h["se"] or not (h["qs"] <= qpos <= h["qe"]):
        return None
    q, s = h["qs"], h["ss"]
    for a, b in zip(h["qseq"], h["sseq"]):
        if a != "-":
            if q == qpos:
                return s if b != "-" else None
            q += 1
        if b != "-":
            s += 1
    return None


def merge_len(iv):
    iv = sorted(iv)
    tot, cur = 0, None
    for a, b in iv:
        if cur is None or a > cur[1]:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    if cur:
        tot += cur[1] - cur[0]
    return tot


def label_target(chrom, t0, t1):
    """CEW1 position class of target interval (0-based half-open)."""
    n = CHR_LEN.get(chrom)
    if n is None:
        return chrom
    mid = (t0 + t1) // 2
    if chrom == "III" and mid < SITE:
        return "III-GRS(<16304)"
    if mid <= 100000 or (chrom == "III" and mid <= 120000):
        return f"{chrom}-L(repeat copy)" if chrom == "III" and mid >= SITE else f"{chrom}-L"
    if mid >= n - 100000:
        return f"{chrom}-R"
    return f"{chrom}-internal"


def target_chr_coord(tname, ts, te):
    """Window name like 'IV:11085226-11185225' + offsets -> (chrom, abs0 start, abs0 end)."""
    if ":" in tname:
        chrom, rng = tname.split(":")
        off = int(rng.split("-")[0]) - 1
        return chrom, off + ts, off + te
    return tname, ts, te


def idf(r):
    return r["nm"] / r["al"]


CS_TOK = re.compile(r"(:\d+|\*[a-z]{2}|[+-][a-z]+)")


def indel_events(b, minsize=20):
    """Indels >= minsize in a block's cs string: ('del'|'ins', first CEW1 base (1-based), size, oriented 0-based query index of the first
    query base after the event). Block orientation is + (oriented query and CEW1 both increase along the cs)."""
    ev, t, q = [], b["t0"], b["oqs"]
    for tok in CS_TOK.findall(b["cs"]):
        if tok[0] == ":":
            n = int(tok[1:])
            t += n
            q += n
        elif tok[0] == "*":
            t += 1
            q += 1
        elif tok[0] == "+":
            if len(tok) - 1 >= minsize:
                ev.append(("ins", t + 1, len(tok) - 1, q))
            q += len(tok) - 1
        else:
            if len(tok) - 1 >= minsize:
                ev.append(("del", t + 1, len(tok) - 1, q))
            t += len(tok) - 1
    return ev


def cew1_map(recs, pos, site_pos):
    """CEW1 coordinate of oriented 1-based query position pos in each whole-reference alignment (>= 500 bp) that spans it: exact by cs for + strand
    alignments, linear (marked ~) for - strand; each is followed by the nearest CEW1 CBM site within 2 kb as [site+/-offset]."""
    out = []
    for r in recs:
        if r["al"] < 500 or not (r["qs"] < pos <= r["qe"]):
            continue
        p0 = pos - 1
        tp = None
        if r["strand"] == "+":
            t, q = r["ts"], r["qs"]
            for tok in CS_TOK.findall(r["cs"]):
                if tok[0] == ":":
                    n = int(tok[1:])
                    if q + n > p0:
                        tp = t + (p0 - q) + 1
                        break
                    t += n
                    q += n
                elif tok[0] == "*":
                    if q == p0:
                        tp = t + 1
                        break
                    t += 1
                    q += 1
                elif tok[0] == "+":
                    q += len(tok) - 1
                    if q > p0:
                        tp = t + 1
                        break
                else:
                    t += len(tok) - 1
        else:
            tp = r["te"] - (pos - r["qs"]) + 1
        if tp is None:
            continue
        mark = "" if r["strand"] == "+" else "~"
        near = min(((abs(sp - tp), sid) for sid, (sc, sp) in site_pos.items() if sc == r["t"]), default=None)
        out.append(f"{r['t']}:{tp}{mark}" + (f"[{near[1]}{'+' if tp >= site_pos[near[1]][1] else '-'}{near[0]}]" if near and near[0] <= 2000 else ""))
    return ";".join(out[:4]) or "none"


def main_analyze(out):
    inp = f"{out}/inputs"
    ex = f"{inp}/extract"
    pwm = Pwm()
    genomes = [r for r in csv.DictReader(open(GENOMES), delimiter="\t") if r["isolate"] != "CEW1"]
    isolates = [g["isolate"] for g in genomes]
    lineage = {}
    for r in csv.DictReader(open(SITE_HISTORY), delimiter="\t"):
        lineage.setdefault(r["isolate"], r["lineage"])
    ref = read_fasta(f"{inp}/ref_regions.fa")
    ref3 = ref["III:1-120000"]
    sites = read_fasta(f"{inp}/cew1_sites_pm200.fa")
    site_info = {n.split("|")[0]: n.split("|")[1] for n in sites}
    site_pos = {r["site_id"]: (r["contig"], int(r["pos_nxOscTipu1.2"])) for r in csv.DictReader(open(SITE_IDS), delimiter="\t")}
    iiil_site_q = f">q\n{sites[[n for n in sites if n.startswith('III-L.1|')][0]]}\n"
    whole = read_paf(f"{inp}/ends_vs_wholeref.paf.gz") if os.path.exists(f"{inp}/ends_vs_wholeref.paf.gz") else None
    sites_fa = f"{inp}/cew1_sites_pm200.fa"
    asm_rows, distal_rows, cluster_rows = [], [], []
    state = {}
    tmpd = tempfile.mkdtemp()
    for iso in isolates:
        meta = list(csv.DictReader(open(f"{ex}/{iso}.iiil_end.tsv"), delimiter="\t"))[0]
        seq = list(read_fasta(f"{ex}/{iso}.iiil_end.fa.gz").values())[0].upper()
        L, strand, contig = int(meta["contig_len"]), meta["strand"], meta["contig"]
        paf = read_paf(f"{ex}/{iso}.regions.paf.gz")
        blocks = []
        for r in paf:
            if r["q"] != contig or r["al"] < 300:
                continue
            qs, qe, s = (L - r["qe"], L - r["qs"], "-" if r["strand"] == "+" else "+") if strand == "-" else (r["qs"], r["qe"], r["strand"])
            if qs >= len(seq):
                continue
            chrom, t0, t1 = target_chr_coord(r["t"], r["ts"], r["te"])
            blocks.append({**r, "oqs": qs, "oqe": qe, "ostrand": s, "chrom": chrom, "t0": t0, "t1": t1})
        # --- collinear chain with CEW1 III (outer start)
        iii = sorted([b for b in blocks if b["t"].startswith("III:1-") and b["ostrand"] == "+" and b["al"] >= 1000], key=lambda b: b["oqs"])
        main = max(iii, key=lambda b: b["al"]) if iii else None
        chain = []
        if main:
            d0 = main["t0"] - main["oqs"]
            chain = [b for b in iii if abs((b["t0"] - b["oqs"]) - d0) <= 3000]
        cq0 = min(b["oqs"] for b in chain) if chain else None
        first = min(chain, key=lambda b: b["oqs"]) if chain else None
        ct0 = first["t0"] + 1 if first else None
        # base-level backward extension of the chain start (exact identity distal of the block start)
        ext = 0
        if first:
            qi, ti = first["oqs"] - 1, first["t0"] - 1
            while qi >= 0 and ti >= 0 and seq[qi] == ref3[ti].upper():
                ext += 1
                qi -= 1
                ti -= 1
        # --- III-L.1 presence by BLASTN of III:16104-16504 (query position i = III:16103+i); per-position match map from the primary HSP
        endfa = f"{tmpd}/{iso}.end.fa"
        open(endfa, "w").write(f">end\n{seq}\n")
        hs = [h for h in blast(iiil_site_q, endfa, ("-word_size", "11", "-evalue", "1e-5", "-max_target_seqs", "5")) if h["pid"] >= 75 and h["ss"] < h["se"]]
        hs.sort(key=lambda h: -h["bits"])
        smap, mmatch = {}, {}
        for h in [h for h in hs if abs(h["ss"] - hs[0]["ss"]) < 1500]:
            qp, sp = h["qs"], h["ss"]
            for a_, b_ in zip(h["qseq"], h["sseq"]):
                if a_ != "-":
                    if b_ != "-" and qp not in smap:
                        smap[qp] = sp
                        mmatch[qp] = a_.upper() == b_.upper()
                    qp += 1
                if b_ != "-":
                    sp += 1
        q_site = smap.get(201) or next((smap[p] - (p - 201) for p in range(202, 262) if p in smap), None) or next((smap[p] + (201 - p) for p in range(200, 140, -1) if p in smap), None)
        left_avail = 200 if q_site is None else min(200, q_site - 1)
        left_cov = sum(1 for p in range(1, 201) if p in smap)
        right_cov = sum(1 for p in range(202, 402) if p in smap)
        left_id = sum(1 for p in range(1, 201) if mmatch.get(p)) / max(1, left_avail)
        right_id = sum(1 for p in range(202, 402) if mmatch.get(p)) / 200
        left_ok, right_ok = left_id >= 0.85, right_id >= 0.85
        site_score = site_k = None
        if q_site is not None:
            lo, hi = max(0, q_site - 1 - 50), min(len(seq), q_site - 1 + 50 + 1)
            r = pwm.best(seq, lo, hi)
            site_score, site_k = (round(r[0], 2), r[3]) if r else (None, None)
        events = []
        for b in chain:
            events += indel_events(b)
        events = sorted(e for e in events if 14000 <= e[1] <= 20000)
        del_site = next((e for e in events if e[0] == "del" and e[1] <= 16320 and e[1] + e[2] - 1 >= 16288), None)
        # --- class and junction (jq = 0-based oriented index of the first CEW1-collinear base after the junction; jt = its III coordinate)
        jq = jt = lq = lt = None
        jtype = ""
        if not chain:
            cls = "unresolved (no III-L collinear chain)"
        elif del_site:
            cls = f"III-L.1 motif deleted (III:{del_site[1]}-{del_site[1] + del_site[2] - 1}, {del_site[2]} bp; flanks retained)"
            jq, jt, lq, lt, jtype = del_site[3], del_site[1] + del_site[2], del_site[3], del_site[1] - 1, "deletion"
        elif left_ok and right_ok:
            cls = "CEW1-like (III-L.1 intact)" if (site_score is not None and site_score >= WEAKEST) else f"CEW1-like flanks (III-L.1 motif degraded, k={site_k})"
        elif right_ok and not left_ok and q_site is not None and q_site - 1 < 1000:
            cls = "CEW1-like (contig begins at the III-L.1 cut position; GRS not assembled)"
        elif not left_ok and not right_ok and cq0 < 300:
            cls = "unresolved (assembly ends within 300 bp of the collinear start)"
        elif not left_ok and not right_ok:
            cls = "derived (III-L.1 absent; junction)"
            jq, jt, jtype = cq0, ct0, "collinear_start"
        else:
            cls = f"other (site flanks left_id={left_id:.2f} right_id={right_id:.2f})"
        dist_end = max(0, (q_site - 1)) if cls.startswith("CEW1-like") else (cq0 if cq0 is not None else 0)
        telo_iv = [(m.start(), m.end()) for m in TELO.finditer(seq[:max(dist_end, 0) + 1]) if m.end() - m.start() >= 12]
        telo_bp = merge_len(telo_iv)
        src = []
        wrecs = []
        if whole is not None:
            for r in whole:
                if r["q"].split("|")[0] != iso or r["al"] < 300:
                    continue
                wrecs.append(r)
                src.append((r["qs"], r["qe"], r["t"], r["ts"], r["te"], r["strand"], r["nm"] / r["al"], r["al"]))
        else:
            for b in blocks:
                src.append((b["oqs"], b["oqe"], b["chrom"], b["t0"], b["t1"], b["ostrand"], b["nm"] / b["al"], b["al"]))
        by_label = defaultdict(list)
        d_rows = []
        for a, b, t, t0, t1, s, i, al in src:
            if a >= dist_end:
                continue
            if whole is not None:
                chrom = t
            else:
                chrom = t
            lab = label_target(chrom, t0, t1)
            by_label[lab].append((a, min(b, dist_end)))
            d_rows.append([iso, a + 1, min(b, dist_end), lab, chrom, t0 + 1, t1, s, round(i, 3), al])
        # order and write blocks (distal part)
        for r in sorted(d_rows, key=lambda r: r[1]):
            distal_rows.append(r)
        allcov = merge_len([iv for ivs in by_label.values() for iv in ivs] + telo_iv)
        label_bp = {lab: merge_len(iv) for lab, iv in by_label.items()}
        unknown = max(0, dist_end - allcov)
        # --- healed reads
        hrows = [r for r in csv.DictReader(open(f"{ex}/{iso}.healed.tsv"), delimiter="\t") if r["side"] == "distal" and 20 < int(r["junction_oriented"]) < len(seq) - 20]
        hrows.sort(key=lambda r: int(r["junction_oriented"]))
        clusters = []
        for r in hrows:
            j = int(r["junction_oriented"])
            if clusters and j - clusters[-1][-1][0] <= 10:
                clusters[-1].append((j, int(r["mapq"]), int(r["clip_len"])))
            else:
                clusters.append([(j, int(r["mapq"]), int(r["clip_len"]))])
        iso_clusters = []
        for c in clusters:
            if len(c) < 2:
                continue
            pos = int(statistics.median(j for j, _, _ in c))
            n20 = sum(1 for _, m, _ in c if m >= 20)
            lo, hi = max(0, pos - 1 - 50), min(len(seq), pos - 1 + 50 + 1)
            sc = pwm.best(seq, lo, hi)
            fam, fsites, fid, fbits = "NA", "", None, None
            if sc:
                s33 = seq[max(0, sc[2] - 50):sc[2] + W + 50]
                bh = blast(f">m\n{s33}\n", sites_fa, ("-word_size", "7", "-evalue", "1e-3", "-max_target_seqs", "50"))
                bh = [h for h in bh if h["qs"] <= (sc[2] - max(0, sc[2] - 50)) + W and h["qe"] >= (sc[2] - max(0, sc[2] - 50)) + 1]
                if bh:
                    topb = max(h["bits"] for h in bh)
                    tops = sorted({h["s"].split("|")[0]: h for h in bh if h["bits"] >= 0.9 * topb}.items(), key=lambda kv: -kv[1]["bits"])
                    fam = ",".join(sorted({site_info[k] for k, _ in tops}))
                    fsites = ",".join(k for k, _ in tops)
                    fid = round(max(h["pid"] for _, h in tops), 1)
                    fbits = round(topb, 1)
            iso_clusters.append({"iso": iso, "pos": pos, "n": len(c), "n_mq20": n20, "score": round(sc[0], 2) if sc else None,
                                 "strand": sc[1] if sc else "", "win_start": sc[2] + 1 if sc else None, "k": sc[3] if sc else None,
                                 "fam": fam, "sites": fsites, "pid": fid, "bits": fbits,
                                 "motif": seq[sc[2]:sc[2] + W] if sc else "", "dist_to_site": (pos - q_site) if q_site else "",
                                 "cew1_map": cew1_map(wrecs, pos, site_pos)})
        iso_clusters.sort(key=lambda c: -c["n"])
        cluster_rows += [c for c in iso_clusters if c["n"] >= 3]
        state[iso] = dict(contig=contig, strand=strand, L=L, seq=seq, blocks=blocks, chain=chain, cq0=cq0, ct0=ct0, ext=ext, q_site=q_site,
                          cls=cls, clusters=iso_clusters, src=src, dist_end=dist_end, jq=jq, jt=jt, lq=lq, lt=lt, jtype=jtype, events=events)
        main_cl = None
        if iso_clusters:
            near = [c for c in iso_clusters if q_site and abs(c["pos"] - q_site) <= 300]
            main_cl = (max(near, key=lambda c: c["n"]) if near else iso_clusters[0])
        top = ";".join(f"{lab}:{bp}bp" for lab, bp in sorted(label_bp.items(), key=lambda kv: -kv[1])[:6])
        ids = [round(i, 3) for a, b, t, t0, t1, s, i, al in src if a < dist_end and al >= 1000]
        distal = (f"distal={dist_end}bp; telomere_repeat={telo_bp}bp; {top or 'no CEW1-homologous block'}; unknown={unknown}bp")
        asm_rows.append({
            "isolate": iso, "lineage": lineage.get(iso, "NA"), "priority": "1" if iso in PRIORITY[:3] else ("2" if iso in PRIORITY[3:] else "3"),
            "iii_L_class": cls, "end_contig": contig, "contig_len": L, "orientation": strand,
            "collinear_start_oriented": (cq0 + 1) if cq0 is not None else "NA", "collinear_start_CEW1": f"III:{ct0}" if ct0 else "NA",
            "chain_exact_ext_bp": ext, "III-L.1_in_assembly_oriented": q_site if q_site else "absent",
            "III-L.1_flank_cov_left_right": f"{left_cov}/{left_avail};{right_cov}/200", "ortholog_site_best33_score": site_score,
            "ortholog_site_k_to_28.06": site_k, "distal_content": distal,
            "distal_tel_bp": telo_bp, "distal_unknown_bp": unknown,
            "junction_assembly": (f"{contig}:{jq + 1}(oriented) fwd {(jq + 1) if strand == '+' else L - jq}" if jq is not None else "NA"),
            "junction_CEW1": f"III:{jt}" if jt else "NA", "junction_type": jtype or "NA",
            "site_flank_identity_left_right": f"{left_id:.2f};{right_id:.2f}",
            "indels_ge20_III14000-20000": ";".join(f"{e[0]}:III{e[1]}+{e[2]}@q{e[3] + 1}" for e in events) or "none",
            "healed_main_junction_oriented": main_cl["pos"] if main_cl else "NA", "healed_reads": main_cl["n"] if main_cl else 0,
            "healed_reads_mq20": main_cl["n_mq20"] if main_cl else 0, "healed_clusters_ge3": sum(1 for c in iso_clusters if c["n"] >= 3),
            "junction_motif_score": main_cl["score"] if main_cl else "NA", "junction_motif_k_to_28.06": main_cl["k"] if main_cl else "NA",
            "junction_motif_family": main_cl["fam"] if main_cl else "NA", "junction_motif_sites": main_cl["sites"] if main_cl else "NA",
            "junction_motif_blast_pid": main_cl["pid"] if main_cl else "NA"})
    # ---- write assemblies
    cols = list(asm_rows[0])
    with open(f"{out}/iiil_assemblies.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(asm_rows, key=lambda r: (r["priority"], r["isolate"])):
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(f"{out}/iiil_distal_blocks.tsv", "w") as fh:
        fh.write("isolate\tq_start_oriented\tq_end_oriented\tcew1_class\tcew1_chrom\tcew1_start\tcew1_end\tstrand\tidentity\talnlen\n")
        for r in distal_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(f"{out}/iiil_healed_clusters.tsv", "w") as fh:
        c2 = ["iso", "pos", "n", "n_mq20", "dist_to_site", "score", "k", "strand", "win_start", "motif", "fam", "sites", "pid", "bits", "cew1_map"]
        fh.write("\t".join(c2) + "\n")
        for c in cluster_rows:
            fh.write("\t".join(str(c[k]) for k in c2) + "\n")
    return dict(state=state, asm_rows=asm_rows, lineage=lineage, ref=ref, ref3=ref3, sites=sites, site_info=site_info, site_pos=site_pos,
                whole=whole, pwm=pwm, tmpd=tmpd, isolates=isolates, sites_fa=sites_fa)


def pairwise_identity(qseq, tseq, tmpd, qrange, tag):
    """minimap2 identity of qseq vs tseq restricted to query oriented range; gap-compressed from nmatch/alnlen."""
    qf, tf = f"{tmpd}/{tag}.q.fa", f"{tmpd}/{tag}.t.fa"
    open(qf, "w").write(f">q\n{qseq}\n")
    open(tf, "w").write(f">t\n{tseq}\n")
    o = subprocess.run(["minimap2", "-x", "asm20", "-c", tf, qf], capture_output=True, text=True, check=True).stdout
    nm = al = 0
    for line in o.splitlines():
        f = line.split("\t")
        if int(f[2]) < qrange[1] and int(f[3]) > qrange[0] and int(f[10]) >= 1000:
            nm += int(f[9])
            al += int(f[10])
    return (nm / al, al) if al else (None, 0)


def main_tests(out, ctx):
    state, asm_rows, lineage, pwm = ctx["state"], ctx["asm_rows"], ctx["lineage"], ctx["pwm"]
    ref3, site_info, site_pos, tmpd = ctx["ref3"], ctx["site_info"], ctx["site_pos"], ctx["tmpd"]
    isolates = ctx["isolates"]
    derived = [i for i in isolates if state[i]["jtype"]]
    present = [i for i in isolates if state[i]["cls"].startswith("CEW1-like")]
    tests, cv, divs, pol = [], [], [], []
    # polarity table from the Illumina matrix (42 isolates) + assemblies
    ons = {}
    if os.path.exists(f"{out}/inputs/ont_span.tsv"):
        ons = {r["isolate"]: r for r in csv.DictReader(open(f"{out}/inputs/ont_span.tsv"), delimiter="\t")}
    sh = {(r["isolate"], r["site_id"]): r for r in csv.DictReader(open(SITE_HISTORY), delimiter="\t")}
    _paf = {}

    def paf_all(p):
        if p not in _paf:
            _paf[p] = read_paf(p)
        return _paf[p]

    mat = {r["strain"]: r for r in csv.DictReader(open(MATRIX), delimiter="\t") if r["end"] == "III-L"}
    for iso, r in mat.items():
        zero = float(r["local_depth_mean"]) == 0.0 or float(r["local_to_chrom_depth"]) < 0.01
        a = next((x for x in asm_rows if x["isolate"] == iso), None)
        pol.append({"isolate": iso, "lineage": lineage.get(iso, "NA"), "illumina_III-L_call": r["call"], "illumina_depth_at_site": r["local_depth_mean"],
                    "depth_ratio_to_chrom": r["local_to_chrom_depth"], "zero_depth": zero, "assembly": r["has_assembly"],
                    "assembly_class": a["iii_L_class"] if a else "NA"})
    with open(f"{out}/iiil_polarity.tsv", "w") as fh:
        c = list(pol[0])
        fh.write("\t".join(c) + "\n")
        for r in sorted(pol, key=lambda r: (r["lineage"], r["isolate"])):
            fh.write("\t".join(map(str, r.values())) + "\n")
    by_lin = defaultdict(lambda: [0, 0, []])
    for r in pol:
        by_lin[r["lineage"]][1 if r["zero_depth"] else 0] += 1
        if r["zero_depth"]:
            by_lin[r["lineage"]][2].append(r["isolate"])
    lin_text = "; ".join(f"{l}: {v[0]} keep III-L.1 depth, {v[1]} zero ({','.join(v[2])})" for l, v in sorted(by_lin.items()))
    for iso in derived:
        s = state[iso]
        a = next(x for x in asm_rows if x["isolate"] == iso)
        tj = s["jt"]
        cq0 = s["jq"]
        cl = s["clusters"][0] if s["clusters"] else None
        ev = f"iiil_assemblies.tsv; iiil_distal_blocks.tsv"
        # 1. empty site: relatives keep CEW1 sequence continuous across the junction (carrier chain start tj) and III-L.1
        rel = [i for i in present if lineage.get(i) == lineage.get(iso)]
        allp = present
        def spans(i):
            ch = state[i]["chain"]
            return any(b["t0"] + 1 <= max(tj - 100, 1) and b["t1"] >= tj + 100 for b in ch)
        cont_rel = [i for i in rel if spans(i)]
        cont_all = [i for i in allp if spans(i)]
        pos_v = "supports_relocation" if s["jtype"] == "collinear_start" else "supports_derived_deletion"
        verdict = pos_v if cont_all else "untestable"
        tests.append([iso, f"III:{tj}", "empty_site", verdict,
                      f"CEW1-like assemblies with chain spanning III:{max(tj - 100, 1)}-{tj + 100} and III-L.1 present: {len(cont_all)}/{len(allp)} ({','.join(cont_all)}); same lineage ({lineage.get(iso)}): {len(cont_rel)}/{len(rel)} ({','.join(cont_rel)}); "
                      f"carrier lacks CEW1 III:{(s['lt'] + 1) if s['jtype'] == 'deletion' else SITE}-{tj - 1} ({tj - ((s['lt'] + 1) if s['jtype'] == 'deletion' else SITE)} bp; {'motif deleted in place, flanks retained' if s['jtype'] == 'deletion' else 'III-L.1 and the CEW1 sequence up to the junction absent'})", ev])
        # 2. copy vs move: family copies that could have donated the junction motif, plus donors of the distal blocks
        fam_set = set(cl["fam"].split(",")) - {"NA", "FAM07"} if cl else set()
        motif_src = sorted(sid for sid, f in site_info.items() if f in fam_set)
        distal_src = set()
        for a_, b_, t, t0, t1, st, idn, al in s["src"]:
            if a_ >= s["dist_end"] or al < 500:
                continue
            for sid, (sc_, sp_) in site_pos.items():
                if sc_ == t and t0 - 50 <= sp_ <= t1 + 50 and site_info[sid] != "FAM07":
                    distal_src.add(sid)
        cand = motif_src + sorted(distal_src - set(motif_src))
        pres_rows = []
        for sid in cand:
            c_, p_ = site_pos[sid]
            r_ = sh.get((iso, sid), {})
            sc = r_.get("seq_call", "unknown")
            stt = ("present_intact" if sc.startswith("intact") else "present_partial" if sc == "cew1_partial_reads" else
                   "present_motif_degraded" if sc.startswith("below") else "deleted" if sc == "deleted" else "no_data")
            hit = None
            for r in paf_all(f"{out}/inputs/extract/{iso}.regions.paf.gz"):
                ch, t0, t1 = target_chr_coord(r["t"], r["ts"], r["te"])
                if ch == c_ and t0 + 1 <= p_ - 50 and t1 >= p_ + 50 and r["al"] >= 1000 and not (r["q"] == s["contig"] and (r["qs"] if s["strand"] == "+" else s["L"] - r["qe"]) < s["dist_end"]):
                    hit = r
                    break
            if stt == "no_data" and hit:
                stt = "present_assembly_block"
            pres_rows.append((sid, stt))
            cv.append([iso, sid, site_info[sid], stt, round(hit["nm"] / hit["al"], 3) if hit else "", r_.get("reads_status", ""), r_.get("reads_n_mq20", ""),
                       r_.get("ont9b_n_span", ""), sc, r_.get("ont9b_deletion", ""), "junction_motif_family" if sid in motif_src else "distal_block_donor"])
        msr = [(sid, st_) for sid, st_ in pres_rows if sid in motif_src]
        npres = sum(1 for _, st_ in msr if st_.startswith("present"))
        ndel = sum(1 for _, st_ in msr if st_ == "deleted")
        if s["jtype"] == "deletion":
            v, txt = "not_applicable", ("junction is a deletion of the motif in place (no relocated motif at the junction); healed reads end at the right edge of the deletion; "
                                        f"distal-block donors: {','.join(f'{a}:{b}' for a, b in pres_rows) or 'none'}")
        elif not msr:
            v, txt = "untestable", "no family copy matched by the junction motif"
        elif npres:
            v, txt = "supports_relocation", (f"copy, not move: {npres}/{len(msr)} family copies still present in the same isolate ({','.join(f'{a}:{b}' for a, b in msr)})"
                                              + (f"; deleted: {ndel}" if ndel else ""))
        elif ndel == len(msr):
            v, txt = "against", f"all {len(msr)} family copies deleted in the isolate: move ({','.join(a for a, _ in msr)})"
        else:
            v, txt = "untestable", f"no state for the family copies ({','.join(f'{a}:{b}' for a, b in msr)})"
        tests.append([iso, f"III:{tj}", "copy_vs_move", v, txt + "; junction motif family " + (cl["fam"] if cl else "NA") + f"; donors of distal blocks: {','.join(sorted(distal_src)) or 'none'}", "iiil_source_copy_vs_move.tsv"])
        # 3. TSD / junction structure: boundaries of the insertion (inner = chain start; outer = distal GRS homology to III:<tj)
        if s["jtype"] == "deletion":
            lt_, k_l, k_r = s["lt"], 0, 0
            while ref3[lt_ - 1 - k_l].upper() == ref3[tj - 2 - k_l].upper() and k_l < 40:
                k_l += 1
            while ref3[lt_ + k_r].upper() == ref3[tj - 1 + k_r].upper() and k_r < 40:
                k_r += 1
            tests.append([iso, f"III:{tj}", "tsd", "untestable",
                          f"pure deletion III:{lt_ + 1}-{tj - 1} with no inserted sequence (flanks q{cq0}|q{cq0 + 1}); no insert, so no TSD; junction microhomology {k_l + k_r} bp "
                          f"({k_l} bp left-sliding, {k_r} bp right-sliding)", "iiil_assemblies.tsv"])
        else:
            dgrs = [b for b in s["blocks"] if b["t"].startswith("III:1-") and b["ostrand"] == "+" and b["oqe"] <= cq0 + 50 and b["al"] >= 300 and b["t0"] < tj - 100]
            if not dgrs:
                tests.append([iso, f"III:{tj}", "tsd", "untestable",
                              f"one boundary only: CEW1 III continues inward at q{cq0 + 1} (III:{tj}); no CEW1 III sequence (III:<{tj}) distal of the insert; "
                              f"exact backward extension of the chain = {s['ext']} bp", "iiil_distal_blocks.tsv"])
            else:
                b = max(dgrs, key=lambda b: b["oqe"])
                lt, lq = b["t1"], b["oqe"]
                gap_q, gap_t = cq0 - lq, tj - 1 - lt
                best = 0
                for k in range(2, 31):
                    if lq - k >= 0 and cq0 + k <= len(s["seq"]) and s["seq"][lq - k:lq] == s["seq"][cq0 + 0:cq0 + k] and ref3[lt - k:lt].upper() == ref3[tj - 1:tj - 1 + k].upper():
                        best = k
                tests.append([iso, f"III:{tj}", "tsd", "supports_relocation" if best >= 2 else "against",
                              f"two boundaries: left III:{lt} (q{lq}), right III:{tj} (q{cq0 + 1}); insert {gap_q} bp vs CEW1 gap {gap_t} bp; direct repeat length {best}", "iiil_distal_blocks.tsv"])
        carrier_flank = [b for b in s["chain"]]
        flank_id = sum(b["nm"] for b in carrier_flank) / max(1, sum(b["al"] for b in carrier_flank))
        rel_ids = []
        lo, hi = cq0 + 2000, cq0 + 80000
        for other in sorted(present, key=lambda o: (lineage.get(o) != lineage.get(iso), o))[:6]:
            idv, al = pairwise_identity(s["seq"], state[other]["seq"], tmpd, (lo, hi), f"{iso}_{other}")
            divs.append([iso, other, lineage.get(other, "NA"), "carrier_vs_non_carrier_flank", round(idv, 4) if idv else "", al])
            if idv:
                rel_ids.append((idv, other))
        mos = [i for a_, b_, t, t0, t1, st, i, al in s["src"] if a_ < s["dist_end"] and al >= 1000 and not t.startswith("III")]
        for a_, b_, t, t0, t1, st, idn, al in s["src"]:
            if a_ < s["dist_end"] and al >= 1000 and not t.startswith("III"):
                divs.append([iso, "CEW1", "NA", f"mosaic_block_q{a_ + 1}-{b_}_to_{label_target(t, t0, t1)}:{t0 + 1}-{t1}", round(idn, 4), al])
        divs.append([iso, "CEW1", "NA", "III_flank_vs_CEW1", round(flank_id, 4), sum(b["al"] for b in carrier_flank)])
        mos_id = statistics.mean(mos) if mos else None
        best_rel = max(rel_ids)[0] if rel_ids else None
        if mos_id is None or best_rel is None:
            v, txt = "untestable", "no distal block >=1 kb to a CEW1 end or no relatives"
        elif mos_id < flank_id:
            v, txt = "supports_relocation", (f"distal blocks {mos_id:.3f} identical to their CEW1 source vs flank {flank_id:.3f} to CEW1 (blocks more diverged than the flank: copied before the CEW1 split or from diverged copies); closest relative flank {best_rel:.4f}")
        else:
            v, txt = "against", f"distal blocks {mos_id:.3f} vs flank {flank_id:.3f} (blocks as close to CEW1 as the flank): recent copy"
        if s["jtype"] == "deletion":
            v = "not_applicable"
            txt = f"in-place deletion, no relocated block to date; flank {flank_id:.3f} to CEW1, closest relative flank {best_rel if best_rel else 'NA'}; distal GRS-side blocks (if any) listed in iiil_divergence.tsv"
        tests.append([iso, f"III:{tj}", "divergence", v, txt, "iiil_divergence.tsv"])
        # 5. polarity
        rel_all = [i for i in isolates if lineage.get(i) == lineage.get(iso) and i != iso]
        rel_keep = [i for i in rel_all if i in present]
        rel_der = [i for i in rel_all if i in derived]
        zero_lin = [r["isolate"] for r in pol if r["lineage"] == lineage.get(iso) and r["zero_depth"] and r["isolate"] != iso]
        v = pos_v if (rel_keep or [r for r in pol if r["lineage"] == lineage.get(iso) and not r["zero_depth"] and r["isolate"] != iso]) else "untestable"
        tests.append([iso, f"III:{tj}", "polarity", v,
                      f"lineage {lineage.get(iso)}: assemblies with III-L.1 intact/flanked: {','.join(rel_keep) or 'none'}; assemblies with the derived junction: {','.join(rel_der) or 'none'}; "
                      f"Illumina zero depth at III-L.1 (all 42 isolates): {','.join(zero_lin) or 'no other isolate'}; per-lineage table in iiil_polarity.tsv",
                      "iiil_polarity.tsv"])
        o = ons.get(iso)
        if o and s["jtype"] == "deletion":
            tests.append([iso, f"III:{tj}", "ont_span_junction", "superseded",
                          f"{o['n_spanning_primary']} ONT reads align across the junction +-100 bp, but alignment span does not show the allele (reads with the CEW1 sequence align across with an insertion); "
                          "allele counts in iiil_typeD_verdicts.tsv", "inputs/ont_span.tsv"])
        elif o:
            n20 = int(o["n_spanning_mapq20"])
            tests.append([iso, f"III:{tj}", "ont_span_junction", pos_v if n20 >= 3 else "untestable",
                          f"{o['n_spanning_primary']} primary ONT reads ({n20} with MAPQ>=20) on the isolate's own assembly span {o['contig_in_bam'][-18:]}:{o['start']}-{o['end']} (junction +-100 bp), "
                          f"{o['n_overlapping_any']} overlap it; spanning reads carry the junction in unclipped alignment", "inputs/ont_span.tsv"])
    with open(f"{out}/inputs/ont_span_queries.tsv", "w") as fh:
        bams = dict(l.split("\t") for l in open(f"{out}/inputs/ont_bams.tsv").read().split("\n") if l)
        fh.write("isolate\tcontig\tstart\tend\tlabel\tbam\n")
        for iso in derived:
            s = state[iso]
            assert s["strand"] == "+", iso
            fh.write(f"{iso}\t{s['contig']}\t{max(1, s['jq'] - 99)}\t{s['jq'] + 101}\t{s['jtype']}_III:{s['jt']}\t{bams[iso]}\n")
    with open(f"{out}/iiil_tests.tsv", "w") as fh:
        fh.write("isolate\tjunction\tjunction_type\ttest\tverdict\tevidence\tevidence_file\n")
        for r in tests:
            fh.write("\t".join(map(str, [r[0], r[1], state[r[0]]["jtype"], *r[2:]])) + "\n")
    with open(f"{out}/iiil_divergence.tsv", "w") as fh:
        fh.write("isolate\tpartner\tpartner_lineage\tcomparison\tidentity\taligned_bp\n")
        for r in divs:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(f"{out}/iiil_source_copy_vs_move.tsv", "w") as fh:
        fh.write("isolate\tsource_site\tfamily\tstate_in_isolate\tassembly_block_identity\tont_reads_status\tont_reads_mq20\tont_span_reads\tseq_call\tont_deletions\tselected_by\n")
        for r in cv:
            fh.write("\t".join(map(str, r)) + "\n")
    return derived


def main_probes(out, ctx):
    """Junction-spanning 80-100 bp probes for counting Illumina reads (junction_index0 = first base after the junction on the probe)."""
    state = ctx["state"]
    ref3 = ctx["ref3"]
    rows, fa, seen_seq = [], [], {}
    for iso in ctx["isolates"]:
        s = state[iso]
        if not s["jtype"]:
            continue
        seq, j, tj = s["seq"], s["jq"], s["jt"]
        for k, (left, right) in enumerate([(40, 40), (25, 55), (55, 25), (70, 30)], 1):
            a, b = j - left, j + right
            if a < 0:
                continue
            ps = seq[a:b]
            if ps in seen_seq:
                rows[seen_seq[ps]][6] += f"; identical in {iso}"
                continue
            name = f"IIIL_{iso}_{s['jtype']}_{k}"
            seen_seq[ps] = len(rows)
            fa.append((name, ps))
            rows.append([name, f"derived_{s['jtype']}_junction", b - a, left, iso, f"{s['contig']}:oriented {a + 1}-{b} (strand {s['strand']}, contig_len {s['L']})",
                         f"junction between oriented base {j} and {j + 1}; first CEW1 base after the junction = III:{tj}"])
    seen = set()
    for iso in ctx["isolates"]:
        s = state[iso]
        if not s["jtype"]:
            continue
        tj = s["jt"] if s["jtype"] == "collinear_start" else s["lt"] + 1
        if tj in seen:
            continue
        seen.add(tj)
        a = tj - 1 - 40
        name = f"IIIL_CEW1_continuous_at_{tj}"
        fa.append((name, ref3[a:a + 80].upper()))
        rows.append([name, "cew1_continuous_empty_site", 80, 40, "CEW1", f"III:{a + 1}-{a + 80}",
                     f"CEW1 sequence continuous across III:{tj} (absent from carriers of the {s['jtype']} junction at III:{s['jt']})"])
    a = SITE - 1 - 40
    fa.append(("IIIL_CEW1_III-L.1_site", ref3[a:a + 80].upper()))
    rows.append(["IIIL_CEW1_III-L.1_site", "cew1_canonical_site", 80, 40, "CEW1", f"III:{a + 1}-{a + 80}", "III-L.1 (III:16304) with 40 bp either side (canonical allele)"])
    for iso in ctx["isolates"]:
        s = state[iso]
        if s["cls"].startswith("CEW1-like flanks") and s["q_site"]:
            a = s["q_site"] - 1 - 40
            n_ = f"IIIL_{iso}_site_allele"
            fa.append((n_, s["seq"][a:a + 80]))
            rows.append([n_, "assembly_site_allele", 80, 40, iso, f"{s['contig']}:oriented {a + 1}-{a + 80}", "assembly allele at III-L.1 (motif degraded, k=4) with 40 bp either side"])
    with open(f"{out}/inputs/junction_windows.fa", "w") as fh:
        for iso in ("CEZ-107", "DF5062", "DF5111"):
            s = state[iso]
            p = s["clusters"][0]["pos"]
            fh.write(f">WIN_{iso}_q{p}_pm400\n{s['seq'][max(0, p - 1 - 400):p - 1 + 400]}\n")
        for n, q in read_fasta(f"{out}/inputs/cew1_sites_pm200.fa").items():
            if n.split("|")[1] in ("FAM03", "FAM10"):
                fh.write(f">CEW1_{n.split('|')[0]}\n{q}\n")
    bams = dict(l.split("\t") for l in open(f"{out}/inputs/ont_bams.tsv").read().split("\n") if l)
    with open(f"{out}/inputs/allele_queries.tsv", "w") as fh:
        fh.write("isolate\tcontig\tstart\tend\tasm_allele\tcew1_alleles\tlabel\tbam\n")
        for iso in ctx["isolates"]:
            s = state[iso]
            if s["jtype"] == "deletion":
                q = s["jq"]
                asm = s["seq"][q - 14:q + 14]
                dele = ref3[s["lt"]:s["jt"] - 1].upper()
                cew = [s["seq"][q - 14:q] + dele[:14], dele[-14:] + s["seq"][q:q + 14]]
                label = f"deletion_III:{s['lt'] + 1}-{s['jt'] - 1}"
            elif s["cls"].startswith("CEW1-like flanks") and s["q_site"]:
                q = s["q_site"]
                asm = s["seq"][q - 1 - 16:q - 1 + 17]
                cew = [ref3[SITE - 1 - 16:SITE - 1 + 17].upper()]
                label = "degraded_site_III:16304"
            else:
                continue
            lo, hi = (max(1, q - 1500), q + 1500) if s["strand"] == "+" else (max(1, s["L"] - q - 1500 + 1), s["L"] - q + 1500 + 1)
            fh.write(f"{iso}\t{s['contig']}\t{lo}\t{hi}\t{asm}\t{','.join(cew)}\t{label}\t{bams[iso]}\n")
    with open(f"{out}/inputs/probes.fa", "w") as fh:
        for n, s_ in fa:
            fh.write(f">{n}\n{s_}\n")
    with open(f"{out}/inputs/probes.tsv", "w") as fh:
        fh.write("probe\tkind\tlength\tjunction_index0\tisolate\tcoordinates\tnote\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

def main():
    if len(sys.argv) != 3 or sys.argv[1] != "analyze":
        sys.exit(__doc__)
    out = sys.argv[2]
    ctx = main_analyze(out)
    main_tests(out, ctx)
    main_probes(out, ctx)


if __name__ == "__main__":
    main()
