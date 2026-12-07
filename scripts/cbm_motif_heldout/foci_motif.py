#!/usr/bin/env python3
"""Foci-anchored break-site motif discovery for one assembly (issue #154).

Break sites are defined from delfies telomere soft-clip foci (S2G) only; no prior
motif enters. Windows are centred on the focus peak and oriented by clip strand.
MEME finds the motif. Negatives are defined by evidence, not by segment label:
any locus whose smoothed read depth is near the core baseline and that has no
telomere-addition read and no focus nearby. Hits overlapping a telomere-repeat
tract in the assembly are a separate class, reported but kept out of the gap.
The separation gap is the weakest motif-bearing site minus the best negative locus.

Foci whose best hit scores no better than random eligible windows are reported as
motif-less, left out of the gap, and the motif is retrained without them.
Leave-one-scaffold-out and a random-window null use the identical pipeline.
The best config has the largest full-data gap.

Outputs (outdir): foci_sites.tsv, foci_motif_runs.tsv, foci_site_scores.tsv,
foci_top_negatives.tsv, summary.tsv, best_motif.meme, motifs/<config>.meme,
MANIFEST.yaml.
"""
import argparse
import csv
import gzip
import hashlib
import random
import re
import shlex
import shutil
import statistics as st
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

SCORE_HALF = 40         # site score = best hit in peak +-SCORE_HALF
FOCUS_EXCL = 100        # loci this close to a focus or telomere-addition read are not negatives
SCAN_MIN = 0.0          # negative hits kept: log-odds score >= SCAN_MIN
TOP_PER_RUN = 2000      # at most this many hits kept per eligible run
DEPTH_FRAC = 0.5        # eligible: smoothed depth >= DEPTH_FRAC * core baseline
DEPTH_SMOOTH = 11       # depth windows in the running median
N_RANDOM = 2000         # random eligible windows that set the motif-less threshold
TEL_UNITS = 2           # telomere-repeat tract: at least this many consecutive units
CONFIGS = [  # name, window radius, oriented by clip strand (else -revcomp), MEME -maxw
    ("R25_oriented", 25, True, 40),
    ("R25_revcomp", 25, False, 40),
    ("R50_oriented", 50, True, 60),
    ("R50_revcomp", 50, False, 60),
]
TR = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s[::-1].translate(TR)


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_genome(path):
    seqs, name, buf = {}, None, []
    with opener(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    seqs[name] = "".join(buf).upper()
    return seqs


def load_segments(path):
    out = []
    with opener(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 4 and f[1].isdigit():
                out.append((f[0], int(f[1]), int(f[2]), f[3]))
    return out


def load_foci(path):
    """Cluster per-base S2G rows into foci; peak = position with most clipped reads."""
    foci = []
    with opener(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s = int(r["start"])
            f, v = int(r["num_supporting_reads__forward"]), int(r["num_supporting_reads__reverse"])
            d = int(r["read_depth"])
            last = foci[-1] if foci else None
            if last and last["scaffold"] == r["contig"] and s <= last["end"] + 1:
                last["end"] = s
                last["F"] += f
                last["R"] += v
                last["depth"] = max(last["depth"], d)
                if f + v > last["_pk"]:
                    last["_pk"], last["peak"] = f + v, s
            else:
                foci.append({"scaffold": r["contig"], "start": s, "end": s, "F": f, "R": v,
                             "depth": d, "_pk": f + v, "peak": s})
    return foci


def load_depth(path):
    """Fixed-window mosdepth regions -> (window size, scaffold -> depth array)."""
    vals, win = {}, None
    with opener(path) as fh:
        for ln in fh:
            f = ln.split("\t")
            if win is None:
                win = int(f[2]) - int(f[1])
            vals.setdefault(f[0], []).append(float(f[3]))
    return win, {k: np.array(v, dtype=np.float32) for k, v in vals.items()}


def load_baseline(path):
    with opener(path) as fh:
        m = re.search(r"SOMATIC_CORE_BASELINE=([0-9.]+)", fh.readline())
    return float(m[1])


def load_telomere_additions(path):
    pos = {}
    with opener(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pos.setdefault(r["contig"], []).append(int(r["start"]))
    return {k: np.array(sorted(v)) for k, v in pos.items()}


def write_fa(path, recs):
    with open(path, "w") as fh:
        for n, s in recs:
            fh.write(f">{n}\n{s}\n")


def run_meme(meme_cmd, fa, outdir, bg, oriented, maxw):
    cmd = meme_cmd + [str(fa), "-dna", "-nmotifs", "1", "-mod", "zoops", "-minw", "8",
                      "-maxw", str(maxw), "-bfile", str(bg), "-oc", str(outdir), "-nostatus"]
    if not oriented:
        cmd.append("-revcomp")
    subprocess.run(cmd, check=True, capture_output=True)
    txt = (outdir / "meme.txt").read_text()
    m = re.search(r"^MOTIF (\S+) .*width =\s+(\d+)\s+sites =\s+(\d+)\s+llr =\s+(\d+)"
                  r"\s+E-value =\s+(\S+)", txt, re.M)
    if not m:
        return None
    return {"consensus": m[1], "width": int(m[2]), "nsites": int(m[3]),
            "llr": int(m[4]), "evalue": m[5]}


def load_pwm(meme_txt, bg):
    """Log-odds matrices (forward, reverse-complement) from a MEME letter-probability
    block, with FIMO's default pseudocount (0.1, split by background)."""
    txt = Path(meme_txt).read_text()
    m = re.search(r"letter-probability matrix: alength= 4 w= (\d+) nsites= (\d+).*\n", txt)
    w, n = int(m[1]), int(m[2])
    rows = txt[m.end():].splitlines()[:w]
    p = np.array([[float(x) for x in r.split()] for r in rows])
    p = (p * n + 0.1 * bg) / (n + 0.1)
    lo = np.log2(p / bg).astype(np.float32)
    pad = np.full((w, 1), -100.0, dtype=np.float32)  # N
    return np.hstack([lo, pad]), np.hstack([lo[::-1, ::-1], pad]), w


def scan(codes, fwd, rev, w):
    """Best-strand log-odds score for every start position (last axis)."""
    n = codes.shape[-1] - w + 1
    f = np.zeros(codes.shape[:-1] + (n,), dtype=np.float32)
    r = np.zeros_like(f)
    for j in range(w):
        c = codes[..., j: j + n]
        f += fwd[j][c]
        r += rev[j][c]
    return np.maximum(f, r)


class Ctx:
    def __init__(self, args):
        self.work = Path(args.workdir)
        self.work.mkdir(parents=True, exist_ok=True)
        self.G = load_genome(args.genome)
        lut = np.full(256, 4, dtype=np.uint8)
        for i, b in enumerate("ACGT"):
            lut[ord(b)] = i
        self.codes = {n: lut[np.frombuffer(s.encode(), dtype=np.uint8)] for n, s in self.G.items()}
        counts = sum(np.bincount(c, minlength=5)[:4] for c in self.codes.values())
        self.bgv = counts / counts.sum()
        self.bg = self.work / "genome_bg_m0.txt"
        self.bg.write_text("# order 0\n" + "".join(
            f"{b} {p:.6e}\n" for b, p in zip("ACGT", self.bgv)))
        self.segs = load_segments(args.segments)
        self.foci = load_foci(args.s2g)
        self.tel = load_telomere_additions(args.telomere_additions) if args.telomere_additions else {}
        self.baseline = load_baseline(args.grs_summary)
        self.win, self.depth = load_depth(args.depth)
        # eligible runs: smoothed depth near the core baseline, whatever the segment label
        self.smooth, self.runs = {}, []
        k = DEPTH_SMOOTH
        for name, d in self.depth.items():
            if name not in self.G:
                continue
            pad = np.pad(d, k // 2, mode="edge")
            sm = np.median(np.lib.stride_tricks.sliding_window_view(pad, k), axis=1)
            self.smooth[name] = sm
            ok = np.concatenate([[False], sm >= DEPTH_FRAC * self.baseline, [False]])
            edges = np.flatnonzero(ok[1:] != ok[:-1])
            for a, b in zip(edges[::2], edges[1::2]):
                s, e = int(a) * self.win, min(int(b) * self.win, len(self.G[name]))
                if e - s >= 2 * self.win:
                    self.runs.append((name, s, e))
        # telomere-repeat tracts (any phase, both strands): cumulative count of tract bases
        u = args.telomere_unit.upper()
        n = len(u) * TEL_UNITS
        kmers = {(u * (TEL_UNITS + 1))[i:i + n] for i in range(len(u))}
        pat = re.compile("(?=(?:%s))" % "|".join(sorted(kmers | {rc(k) for k in kmers})))
        self.telcum = {}
        for name, s in self.G.items():
            d = np.zeros(len(s) + 1, dtype=np.int32)
            for m in pat.finditer(s):
                d[m.start()] += 1
                d[min(m.start() + n, len(s))] -= 1
            self.telcum[name] = np.concatenate([[0], np.cumsum(np.cumsum(d[:-1]) > 0)])

    def in_tract(self, sc, a, b):
        """Any telomere-repeat tract base in [a, b)."""
        c = self.telcum[sc]
        return bool(c[min(b, len(c) - 1)] - c[max(a, 0)])

    def seg(self, sc, p):
        for s in self.segs:
            if s[0] == sc and s[1] <= p < s[2]:
                return s[3]
        return "other"

    def depth_at(self, sc, p):
        sm = self.smooth.get(sc)
        return float(sm[min(p // self.win, len(sm) - 1)]) if sm is not None else float("nan")

    def has_signal(self, sc, p):
        """A focus or any telomere-addition read within FOCUS_EXCL."""
        if any(f["scaffold"] == sc and abs(f["peak"] - p) <= FOCUS_EXCL for f in self.foci):
            return True
        t = self.tel.get(sc)
        if t is None:
            return False
        return bool(np.searchsorted(t, p + FOCUS_EXCL, "right") - np.searchsorted(t, p - FOCUS_EXCL))

    def window(self, site, R, oriented):
        s = self.G[site["scaffold"]][max(site["peak"] - R, 0): site["peak"] + R + 1]
        return rc(s) if oriented and site["flip"] else s

    def site_codes(self, sites, pad):
        """2D code array of peak +-pad windows (N-padded at scaffold ends)."""
        out = np.full((len(sites), 2 * pad + 1), 4, dtype=np.uint8)
        for i, s in enumerate(sites):
            c = self.codes[s["scaffold"]]
            a, b = s["peak"] - pad, s["peak"] + pad + 1
            lo, hi = max(a, 0), min(b, len(c))
            out[i, lo - a: hi - a] = c[lo:hi]
        return out


def score_sites(ctx, pwm, sites):
    """Best hit with centre within peak +-SCORE_HALF -> (scores, offsets)."""
    fwd, rev, w = pwm
    half = w // 2
    best = scan(ctx.site_codes(sites, SCORE_HALF + w), fwd, rev, w)
    # start index i has centre offset i + half - (SCORE_HALF + w)
    lo = SCORE_HALF + w - half - SCORE_HALF
    sub = best[:, lo: lo + 2 * SCORE_HALF + 1]
    j = sub.argmax(axis=1)
    return sub[np.arange(len(sites)), j], j - SCORE_HALF


def scan_negatives(ctx, pwm, sites):
    """Hits (score >= SCAN_MIN) in eligible runs with no telomere signal nearby,
    split into (negatives, hits overlapping a telomere-repeat tract)."""
    fwd, rev, w = pwm
    half = w // 2
    neg, tract = {}, {}
    for name, a, b in ctx.runs:
        if b - a < w:
            continue
        best = scan(ctx.codes[name][a:b], fwd, rev, w)
        idx = np.flatnonzero(best >= SCAN_MIN)
        if len(idx) > TOP_PER_RUN:  # weak (null) motifs: keep only the best loci
            idx = idx[np.argpartition(best[idx], -TOP_PER_RUN)[-TOP_PER_RUN:]]
        for i in idx:
            c = a + int(i) + half
            if ctx.has_signal(name, c) or any(
                    s["scaffold"] == name and abs(s["peak"] - c) <= FOCUS_EXCL for s in sites):
                continue
            (tract if ctx.in_tract(name, a + int(i), a + int(i) + w) else neg)[(name, c)] = float(best[i])
    return neg, tract


def summarise(scores, negs):
    neg, tract = negs
    top = max(neg.values(), default=SCAN_MIN)
    return {"site_min": float(min(scores)), "site_median": float(np.median(scores)),
            "top_negative": top, "gap": float(min(scores)) - top,
            "sites_below_top_negative": int(sum(v < top for v in scores)),
            "negatives_ge_site_min": int(sum(v >= min(scores) for v in neg.values())),
            "top_telomere_tract": max(tract.values(), default=""),
            "telomere_tracts_ge_site_min": int(sum(v >= min(scores) for v in tract.values()))}


def dump(path, data):
    keys = []
    for r in data:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        w.writerows(data)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--assembly-id", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--s2g", required=True, help="delfies breakpoint_foci__S2G.tsv[.gz]")
    ap.add_argument("--segments", required=True, help="pde_segments.bed[.gz] (labels only)")
    ap.add_argument("--depth", required=True, help="mosdepth fixed-window regions.bed.gz")
    ap.add_argument("--grs-summary", required=True, help="final.grs_summary.tsv (core baseline)")
    ap.add_argument("--telomere-additions", default="", help="delfies telomere_additions.tsv")
    ap.add_argument("--telomere-unit", default="TTAGGC", help="telomere repeat unit")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--meme", default="meme", help="MEME command, may include a container prefix")
    ap.add_argument("--min-support", type=int, default=10, help="clipped reads summed over a focus")
    ap.add_argument("--min-frac", type=float, default=0.05, help="support / max depth in the focus")
    ap.add_argument("--n-null", type=int, default=5)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--seed", type=int, default=154)
    ap.add_argument("--code-version", default="", help="git commit of this script")
    args = ap.parse_args()

    meme_cmd = shlex.split(args.meme)
    out = Path(args.outdir)
    (out / "motifs").mkdir(parents=True, exist_ok=True)
    ctx = Ctx(args)
    rng = random.Random(args.seed)

    # sites from foci alone
    sites = []
    for f in ctx.foci:
        sup = f["F"] + f["R"]
        f["kept"] = (sup >= args.min_support and sup / max(f["depth"], 1) >= args.min_frac
                     and f["peak"] >= 60 and f["peak"] + 61 <= len(ctx.G[f["scaffold"]])
                     and "N" not in ctx.G[f["scaffold"]][f["peak"] - 50: f["peak"] + 51])
        if f["kept"]:
            f["id"] = f"F{len(sites) + 1:02d}"
            f["flip"] = f["R"] > f["F"]
            left, right = ctx.seg(f["scaffold"], f["peak"] - 500), ctx.seg(f["scaffold"], f["peak"] + 500)
            dl, dr = ctx.depth_at(f["scaffold"], f["peak"] - 3000), ctx.depth_at(f["scaffold"], f["peak"] + 3000)
            if f["flip"]:
                left, right, dl, dr = right, left, dr, dl
            f["left"], f["right"], f["dl"], f["dr"] = left, right, round(dl, 1), round(dr, 1)
            sites.append(f)
    with open(out / "foci_sites.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["id", "scaffold", "peak0", "focus_start0", "focus_end0", "fwd", "rev",
                    "depth", "kept", "flip", "oriented_left", "oriented_right",
                    "oriented_depth_left", "oriented_depth_right"])
        for f in ctx.foci:
            w.writerow([f.get("id", ""), f["scaffold"], f["peak"], f["start"], f["end"], f["F"],
                        f["R"], f["depth"], int(f["kept"]), int(f.get("flip", 0)),
                        f.get("left", ""), f.get("right", ""), f.get("dl", ""), f.get("dr", "")])
    elig_bp = sum(e - s for _, s, e in ctx.runs)
    print(f"{args.assembly_id}: foci {len(ctx.foci)} kept {len(sites)} eligible {elig_bp / 1e6:.1f} Mb")

    summary = {"assembly_id": args.assembly_id, "n_foci": len(ctx.foci), "n_sites": len(sites),
               "core_baseline": ctx.baseline, "eligible_mb": round(elig_bp / 1e6, 1)}
    if len(sites) < 5 or not ctx.runs:
        summary["status"] = "too_few_sites" if ctx.runs else "no_eligible_sequence"
        dump(out / "summary.tsv", [summary])
        print("OK foci_motif (no motif attempted)")
        return

    run_wts = [e - s for _, s, e in ctx.runs]

    def random_windows(n, margin=1000):
        res, tries = [], 0
        while len(res) < n and tries < 200 * n:
            tries += 1
            sc, a, b = rng.choices(ctx.runs, weights=run_wts)[0]
            if b - a <= 2 * margin:
                continue
            p = rng.randrange(a + margin, b - margin)
            if ctx.has_signal(sc, p) or "N" in ctx.G[sc][p - 60: p + 61]:
                continue
            res.append({"id": f"X{len(res) + 1:02d}", "scaffold": sc, "peak": p,
                        "flip": rng.random() < 0.5})
        return res

    background = random_windows(N_RANDOM)

    def train(R, oriented, maxw, train_sites, tag):
        seen, recs = set(), []
        for s in train_sites:  # deduplicate identical windows
            seq = ctx.window(s, R, oriented)
            if seq not in seen and rc(seq) not in seen:
                seen.add(seq)
                recs.append((s["id"], seq))
        d = ctx.work / tag
        d.mkdir(parents=True, exist_ok=True)
        write_fa(d / "train.fa", recs)
        info = run_meme(meme_cmd, d / "train.fa", d / "meme", ctx.bg, oriented, maxw)
        if info is None:
            return None, None
        info["n_train"] = len(recs)
        return load_pwm(d / "meme/meme.txt", ctx.bgv), info

    def run_full(cfg):
        """Train on all sites, set motif-less foci aside, retrain without them."""
        name, R, oriented, maxw = cfg
        pwm, info = train(R, oriented, maxw, sites, f"{name}.pass1")
        if pwm is None:
            return cfg, None
        thr = float(score_sites(ctx, pwm, background)[0].max())
        sc1, _ = score_sites(ctx, pwm, sites)
        less = {s["id"] for s, v in zip(sites, sc1) if v <= thr}
        keep = [s for s in sites if s["id"] not in less]
        tag = f"{name}.pass1"
        if less and len(keep) >= 5:
            pwm2, info2 = train(R, oriented, maxw, keep, f"{name}.full")
            if pwm2 is not None:
                pwm, info, tag = pwm2, info2, f"{name}.full"
                thr = float(score_sites(ctx, pwm, background)[0].max())
        elif less:
            less, keep = set(), sites
        sc, off = score_sites(ctx, pwm, sites)
        neg = scan_negatives(ctx, pwm, sites)
        shutil.copy(ctx.work / tag / "meme/meme.txt", out / "motifs" / f"{name}.meme")
        return cfg, {"info": info, "thr": thr, "less": less, "keep": keep,
                     "sc": dict(zip((s["id"] for s in sites), map(float, sc))),
                     "off": dict(zip((s["id"] for s in sites), map(int, off))), "neg": neg}

    with ThreadPoolExecutor(args.threads) as ex:
        full = dict((c[0], r) for c, r in ex.map(run_full, CONFIGS))

    jobs = []  # (cfg, kind, key, train_sites, eval_sites)
    for cfg in CONFIGS:
        res = full[cfg[0]]
        if res is None:
            continue
        by_scaf = {}
        for s in res["keep"]:
            by_scaf.setdefault(s["scaffold"], []).append(s)
        res["by_scaf"] = by_scaf
        if len(by_scaf) >= 3:
            for sc in sorted(by_scaf):
                tr = [s for s in res["keep"] if s["scaffold"] != sc]
                if len(tr) >= 5:
                    jobs.append((cfg, "loso", sc, tr, by_scaf[sc]))
        for i in range(args.n_null):
            nw = random_windows(len(res["keep"]))
            jobs.append((cfg, "null", str(i), nw, nw))

    def run_other(job):
        (name, R, oriented, maxw), kind, key, tr, ev = job
        pwm, info = train(R, oriented, maxw, tr, f"{name}.{kind}.{key}")
        if pwm is None:
            return job, None, None
        return job, info, summarise(score_sites(ctx, pwm, ev)[0], scan_negatives(ctx, pwm, ev))

    with ThreadPoolExecutor(args.threads) as ex:
        others = list(ex.map(run_other, jobs))

    rows, site_rows, neg_rows, cands = [], [], [], []
    for cfg in CONFIGS:
        name = cfg[0]
        res = full[name]
        if res is None:
            rows.append({"config": name, "kind": "full", "key": "all", "consensus": ""})
            continue
        keep_ids = [s["id"] for s in res["keep"]]
        summ = summarise([res["sc"][i] for i in keep_ids], res["neg"])
        offs = [res["off"][s["id"]] * (-1 if s["flip"] else 1) for s in res["keep"]]
        frow = {"config": name, "kind": "full", "key": "all", **res["info"], **summ,
                "n_motifless": len(res["less"]), "motifless_threshold": round(res["thr"], 2),
                "offset_median": st.median(offs), "offset_sd": round(st.pstdev(offs), 2)}
        rows.append(frow)
        for s in sites:
            site_rows.append({"config": name, "id": s["id"], "scaffold": s["scaffold"],
                              "peak0": s["peak"], "score": round(res["sc"][s["id"]], 2),
                              "offset": res["off"][s["id"]],
                              "motifless": int(s["id"] in res["less"])})
        for cls, hits in zip(("negative", "telomere_tract"), res["neg"]):
            for (c, p), v in sorted(hits.items(), key=lambda kv: -kv[1])[:20]:
                neg_rows.append({"config": name, "class": cls, "scaffold": c, "centre0": p,
                                 "score": round(v, 2), "segment": ctx.seg(c, p),
                                 "smoothed_depth": round(ctx.depth_at(c, p), 1)})
        loso = [(j, s) for j, i, s in others if j[0][0] == name and j[1] == "loso" and i]
        null = [(j, i, s) for j, i, s in others if j[0][0] == name and j[1] == "null" and i]
        for j, i, s in others:
            if j[0][0] == name:
                rows.append({"config": name, "kind": j[1], "key": j[2], **(i or {"consensus": ""}),
                             **(s or {})})
        n_held = sum(len(j[4]) for j, _ in loso)
        cands.append((-summ["gap"], {
            "best_config": name, "consensus": res["info"]["consensus"],
            "width": res["info"]["width"], "evalue": res["info"]["evalue"],
            "n_motif_sites": len(keep_ids), "n_motifless": len(res["less"]),
            "motifless_threshold": round(res["thr"], 2),
            "site_min": round(summ["site_min"], 2), "site_median": round(summ["site_median"], 2),
            "top_negative": round(summ["top_negative"], 2), "gap": round(summ["gap"], 2),
            "sites_below_top_negative": summ["sites_below_top_negative"],
            "negatives_ge_site_min": summ["negatives_ge_site_min"],
            "top_telomere_tract": round(summ["top_telomere_tract"], 2) if summ["top_telomere_tract"] != "" else "",
            "telomere_tracts_ge_site_min": summ["telomere_tracts_ge_site_min"],
            "offset_sd": frow["offset_sd"], "loso_sites": n_held,
            "loso_below_top_negative": sum(s["sites_below_top_negative"] for _, s in loso) if n_held else "",
            "loso_min_gap": round(min(s["gap"] for _, s in loso), 2) if loso else "",
            "null_max_gap": round(max(s["gap"] for _, _, s in null), 2) if null else "",
            "null_min_evalue": min((i["evalue"] for _, i, _ in null), key=float) if null else ""}))
    dump(out / "foci_motif_runs.tsv", rows)
    dump(out / "foci_site_scores.tsv", site_rows)
    dump(out / "foci_top_negatives.tsv", neg_rows)

    if not cands:
        summary["status"] = "no_motif"
    else:
        best = min(cands, key=lambda c: c[0])[1]
        summary.update({"status": "ok", **best})
        shutil.copy(out / "motifs" / f"{best['best_config']}.meme", out / "best_motif.meme")
    dump(out / "summary.tsv", [summary])

    ver = subprocess.run(meme_cmd + ["-version"], capture_output=True, text=True).stdout.strip()
    with open(out / "MANIFEST.yaml", "w") as fh:
        fh.write(f"analysis: cbm_foci_motif\nassembly_id: {args.assembly_id}\n"
                 f"code: scripts/cbm_motif_heldout/foci_motif.py\ncode_version: {args.code_version}\n"
                 f"meme_version: {ver}\nseed: {args.seed}\n"
                 f"params:\n  min_support: {args.min_support}\n  min_frac: {args.min_frac}\n"
                 f"  n_null: {args.n_null}\n  score_half: {SCORE_HALF}\n  focus_excl: {FOCUS_EXCL}\n"
                 f"  depth_frac: {DEPTH_FRAC}\n  depth_smooth: {DEPTH_SMOOTH}\n"
                 f"  n_random: {N_RANDOM}\n  telomere_unit: {args.telomere_unit}\n"
                 f"  tel_units: {TEL_UNITS}\ninputs:\n")
        for k in ("genome", "s2g", "segments", "depth", "grs_summary", "telomere_additions"):
            p = getattr(args, k)
            if p:
                fh.write(f"  {k}:\n    path: {p}\n    sha256: {sha256(p)}\n")
    print("\t".join(f"{k}={v}" for k, v in summary.items()))
    print("OK foci_motif")


if __name__ == "__main__":
    main()
