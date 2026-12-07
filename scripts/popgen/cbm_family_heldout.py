#!/usr/bin/env python3
"""Held-out specificity of the 1.2 CBM PWM by sequence family, and the Srinivasan 2026 models (#98 analysis 7).

Usage: cbm_family_heldout.py GENOME_1P2 [OUT_DIR]   (local; needs meme 5.5.9 and blastn on PATH)

1. Families on nxOscTipu1.2, two levels:
   flank   single-linkage on seed-vs-seed blastn of the site 33-mer +-50 bp (cbm_hunt_seedout_scan.py rule:
           -task blastn -dust no, >= 85% identity over >= 60 bp, the hit spans the query core within 4 bp)
   33-mer  single-linkage on <= COPY_MM mismatches between site 33-mers (motif orientation, both strands)
2. Leave-family-out: for every flank family, and every 33-mer group not already a flank family, with a canonical member, MEME is rerun exactly as for the 1.2 PWM
   (foci_motif.py R25_oriented: zoops, -minw 8 -maxw 40, the run's m0 background) on the training windows of the
   other canonical sites (inputs/hit_windows_1.2.fa, the original run's train.fa). Every member of the held-out
   family is scored against the best window outside the 25 sites. Fold `none` (all 12) must reproduce the 1.2 PWM.
   Families without a canonical member (FAM03, FAM10 on 1.1) are held out in fold `none` already.
3. Srinivasan et al. 2026: mismatches to their 29-bp SFE consensus (Fig. 1B; 4-bp-spacer sites aligned by deleting
   the extra spacer base, as in their Fig. 1A), and the 29-bp palindromic PWM (configs/motifs/nxOscTipu1.1.sfe_pal12.meme,
   MEME -pal on the 12 canonical sites of 1.1; the closest available form of the Dockendorff/Srinivasan FIMO model).

A window belongs to a site when its start lies within SITE_PAD bp (plus the motif width) of the site position;
the best non-site window is the highest-scoring window outside all 25 sites, both strands.
"""
import csv
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_frame_1p2 import COPY_MM, Scorer, rc, site_kmers, write  # noqa: E402
from cbm_min_substitutions import read_fasta  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BMO = ROOT / "results/UNFROZEN/popgen/break_motif_origin"
SITES = BMO / "site_ids/site_ids.tsv"
MEME_12 = ROOT / "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme"
PAL12 = ROOT / "configs/motifs/nxOscTipu1.1.sfe_pal12.meme"
SITE_PAD = 50
SEED_FLANK = 50
CORE_MARGIN = 4
MERGE = 50
SRI_CONS = "TTTAGGTTTGGGCTTAGCCAAAGCCCAAA"   # Srinivasan et al. 2026 Fig. 1B/E
SRI_DEL = 16                               # 0-based spacer position removed from 30-mers (4-bp spacer sites)
SRI_DI = {"II-L.1": 6, "II-R.1": 11, "III-L.1": 9, "IV-L.1": 8, "IV-R.1": 5, "X-R.1": 8, "I-L.1": 5, "I-R.1": 5,
          "III-R.1": 3, "V-L.1": 4, "V-R.1": 4, "X-L.1": 12}   # their Fig. 1A DI column (nxOscTipu1.1 sequence)
LUT = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    LUT[ord(_b)] = _i


def codes_of(s):
    return LUT[np.frombuffer(s.upper().encode(), dtype=np.uint8)]


def load_pwm(meme_txt, bg):
    """FIMO log-odds (pseudocount 0.1 split by background) from the first letter-probability block, as foci_motif.py."""
    txt = Path(meme_txt).read_text()
    m = re.search(r"letter-probability matrix: alength= 4 w= (\d+) nsites= (\d+).*\n", txt)
    w, n = int(m[1]), int(m[2])
    p = np.array([[float(x) for x in r.split()] for r in txt[m.end():].splitlines()[:w]])
    p = (p * n + 0.1 * bg) / (n + 0.1)
    return np.log2(p / bg)


def read_bg(path):
    d = {ln.split()[0]: float(ln.split()[1]) for ln in open(path) if ln[0] in "ACGT"}
    return np.array([d[b] for b in "ACGT"])


def scan(codes, L):
    """Best score over both strands for every window start (non-ACGT windows -inf)."""
    w = len(L)
    n = len(codes) - w + 1
    out = np.full(n, -np.inf, dtype=np.float32)
    for M in (L, L[::-1, ::-1]):
        m = np.hstack([M, np.full((w, 1), -np.inf)]).astype(np.float32)
        s = np.zeros(n, dtype=np.float32)
        for i in range(w):
            s += m[i][codes[i:i + n]]
        np.maximum(out, s, out=out)
    return out


def scan_sri(codes):
    """Fewest mismatches to SRI_CONS per window start (29-mer, or 30-mer minus the spacer base), both strands."""
    best = None
    for cons in (SRI_CONS, rc(SRI_CONS)):
        cc = codes_of(cons)
        for gap in (False, True):
            span = 30 if gap else 29
            n = len(codes) - span + 1
            mm = np.zeros(n, dtype=np.int16)
            cols = [j for j in range(span) if not (gap and j == (SRI_DEL if cons == SRI_CONS else 29 - SRI_DEL))]
            for k, j in enumerate(cols):
                mm += codes[j:j + n] != cc[k]
            mm = np.pad(mm, (0, len(codes) - 28 - n), constant_values=99)
            best = mm if best is None else np.minimum(best, mm)
    return best


class Genome:
    def __init__(self, fa, sites):
        self.seq = read_fasta(fa)
        self.codes = {c: codes_of(s) for c, s in self.seq.items()}
        self.sites = sites

    def site_mask(self, c, n, w):
        m = np.zeros(n, dtype=bool)
        for s in self.sites:
            if s["contig"] == c:
                p = int(s["pos_nxOscTipu1.2"]) - 1
                m[max(0, p - SITE_PAD - w):min(n, p + SITE_PAD + 1)] = True
        return m

    def evaluate(self, values, w, higher_better=True):
        """per-site best value, best non-site value and locus, and a function counting non-site loci at a value."""
        site_val, nonsite = {}, []
        best = None
        for c, cd in self.codes.items():
            v = values(cd)
            mask = self.site_mask(c, len(v), w)
            for s in self.sites:
                if s["contig"] == c:
                    p = int(s["pos_nxOscTipu1.2"]) - 1
                    seg = v[max(0, p - SITE_PAD - w):p + SITE_PAD + 1]
                    site_val[s["site_id"]] = float(seg.max() if higher_better else seg.min())
            vv = np.where(mask, -np.inf if higher_better else 99, v)
            i = int(vv.argmax() if higher_better else vv.argmin())
            if best is None or (vv[i] > best[0] if higher_better else vv[i] < best[0]):
                best = (float(vv[i]), f"{c}:{i + 1}")
            nonsite.append((c, vv))
        return site_val, best, nonsite


def loci_at(nonsite, t, higher_better=True):
    """non-site loci (windows merged within MERGE bp) at or beyond t."""
    n = 0
    for _, v in nonsite:
        idx = np.flatnonzero(v >= t if higher_better else v <= t)
        if len(idx):
            n += 1 + int((np.diff(idx) > MERGE).sum())
    return n


def families(genome, kmers, work):
    seeds, core = {}, {}
    for k in kmers:
        a = k["start_1p2"] - 1
        seq = genome.seq[k["contig"]][max(0, a - SEED_FLANK):a + 33 + SEED_FLANK].upper()
        seeds[k["site_id"]] = seq if k["strand"] == "+" else rc(seq)
        core[k["site_id"]] = (SEED_FLANK + 1, SEED_FLANK + 33)
    fa = work / "seeds.fa"
    fa.write_text("".join(f">{i}\n{s}\n" for i, s in seeds.items()))
    out = subprocess.run(["blastn", "-task", "blastn", "-query", fa, "-subject", fa, "-dust", "no", "-soft_masking", "false",
                          "-perc_identity", "80", "-evalue", "1e-5", "-max_hsps", "500", "-outfmt",
                          "6 qseqid sseqid pident length qstart qend"], capture_output=True, text=True, check=True).stdout
    ids = [k["site_id"] for k in kmers]

    def single_linkage(pairs):
        parent = {i: i for i in ids}

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x
        for a, b in pairs:
            parent[find(b)] = find(a)
        groups = defaultdict(list)
        for i in ids:
            groups[find(i)].append(i)
        return {m: g for g in groups.values() for m in g}

    fl = []
    for ln in out.splitlines():
        q, s, pid, ln_, qs, qe = ln.split("\t")
        lo, hi = core[q]
        if q != s and float(pid) >= 85 and int(ln_) >= 60 and int(qs) <= lo + CORE_MARGIN and int(qe) >= hi - CORE_MARGIN:
            fl.append((q, s))
    km = {k["site_id"]: k["kmer"] for k in kmers}
    mm = [(a, b) for a in ids for b in ids if a < b and min(sum(x != y for x, y in zip(km[a], km[b])),
                                                            sum(x != y for x, y in zip(rc(km[a]), km[b]))) <= COPY_MM]
    return single_linkage(fl), single_linkage(mm)


def run_meme(train, bg, d):
    d.mkdir(parents=True, exist_ok=True)
    seen, recs = set(), []
    for n, s in train:              # deduplicate identical windows, as foci_motif.train
        if s not in seen and rc(s) not in seen:
            seen.add(s)
            recs.append((n, s))
    (d / "train.fa").write_text("".join(f">{n}\n{s}\n" for n, s in recs))
    subprocess.run(["meme", str(d / "train.fa"), "-dna", "-nmotifs", "1", "-mod", "zoops", "-minw", "8", "-maxw", "40",
                    "-bfile", str(bg), "-oc", str(d / "meme"), "-nostatus"], check=True, capture_output=True)
    txt = (d / "meme/meme.txt").read_text()
    m = re.search(r"^MOTIF (\S+) .*width =\s+(\d+)\s+sites =\s+(\d+)\s+llr =\s+(\d+)\s+E-value =\s+(\S+)", txt, re.M)
    return {"consensus": m[1], "width": int(m[2]), "nsites": int(m[3]), "evalue": m[5], "n_train": len(recs)}


def main(genome_fa, out):
    out = Path(out)
    inp = out / "inputs"
    sites = list(csv.DictReader(open(SITES), delimiter="\t"))
    canon = sorted([s for s in sites if s["canonical"] == "True"], key=lambda s: (s["contig"], int(s["pos_nxOscTipu1.2"])))
    G = Genome(genome_fa, sites)
    kmers = site_kmers(Scorer(MEME_12), G.seq, SITES)
    win = [ln.strip() for ln in open(inp / "hit_windows_1.2.fa") if ln[0] != ">"]
    assert len(win) == 12
    windows = {s["site_id"]: w for s, w in zip(canon, win)}
    for s in canon:   # each training window carries its site's 33-mer (either strand)
        k = next(k["kmer"] for k in kmers if k["site_id"] == s["site_id"])
        assert k in windows[s["site_id"]] or rc(k) in windows[s["site_id"]], s["site_id"]
    bg_path = inp / "genome_bg_m0.txt"
    bg = read_bg(bg_path)

    fam_fl, fam_km = families(G, kmers, Path(tempfile.mkdtemp()))
    name = {g: "+".join(sorted({s["family"] for s in sites if s["site_id"] in g})) for g in {tuple(v) for v in fam_fl.values()}}
    fam_rows = []
    for s in sites:
        i = s["site_id"]
        fam_rows.append({"site_id": i, "canonical": s["canonical"], "family_1p1": s["family"],
                         "flank_family_1p2": name[tuple(fam_fl[i])], "flank_members_1p2": ",".join(fam_fl[i]),
                         "kmer33_members_1p2": ",".join(fam_km[i]), "flank_family_changed": set(fam_fl[i]) != {x["site_id"] for x in sites if x["family"] == s["family"]}})
    write(out / "families_1p2.tsv", fam_rows)

    folds, seen = [("none", [])], set()
    for level, fam in (("flank", fam_fl), ("kmer33", fam_km)):     # a 33-mer group already tested at flank level is skipped
        for s in canon:
            g = tuple(fam[s["site_id"]])
            if frozenset(g) not in seen:
                seen.add(frozenset(g))
                folds.append((f"{level}:{name[tuple(fam_fl[s['site_id']])]}" + ("" if level == "flank" else f"+{len(g)}"), list(g)))
    fold_rows, held_rows, nonsite_none = [], [], None
    for fname, members in folds:
        train = [(s["site_id"], windows[s["site_id"]]) for s in canon if s["site_id"] not in members]
        info = run_meme(train, bg_path, out / "work" / f"fold_{fname.replace(':', '_').replace('+', '_')}")
        L = load_pwm(out / "work" / f"fold_{fname.replace(':', '_').replace('+', '_')}" / "meme/meme.txt", bg)
        sv, best, nonsite = G.evaluate(lambda cd: scan(cd, L), len(L))
        if fname == "none":
            nonsite_none = nonsite
        tested = members if members else [s["site_id"] for s in sites if s["site_id"] not in windows]  # `none`: the 13 never trained on
        fold_rows.append({"fold": fname, "held_out": ",".join(members), **info, "best_nonsite": round(best[0], 2),
                          "best_nonsite_locus": best[1], "min_site_all25": round(min(sv.values()), 2),
                          "held_min": round(min(sv[i] for i in tested), 2),
                          "held_min_margin": round(min(sv[i] for i in tested) - best[0], 2),
                          "held_below_best_nonsite": sum(sv[i] < best[0] for i in tested)})
        for i in tested:
            held_rows.append({"fold": fname, "site_id": i, "flank_family_1p2": name[tuple(fam_fl[i])],
                              "score": round(sv[i], 2), "best_nonsite": round(best[0], 2), "margin": round(sv[i] - best[0], 2),
                              "nonsite_loci_ge": loci_at(nonsite, sv[i])})
        print(fold_rows[-1])
    write(out / "folds.tsv", fold_rows)
    write(out / "heldout_scores.tsv", held_rows)

    # Srinivasan 2026: consensus mismatches and the 29-bp palindromic PWM
    sv, best, nonsite = G.evaluate(scan_sri, 30, higher_better=False)
    sri_sites = [{"site_id": s["site_id"], "canonical": s["canonical"], "mismatches_1p2": int(sv[s["site_id"]]),
                  "srinivasan_DI_1p1": SRI_DI.get(s["site_id"], "")} for s in sites]
    write(out / "srinivasan_consensus_sites.tsv", sri_sites)
    worst = max(r["mismatches_1p2"] for r in sri_sites)
    write(out / "srinivasan_consensus_genome.tsv",
          [{"max_mismatches": k, "sites_within": sum(r["mismatches_1p2"] <= k for r in sri_sites),
            "nonsite_loci_within": loci_at(nonsite, k, higher_better=False)} for k in range(0, worst + 1)])
    Lp = load_pwm(PAL12, bg)
    sp, bp, nsp = G.evaluate(lambda cd: scan(cd, Lp), len(Lp))
    f0 = fold_rows[0]
    comp = [{"model": "1.2 PWM (33 bp, 12 canonical)", "site_min": f0["min_site_all25"], "best_nonsite": f0["best_nonsite"],
             "margin": round(f0["min_site_all25"] - f0["best_nonsite"], 2),
             "nonsite_loci_at_or_beyond_site_min": loci_at(nonsite_none, f0["min_site_all25"])},
            {"model": "29-bp palindromic PWM (sfe_pal12, 1.1-trained)", "site_min": round(min(sp.values()), 2),
             "best_nonsite": round(bp[0], 2), "margin": round(min(sp.values()) - bp[0], 2),
             "nonsite_loci_at_or_beyond_site_min": loci_at(nsp, min(sp.values()))},
            {"model": "Srinivasan consensus (mismatches; margin = best non-site minus worst site)", "site_min": worst,
             "best_nonsite": int(best[0]), "margin": int(best[0]) - worst,
             "nonsite_loci_at_or_beyond_site_min": loci_at(nonsite, worst, higher_better=False)}]
    write(out / "model_comparison.tsv", comp)
    write(out / "pal12_sites.tsv", [{"site_id": i, "score": round(v, 2)} for i, v in sp.items()])
    for c in comp:
        print(c)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else BMO / "family_heldout")
