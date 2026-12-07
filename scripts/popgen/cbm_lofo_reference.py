#!/usr/bin/env python3
"""Leave-one-family-out test of the reference CBM matrix (#98, pwm_bar d with the published fit).

Each fold refits the published model, MEME 5.5.9 ZOOPS with fixed width 33, no reverse complements and the
genome background, on the oriented 51-bp windows of the canonical boundaries (hit_windows_1.2.fa; F01..F12
are the canonical sites in contig, position order). A fold leaves out every member of one family: the
canonical members leave training, and all members, canonical or not, are scored as held-out sites. Families
are the flank families (`flank_members_1p2`) or the 33-mer families (`kmer33_members_1p2`, <= 5 mismatches,
single linkage) of families_1p2.tsv. Fold `none` is the published fit.

Scoring follows cbm_min_substitutions.py: FIMO log-odds, both strands of nxOscTipu1.2; a site scores the best
window starting within +-SITE_PAD of it; non-site windows are all others. The gap is the weakest held-out site
minus the best non-site window; non-site windows at or above the weakest held-out site are counted and merged
into loci within MERGE bp.

Usage: cbm_lofo_reference.py INPUTS_DIR GENOME_FA OUT_DIR
  INPUTS_DIR = results/UNFROZEN/popgen/break_motif_origin/pwm_bar/inputs
"""
import csv
import subprocess
import sys
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

sys.path.insert(0, str(Path(__file__).parent))
from cbm_min_substitutions import CHUNK, MERGE, SITE_PAD, encode, read_fasta, read_meme  # noqa: E402

W = 33
inp, fasta, out = (Path(a) for a in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
sites = list(csv.DictReader(open(inp / "site_ids.tsv"), delimiter="\t"))
canon = sorted([s for s in sites if s["canonical"] == "True"], key=lambda s: (s["contig"], int(s["pos_nxOscTipu1.2"])))
windows = [line.strip() for line in open(inp / "hit_windows_1.2.fa") if line[0] != ">"]
assert len(windows) == len(canon) == 12
train_window = {s["site_id"]: w for s, w in zip(canon, windows)}
families = list(csv.DictReader(open(inp / "families_1p2.tsv"), delimiter="\t"))

folds = [("none", "none", [])]
for scheme, column in (("flank", "flank_members_1p2"), ("kmer33", "kmer33_members_1p2")):
    groups = sorted({tuple(sorted(r[column].split(","))) for r in families})
    for members in groups:
        label = next(r["flank_family_1p2"] for r in families if r["site_id"] == members[0]) if scheme == "flank" \
            else "+".join(members) if len(members) <= 2 else f"{members[0]}+{len(members) - 1}"
        folds.append((scheme, label, list(members)))


def fit(name, train_ids):
    d = out / "fits" / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "train.fa").write_text("".join(f">{i}\n{train_window[i]}\n" for i in train_ids))
    r = subprocess.run(["meme", str(d / "train.fa"), "-dna", "-nmotifs", "1", "-mod", "zoops", "-w", str(W),
                        "-bfile", str(inp / "genome_bg_m0.txt"), "-text", "-nostatus"],
                       capture_output=True, text=True, check=True)
    (d / "meme.txt").write_text(r.stdout)
    return read_meme(d / "meme.txt")


mats, train = {}, {}
for scheme, label, held in folds:
    name = f"{scheme}_{label}"
    train[name] = [i for i in train_window if i not in held]
    if name in mats or not train[name]:
        continue
    if scheme != "none" and len(train[name]) == 12:
        continue                                   # nothing left training: same fit as `none`
    L = fit(name, train[name])
    mats[name] = (L, L[::-1, ::-1].copy())
    print(name, "train", len(train[name]), file=sys.stderr)

rows = np.arange(W)


def scores(m, win):
    fwd, rev = mats[m]
    return np.maximum(fwd[rows, win].sum(1), rev[rows, win].sum(1))


genome = read_fasta(fasta)
codes = {c: encode(s) for c, s in genome.items()}

# pass 1: each site scores its best window starting within +-SITE_PAD
site_best = {m: {} for m in mats}
for s in sites:
    c, pos = s["contig"], int(s["pos_nxOscTipu1.2"])
    lo, hi = max(0, pos - SITE_PAD - W + 1), min(len(codes[c]) - W + 1, pos + SITE_PAD + 1)
    win = sliding_window_view(codes[c], W)[lo:hi]
    ok = ~(win == 4).any(1)
    for m in mats:
        site_best[m][s["site_id"]] = float(scores(m, np.where(win == 4, 0, win))[ok].max())

# held-out minimum per fold, the bar non-site windows are counted against
table = []
for scheme, label, held in folds:
    name = f"{scheme}_{label}"
    model = name if name in mats else "none_none"
    scored = held or [s["site_id"] for s in sites]
    hmin_site = min(scored, key=lambda sid: site_best[model][sid])
    table.append({"scheme": scheme, "fold": label, "held": held, "name": name, "model": model,
                  "hmin": site_best[model][hmin_site], "hmin_site": hmin_site})
bars = {m: sorted({t["hmin"] for t in table if t["model"] == m}) for m in mats}

# pass 2: non-site windows genome-wide
best_non = {m: (-np.inf, "") for m in mats}
above = {(m, b): [] for m in mats for b in bars[m]}   # (contig, start) arrays at or above each bar
for contig, cod in codes.items():
    n = len(cod) - W + 1
    site_win = np.zeros(n, dtype=bool)
    for s in sites:
        if s["contig"] == contig:
            pos = int(s["pos_nxOscTipu1.2"])
            site_win[max(0, pos - SITE_PAD - W + 1):max(0, min(n, pos + SITE_PAD + 1))] = True
    for c0 in range(0, n, CHUNK):
        starts = np.arange(c0, min(n, c0 + CHUNK))
        win = sliding_window_view(cod, W)[starts]
        bad = (win == 4).any(1) | site_win[starts]
        win = np.where(win == 4, 0, win)
        for m in mats:
            S = scores(m, win)
            S[bad] = -np.inf
            i = int(S.argmax())
            if S[i] > best_non[m][0]:
                best_non[m] = (float(S[i]), f"{contig}:{int(starts[i]) + 1}")
            for b in bars[m]:
                idx = starts[S >= b]
                if idx.size:
                    above[m, b].append((contig, idx))
    print(contig, file=sys.stderr)


def count_loci(chunks):
    n_win, loci = 0, 0
    by_contig = {}
    for c, idx in chunks:
        by_contig.setdefault(c, []).append(idx)
    for idx in by_contig.values():
        pos = np.sort(np.concatenate(idx))
        n_win += pos.size
        loci += 1 + int((np.diff(pos) > MERGE).sum()) if pos.size else 0
    return n_win, loci


with open(out / "site_scores.tsv", "w") as fh:
    fh.write("model\tsite_id\tscore\n")
    for m in mats:
        for s in sites:
            fh.write(f"{m}\t{s['site_id']}\t{site_best[m][s['site_id']]:.2f}\n")

with open(out / "lofo_reference.tsv", "w") as fh:
    fh.write("scheme\tfold\theldout_sites\tn_train\theldout_min\theldout_min_site\tweakest_site_all25\t"
             "best_nonsite\tbest_nonsite_locus\tgap\tnonsite_windows_ge_heldout_min\tnonsite_loci_ge_heldout_min\n")
    for t in table:
        m = t["model"]
        bn, locus = best_non[m]
        n_win, loci = count_loci(above[m, t["hmin"]])
        fh.write(f"{t['scheme']}\t{t['fold']}\t{','.join(t['held']) or 'all25'}\t{len(train[t['name']])}\t"
                 f"{t['hmin']:.2f}\t{t['hmin_site']}\t{min(site_best[m].values()):.2f}\t{bn:.2f}\t{locus}\t"
                 f"{t['hmin'] - bn:.2f}\t{n_win}\t{loci}\n")
print(f"wrote {out / 'lofo_reference.tsv'}", file=sys.stderr)
