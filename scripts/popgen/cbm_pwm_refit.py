#!/usr/bin/env python3
"""Descent-corrected refit of the CEW1 CBM PWM (#98, pwm_bar).

Refits the 33-bp MEME 5.5.9 motif (ZOOPS, fixed width 33, no reverse complements, genome background,
as in the matched-window test) on the oriented 51-bp training windows of the canonical sites, keeping
ONE canonical site per related-copy family. Families are the single-linkage 33-mer families of
family_heldout (<= 5 mismatches; `kmer33_members_1p2`), because the 12 canonical sites already sit in
12 distinct flank families, so a flank-family representative set is the full training set.

Fits written to OUT/refit/<name>/ (meme.txt, train.fa): `all12` (control, fixed width), and one per
choice of the canonical member of the multi-canonical 33-mer family (`rep_<site>`).

Usage: cbm_pwm_refit.py OUT_DIR   (inputs under OUT_DIR/inputs; meme 5.5.9 on PATH)
"""
import csv
import subprocess
import sys
from pathlib import Path

out = Path(sys.argv[1])
inp = out / "inputs"
sites = list(csv.DictReader(open(inp / "site_ids.tsv"), delimiter="\t"))
canon = sorted([s for s in sites if s["canonical"] == "True"], key=lambda s: (s["contig"], int(s["pos_nxOscTipu1.2"])))
win = [ln.strip() for ln in open(inp / "hit_windows_1.2.fa") if ln[0] != ">"]
assert len(win) == len(canon) == 12
windows = {s["site_id"]: w for s, w in zip(canon, win)}   # F01..F12 = canonical sites in contig, position order
fam = {r["site_id"]: r["kmer33_members_1p2"].split(",") for r in csv.DictReader(open(inp / "families_1p2.tsv"), delimiter="\t")}
canon_ids = list(windows)
groups = {}
for c in canon_ids:
    groups.setdefault(tuple(sorted(fam[c])), []).append(c)
groups = list(groups.values())          # canonical members per 33-mer family
multi = [g for g in groups if len(g) > 1]
assert len(multi) == 1, groups
singles = [g[0] for g in groups if len(g) == 1]
print("canonical members per 33-mer family:", groups)


def fit(name, ids):
    d = out / "refit" / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "train.fa").write_text("".join(f">{i}\n{windows[i]}\n" for i in ids))
    r = subprocess.run(["meme", str(d / "train.fa"), "-dna", "-nmotifs", "1", "-mod", "zoops", "-w", "33",
                        "-bfile", str(inp / "genome_bg_m0.txt"), "-text", "-nostatus"], capture_output=True, text=True, check=True)
    (d / "meme.txt").write_text(r.stdout)
    print(name, len(ids), [l for l in r.stdout.splitlines() if l.startswith("MOTIF")])


fit("all12", canon_ids)
for m in multi[0]:
    fit(f"rep_{m}", singles + [m])
