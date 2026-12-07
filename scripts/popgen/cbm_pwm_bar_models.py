#!/usr/bin/env python3
"""Functional-allele PWMs for the CEW1 CBM model, and leave-one-family-out folds (#98, pwm_bar b2/c/d).

Training alleles = distinct oriented 33-mers observed to break:
  * the 25 CEW1 END-seq sites (variant_table.tsv, PWM orientation);
  * variant alleles of isolate_alleles.tsv at a site where that isolate's calibrated somatic end lies
    (somatic_end_calls.tsv, status `consistent`, somatic_end == the site), unless the isolate's own reads
    give a different base than the allele call (V-R.1 CEZ-274: ONT reads read the CEW1 allele);
    healed reads outward of a somatic end do not make an allele functional;
  * the DF5062 FAM10 allele (V-L.2/V-L.4) and the DF5110-clade IV-L.1 allele (given; df5110_33mer_allele.tsv,
    reverse-complemented to PWM orientation).
Family = flank family of the site (site_ids.tsv); the 33-mer family scheme links the 25 CEW1 33-mers
at <= 5 mismatches (single linkage, either strand). Weights: each family totals 1, split evenly over its
distinct alleles (an allele in two families sums their shares); Henikoff position-based weights over all
distinct alleles, rescaled to the number of families. Matrix = weighted base counts, written as a MEME
file whose nsites is the total weight, so scorers add the FIMO pseudocount 0.1 x background (as for the
reference model): p = (count + 0.1 bg) / (N + 0.1); log-odds log2(p/bg), genome background.

Widths: 33 = positions 1-33; 30 = positions 4-33 (drops positions 1-3, where the IV-L.1 clade allele
differs from CEW1: genomic positions 31-33 of the 33-mer in the forward genome); 30b = positions 1-30.

Usage: cbm_pwm_bar_models.py OUT_DIR   (inputs in OUT_DIR/inputs)
"""
import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
inp = out / "inputs"
ALPH = "ACGT"
PSEUDO = 0.1
COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]
tsv = lambda p: list(csv.DictReader((l for l in open(p) if not l.startswith("#")), delimiter="\t"))
WIDTHS = {"33": slice(0, 33), "30": slice(3, 33), "30b": slice(0, 30)}


def read_meme(path):
    lines = open(path).read().splitlines()
    for i, l in enumerate(lines):
        if l.startswith("Background letter frequencies"):
            f = lines[i + 1].split()
            bg = np.array([float(f[f.index(a) + 1]) for a in ALPH])
        if l.startswith("letter-probability matrix"):
            w = int(l.split("w=")[1].split()[0])
            n = float(l.split("nsites=")[1].split()[0])
            return np.array([list(map(float, lines[j].split())) for j in range(i + 1, i + 1 + w)]), n, bg


def write_meme(path, p, n, bg):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\n"
                 + " ".join(f"{a} {b:.3f}" for a, b in zip(ALPH, bg)) + "\n\n")
        fh.write(f"MOTIF {Path(path).stem} pwm_bar\n\nletter-probability matrix: alength= 4 w= {len(p)} nsites= {n:.6f} E= 0\n")
        for row in p:
            fh.write(" " + " ".join(f"{x:.6f}" for x in row) + " \n")


def logodds(p, n, bg):
    q = (p * n + PSEUDO * bg) / (n + PSEUDO)
    return np.log2(q / bg)


def score(L, seq):
    return float(sum(L[i, ALPH.index(c)] for i, c in enumerate(seq)))


ref_p, ref_n, bg = read_meme(inp / "nxOscTipu1.2.cbm_hit_r25.meme")
sites = {r["site_id"]: r for r in tsv(inp / "site_ids.tsv")}
cew1 = {r["site"]: r["seq"] for r in tsv(inp / "variant_table.tsv")}
assert len(cew1) == 25 and all(len(s) == 33 for s in cew1.values())

# 33-mer families
parent = {s: s for s in cew1}
find = lambda x: x if parent[x] == x else find(parent[x])
for a, b in itertools.combinations(cew1, 2):
    mm = min(sum(x != y for x, y in zip(cew1[a], cew1[b])), sum(x != y for x, y in zip(cew1[a], rc(cew1[b]))))
    if mm <= 5:
        parent[find(b)] = find(a)
kfam = {s: "K:" + min(m for m in cew1 if find(m) == find(s)) for s in cew1}

# alleles: seq -> record
A = {}


def add(seq, site, fam, isolates, evidence, tier):
    r = A.setdefault(seq, {"sites": [], "fams": set(), "isolates": [], "evidence": [], "tier": set()})
    r["sites"].append(site)
    r["fams"].add(fam)
    r["isolates"] += isolates
    r["evidence"].append(evidence)
    r["tier"].add(tier)


for s, q in cew1.items():
    add(q, s, sites[s]["family"], ["CEW1"], "CEW1 END-seq break", "cew1")

somatic = {(r["isolate"], r["end"]): r for r in tsv(inp / "somatic_end_calls.tsv")}
long = {(r["site"], r["isolate"]): r for r in tsv(inp / "site_isolate_long.tsv")}
excluded = []
for r in tsv(inp / "isolate_alleles.tsv"):
    end = r["site"].rsplit(".", 1)[0]
    for iso in r["isolates"].split(","):
        x = somatic.get((iso, end))
        if not x or x["status"] != "consistent" or x["somatic_end"] != r["site"]:
            excluded.append((r["site"], r["code"], iso, "somatic end not at this site"))
            continue
        L = long[(r["site"], iso)]
        if L["ont_allele"] and L["ont_allele"] != r["allele"]:
            excluded.append((r["site"], r["code"], iso, "own ONT reads give a different allele"))
            continue
        src = r["sources"]
        tier = "read" if ("ilmn" in src or L["ont_allele"] == r["allele"]) else "assembly_only"
        add(r["allele"], r["site"], sites[r["site"]]["family"], [iso],
            f"somatic end at site ({x['somatic_count']} reads); allele from {src}", tier)
# the two given alleles
df5062 = next(r for r in tsv(inp / "isolate_alleles.tsv") if r["site"] == "V-L.2")["allele"]
add(df5062, "V-L.2/V-L.4", "FAM10", ["DF5062"], "given: DF5062 FAM10 16G>A allele (26.79), used as a FAM10 break", "read")
ivl = rc(next(r for r in tsv(inp / "df5110_33mer_allele.tsv") if r["sequence"].startswith("DF5110"))["allele"])
add(ivl, "IV-L.1", "FAM09", ["DF5110", "JU1094", "JU177", "JU178", "JU2551"],
    "given: DF5110-clade IV-L.1 rearranged allele (24.21), healed ONT junction in the motif", "read")
seqs = list(A)
kmap = {}
for q in seqs:
    kmap[q] = {kfam[s] for s in A[q]["sites"] if s in kfam}
    if not kmap[q]:                         # variant/given alleles take the family of their site(s)
        kmap[q] = {kfam[s.split("/")[0]] for s in A[q]["sites"]}
for r in A.values():
    pass


def weights(keep, scheme):
    """keep: allele list; scheme 'flank' | 'kmer33' -> weights per allele (each family totals 1)."""
    fams = defaultdict(list)
    for q in keep:
        for f in (A[q]["fams"] if scheme == "flank" else kmap[q]):
            fams[f].append(q)
    w = defaultdict(float)
    for f, qs in fams.items():
        for q in qs:
            w[q] += 1 / len(qs)
    return w, fams


def henikoff(keep, total):
    L = len(keep[0])
    w = np.zeros(len(keep))
    for j in range(L):
        col = [q[j] for q in keep]
        for i, c in enumerate(col):
            w[i] += 1 / (len(set(col)) * col.count(c))
    return dict(zip(keep, w / w.sum() * total))


def matrix(wd):
    N = sum(wd.values())
    c = np.zeros((33, 4))
    for q, wt in wd.items():
        for j, ch in enumerate(q):
            c[j, ALPH.index(ch)] += wt
    return c / N, N


models = {}
wf, fams_f = weights(seqs, "flank")
wk, fams_k = weights(seqs, "kmer33")
models["b2_weighted"] = matrix(wf)
models["b2_kmer33"] = matrix(wk)
models["b2_henikoff"] = matrix(henikoff(seqs, len(fams_f)))
wh = henikoff(seqs, len(fams_f))
models["reference"] = (ref_p, ref_n)
p1, n1, _ = read_meme(sys.argv[2] if len(sys.argv) > 2 else out / "refit/rep_I-L.1/meme.txt")
models["onefam_I-L.1"] = (p1, n1)

(out / "b2").mkdir(exist_ok=True)
with open(out / "b2/functional_alleles.tsv", "w") as fh:
    fh.write("allele\tfamily_flank\tfamily_kmer33\tsite\tisolates\tevidence\ttier\tweight_flank\tweight_kmer33\tweight_henikoff\n")
    for q in seqs:
        a = A[q]
        fh.write(f"{q}\t{','.join(sorted(a['fams']))}\t{','.join(sorted(kmap[q]))}\t{','.join(dict.fromkeys(a['sites']))}\t"
                 f"{','.join(dict.fromkeys(a['isolates']))}\t{' | '.join(dict.fromkeys(a['evidence']))}\t{'/'.join(sorted(a['tier']))}\t"
                 f"{wf[q]:.4f}\t{wk[q]:.4f}\t{wh[q]:.4f}\n")
with open(out / "b2/excluded_variants.tsv", "w") as fh:
    fh.write("site\tcode\tisolate\treason\n" + "".join("\t".join(e) + "\n" for e in excluded))

# models, widths, scores
(out / "models").mkdir(exist_ok=True)
rows = []
for m, (p, n) in models.items():
    for wn, sl in WIDTHS.items():
        write_meme(out / f"models/{m}_w{wn}.meme", p[sl], n, bg)
        L = logodds(p, n, bg)[sl]
        sc = {q: score(L, q[sl]) for q in seqs}
        strict = [v for q, v in sc.items() if "assembly_only" not in A[q]["tier"]]
        cew = [sc[q] for q in seqs if "cew1" in A[q]["tier"]]
        weakest_q = min(sc, key=sc.get)
        rows.append({"model": m, "width": wn, "weakest_functional": f"{min(sc.values()):.2f}",
                     "weakest_allele": f"{','.join(dict.fromkeys(A[weakest_q]['sites']))}:{','.join(dict.fromkeys(A[weakest_q]['isolates']))}",
                     "weakest_excl_assembly_only": f"{min(strict):.2f}", "weakest_cew1": f"{min(cew):.2f}",
                     "allele_24.21": f"{sc[ivl]:.2f}", "allele_26.79": f"{sc[df5062]:.2f}"})
        if wn == "33":
            with open(out / f"models/allele_scores_{m}.tsv", "w") as fh:
                fh.write("allele\tsites\tisolates\ttier\tscore\n")
                for q in sorted(seqs, key=sc.get):
                    fh.write(f"{q}\t{','.join(dict.fromkeys(A[q]['sites']))}\t{','.join(dict.fromkeys(A[q]['isolates']))}\t{'/'.join(sorted(A[q]['tier']))}\t{sc[q]:.2f}\n")
with open(out / "models/model_bars.tsv", "w") as fh:
    fh.write("\t".join(rows[0]) + "\n" + "".join("\t".join(r.values()) + "\n" for r in rows))

# leave-one-family-out (b2 weighted): fold = all alleles of a family leave training
for scheme in ("flank", "kmer33"):
    fams = fams_f if scheme == "flank" else fams_k
    for wn in ("33", "30"):
        sl = WIDTHS[wn]
        man = []
        for f, held in sorted(fams.items()):
            keep = [q for q in seqs if q not in held]
            wd, _ = weights(keep, scheme)
            p, n = matrix(wd)
            name = f.replace(":", "_")
            write_meme(out / f"lofo/{scheme}_w{wn}/{name}.meme", p[sl], n, bg)
            L = logodds(p, n, bg)[sl]
            ho = {q: score(L, q[sl]) for q in held}
            q0 = min(ho, key=ho.get)
            man.append((name, len(held), len(keep), f"{ho[q0]:.2f}", ",".join(dict.fromkeys(A[q0]["sites"]))))
        with open(out / f"lofo/{scheme}_w{wn}/manifest.tsv", "w") as fh:
            fh.write("fold\tn_heldout_alleles\tn_train_alleles\theldout_min\theldout_min_allele_site\n")
            fh.write("".join("\t".join(map(str, r)) + "\n" for r in man))
print(f"{len(seqs)} distinct functional alleles; {len(fams_f)} flank families; {len(fams_k)} 33-mer families; excluded {len(excluded)}")
print(open(out / "models/model_bars.tsv").read())
