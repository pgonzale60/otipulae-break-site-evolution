#!/usr/bin/env python3
"""Site x isolate CBM alleles for the 20 non-CEW1 assemblies (Hamilton et al. 2016 Fig. 4B analogue, #98).

Layers per (site, isolate), each kept as its own columns:
  ilmn   Illumina pairs spanning the site 33-mer +-20 bp, MAPQ >= 20, no telomere in the read (s6_strain_alleles.py
         consensus, read set span20; illumina/strain_allele_scores.tsv), >= 3 reads per position. Germline (uncut)
         alleles. ilmn_germ_motif: the motif window of the germall consensus (healed reads included), anchored on
         12 bp of CEW1 flank, `N` where uncalled; at a used site it reads the retained side up to the cut. Not set
         for FAM03/FAM10 (germall takes any MAPQ, so their copies pool).
  ont    ONT reads mapped to nxOscTipu1.2 (MAPQ >= 20, primary) aligned across the site 33-mer +-200 bp, consensus over
         the site +-40 bp (cbm_site_ont.lsf.sh, inputs/ont/<iso>.ont_sites.tsv); called with >= MIN_ONT such reads.
  asm    the isolate assembly read between the two CEW1 flanks when both map contiguously (isolate_sites.tsv).
  locus  an isolate PWM locus (frame_1p2 genome_loci_1p2.tsv, score >= 12) whose own flanks map within 300 bp of the
         site on nxOscTipu1.2 (locus_flanks.paf); not used where it duplicates an `asm` call at another site.
  reads  #347 Illumina read consensus (frame_1p2 panscan_1p2.tsv, conserved / variant_motif_retained).
  own    canonical sites only: the isolate's registered ONT reads on its own assembly at the site located there by
         its retained side (cbm_own_frame.py locate + cbm_locus_healed.py; inputs/own_frame/<iso>/; own_kind motif,
         motif_partial where the assembly stops inside the motif, expected where no retained side is found next to
         the CEW1 flank, contig_end). own_allele: consensus of reads without a telomeric clip (>= MIN_ONT reads and
         OWN_FRAC of them per position), all 33 positions, no telomere repeat (an assembly ending in the healed
         telomere lets healed reads align unclipped); motif kind only. own_germ_motif: consensus of all reads,
         healed included (>= OWN_DEPTH reads, OWN_FRAC), `N` where uncalled; not for contig_end. own_healed: healed
         junctions within 60 bp of the target; own_span: uncut reads across it +-100 bp.
  flank  which CEW1 flanks map to the assembly at MAPQ >= 20 (paf/<iso>.paf).
Every allele is the best 33-mer on the CEW1 motif strand, scored with the 1.2 PWM. Cell precedence: the first of ilmn,
asm, locus, ont, own whose allele is within MAX_MM of CEW1 and scores >= MIN_SCORE; else the first assembly layer
present (`x`); then reads, flank. An asm/locus allele is dropped when ilmn_germ_motif calls the CEW1 base at one of its
substituted positions (asm_contradicted). ONT fills cells only: a consensus of 2-5 ONT reads disagrees with a good
assembly allele at 1-5 positions in about half the cells both call, so an ONT allele counts only if it equals CEW1 or
an allele an Illumina or assembly layer reads elsewhere. Duplicated families (FAM03, FAM10) take no asm/locus calls:
their assembly flanks cannot tell copies apart.

Codes in site_x_isolate.tsv: `=` CEW1 allele; a, b, ... other alleles (isolate_alleles.tsv); suffix `-` scores below
THR (weakest CEW1 site); `x` an assembly 33-mer more than MAX_MM from CEW1 or scoring below MIN_SCORE (motif lost,
replaced or misassembled) and no layer reads a motif; for >= MIN_ONT spanning ONT reads whose consensus is neither
CEW1 nor a known allele, `~` CEW1 33-mer within ONT_EDIT edits of the consensus (N matches) and `o` farther (variant
or read error), `D` all of them carry a deletion covering the site +-40 bp; `h` no spanning allele, but
ilmn_germ_motif, else own_germ_motif, calls >= MIN_GERM motif positions, all CEW1 (healed reads stop at the cut;
the rest is unseen); `r`/`r-` #347 reads only, at/below THR; `>` only the retained-side flank maps; `<` only the other
flank; `.` neither. `~`/`o` apply to the own allele as to the ont allele.

Usage: cbm_isolate_site_matrix.py DIR   (DIR holds variant_table.tsv and inputs/; writes site_isolate_long.tsv,
       site_x_isolate.tsv, isolate_alleles.tsv, layer_agreement.tsv, site_events.tsv, gains.tsv)

site_events.tsv: one row per cell that differs from CEW1 (codes x, o, D, letters) with the change in nxOscTipu1.2
coordinates (substitutions as contig:pos:<motif pos><CEW1>><isolate>; ONT indels as in cbm_site_ont.lsf.sh) and the
isolate assembly locus. gains.tsv: isolate PWM loci >= THR not placed within LOCUS_BP of a CEW1 site, with where
their flanks put them on nxOscTipu1.2 (empty when neither flank maps).
"""
import csv
import glob
import os
import re
import sys
from collections import Counter

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FRAME = f"{REPO}/results/UNFROZEN/popgen/break_motif_origin/frame_1p2"
A = "ACGT"
RC = str.maketrans("ACGTN", "TGCAN")
W = 33
THR = 28.06
MIN_SCORE = 12.0
MAX_MM = 5
MIN_ONT = 2
ONT_EDIT = 2
MIN_GERM = 12
OWN_DEPTH = 3             # own layer, healed reads included: reads per position for a base
OWN_FRAC = 0.8            # own layer: share of reads at a position the top base must hold
TPAD = 10                 # own layer: bp each side of the target 33-mer in the read counts (cbm_own_frame.lsf.sh)
OWN_SHIFT = 5             # own layer: motif offset searched around TPAD (read indels vs the assembly)
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
LOCUS_BP = 300
DUP = {"FAM03", "FAM10"}
ORDER = ["DF5111", "DF5123", "DF5062", "CEZ-010", "CEZ-047", "CEZ-061", "CEZ-077", "CEZ-083", "CEZ-107",
         "CEZ-119", "CEZ-138", "CEZ-144", "CEZ-156", "CEZ-166", "CEZ-224", "CEZ-253", "CEZ-263", "CEZ-274",
         "DF5103", "DF5110"]


def rc(s):
    return s.translate(RC)[::-1]


def edit_in(p, t):
    """Fewest edits placing p inside t (semi-global); N in t matches any base."""
    prev = [0] * (len(t) + 1)
    for i, a in enumerate(p, 1):
        cur = [i] + [0] * len(t)
        for j, b in enumerate(t, 1):
            cur[j] = min(prev[j - 1] + (a != b and b != "N"), prev[j] + 1, cur[j - 1] + 1)
        prev = cur
    return min(prev)


def tsv(path, skip_hash=True):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not (skip_hash and l.startswith("#"))), delimiter="\t"))


def read_meme(path):
    lines = open(path).read().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("Background letter"):
            f = lines[i + 1].split()
            bg = np.array([float(f[f.index(a) + 1]) for a in A])
        if line.startswith("letter-probability"):
            n = float(re.search(r"nsites=\s*(\S+)", line).group(1))
            p = np.array([list(map(float, lines[j].split())) for j in range(i + 1, i + 1 + W)])
            break
    return np.log2(((p * n + 0.1 * bg) / (n + 0.1)) / bg)


def read_paf(path):
    hits = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        tags = {t.split(":", 2)[0]: t.split(":", 2)[2] for t in f[12:]}
        hits.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5], ts=int(f[7]),
                         te=int(f[8]), mapq=int(f[11]), AS=int(tags.get("AS", 0))))
    return hits


def own_consensus(counts, min_depth):
    """+ strand consensus from cbm_locus_healed.py base counts ('pos:A5,-1,+GC2;...'): N below min_depth reads or
    where the top base holds < OWN_FRAC of them; a majority deletion drops the base; a majority insertion is kept."""
    out = []
    for item in counts.split(";"):
        body = item.split(":", 1)[1] if ":" in item else ""
        c = Counter()
        for tok in body.split(",") if body else []:
            m = re.fullmatch(r"(\+[ACGTN]+|[ACGTN-])(\d+)", tok)
            if m:
                c[m.group(1)] += int(m.group(2))
        depth = sum(n for b, n in c.items() if not b.startswith("+"))
        top = max((b for b in c if not b.startswith("+")), key=c.get, default=None)
        if depth < min_depth or top is None or c[top] < OWN_FRAC * depth:
            out.append("N")
        elif top != "-":
            out.append(top)
        ins = max((b for b in c if b.startswith("+")), key=c.get, default=None)
        if ins and depth >= min_depth and c[ins] * 2 > depth:
            out.append(ins[1:])
    return "".join(out)


def main(d):
    lo = read_meme(f"{REPO}/configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme")

    def score(k):
        return float(sum(lo[i, A.index(c)] for i, c in enumerate(k))) if len(k) == W and set(k) <= set(A) else None

    def best33(seg):
        best = (None, "")
        for i in range(len(seg) - W + 1):
            v = score(seg[i:i + W])
            if v is not None and (best[0] is None or v > best[0]):
                best = (v, seg[i:i + W])
        return best

    sites = tsv(f"{d}/variant_table.tsv")
    S = {s["site"]: s for s in sites}
    for s in sites:
        s["contig"] = s["site"].split("-")[0]
        s["p0"] = int(s["start1"]) - 1

    def retained(site):
        return "R" if site.split(".")[0].endswith("L") else "L"

    def mm(site, k):
        return sum(a != b for a, b in zip(k, S[site]["seq"]))

    cells = {(s, i): {"site": s, "isolate": i, "family": S[s]["family"], "canonical": S[s]["canonical"]}
             for s in S for i in ORDER}

    # flank layer
    for i in ORDER:
        good = Counter()
        for h in read_paf(f"{d}/inputs/paf/{i}.paf"):
            if h["mapq"] >= 20:
                good[h["q"]] += 1
        for s in S:
            cells[(s, i)]["flank"] = "".join(x for x in "LR" if good[f"{s}|{x}"])

    # asm layer (contiguous flanks)
    asm_pos = {}
    for r in tsv(f"{d}/inputs/isolate_sites.tsv"):
        if r["isolate"] == "CEW1" or r["status"] != "both_flanks":
            continue
        c = cells[(r["site"], r["isolate"])]
        c.update(asm_allele=r["allele"], asm_score=r["score"], asm_locus=f"{r['contig']}:{r['pos1']}")
        asm_pos.setdefault((r["isolate"], r["contig"]), []).append((int(r["pos1"]), r["site"]))

    # locus layer
    loci = {(r["isolate"], r["contig"], r["start"]): r for r in tsv(f"{FRAME}/genome_loci_1p2.tsv")
            if r["isolate"] != "CEW1"}
    by_q = {}
    for h in read_paf(f"{d}/inputs/locus_flanks.paf"):
        by_q.setdefault(h["q"], []).append(h)
    placed = {}  # every locus with a mapped flank: (ambiguous, dist to nearest site, site, 1.2 contig, 1.2 pos0)
    for q, hs in by_q.items():
        hs.sort(key=lambda x: -x["AS"])
        h = hs[0]
        amb = len(hs) > 1 and hs[1]["AS"] >= 0.95 * h["AS"]
        iso, contig, start, side = q.split("~")
        gap = h["qlen"] - h["qe"] if side == "L" else h["qs"]
        if side == "L":
            proj = h["te"] + gap if h["st"] == "+" else h["ts"] - gap - W
        else:
            proj = h["ts"] - h["qs"] - W if h["st"] == "+" else h["te"] + h["qs"]
        dist, site = min([(abs(S[s]["p0"] - proj), s) for s in S if S[s]["contig"] == h["t"]] or [(1e12, "")])
        key = (iso, contig, start)
        rank = (dist > LOCUS_BP, amb, dist)  # a flank within LOCUS_BP of a site beats any far placement
        if key not in placed or rank < (placed[key][1] > LOCUS_BP, *placed[key][:2]):
            placed[key] = (amb, dist, site, h["t"], proj)
    assigned = {k: (v[2], v[0], v[1]) for k, v in placed.items() if v[1] <= LOCUS_BP}
    for (iso, contig, start), (site, amb, dist) in assigned.items():
        if any(abs(int(start) - p) <= 150 and s2 != site for p, s2 in asm_pos.get((iso, contig), [])):
            continue
        r = loci[(iso, contig, start)]
        c = cells[(site, iso)]
        if float(r["score_1p2"]) > float(c.get("locus_score", -1e9)):
            c.update(locus_allele=r["kmer"], locus_score=r["score_1p2"], locus_pos=f"{contig}:{start}",
                     locus_ambiguous=amb)
        c["locus_n"] = c.get("locus_n", 0) + 1

    # reads layer (#347)
    for r in tsv(f"{FRAME}/panscan_1p2.tsv"):
        if r["isolate"] in ORDER and r["site_id"] in S and r["status_1p1"] in ("conserved", "variant_motif_retained"):
            cells[(r["site_id"], r["isolate"])].update(reads_score=r["consensus_score_1p2"])

    # ont layer
    for path in glob.glob(f"{d}/inputs/ont/*.ont_sites.tsv"):
        for r in tsv(path):
            c = cells[(r["site"], r["isolate"])]
            c.update(ont_n_window=r["n_window"], ont_n_span=r["n_span"], ont_sv=r["sv"])
            cons = r["consensus"].upper().replace("*", "")
            if int(r["n_span"]) >= MIN_ONT and not cons:
                c["ont_deleted"] = True  # every spanning read lacks the whole site +-40 bp
            elif int(r["n_span"]) >= MIN_ONT:
                seg = cons if S[r["site"]]["strand"] == "+" else rc(cons)
                v, k = best33(seg)
                if v is not None:
                    c.update(ont_allele=k, ont_score=round(v, 2), ont_edit=edit_in(S[r["site"]]["seq"], seg))

    # own layer: the isolate's registered ONT reads on its own assembly at the located canonical site
    # (cbm_own_frame.py locate + cbm_locus_healed.py; inputs/own_frame/<iso>/)
    def own_window(s, cons, strand):
        """Motif-strand 33-mer of a padded own-frame consensus that best matches CEW1, and its edit distance."""
        seg, m = (cons if strand == "+" else rc(cons)), S[s]["seq"]
        best = None
        for o in range(max(0, TPAD - OWN_SHIFT), min(len(seg) - W, TPAD + OWN_SHIFT) + 1):
            win = seg[o:o + W]
            key = (sum((x != y) - (x == y) for x, y in zip(win, m) if x != "N"), abs(o - TPAD))
            if best is None or key < best[0]:
                best = (key, win)
        return (best[1], edit_in(m, seg)) if best else None

    for path in glob.glob(f"{d}/inputs/own_frame/*/regions.tsv"):
        iso = os.path.basename(os.path.dirname(path))
        for g in tsv(path):
            s, c = g["site"], cells[(g["site"], iso)]
            t = tsv(f"{os.path.dirname(path)}/{s}.targets.tsv")[0]
            c.update(own_locus=f"{g['contig']}:{g['t_start']}({g['strand']})", own_kind=g["kind"],
                     own_asm_mm=g["mm"], own_span=t["span_reads"], own_healed=t["healed_within_near"])
            if g["kind"] == "contig_end":  # the target is clamped to the contig end, not the site
                continue
            pre = "N" * max(0, TPAD + 1 - int(g["t_start"]))  # read counts start at contig base 1
            part = own_window(s, pre + own_consensus(t["base_counts"], OWN_DEPTH), g["strand"])
            if part:
                c["own_germ_motif"] = part[0]
            if g["kind"] != "motif":  # partial or no motif-like 33-mer: only the CEW1-identical partial counts
                continue
            full = own_window(s, pre + own_consensus(t["uncut_base_counts"], MIN_ONT), g["strand"])
            if full and "N" not in full[0] and not TELO.search(full[0]):
                # an assembly that ends in the healed telomere lets healed reads align without a clip
                v = score(full[0])
                if v is not None:
                    c.update(own_allele=full[0], own_score=round(v, 2), own_edit=full[1])

    # ilmn layer: spanning germline pairs (span20) and the anchored germall motif window
    ilmn_dir = f"{d}/illumina"
    for r in tsv(f"{ilmn_dir}/strain_allele_scores.tsv"):
        if r["kind"] == "site" and r["read_set"] == "span20" and r["isolate"] in ORDER and r["best_kmer"]:
            cells[(r["target"], r["isolate"])].update(ilmn_allele=r["best_kmer"], ilmn_score=r["score"],
                                                       ilmn_n=r["n_reads"])
    germ = {}
    for path in glob.glob(f"{ilmn_dir}/inputs/consensus/*.consensus.tsv"):
        for r in tsv(path):
            if r["kind"] == "site" and r["read_set"] == "germall":
                germ[(r["target"], r["isolate"])] = r["consensus"]
    for s in (s for s in S if S[s]["family"] not in DUP):  # germall is any MAPQ: copies of FAM03/FAM10 pool
        m = S[s]["seq"]
        cw = germ.get((s, "CEW1"), "")
        cw = cw if S[s]["strand"] == "+" else rc(cw)
        k0 = cw.find(m)
        if k0 < 12:
            continue
        up, down = cw[k0 - 12:k0], cw[k0 + W:k0 + W + 12]
        for i in ORDER:
            g = germ.get((s, i), "")
            g = g if S[s]["strand"] == "+" else rc(g)
            j = g.find(up)
            win = g[j + 12:j + 12 + W] if j >= 0 else ""
            if not win and len(down) == 12 and (j := g.find(down)) >= W:
                win = g[j - W:j]
            if len(win) == W:
                cells[(s, i)]["ilmn_germ_motif"] = win

    def contradicted(s, c, k):
        """1-based motif positions where an allele's substitution meets a read-called CEW1 base."""
        g = c.get("ilmn_germ_motif", "")
        return [j + 1 for j, (x, y) in enumerate(zip(k, S[s]["seq"])) if x != y and g and g[j] == y]

    # final cell
    alle = {s: {} for s in S}
    # alleles an Illumina or assembly layer reads somewhere; an ONT consensus matching one is taken as that allele
    known = {(s, c[f"{x}_allele"]) for (s, i), c in cells.items() for x in ("ilmn", "asm", "locus")
             if c.get(f"{x}_allele") and (x == "ilmn" or S[s]["family"] not in DUP)}
    for (s, i), c in cells.items():
        for x in ("asm", "locus"):
            if c.get(f"{x}_allele") and (bad := contradicted(s, c, c[f"{x}_allele"])):
                c[f"{x}_contradicted"] = ",".join(map(str, bad))
        present = [x for x in ("ilmn", "asm", "locus", "ont", "own") if c.get(f"{x}_allele")
                   and not (x in ("asm", "locus") and (S[s]["family"] in DUP or c.get(f"{x}_contradicted")))]
        ok = [x for x in present
              if mm(s, c[f"{x}_allele"]) <= MAX_MM and float(c[f"{x}_score"]) >= MIN_SCORE]
        src = (ok or [x for x in present if x not in ("ont", "own")] or [x for x in present if x in ("ont", "own")]
               or [None])[0]
        g = c.get("ilmn_germ_motif", "")
        called = [j for j, x in enumerate(g) if x != "N"]
        og = c.get("own_germ_motif", "") if c.get("own_kind") != "contig_end" else ""
        own_called = [j for j, x in enumerate(og) if x != "N"]
        if src in ("ont", "own") and (s, c[f"{src}_allele"]) not in known and mm(s, c[f"{src}_allele"]):
            # a 2-5 read ONT consensus: a variant and a read error (mostly homopolymer indels) are not separable
            code, c["call_src"] = ("~" if c[f"{src}_edit"] <= ONT_EDIT else "o"), src
        elif src:
            k, v = c[f"{src}_allele"], float(c[f"{src}_score"])
            m = mm(s, k)
            if src not in ok:
                code = "x"
            else:
                code = "=" if m == 0 else alle[s].setdefault(k, chr(ord("a") + len(alle[s])))
                code += "" if v >= THR else "-"
            c.update(call_src=src, call_allele=k, call_score=round(v, 2), call_mm=m)
        elif c.get("ont_deleted"):
            code, c["call_src"] = "D", "ont"
        elif len(called) >= MIN_GERM and all(g[j] == S[s]["seq"][j] for j in called):
            code, c["call_src"] = "h", "ilmn_germ"
        elif len(own_called) >= MIN_GERM and all(og[j] == S[s]["seq"][j] for j in own_called):
            code, c["call_src"] = "h", "own_germ"
        elif c.get("reads_score"):
            code, c["call_src"] = ("r" if float(c["reads_score"]) >= THR else "r-"), "reads"
        else:
            f = c["flank"]
            code = ">" if retained(s) in f else ("<" if f else ".")
            c["call_src"] = "flank"
        c["code"] = code

    cols = ["site", "isolate", "family", "canonical", "code", "call_src", "call_allele", "call_score", "call_mm",
            "ilmn_n", "ilmn_allele", "ilmn_score", "ilmn_germ_motif", "ont_n_window", "ont_n_span", "ont_allele",
            "ont_score", "ont_edit", "ont_deleted", "ont_sv", "asm_allele", "asm_score", "asm_locus",
            "asm_contradicted", "locus_allele", "locus_score", "locus_pos", "locus_n", "locus_ambiguous",
            "locus_contradicted", "reads_score", "own_locus", "own_kind", "own_asm_mm", "own_span", "own_healed",
            "own_allele", "own_score", "own_edit", "own_germ_motif", "flank"]
    with open(f"{d}/site_isolate_long.tsv", "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for s in S:
            for i in ORDER:
                w.writerow(cells[(s, i)])
    with open(f"{d}/site_x_isolate.tsv", "w") as fh:
        fh.write("site\t" + "\t".join(ORDER) + "\n")
        for s in S:
            fh.write(s + "\t" + "\t".join(cells[(s, i)]["code"] for i in ORDER) + "\n")
    with open(f"{d}/isolate_alleles.tsv", "w") as fh:
        fh.write("site\tcode\tallele\tsubs\tscore\tcew1_score\tisolates\tsources\n")
        for s in S:
            for k, code in alle[s].items():
                hits = [i for i in ORDER if cells[(s, i)].get("call_allele") == k]
                subs = ",".join(f"{j + 1}{S[s]['seq'][j]}>{x}" for j, x in enumerate(k) if x != S[s]["seq"][j])
                fh.write(f"{s}\t{code}\t{k}\t{subs}\t{round(score(k), 2)}\t{S[s]['score']}\t{','.join(hits)}\t"
                         f"{','.join(sorted({cells[(s, i)]['call_src'] for i in hits}))}\n")
    # agreement between layers where two call the same cell
    agree = Counter()
    for c in cells.values():
        calls = {x: c[f"{x}_allele"] for x in ("ilmn", "ont", "own", "asm", "locus") if c.get(f"{x}_allele")}
        if c.get("reads_score"):
            calls["reads"] = "intact" if float(c["reads_score"]) >= THR else "weak"
        names = sorted(calls)
        for a in range(len(names)):
            for b in range(a + 1, len(names)):
                x, y = names[a], names[b]
                if "reads" in (x, y):
                    other = calls[x if y == "reads" else y]
                    same = (score(other) >= THR) == (calls["reads"] == "intact")
                else:
                    same = calls[x] == calls[y]
                agree[("multi" if c["family"] in DUP else "single", x, y, same)] += 1
    with open(f"{d}/layer_agreement.tsv", "w") as fh:
        fh.write("copies\tlayer_a\tlayer_b\tagree\tcells\n")
        for (cp, x, y, same), n in sorted(agree.items()):
            fh.write(f"{cp}\t{x}\t{y}\t{same}\t{n}\n")

    # where each isolate's site differs from CEW1, in nxOscTipu1.2 coordinates
    def g1(s, j):  # 1-based genome coordinate of motif position j (1-based, motif strand)
        return int(S[s]["start1"]) + (j - 1 if S[s]["strand"] == "+" else W - j)

    with open(f"{d}/site_events.tsv", "w") as fh:
        fh.write("site\tisolate\tcode\tevent\tcew1_site\tchanges_1p2\tisolate_locus\tsupport\n")
        for s in S:
            site_1p2 = f"{S[s]['contig']}:{S[s]['start1']}-{int(S[s]['start1']) + W - 1}({S[s]['strand']})"
            for i in ORDER:
                c = cells[(s, i)]
                code = c["code"].rstrip("-")
                for x in ("asm", "locus"):  # assembly alleles the reads refute: where the assembly is wrong
                    if c.get(f"{x}_contradicted"):
                        bad = c[f"{x}_contradicted"]
                        changes = ",".join(f"{S[s]['contig']}:{g1(s, int(j))}:{j}{c[f'{x}_allele'][int(j) - 1]}"
                                           f"(reads {S[s]['seq'][int(j) - 1]})" for j in bad.split(","))
                        locus = c.get("asm_locus") if x == "asm" else c.get("locus_pos")
                        fh.write(f"{s}\t{i}\t{c['code']}\t{x}_allele_refuted_by_reads\t{site_1p2}\t{changes}\t"
                                 f"{locus}\tilmn_germ\n")
                if code in ("=", ">", "<", ".", "r", "~", "h"):
                    continue
                k = c.get("call_allele", "")
                if code == "D":
                    event, changes = "deletion", c["ont_sv"]
                elif code == "x":
                    event, changes = "broken_in_assembly", c.get("ont_sv", "")
                elif code == "o":
                    event, changes = "unresolved_ont", c.get("ont_sv", "")
                else:
                    event = "substitution"
                    changes = ",".join(f"{S[s]['contig']}:{g1(s, j + 1)}:{j + 1}{S[s]['seq'][j]}>{x}"
                                       for j, x in enumerate(k) if x != S[s]["seq"][j])
                src = c["call_src"]
                locus = {"asm": c.get("asm_locus"), "locus": c.get("locus_pos"), "own": c.get("own_locus")}.get(src) \
                    or c.get("asm_locus") \
                    or c.get("locus_pos") or ""
                support = {"ont": f"ont:{c.get('ont_n_span')}_reads", "own": f"own:{c.get('own_span')}_reads",
                           "ilmn": f"ilmn:{c.get('ilmn_n')}_pairs"}.get(src, src)
                fh.write(f"{s}\t{i}\t{c['code']}\t{event}\t{site_1p2}\t{changes}\t{locus}\t{support}\n")

    # isolate PWM loci >= THR that are not at a CEW1 site: candidate gains. class: allele_of_nearest_site (reads or
    # assembly call this exact 33-mer at the nearest site in the same isolate: that site, misplaced by its flank),
    # nearest_site_allele_in_reads (reads mapped to the isolate's own assembly at the locus, cbm_locus_healed.py,
    # carry the nearest site's called or CEW1 allele: the assembly 33-mer is a misassembly of that site),
    # same_family_near_site (a CEW1 site of the same family within 1 kb that has no allele call; most likely that
    # site with an imprecise one-flank projection), candidate_gain (incl. near a site whose own allele is called
    # and differs), or unplaced (neither flank maps to nxOscTipu1.2). locus_reads: per read set at the locus,
    # healed junctions within 50 bp and uncut spanning reads (inputs/locus_healed/<iso>/<set>.targets.tsv)
    own = {}
    for path in sorted(glob.glob(f"{d}/inputs/locus_healed/*/*.targets.tsv")):
        iso = os.path.basename(os.path.dirname(path))
        for t in tsv(path):
            own.setdefault((iso, t["contig"], t["interval"].split("-")[0]), []).append(t)
    with open(f"{d}/gains.tsv", "w") as fh:
        fh.write("isolate\tisolate_locus\tstrand\tscore\tkmer\tnearest_family\tplaced_1p2\tnearest_site\t"
                 "dist_to_site_bp\tambiguous\tclass\tlocus_reads\n")
        for (iso, contig, start), r in loci.items():
            if iso not in ORDER or float(r["score_1p2"]) < THR or (iso, contig, start) in assigned:
                continue
            reads = own.get((iso, contig, start), [])
            p = placed.get((iso, contig, start))
            if p:
                call = cells[(p[2], iso)].get("call_allele") if p[2] in S else None
                near = p[1] <= 1000 and p[2] in S and S[p[2]]["family"] == r["nearest_family"] and not call
                same = call == r["kmer"]
                expect = call or (S[p[2]]["seq"] if p[2] in S else None)
                in_reads = bool(expect) and any(
                    expect in (t["read_consensus"].translate(RC)[::-1] if r["strand"] == "-" else t["read_consensus"])
                    for t in reads)
                where = (f"{p[3]}:{p[4] + 1}", p[2], round(p[1]), p[0], "allele_of_nearest_site" if same
                         else "nearest_site_allele_in_reads" if in_reads
                         else "same_family_near_site" if near else "candidate_gain")
            else:
                where = ("", "", "", "", "unplaced")
            note = ",".join(f"{t['set']}:healed={t['healed_within_near']};uncut={t['span_reads']}" for t in reads)
            fh.write(f"{iso}\t{contig}:{start}\t{r['strand']}\t{r['score_1p2']}\t{r['kmer']}\t{r['nearest_family']}\t"
                     + "\t".join(str(x) for x in where) + f"\t{note}\n")


if __name__ == "__main__":
    if len(sys.argv) != 2 or not os.path.isdir(sys.argv[1]):
        sys.exit(__doc__)
    main(sys.argv[1])
