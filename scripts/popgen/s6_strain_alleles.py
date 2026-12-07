#!/usr/bin/env python3
"""Each strain's own allele at the Table S6 entries it was seen at, scored on the 1.2 CBM PWM (#98 analysis 2b).

Analysis 2 (s6_reanalysis.py) scored CEW1 sequence at the S6 positions. A strain whose healed reads map to an
off-site S6 position may carry a CBM there that CEW1 lacks. This reads the strain's sequence from its own reads.

Subcommands:
  targets S6_SITES SITE_IDS GENOME_1P2 OUT_DIR   (local)
      Off-site S6 entries (s6_reanalysis site_relation `off`) seen in >= 1 strain other than CEW1, plus the 25 CEW1
      sites as positive controls. Region = the located S6 51-mer +-FLANK bp (sites: the site +-FLANK). Motif
      interval mlo..mhi = the 51-mer (sites: the CEW1 33-mer of frame_1p2/genome_loci_1p2.tsv, the existing
      1.2 PWM genome scan, within 50 bp of the site). Writes targets.tsv,
      windows_2kb.fa (region +-PAD bp, the BBDuk reference) and strains.txt.
  consensus TARGETS ISOLATE OUT                  (Farm22, stdlib only; SAM on stdin, full nxOscTipu1.2)
      Per target, pileup consensus of five read sets over the region:
        germ20   reads without a telomeric soft clip, MAPQ >= 20
        germall  reads without a telomeric soft clip, any MAPQ
        healed   reads with a soft clip >= CLIP bp that holds >= 2 telomere units (the aligned, non-telomeric part)
        span20   reads aligned without interruption from SPAN bp before mlo to SPAN bp after mhi, with no 2-unit
                 telomere anywhere in the read, MAPQ >= 20
        spanall  as span20, any MAPQ (identical copies: family-level allele)
      germ20/germall are not germline alleles at a used site: healed reads whose telomere tail is shorter than CLIP
      or partly aligned are counted there, and they outnumber germline reads (somatic DNA dominates mixed-stage
      worms). CEW1 IV-R.1 is the example: germ20 reads TTAGGC over the motif. span20/spanall are the allele sets.
      A position is called with >= MIN_DEPTH reads (majority base or deletion); an insertion is kept when more than
      half the reads covering the position carry it. Uncalled positions are `N`. Also counts reads with a
      non-telomeric soft clip >= CLIP bp starting in the region (a structural difference from CEW1 there).
  score TARGETS CONSENSUS_DIR S6_SITES OUT_DIR    (local)
      Best PWM window and minimum substitutions to the weakest site for each consensus (germ20/germall: >= MIN_COVERED
      of the region called; other sets: any 33-bp window without N), against CEW1, for the S6-positive (entry,
      strain) pairs and the sites.
"""
import csv
import os
import re
import sys
from collections import Counter, defaultdict

FLANK = 100       # bp each side of the S6 51-mer, as scored in s6_reanalysis.py
PAD = 2000        # bp each side of the region for the BBDuk reference
MIN_DEPTH = 3
MIN_COVERED = 0.8  # fraction of region positions called for a consensus to be scored
MAPQ = 20
CLIP = 12
SPAN = 20         # aligned bp required on each side of the motif interval for span20/spanall
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cmd_targets(s6_sites, site_ids, genome_fa, out):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from pathlib import Path
    from cbm_min_substitutions import read_fasta
    loci = read_tsv(Path(__file__).resolve().parents[2]
                    / "results/UNFROZEN/popgen/break_motif_origin/frame_1p2/genome_loci_1p2.tsv")
    cew1 = [r for r in loci if r["isolate"] == "CEW1" and r["ge_weakest_site"] == "True"]
    genome = read_fasta(genome_fa)
    os.makedirs(out, exist_ok=True)
    rows, strains = [], set()
    for r in read_tsv(s6_sites):
        others = [s for s in r["s6_strains"].split(",") if s and s != "CEW1"]
        if r["site_relation"] != "off" or not others:
            continue
        a = int(r["s6_51mer_on_1.2"][:-1])                    # 1-based start of the located 51-mer
        rows.append({"target": r["s6_name"], "kind": "s6_off", "contig": r["contig"], "lo": a - FLANK,
                     "hi": a + 50 + FLANK, "mlo": a, "mhi": a + 50, "s6_strains": ",".join(others)})
        strains.update(others)
    for s in read_tsv(site_ids):
        p = int(s["pos_nxOscTipu1.2"])
        m = [int(r["start"]) for r in cew1 if r["contig"] == s["contig"] and abs(int(r["start"]) - p) <= 50]
        assert len(m) == 1, (s["site_id"], m)
        rows.append({"target": s["site_id"], "kind": "site", "contig": s["contig"], "lo": p - FLANK, "hi": p + FLANK,
                     "mlo": m[0], "mhi": m[0] + 32, "s6_strains": ""})
    write_tsv(f"{out}/targets.tsv", rows)
    with open(f"{out}/windows_2kb.fa", "w") as fh:
        for r in rows:
            seq = genome[r["contig"]]
            fh.write(f">{r['target']}\n{seq[max(0, r['lo'] - 1 - PAD):r['hi'] + PAD]}\n")
    with open(f"{out}/strains.txt", "w") as fh:
        fh.write("\n".join(["CEW1"] + sorted(strains)) + "\n")
    print(f"{sum(r['kind'] == 's6_off' for r in rows)} off-site entries, 25 sites, {len(strains)} strains + CEW1")


class Pile:
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        self.base = [Counter() for _ in range(hi - lo + 1)]
        self.ins = [Counter() for _ in range(hi - lo + 1)]
        self.n = 0

    def add(self, pos, cigar, seq):
        """pos: 1-based leftmost aligned reference position; soft clips are skipped."""
        self.n += 1
        r, q = pos, 0
        for ln, op in CIG.findall(cigar):
            ln = int(ln)
            if op in "M=X":
                for k in range(ln):
                    if self.lo <= r + k <= self.hi:
                        self.base[r + k - self.lo][seq[q + k]] += 1
                r += ln
                q += ln
            elif op in "DN":
                for k in range(ln):
                    if self.lo <= r + k <= self.hi:
                        self.base[r + k - self.lo]["-"] += 1
                r += ln
            elif op == "I":
                if self.lo <= r - 1 <= self.hi:
                    self.ins[r - 1 - self.lo][seq[q:q + ln]] += 1
                q += ln
            elif op == "S":
                q += ln

    def consensus(self):
        out, called = [], 0
        for b, i in zip(self.base, self.ins):
            d = sum(b.values())
            if d < MIN_DEPTH:
                out.append("N")
                continue
            called += 1
            sym = b.most_common(1)[0][0]
            if sym != "-":
                out.append(sym)
            if i:
                s, c = i.most_common(1)[0]
                if c * 2 > d:
                    out.append(s)
        return "".join(out), called / len(self.base)


def clips(cigar, seq):
    """(left clip sequence, right clip sequence) of soft clips."""
    c = CIG.findall(cigar)
    left = seq[:int(c[0][0])] if c and c[0][1] == "S" else ""
    right = seq[len(seq) - int(c[-1][0]):] if c and c[-1][1] == "S" else ""
    return left, right


def ref_end(pos, cigar):
    return pos + sum(int(n) for n, op in CIG.findall(cigar) if op in "MDN=X") - 1


def cmd_consensus(targets, isolate, out):
    tg = read_tsv(targets)
    by = defaultdict(list)
    for t in tg:
        t["lo"], t["hi"], t["mlo"], t["mhi"] = int(t["lo"]), int(t["hi"]), int(t["mlo"]), int(t["mhi"])
        t["piles"] = {k: Pile(t["lo"], t["hi"]) for k in ("germ20", "germall", "healed", "span20", "spanall")}
        t["struct_clips"] = 0
        by[t["contig"]].append(t)
    for line in sys.stdin:
        if line[0] == "@":
            continue
        f = line.split("\t", 11)
        flag, contig, pos, mapq, cigar, seq = int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9]
        if flag & 0x904 or cigar == "*" or contig not in by:
            continue
        end = ref_end(pos, cigar)
        hits = [t for t in by[contig] if pos <= t["hi"] and end >= t["lo"]]
        if not hits:
            continue
        left, right = clips(cigar, seq)
        telo = any(len(c) >= CLIP and TELO.search(c) for c in (left, right))
        struct = [(c, p) for c, p in ((left, pos), (right, end)) if len(c) >= CLIP and not TELO.search(c)]
        telo_any = TELO.search(seq) is not None
        for t in hits:
            if telo:
                t["piles"]["healed"].add(pos, cigar, seq)
                continue
            t["piles"]["germall"].add(pos, cigar, seq)
            if mapq >= MAPQ:
                t["piles"]["germ20"].add(pos, cigar, seq)
                t["struct_clips"] += sum(t["lo"] <= p <= t["hi"] for c, p in struct if len(c) >= 20)
            if not telo_any and pos <= t["mlo"] - SPAN and end >= t["mhi"] + SPAN:
                t["piles"]["spanall"].add(pos, cigar, seq)
                if mapq >= MAPQ:
                    t["piles"]["span20"].add(pos, cigar, seq)
    rows = []
    for t in tg:
        for k, p in t["piles"].items():
            cons, cov = p.consensus()
            rows.append({"target": t["target"], "kind": t["kind"], "isolate": isolate, "read_set": k, "n_reads": p.n,
                         "covered": round(cov, 3), "struct_clips_mq20": t["struct_clips"], "consensus": cons})
    write_tsv(out, rows)


def cmd_score(targets, cons_dir, s6_sites, out):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from pathlib import Path
    import statistics
    from cbm_frame_1p2 import Scorer, rc
    root = Path(__file__).resolve().parents[2]
    bmo = root / "results/UNFROZEN/popgen/break_motif_origin"
    scorer = Scorer(root / "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme")
    T = {r["threshold"]: float(r["score"]) for r in read_tsv(bmo / "min_substitutions/thresholds.tsv")}["weakest_site"]
    tg = {t["target"]: t for t in read_tsv(targets)}
    s6 = {r["s6_name"]: r for r in read_tsv(s6_sites)}
    site_ref = {r["site_id"]: float(r["score_here"]) for r in read_tsv(bmo / "min_substitutions/site_scores.tsv")}
    cons = [r for f in sorted(Path(cons_dir).glob("*.consensus.tsv")) for r in read_tsv(f)]

    def sc(seq):
        """(score, k to the weakest site, best 33-mer in motif orientation) or blanks."""
        b = scorer.best(seq)
        if not b:
            return "", "", ""
        kmer = seq[b[2]:b[2] + 33]
        return round(b[0], 2), scorer.kmin_seq(seq, T), kmer if b[1] == "+" else rc(kmer)

    rows = []
    for r in cons:
        ok = r["read_set"] not in ("germ20", "germall") or float(r["covered"]) >= MIN_COVERED  # others: partial cover
        s, k, kmer = sc(r["consensus"]) if ok else ("", "", "")
        rows.append({**{k2: r[k2] for k2 in ("target", "kind", "isolate", "read_set", "n_reads", "covered", "struct_clips_mq20")},
                     "scored": s != "", "score": s, "k_weakest_site": k, "best_kmer": kmer,
                     "cew1_score": float(s6[r["target"]]["score_flank"]) if r["target"] in s6 else site_ref[r["target"]],
                     "s6_positive": r["isolate"] in tg[r["target"]]["s6_strains"].split(","),
                     "ge_weakest_site": s != "" and s >= T})
    cew1_kmer = {(r["target"], r["read_set"]): r["best_kmer"] for r in rows if r["isolate"] == "CEW1" and r["best_kmer"]}
    for r in rows:
        c = cew1_kmer.get((r["target"], r["read_set"]))
        r["kmer_differs_from_cew1"] = "" if not (r["best_kmer"] and c) or r["isolate"] == "CEW1" else r["best_kmer"] != c
    write_tsv(f"{out}/strain_allele_scores.tsv", rows)

    summ = []
    for kind in ("site", "s6_off"):
        for rset in ("germ20", "germall", "healed", "span20", "spanall"):
            g = [r for r in rows if r["kind"] == kind and r["read_set"] == rset and r["isolate"] != "CEW1"]
            pos = [r for r in g if kind == "site" or r["s6_positive"]]
            sco = [r for r in pos if r["score"] != ""]
            summ.append({"kind": kind, "read_set": rset, "pairs": len(pos), "scored": len(sco),
                         "kmer_differs_from_cew1": sum(r["kmer_differs_from_cew1"] is True for r in sco),
                         "ge_weakest_site": sum(r["ge_weakest_site"] for r in sco),
                         "k_le2": sum(r["k_weakest_site"] <= 2 for r in sco),
                         "median_score": statistics.median(r["score"] for r in sco) if sco else "",
                         "max_score": max((r["score"] for r in sco), default=""),
                         "struct_clip_pairs": sum(int(r["struct_clips_mq20"]) >= 2 for r in pos)})
    write_tsv(f"{out}/summary.tsv", summ)
    for r in summ:
        print(r)


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    {"targets": cmd_targets, "consensus": cmd_consensus, "score": cmd_score}[cmd](*args)
