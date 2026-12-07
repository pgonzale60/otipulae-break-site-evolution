#!/usr/bin/env python3
"""Triage of the five unplaced minor second telomere junctions of the 42 x 12 Illumina scan (#98).

Usage:
  cbm_unplaced_junction_triage.py WINDOWS_FA READ_CONSENSUS_TSV EDITS MEME SITE_TSV OUT_TSV

WINDOWS_FA: 201-bp windows, junction base at index 100 (0-based), in nxOscTipu1.2 orientation:
  nxOscTipu1.2 windows (samtools faidx of the 1.2 primary) and one CEZ-156 germline-assembly window orthologous to
  IV-R (CEZ-156.verified_genome.fa, JASJZI010000002 minus strand, found by minimap2 -x asm20 of the 1.2 IV ±1 kb flank).
  Record names: <junction_id>|<source>|<region>[|revcomp]; the assembly window is stored reverse-complemented (minus-strand contig).
  Window orientation: 1.2 forward. Junction base is index 100.
READ_CONSENSUS_TSV: samtools consensus of the healed reads' aligned part, 5' of the junction for R ends, 3' for L ends.
EDITS: frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv.  MEME: nxOscTipu1.2.cbm_hit_r25.meme.
SITE_TSV: site_ids/site_ids.tsv.

The junction is the last retained base (R ends) or first retained base (L ends). Scoring reuses Scorer, Lifter and the
threshold convention of cbm_frame_1p2.py: every 33-mer on both strands; scores compared after rounding to 2 dp with the
weakest CEW1 site (28.06). "pm100"/"pm50" keep 33-mers whose centre lies within that distance of the junction (the 25
CEW1 sites have their 33-mer centre at the junction base +-16 bp).
"""

import csv
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cbm_frame_1p2 import Lifter, Scorer  # noqa: E402
from cbm_min_substitutions import encode  # noqa: E402

T = 28.06
W = 33
# pure telomere-like runs of >= 3 units in any phase on either strand
TELO_RUN = re.compile("|".join(f"(?:{u[i:] + u[:i]}){{3,}}" for u in ("TTAGGC", "GCCTAA") for i in range(6)))

# id: isolate, end, contig, 1.1 junction base, side, healed reads (all, MAPQ>=20) at that base, context class, verdict, evidence
# Healed reads: samtools view -F 0x904 of the telomere BAMs, clips >= 12 bp ending at the junction base (see MANIFEST).
JUNCTIONS = {
    "BC4783_I-R_main": (
        "BC4783",
        "I-R",
        "I",
        8861602,
        "R",
        34,
        13,
        "multi-copy subtelomeric repeat",
        "b",
        "21/34 reads MAPQ<20 (20 MAPQ 0); 228-bp window places at 8 loci (91-93% id); healed piles also at the "
        "I:8864650 and X:11288622 copies; no 33-mer >= 28.06 in +-100 bp of CEW1",
    ),
    "BC4783_I-R_secondary": (
        "BC4783",
        "I-R",
        "I",
        8861522,
        "R",
        11,
        2,
        "multi-copy subtelomeric repeat",
        "b",
        "same repeat copy, 80 bp proximal of the main pile; 9/11 reads MAPQ<20 on 32-60 bp anchors",
    ),
    "BC4783_X-R": (
        "BC4783",
        "X-R",
        "X",
        11244376,
        "R",
        6,
        6,
        "unique",
        "c",
        "6 unique reads (MAPQ 60), pure telomere tract >=42 bp; best 33-mer within +-100 bp of the junction in CEW1 "
        "is -29.9 (7 substitutions from 28.06): not at a motif; BC4783 has no assembly, so its own allele is unscored",
    ),
    "CEZ-156_IV-R": (
        "CEZ-156",
        "IV-R",
        "IV",
        11181458,
        "R",
        8,
        6,
        "germline telomere-like array + repeat element",
        "b",
        "CEZ-156 germline assembly carries the same array (TTAGGC x8, one G missing) followed by the "
        "GGCTTCATTGCAGCTTTGC repeat element at this point: a germline allele, not somatic healing",
    ),
    "JU149_II-L": (
        "JU149",
        "II-L",
        "II",
        19528,
        "L",
        8,
        7,
        "paralog family (5-6 copies, 91-98% id)",
        "c",
        "7/8 reads MAPQ 37-49, GCCTAA tract up to 72 bp; best 33-mer within +-100 bp in CEW1 is -36.7 (8 substitutions): "
        "not at a motif, repeat-family context; JU149 has no assembly, so its own allele is unscored",
    ),
    "PS320_II-R": (
        "PS320",
        "II-R",
        "II",
        8891404,
        "R",
        16,
        16,
        "unique, telomere-like indel",
        "b",
        "tract only 14-20 bp then the CEW1 reference sequence resumes (CTCACATAAGGCG): a telomere-like "
        "insertion in unbroken sequence, not a break; no 33-mer >= 28.06 in +-100 bp of CEW1",
    ),
}


def read_fa(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            out[name] = ""
        elif name:
            out[name] += line.upper()
    return out


def window_scores(scorer, seq, centre, half):
    """(best score, centre offset from junction, strand, n 33-mers >= T, all scores rounded) over centres within half."""
    codes = encode(seq)
    best, n_ge = (-np.inf, None, None), 0
    for st in "+-":
        S = scorer.scores(codes, st)
        for i, v in enumerate(S):
            off = i + W // 2 - centre
            if abs(off) > half or not np.isfinite(v):
                continue
            if round(v, 2) >= T:
                n_ge += 1
            if v > best[0]:
                best = (float(v), off, st)
    return best, n_ge


def main(windows, consensus, edits, meme, site_tsv, out):
    scorer, lift = Scorer(meme), Lifter(edits)
    sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
    wins = {}
    for name, seq in read_fa(windows).items():
        jid, src = name.split("|")[:2]
        wins[(jid, src)] = seq
    cons = {
        r["junction_id"]: r["consensus_proximal_to_junction"] for r in csv.DictReader(open(consensus), delimiter="\t")
    }
    rows = []
    for jid, (iso, end, contig, p11, side, n_all, n_hq, ctx, verdict, evid) in JUNCTIONS.items():
        p12 = lift(contig, p11)
        near = min(((abs(int(s["pos_nxOscTipu1.2"]) - p12), s["site_id"]) for s in sites if s["contig"] == contig))
        sources = [(src, seq) for (j, src), seq in wins.items() if j == jid]
        sources.append(("read_consensus", cons[jid]))
        for src, seq in sources:
            if src == "read_consensus":
                # only the retained side is known: junction is the last (R) or first (L) base
                centre = len(seq) - 1 if side == "R" else 0
            else:
                assert len(seq) == 201, (jid, src, len(seq))
                centre = 100
            (b100, o100, s100), n100 = window_scores(scorer, seq, centre, 100)
            (b50, o50, s50), _ = window_scores(scorer, seq, centre, 50)
            kmin = scorer.kmin_seq(seq, T)
            distal = seq[centre + 1 :] if src != "read_consensus" else ""
            proximal = seq[: centre + 1] if src != "read_consensus" else seq
            rows.append(
                {
                    "junction_id": jid,
                    "isolate": iso,
                    "end": end,
                    "contig": contig,
                    "pos_1p1": p11,
                    "pos_1p2": p12,
                    "healed_reads_all": n_all,
                    "healed_reads_mapq20": n_hq,
                    "source": src,
                    "window_bp": len(seq),
                    "best_score_pm100": round(b100, 2),
                    "best_centre_off_pm100": o100,
                    "best_strand_pm100": s100,
                    "best_score_pm50": round(b50, 2),
                    "best_centre_off_pm50": o50,
                    "best_strand_pm50": s50,
                    "n_33mers_ge_28.06": n100,
                    "min_subs_to_28.06": kmin,
                    "telo_like_run_proximal_bp": max((len(m.group()) for m in TELO_RUN.finditer(proximal)), default=0),
                    "telo_like_run_distal_bp": max((len(m.group()) for m in TELO_RUN.finditer(distal)), default=0),
                    "nearest_site": near[1],
                    "nearest_site_dist_bp": near[0],
                    "context": ctx,
                    "verdict": verdict,
                    "evidence": evid,
                }
            )
    for unit in ("TTAGGC", "GCCTAA"):  # baseline: a pure telomere array is itself motif-like
        seq = unit * 10
        (b, o, st), n = window_scores(scorer, seq, 30, 30)
        rows.append(
            {k: "" for k in rows[0]}
            | {
                "junction_id": f"control_{unit}x10",
                "isolate": "control",
                "source": "synthetic",
                "window_bp": len(seq),
                "best_score_pm100": round(b, 2),
                "best_centre_off_pm100": o,
                "best_strand_pm100": st,
                "n_33mers_ge_28.06": n,
                "min_subs_to_28.06": scorer.kmin_seq(seq, T),
            }
        )
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:7])
