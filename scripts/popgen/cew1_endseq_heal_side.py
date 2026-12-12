#!/usr/bin/env python3
"""Which side of each CEW1 break site receives the telomere in END-seq (orientation test).

At a retention boundary the telomere is added to the chromosome (centromere-side) piece. The question is whether
the CBM's orientation decides that side: at an inverted site (A/T-rich extension facing the telomere,
site_orientation.tsv) motif-directed healing would favour the telomere-side piece, while geometry or survival of
the retained fragment would favour the centromere side as at standard sites. END-seq libraries come from embryos
during elimination, before eliminated fragments are degraded, so both products of an outer-site cut are present.

scan: for one END-seq BAM (bwa mem on nxOscTipu1.2 = CEW1-patched), primary alignments (-F 0x904) overlapping
+-REGION bp of each site; a read counts when a soft clip of >= MIN_CLIP bp carries >= 3 tandem telomere units
(TTAGGC or GCCTAA) and the clip junction lies within +-JWIN bp of the site position. The genomic piece is the
aligned part; a clip on its left means the telomere was added to a piece lying right of the junction. On a left end
the right-hand piece is the centromere side; on a right end, the telomere side. For each read: site, offset of the
junction from the site position, piece side (centromere / telomere), kept motif half (standard site: centromere side
keeps positions 1-17; inverted site: 18-33), MAPQ tier, and telomere polarity (a correctly added repeat reads
GCCTAA on the + strand left of the piece and TTAGGC right of it).

summarise: pools scan outputs with the run metadata into counts per orientation class, site and time point.

Usage:
  cew1_endseq_heal_side.py scan BAM RUN SITE_IDS_TSV ORIENTATION_TSV OUT_TSV [SAMTOOLS_CMD...]
  cew1_endseq_heal_side.py summarise RUN_META_TSV OUT_DIR SCAN_TSV [SCAN_TSV ...]
SAMTOOLS_CMD defaults to `samtools`; on Farm22 pass the singularity prefix (see cew1_endseq_heal_side.lsf.sh).
Environment (sensitivity runs): HEAL_MIN_CLIP (default 18) and HEAL_UNITS (tandem telomere units, default 3).
"""
import csv
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

REGION = 200     # bp around the site position for the samtools query
JWIN = 30        # bp: clip junction within this distance of the site position
MIN_CLIP = int(os.environ.get("HEAL_MIN_CLIP", 18))  # bp: soft clip long enough to hold the telomere units
UNITS = int(os.environ.get("HEAL_UNITS", 3))
TELO = re.compile(rf"(TTAGGC){{{UNITS}}}|(GCCTAA){{{UNITS}}}")
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
OUT_COLS = ["run", "site_id", "end", "family", "canonical", "orientation", "offset", "piece_side", "kept_half",
            "mapq_tier", "polarity_ok", "reads"]


def aligned_ref_len(cigar):
    return sum(int(n) for n, op in CIGAR.findall(cigar) if op in "MDN=X")


def scan(bam, run, site_tsv, orient_tsv, out_tsv, samtools):
    orient = {r["site_id"]: r for r in csv.DictReader(open(orient_tsv), delimiter="\t")}
    counts = Counter()
    for s in csv.DictReader(open(site_tsv), delimiter="\t"):
        sid, contig, pos = s["site_id"], s["contig"], int(s["pos_nxOscTipu1.2"])
        left_end = s["end"].endswith("L")
        o = orient[sid]["orientation"]
        region = f"{contig}:{max(1, pos - REGION)}-{pos + REGION}"
        sam = subprocess.run(samtools + ["view", "-F", "0x904", bam, region], capture_output=True, text=True,
                             check=True).stdout
        for line in sam.splitlines():
            f = line.split("\t")
            start, mapq, cigar, seq = int(f[3]), int(f[4]), f[5], f[9]
            ops = CIGAR.findall(cigar)
            if not ops:
                continue
            clips = []
            if ops[0][1] == "S" and int(ops[0][0]) >= MIN_CLIP:
                clips.append(("left", seq[:int(ops[0][0])], start))
            if ops[-1][1] == "S" and int(ops[-1][0]) >= MIN_CLIP:
                clips.append(("right", seq[-int(ops[-1][0]):], start + aligned_ref_len(cigar)))
            for clip_side, clip, junction in clips:
                m = TELO.search(clip)
                if not m or abs(junction - pos) > JWIN:
                    continue
                piece_right = clip_side == "left"
                piece_side = "centromere" if piece_right == left_end else "telomere"
                cen_half = "1-17" if o == "standard" else "18-33"
                kept = cen_half if piece_side == "centromere" else ("18-33" if cen_half == "1-17" else "1-17")
                unit = "GCCTAA" if m.group(2) else "TTAGGC"
                polarity_ok = (clip_side == "left") == (unit == "GCCTAA")
                key = (sid, s["end"], s["family"], s["canonical"], o, junction - pos, piece_side, kept,
                       "Q20" if mapq >= 20 else "low", polarity_ok)
                counts[key] += 1
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(OUT_COLS) + "\n")
        for k, n in sorted(counts.items(), key=lambda kv: [str(x) for x in kv[0]]):
            fh.write("\t".join([run] + [str(x) for x in k] + [str(n)]) + "\n")


def summarise(meta_tsv, out_dir, scans):
    meta = {r["run"]: r for r in csv.DictReader(open(meta_tsv), delimiter="\t")}
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    by_site, by_class = defaultdict(Counter), defaultdict(Counter)
    for p in scans:
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r["polarity_ok"] != "True":
                continue
            m = meta[r["run"]]
            if not m["group"].startswith("WT"):  # the PdeSb29 mutant library is scanned but not pooled
                continue
            cls = ("boundary" if r["canonical"] == "True" else "outer") + "_" + r["orientation"]
            n = int(r["reads"])
            by_site[(r["site_id"], cls, r["family"], r["mapq_tier"])][r["piece_side"]] += n
            by_class[(cls, m["time_min"], r["mapq_tier"])][r["piece_side"]] += n
    with open(out / "heal_side_by_site.tsv", "w") as fh:
        fh.write("site_id\tclass\tfamily\tmapq_tier\tcentromere_side\ttelomere_side\ttelomere_side_fraction\n")
        for (sid, cls, fam, tier), c in sorted(by_site.items()):
            tot = c["centromere"] + c["telomere"]
            fh.write(f"{sid}\t{cls}\t{fam}\t{tier}\t{c['centromere']}\t{c['telomere']}\t"
                     f"{c['telomere'] / tot if tot else float('nan'):.3f}\n")
    with open(out / "heal_side_by_class.tsv", "w") as fh:
        fh.write("class\ttime_min\tmapq_tier\tcentromere_side\ttelomere_side\ttelomere_side_fraction\n")
        for (cls, t, tier), c in sorted(by_class.items(), key=lambda kv: (kv[0][0], float(kv[0][1]), kv[0][2])):
            tot = c["centromere"] + c["telomere"]
            fh.write(f"{cls}\t{t}\t{tier}\t{c['centromere']}\t{c['telomere']}\t"
                     f"{c['telomere'] / tot if tot else float('nan'):.3f}\n")


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        scan(*sys.argv[2:7], samtools=sys.argv[7:] or ["samtools"])
    elif sys.argv[1] == "summarise":
        summarise(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        sys.exit(__doc__)
