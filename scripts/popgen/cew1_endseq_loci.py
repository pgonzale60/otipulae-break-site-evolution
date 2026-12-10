#!/usr/bin/env python3
"""R1 5' ends at the 25 curated END-seq loci of analysis/endseq_common01/analyze_completed.py (cew1.fa == nxOscTipu1.1 coordinates),
lifted to nxOscTipu1.2, in all 16 libraries. Same counting rule as the original: R1 only, flags 0x4/0x100/0x800 excluded, 5' end
within +-200 bp of the (lifted) CBM midpoint, reported as all-MAPQ and MAPQ>=20, plus RPM of mapq>=20 over all mapped-R1 5' ends.
Usage: cew1_endseq_loci.py EDITS_TSV ENDSEQ_DIR META_TSV OUT_TSV   (needs samtools on PATH; imports Lift from cew1_val12_compare.py)"""
import csv, os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cew1_val12_compare import Lift

LOCI = [
    ("I", 15113, 15149, "chrI-L-a2", "alternative"), ("I", 20959, 20991, "chrI-L-a1", "alternative"),
    ("I", 27170, 27202, "chrI-L_ref", "canonical"), ("I", 8860864, 8860900, "chrI-R_ref", "canonical"),
    ("II", 25162, 25198, "chrII-L_ref", "canonical"), ("II", 8999744, 8999776, "chrII-R_ref", "canonical"),
    ("II", 9006174, 9006210, "chrII-R-a1", "alternative"), ("III", 16284, 16316, "chrIII-L_ref", "canonical"),
    ("III", 9596307, 9596339, "chrIII-R_ref", "canonical"), ("III", 9617938, 9617974, "chrIII-R-a1", "alternative"),
    ("IV", 26238, 26270, "chrIV-L-a2", "alternative"), ("IV", 33020, 33052, "chrIV-L-a1", "alternative"),
    ("IV", 39768, 39800, "chrIV-L_ref", "canonical"), ("IV", 11179827, 11179863, "chrIV-R_ref", "canonical"),
    ("V", 21220, 21252, "chrV-L-a2", "alternative"), ("V", 25749, 25785, "common_01", "other_GRS"),
    ("V", 26111, 26143, "chrV-L-a1", "alternative"), ("V", 30654, 30686, "chrV-L_ref", "canonical"),
    ("V", 10783434, 10783466, "chrV-R_ref", "canonical"), ("V", 10790406, 10790442, "chrV-R-a1", "alternative"),
    ("X", 25104, 25140, "chrX-L-a2", "alternative"), ("X", 46679, 46715, "chrX-L-a1", "alternative"),
    ("X", 51829, 51861, "chrX-L_ref", "canonical"), ("X", 11175668, 11175700, "chrX-R_ref", "canonical"),
    ("X", 11282328, 11282364, "chrX-R-a1", "alternative"),
]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
edits, d, meta, out = sys.argv[1:5]
lift = Lift(edits)
tot = {r["run"]: int(r["r1_5p_ends_mq20"]) for r in csv.DictReader(open(f"{d}/peaks/endseq_nxOscTipu1.2.run_totals.tsv"), delimiter="\t")}
runs = list(csv.DictReader(open(meta), delimiter="\t"))
with open(out, "w") as o:
    o.write("locus\tclass\tcontig\tmid_1.1\tmid_1.2\trun\tgroup\ttime_min\tn_all\tn_mq20\trpm_mq20\n")
    for c, s, e, lab, cls in LOCI:
        m11 = (s + e) // 2; m12 = lift(c, m11)
        for r in runs:
            bam = f"{d}/bam/{r['run']}.nxOscTipu1.2.bam"
            na = nq = 0
            for line in subprocess.check_output(["samtools", "view", bam, f"{c}:{max(1, m12 - 200)}-{m12 + 200}"], text=True).splitlines():
                f = line.split("\t"); fl = int(f[1])
                if fl & 0x904 or not fl & 0x40: continue
                p5 = int(f[3]) + sum(int(n) for n, op in CIG.findall(f[5]) if op in "MDN=X") - 1 if fl & 0x10 else int(f[3])
                if abs(p5 - m12) <= 200:
                    na += 1; nq += int(f[4]) >= 20
            o.write(f"{lab}\t{cls}\t{c}\t{m11}\t{m12}\t{r['run']}\t{r['group']}\t{r['time_min']}\t{na}\t{nq}\t{1e6 * nq / tot[r['run']]:.2f}\n")
