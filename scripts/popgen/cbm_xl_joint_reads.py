#!/usr/bin/env python3
"""Do ONT reads support the assembled tails (inverted copies, chimeras) past the X-L telomere? (#98, REPORT
cbm_isolate_sites §4/§7). Farm22 host python3; samtools and minimap2 from a container.

Usage: cbm_xl_joint_reads.py TIPS_TSV ISOLATES BAM_DIR OUT_DIR
  TIPS_TSV  site_relations/fam03/xl2_tip/tips.tsv (cbm_xl2_tip_blast.py): contig and seg_len (the tip run, both arms)
  ISOLATES  comma list, e.g. CEZ-274,DF5062
  BAM_DIR   <isolate>.ont.sorted.bam: ONT reads on the germline T2T assembly (delfies_t2t/bam)

Every read with any record on contig 1..seg_len is taken whole (its primary record) and realigned with minimap2
-x map-ont -c to nxOscTipu1.2, which has no fold. An arm alignment is one on X overlapping ARM (X-L.1 to 70 kb);
its tip side is its X start. Per read:
  fold        two arm alignments on opposite strands, disjoint in the read: the read itself crosses the joint
  healed      one arm orientation; the read runs >= MIN_TIP bp past the arm's tip side, and that stretch is >= TEL_FRAC
              telomere hexamers (TTAGGC|GCCTAA bases): an end healed near X-L.1 with no second arm
  other_tip   one arm orientation, >= MIN_TIP bp past the tip side that is not telomere
  uncut       an arm alignment starting tipward of UNCUT (collinear with CEW1 past X-L.1)
  short_tip   one arm orientation, < MIN_TIP bp past the tip side: uninformative
  no_arm      no arm alignment (the read lies on the telomere run only, or elsewhere)
Outputs: reads.tsv, summary.tsv
"""
import os
import re
import subprocess
import sys
from collections import Counter

tips_tsv, isolates, bam_dir, out = sys.argv[1:5]
S, PG17 = os.environ["SCRATCH"], os.environ["PG17"]
REF12 = f"{S}/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa"
IMG = f"{PG17}/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img"
X = f"singularity exec -B /lustre -B /nfs {IMG}"
ARM, UNCUT, MIN_TIP, TEL_FRAC = (51848, 70000), 51700, 100, 0.5
TEL = re.compile("(?=(TTAGGC|GCCTAA))")


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


def tel(seq):
    """Telomere-hexamer bases, and GCCTAA / TTAGGC hexamer counts, in seq."""
    cov, n = set(), Counter()
    for m in TEL.finditer(seq):
        cov.update(range(m.start(), m.start() + 6))
        n[m.group(1)] += 1
    return len(cov), n["GCCTAA"], n["TTAGGC"]


os.makedirs(out, exist_ok=True)
tips = {r[0]: r for r in (l.split("\t") for l in open(tips_tsv).read().split("\n")[1:] if l)}
rows, summ = [], []
for iso in isolates.split(","):
    ctg, seg = tips[iso][1], int(tips[iso][3])
    bam, d = f"{bam_dir}/{iso}.ont.sorted.bam", f"{out}/{iso}"
    os.makedirs(d, exist_ok=True)
    names = sorted(set(sh(f"{X} samtools view -F 4 {bam} {ctg}:1-{seg} | cut -f1").split()))
    open(f"{d}/names.txt", "w").write("\n".join(names) + "\n")
    sh(f"{X} samtools view -b -F 0x904 -N {d}/names.txt {bam} -o {d}/prim.bam")
    sh(f"{X} samtools fastq {d}/prim.bam > {d}/reads.fq")
    seqs, lines = {}, open(f"{d}/reads.fq").read().split("\n")
    for i in range(0, len(lines) - 3, 4):
        seqs[lines[i][1:].split()[0]] = lines[i + 1]
    sh(f"{X} minimap2 -c -x map-ont -t 4 {REF12} {d}/reads.fq > {d}/reads.paf")
    alns = {}
    for l in open(f"{d}/reads.paf"):
        f = l.split("\t")
        alns.setdefault(f[0], []).append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[11])))
    cls = Counter()
    for rd in names:
        s = seqs.get(rd, "")
        al = sorted(alns.get(rd, []))
        arm = [a for a in al if a[3] == "X" and a[5] > ARM[0] and a[4] < ARM[1]]
        strands = {a[2] for a in arm}
        tip_bp, tip_tel, gap_bp, gap_tel = "", "", "", ""
        if not arm:
            c = "no_arm"
        elif any(a[4] < UNCUT for a in arm):
            c = "uncut"
        elif len(strands) == 2:
            p = next(a for a in arm if a[2] == "+")
            m = next(a for a in arm if a[2] == "-")
            lo, hi = sorted([p, m])
            if lo[1] <= hi[0]:
                c = "fold"
                g = s[lo[1]:hi[0]]
                gap_bp, gap_tel = len(g), "%d/%d/%d" % tel(g)
            else:
                c = "overlapping_arms"
        else:
            a = min(arm, key=lambda a: a[4])  # most tipward arm alignment
            t = s[:a[0]] if a[2] == "+" else s[a[1]:]
            tb, ng, nt = tel(t)
            tip_bp, tip_tel = len(t), f"{tb}/{ng}/{nt}"
            c = "short_tip" if len(t) < MIN_TIP else ("healed" if tb >= TEL_FRAC * len(t) else "other_tip")
        cls[c] += 1
        rows.append([iso, rd, len(s), c, ";".join(f"{a[3]}:{a[4]}-{a[5]}{a[2]}@{a[0]}-{a[1]}q{a[6]}" for a in al),
                     tip_bp, tip_tel, gap_bp, gap_tel])
    summ.append([iso, len(names)] + [cls[k] for k in
                 ("fold", "healed", "other_tip", "uncut", "short_tip", "overlapping_arms", "no_arm")])

with open(f"{out}/reads.tsv", "w") as fh:
    fh.write("isolate\tread\tread_len\tclass\talignments\ttip_bp\ttip_tel_bp/GCCTAA/TTAGGC\tfold_gap_bp\t"
             "fold_gap_tel_bp/GCCTAA/TTAGGC\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
with open(f"{out}/summary.tsv", "w") as fh:
    fh.write("isolate\treads\tfold\thealed\tother_tip\tuncut\tshort_tip\toverlapping_arms\tno_arm\n")
    for r in summ:
        fh.write("\t".join(map(str, r)) + "\n")
