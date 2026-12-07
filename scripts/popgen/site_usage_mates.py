#!/usr/bin/env python3
"""Farm22 (stdlib): find the Illumina pairs of healed reads and write each mate's sequence (#98 round 4).
usage: site_usage_mates.py ISOLATE FLANKS_FA READ_IDS.txt OUT.tsv
Healed reads are known only by their index in the telomere-read fasta, so each read is located in the fastq by 32 bp at the far end of its
retained flank (flanks < 58 bp are skipped) (either strand; flank string has the junction at its start for a left-side hit, at its end for a right-side hit).
Output: read id, mate = R1|R2 (the file that does NOT hold the flank), mate sequence as sequenced, record index, fastq base name."""
import glob
import subprocess
import sys

iso, flanks, ids_file, out = sys.argv[1:5]
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]
ids = {l.strip() for l in open(ids_file) if l.strip()}
seeds = {}
name = None
for l in open(flanks):
    l = l.strip()
    if l.startswith(">"):
        name = l[1:].split("|")
    elif name[0] in ids:
        seq = l.upper()
        if len(seq) < 58:  # the first 28 bp of an IV-L.3 flank are shared with V-L.2/V-L.4: seed from the far end, flank must reach beyond it
            continue
        s = seq[-32:] if name[1] == "left" else seq[:32]
        seeds[s] = name[0]
        seeds[rc(s)] = name[0]
BASE = "/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data/%s/illumina/" % iso
SEEDF = f"seeds.{iso}.tmp"
open(SEEDF, "w").write("\n".join(seeds) + "\n")
rows = []
for r1 in sorted(glob.glob(BASE + "*_1.fastq.gz")):
    r2 = r1.replace("_1.fastq.gz", "_2.fastq.gz")
    hits = {}
    for tag, f in (("R1", r1), ("R2", r2)):
        p = subprocess.run(f"zcat {f} | awk 'NR%4==2' | grep -n -F -f {SEEDF}", shell=True, capture_output=True, text=True)
        for line in p.stdout.splitlines():
            n, seq = line.split(":", 1)
            rid = next((v for k, v in seeds.items() if k in seq), None)
            if rid:
                hits.setdefault(int(n), []).append((tag, rid))
    if not hits:
        continue
    want = ",".join(map(str, hits))
    mates = {}
    for tag, f in (("R1", r1), ("R2", r2)):
        p = subprocess.run(
            f"zcat {f} | awk -v L='{want}' 'BEGIN{{n=split(L,a,\",\");for(i=1;i<=n;i++)w[a[i]]=1}} NR%4==2{{k=(NR-2)/4+1; if(k in w) print k\"\\t\"$0}}'",
            shell=True, capture_output=True, text=True)
        for line in p.stdout.splitlines():
            k, seq = line.split("\t")
            mates[(tag, int(k))] = seq
    for n, lst in hits.items():
        for tag, rid in lst:
            other = "R2" if tag == "R1" else "R1"
            rows.append((rid, other, mates.get((other, n), "NA"), n, r1.split("/")[-1], mates.get((tag, n), "NA")))
with open(out, "w") as fh:
    fh.write("read\tmate\tmate_seq\trecord\tfastq\tflank_read_seq\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(len(rows), "pairs found for", len(ids), "reads")
