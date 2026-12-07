#!/usr/bin/env python3
"""What lies tipward of the X-L.2 interior flank in the isolates where X-L.2 is missing? (#98, REPORT
cbm_isolate_sites §7). Farm22 host python3; samtools and blast from containers.

Usage: cbm_xl2_tip_blast.py CALLS_TSV GENOMES_TSV OUT_DIR
  CALLS_TSV    site_relations/fam03/flank_blast_calls.tsv (cbm_fam03_flank_blast.py); rows copy X-L.2, call
               no_unit_past_flank give the isolate, its X contig and end_bp (bp from the contig start to the
               interior-flank hit, which lies at CEW1 X:52,260, 412 bp interior of X-L.1)
  GENOMES_TSV  isolate<TAB>fasta (the germline T2T assemblies)

Per isolate the tip segment is contig 1..end_bp + TAIL (the tip run plus TAIL bp of the anchored X sequence).
blastn -task blastn -dust no -soft_masking false (evalue 1e-20) of each segment against nxOscTipu1.2 and against
itself (inverted repeats); HSPs >= MIN_ID identity and >= MIN_LEN bp. tel_hex: (TTAGGC|GCCTAA) hexamers in the
first TEL_WIN bp of the segment (an assembled telomere at the tip).
Outputs: tips.tsv, hits_cew1.tsv, hits_self.tsv, tips.fa
"""
import csv
import os
import re
import subprocess
import sys

calls_tsv, genomes_tsv, out = sys.argv[1:4]
S, PG17 = os.environ["SCRATCH"], os.environ["PG17"]
REF12 = f"{S}/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa"
PY = f"{PG17}/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img"
BLAST = "/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity/blast-2.16.0--h66d330f_5.img"
X = "singularity exec -B /lustre -B /nfs"
TAIL, TEL_WIN, MIN_ID, MIN_LEN = 3000, 600, 85.0, 100
COLS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore slen"
BLASTN = "blastn -task blastn -dust no -soft_masking false -evalue 1e-20 -num_threads 4 -outfmt '6 " + COLS + "'"


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


def keep(raw, fh, prefix=""):
    for l in raw.splitlines():
        f = l.split("\t")
        if float(f[2]) >= MIN_ID and int(f[3]) >= MIN_LEN:
            fh.write(prefix + l + "\n")


os.makedirs(f"{out}/db", exist_ok=True)
fasta = dict(l.split("\t")[:2] for l in open(genomes_tsv).read().split("\n") if l)
rows = [r for r in csv.DictReader(open(calls_tsv), delimiter="\t")
        if r["copy"] == "X-L.2" and r["call"] == "no_unit_past_flank"]
with open(f"{out}/tips.fa", "w") as fa, open(f"{out}/tips.tsv", "w") as tt:
    tt.write("isolate\tcontig\tend_bp\tseg_len\ttel_hex\n")
    for r in rows:
        end = int(r["end_bp"])
        seq = "".join(sh(f"{X} {PY} samtools faidx {fasta[r['genome']]} {r['best_contig']}:1-{end + TAIL}")
                      .splitlines()[1:]).upper()
        tel = len(re.findall("(?=TTAGGC|GCCTAA)", seq[:TEL_WIN]))
        fa.write(f">{r['genome']}\n{seq}\n")
        tt.write(f"{r['genome']}\t{r['best_contig']}\t{end}\t{len(seq)}\t{tel}\n")

if not os.path.exists(f"{out}/db/CEW1.ndb"):
    sh(f"{X} {BLAST} makeblastdb -in {REF12} -dbtype nucl -out {out}/db/CEW1")
with open(f"{out}/hits_cew1.tsv", "w") as h:
    h.write(COLS.replace(" ", "\t") + "\n")
    keep(sh(f"{X} {BLAST} {BLASTN} -max_target_seqs 500 -query {out}/tips.fa -db {out}/db/CEW1"), h)
with open(f"{out}/hits_self.tsv", "w") as h:
    h.write(COLS.replace(" ", "\t") + "\n")
    for r in rows:
        g = r["genome"]
        sh(f"{X} {PY} samtools faidx {out}/tips.fa {g} > {out}/db/{g}.fa")
        keep(sh(f"{X} {BLAST} {BLASTN} -query {out}/db/{g}.fa -subject {out}/db/{g}.fa"), h)
