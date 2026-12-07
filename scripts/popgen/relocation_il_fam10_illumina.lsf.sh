#!/usr/bin/env bash
# #444 I-L/FAM10 test 4: count Illumina reads that span the I-L junction probes (probes.fa) in each isolate, one task per isolate.
# Stage in $D: probes.fa, probes.tsv, relocation_il_fam10.py, isolates_illumina.txt (one isolate per line, from ls $GD minus ont).
# Per isolate: BBDuk (k=25, hdist=1) against probes.fa on every R1/R2 pair -> minimap2 -ax sr --MD to probes.fa -> relocation_il_fam10.py classify.
# Submit: bsub -J "il_illumina[1-44]" < relocation_il_fam10_illumina.lsf.sh
#BSUB -J "il_illumina[1-44]"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 12000
#BSUB -R "select[mem>12000] rusage[mem=12000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/il_fam10/logs/ilmn_%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/il_fam10/logs/ilmn_%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/relocation_tests/il_fam10
GD=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data
CACHE=/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity
IMG_BB=$CACHE/bbmap-39.10--h92535d8_0.img
IMG_MM=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img
BIND="-B /lustre -B /nfs"
export SINGULARITY_TMPDIR=/tmp
ISO=$(sed -n "${LSB_JOBINDEX}p" "$D/isolates_illumina.txt")
W=$D/work/$ISO
mkdir -p "$W" "$D/out"
cd "$W"
: > f_1.fq.gz
: > f_2.fq.gz
n=0
for r1 in "$GD/$ISO"/illumina/*_1.fastq.gz; do
  [ -e "$r1" ] || { echo "NO_ILLUMINA $ISO" >&2; exit 3; }
  r2=${r1%_1.fastq.gz}_2.fastq.gz
  singularity exec $BIND "$IMG_BB" bbduk.sh -Xmx8g threads=4 in="$r1" in2="$r2" ref="$D/probes.fa" \
    k=25 hdist=1 outm=m_1.fq.gz outm2=m_2.fq.gz overwrite=t 2> "bbduk.$n.log"
  cat m_1.fq.gz >> f_1.fq.gz
  cat m_2.fq.gz >> f_2.fq.gz
  n=$((n+1))
done
rm -f m_1.fq.gz m_2.fq.gz
NR=$(zcat f_1.fq.gz | awk 'END{print NR/4}')
singularity exec $BIND "$IMG_MM" minimap2 -ax sr --MD -N 10 -t 4 "$D/probes.fa" f_1.fq.gz f_2.fq.gz \
  | python3 "$D/relocation_il_fam10.py" classify "$D/probes.tsv" > "$D/out/$ISO.probe_counts.tsv"
echo "DONE $ISO pairs_pulled=$NR datasets=$n" >&2
