#!/usr/bin/env bash
# #98 III-L short-read tests: per isolate, BBDuk (k=25, hdist=1) pull of reads matching slices.fa (III:1-100000, a III:5.0-5.1 Mb control
# and every Dockendorff Table S6 candidate +-5 kb, nxOscTipu1.2) -> minimap2 -ax sr -> relocation_iiil_shortreads.py pileup
# (MAPQ>=20 depth in 1-kb windows, zero-depth runs, soft-clipped telomere junctions).
# Stage in $D: slices.tsv, slices.fa (see PREP), relocation_iiil_shortreads.py, isolates_illumina.txt (44 isolates, copied from il_fam10).
# PREP (once, Farm22): for each slices.tsv row `samtools faidx $REF contig:start-end` with the header replaced by the slice id -> slices.fa
# Submit (arrays 1-2 ran in job 720864 with -n 4 -M 12000): bsub < relocation_iiil_shortreads.lsf.sh
#BSUB -J "iiil_sr[3-44]"
#BSUB -q normal
#BSUB -n 2
#BSUB -M 4000
#BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/iiil/logs/sr_%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/iiil/logs/sr_%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/relocation_tests/iiil
GD=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data
CACHE=/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity
IMG_BB=$CACHE/bbmap-39.10--h92535d8_0.img
IMG_MM=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img
BIND="-B /lustre -B /nfs"
export SINGULARITY_TMPDIR=/tmp
ISO=$(sed -n "${LSB_JOBINDEX}p" "$D/isolates_illumina.txt")
W=$D/sr_work/$ISO
mkdir -p "$W" "$D/sr_out"
cd "$W"
: > f_1.fq.gz
: > f_2.fq.gz
n=0
for r1 in "$GD/$ISO"/illumina/*_1.fastq.gz; do
  [ -e "$r1" ] || { echo "NO_ILLUMINA $ISO" >&2; exit 3; }
  r2=${r1%_1.fastq.gz}_2.fastq.gz
  singularity exec $BIND "$IMG_BB" bbduk.sh -Xmx3g threads=2 in="$r1" in2="$r2" ref="$D/slices.fa" \
    k=25 hdist=1 outm=m_1.fq.gz outm2=m_2.fq.gz overwrite=t 2> "bbduk.$n.log"
  cat m_1.fq.gz >> f_1.fq.gz
  cat m_2.fq.gz >> f_2.fq.gz
  n=$((n+1))
done
rm -f m_1.fq.gz m_2.fq.gz
NR=$(zcat f_1.fq.gz | awk 'END{print NR/4}')
singularity exec $BIND "$IMG_MM" bash -c "minimap2 -ax sr -N 10 -t 2 '$D/slices.fa' f_1.fq.gz f_2.fq.gz \
  | python3 '$D/relocation_iiil_shortreads.py' pileup '$D/slices.tsv' '$ISO' '$D/sr_out/$ISO'"
echo "DONE $ISO pairs_pulled=$NR datasets=$n" >&2
