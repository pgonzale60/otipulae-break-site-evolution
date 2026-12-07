#!/usr/bin/env bash
# #98 analysis 2b: each strain's own allele at the S6 entries (s6_strain_alleles.py consensus), one task per strain.
# Stage into $D: targets.tsv, windows_2kb.fa, strains.txt (s6_strain_alleles.py targets) and scripts/s6_strain_alleles.py.
# S6_DIR overrides $D (another strain set on the same targets; pass -J/-o/-e on the bsub line to match).
# Per strain: BBDuk (k=31, hdist=0) against the +-2 kb windows -> minimap2 -ax sr to the full nxOscTipu1.2 ->
# samtools view -F 0x904 -> consensus. DF5062 uses both Illumina datasets.
# REUSE_READS=1 skips BBDuk and remaps the work/<strain>/f_{1,2}.fq.gz of an earlier run (targets.tsv regions unchanged).
#BSUB -J "s6_alleles[1-24]"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/s6_strain_alleles/logs/%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/s6_strain_alleles/logs/%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=${S6_DIR:-$S/s6_strain_alleles}
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
GD=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data
CACHE=/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity
IMG_BB=$CACHE/bbmap-39.10--h92535d8_0.img
IMG_MM=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img
BIND="-B /lustre -B /nfs"
export SINGULARITY_TMPDIR=/tmp

ISO=$(sed -n "${LSB_JOBINDEX}p" "$D/strains.txt")
W=$D/work/$ISO
mkdir -p "$W" "$D/out"
cd "$W"
if [ "${REUSE_READS:-0}" != 1 ]; then
  : > f_1.fq.gz
  : > f_2.fq.gz
  for r1 in "$GD/$ISO"/illumina/*_1.fastq.gz; do
    r2=${r1%_1.fastq.gz}_2.fastq.gz
    singularity exec $BIND "$IMG_BB" bbduk.sh -Xmx12g threads=4 in="$r1" in2="$r2" ref="$D/windows_2kb.fa" \
      k=31 hdist=0 outm=m_1.fq.gz outm2=m_2.fq.gz overwrite=t 2> "bbduk.$(basename "$r1" _1.fastq.gz).log"
    cat m_1.fq.gz >> f_1.fq.gz
    cat m_2.fq.gz >> f_2.fq.gz
  done
  rm -f m_1.fq.gz m_2.fq.gz
fi
singularity exec $BIND "$IMG_MM" minimap2 -ax sr -t 4 "$REF" f_1.fq.gz f_2.fq.gz \
  | singularity exec $BIND "$IMG_MM" samtools view -F 0x904 - \
  | python3 "$D/scripts/s6_strain_alleles.py" consensus "$D/targets.tsv" "$ISO" "$D/out/$ISO.consensus.tsv"
echo DONE "$ISO"
