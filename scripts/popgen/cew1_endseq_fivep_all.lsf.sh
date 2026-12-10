#!/usr/bin/env bash
# 6b: per END-seq run, stranded R1 5'-end counts at any MAPQ plus bwa XA alternative locations -> endseq/fivep_all/<run>.tsv.gz
# Needs endseq/bam/<run>.nxOscTipu1.2.bam. Rows of endseq/runs.tsv: project, run.
#BSUB -J "cew1_fivep_all[1-16]"
#BSUB -q normal
#BSUB -n 2
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/fivep_all_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/fivep_all_%I.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PG17=/lustre/scratch122/tol/teams/blaxter/users/pg17
PY_SIF=$PG17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
SAM_SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/samtools/1.20--h50ea8bc_0/quay.io-biocontainers-samtools-1.20--h50ea8bc_0-sha256:d0ebd10e887e3ddd02d071f1ca7b649dc90dc6fb99a5ffd0f5ebf8611a1f92cc.sif
cd "$OUT/endseq"
read -r PRJ RUN < <(awk -v i="${LSB_JOBINDEX}" 'NR==i{print $1, $2}' runs.tsv)
mkdir -p fivep_all
# R1 (0x40); drop unmapped, secondary, supplementary, QC-fail, duplicate (0xF04); no MAPQ filter
singularity exec --cleanenv -B /lustre "$SAM_SIF" samtools view -@ 1 -f 0x40 -F 0xF04 "bam/$RUN.nxOscTipu1.2.bam" \
  | singularity exec --cleanenv -B /lustre "$PY_SIF" python3 "$OUT/scripts/cew1_endseq_fivep_all.py" - "fivep_all/$RUN.tsv.gz"
echo "DONE $RUN"
