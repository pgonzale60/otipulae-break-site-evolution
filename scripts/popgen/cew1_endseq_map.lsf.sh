#!/usr/bin/env bash
# 6b: map one END-seq run to the patched reference nxOscTipu1.2, one array task per row of popgen_6a/endseq/runs.tsv
# (project, run). Same command as analysis/endseq_common01/map_endseq.sh (bwa 0.7.18 mem, default parameters, samtools sort), so
# the XA alternative-hit tags are kept and multimappers stay visible. Reads are the staged fastq under $TOL/.../endseq (read only).
#BSUB -J "cew1_endseq_map[1-16]"
#BSUB -q normal
#BSUB -n 8
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_map_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_map_%I.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
FQ=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/endseq
BWA_SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/bwa/0.7.18--he4a0461_1/quay.io-biocontainers-bwa-0.7.18--he4a0461_1-sha256:239581ff47177f05f40d82709cf4bb9f0b391a729e1e299b82c6516f04cb69a4.sif
SAM_SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/samtools/1.20--h50ea8bc_0/quay.io-biocontainers-samtools-1.20--h50ea8bc_0-sha256:d0ebd10e887e3ddd02d071f1ca7b649dc90dc6fb99a5ffd0f5ebf8611a1f92cc.sif
REF=$OUT/ref/nxOscTipu1.2.primary.fa
export SINGULARITY_TMPDIR=/tmp

cd "$OUT/endseq"
read -r PRJ RUN < <(awk -v i="${LSB_JOBINDEX}" 'NR==i{print $1, $2}' runs.tsv)
[[ -n "${RUN:-}" ]] || { echo "No run for index ${LSB_JOBINDEX}" >&2; exit 1; }
mkdir -p bam
R1=$FQ/$PRJ/${RUN}_1.fastq.gz; R2=$FQ/$PRJ/${RUN}_2.fastq.gz
[[ -s "$R1" && -s "$R2" ]] || { echo "missing fastq for $RUN" >&2; exit 1; }
singularity exec -B /lustre "$BWA_SIF" bwa mem -t "${LSB_DJOB_NUMPROC:-8}" "$REF" "$R1" "$R2" \
  | singularity exec -B /lustre "$SAM_SIF" samtools sort -@ 4 -m 2G -o "bam/$RUN.nxOscTipu1.2.bam" -
singularity exec -B /lustre "$SAM_SIF" samtools index -@ 4 "bam/$RUN.nxOscTipu1.2.bam"
singularity exec -B /lustre "$SAM_SIF" samtools flagstat "bam/$RUN.nxOscTipu1.2.bam" | tee "bam/$RUN.nxOscTipu1.2.flagstat"
echo "DONE $RUN"
