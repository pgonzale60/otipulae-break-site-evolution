#!/usr/bin/env bash
# 6b: bwa index of the patched reference nxOscTipu1.2 (popgen_6a/ref/nxOscTipu1.2.primary.fa), with the bwa 0.7.18 that mapped
# the original END-seq BAMs (analysis/endseq_common01/map_endseq.sh), so 1.1 and 1.2 mappings are comparable.
#BSUB -J "cew1_endseq_index"
#BSUB -q normal
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_index.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_index.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
BWA_SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/bwa/0.7.18--he4a0461_1/quay.io-biocontainers-bwa-0.7.18--he4a0461_1-sha256:239581ff47177f05f40d82709cf4bb9f0b391a729e1e299b82c6516f04cb69a4.sif
export SINGULARITY_TMPDIR=/tmp
singularity exec -B /lustre "$BWA_SIF" bwa index "$OUT/ref/nxOscTipu1.2.primary.fa"
echo DONE
