#!/usr/bin/env bash
# Healing side at the 25 CEW1 break sites in END-seq: one array task per row of popgen_6a/endseq/runs.tsv (project, run).
# Run from $SCRATCH/Oscheius_tipulae/popgen_6a/endseq/heal_side with scripts/cew1_endseq_heal_side.py and
# inputs/{site_ids.tsv,site_orientation.tsv,run_meta.tsv} staged from the repository (run_meta.tsv =
# scripts/popgen/cew1_endseq_run_meta.tsv); BAMs are those of cew1_endseq_map.lsf.sh.
# Afterwards: python3 scripts/cew1_endseq_heal_side.py summarise inputs/run_meta.tsv out scan/*.tsv
#BSUB -J "cew1_endseq_heal_side[1-16]"
#BSUB -q yesterday
#BSUB -n 1
#BSUB -M 2000
#BSUB -R "select[mem>2000] rusage[mem=2000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_heal_side_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_heal_side_%I.%J.err
set -euo pipefail
E=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/endseq
SAM_SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/samtools/1.20--h50ea8bc_0/quay.io-biocontainers-samtools-1.20--h50ea8bc_0-sha256:d0ebd10e887e3ddd02d071f1ca7b649dc90dc6fb99a5ffd0f5ebf8611a1f92cc.sif
export SINGULARITY_TMPDIR=/tmp

cd "$E/heal_side"
read -r PRJ RUN < <(awk -v i="${LSB_JOBINDEX}" 'NR==i{print $1, $2}' "$E/runs.tsv")
[[ -n "${RUN:-}" ]] || { echo "No run for index ${LSB_JOBINDEX}" >&2; exit 1; }
# Sensitivity runs: bsub -env "all,HEAL_MIN_CLIP=12,HEAL_UNITS=2,HEAL_SCAN_DIR=scan_clip12_u2" < this script
SCAN_DIR=${HEAL_SCAN_DIR:-scan}
mkdir -p "$SCAN_DIR"
python3 scripts/cew1_endseq_heal_side.py scan "$E/bam/$RUN.nxOscTipu1.2.bam" "$RUN" inputs/site_ids.tsv \
  inputs/site_orientation.tsv "$SCAN_DIR/$RUN.tsv" singularity exec -B /lustre "$SAM_SIF" samtools
echo "DONE $RUN ($PRJ)"
