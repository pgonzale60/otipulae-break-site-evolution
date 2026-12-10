#!/usr/bin/env bash
# 6b: per END-seq run, DELFIES on the nxOscTipu1.2 BAM (R1 5'-end counts for peak calling: cew1_endseq_fivep_all.lsf.sh).
# Input: popgen_6a/endseq/bam/<run>.nxOscTipu1.2.bam (cew1_endseq_map.lsf.sh). Rows of endseq/runs.tsv: project, run.
#BSUB -J "cew1_endseq_dc[1-16]"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_dc_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_dc_%I.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PG17=/lustre/scratch122/tol/teams/blaxter/users/pg17
DELFIES_SIF=$PG17/singularity_cache/depot.galaxyproject.org-singularity-delfies-0.11.0--pyhdfd78af_0.img
REF=$OUT/ref/nxOscTipu1.2.primary.fa
export SINGULARITY_TMPDIR=/tmp
cd "$OUT/endseq"
read -r PRJ RUN < <(awk -v i="${LSB_JOBINDEX}" 'NR==i{print $1, $2}' runs.tsv)
BAM=bam/$RUN.nxOscTipu1.2.bam
[[ -s "$BAM.bai" ]] || { echo "no BAM for $RUN" >&2; exit 1; }
mkdir -p delfies/"$RUN"
singularity exec --cleanenv -B /lustre "$DELFIES_SIF" delfies --threads 4 --sample_name "$RUN" --telo_forward_seq TTAGGC "$REF" "$BAM" delfies/"$RUN"
echo "DONE $RUN"
