#!/usr/bin/env bash
# 6a J2: Clair3 (ONT) on remaining reads, one array task per GRS window (+/-10 kb).
#BSUB -J "cew1_6a_clair3[1-12]"
#BSUB -q normal
#BSUB -n 2
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/clair3_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/clair3_%I.%J.err
set -euo pipefail

OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
CLAIR_IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/hkubal-clair3-v1.2.0.sif
export SINGULARITY_TMPDIR=/tmp

cd "$OUT"
read -r CHR START END NAME < <(awk -v i="${LSB_JOBINDEX}" 'NR==i{print $1, $2, $3, $4}' partition/windows.bed)
[[ -n "${NAME:-}" ]] || { echo "No window for index ${LSB_JOBINDEX}" >&2; exit 1; }

WIN_OUT="clair3/${NAME}"
mkdir -p "$WIN_OUT"
printf '%s\t%s\t%s\n' "$CHR" "$START" "$END" > "$WIN_OUT/window.bed"
# Clair3 has no --ctg_start/--ctg_end; restrict calling with a one-line BED (0-based, as windows.bed).
singularity exec --cleanenv -B /lustre -B /software "$CLAIR_IMG" run_clair3.sh \
  --bam_fn="$OUT/partition/remaining.bam" \
  --ref_fn="$OUT/ref/nxOscTipu1.1.primary.fa" \
  --threads="${LSB_DJOB_NUMPROC:-4}" \
  --platform=ont \
  --model_path=/opt/models/ont \
  --ctg_name="$CHR" \
  --bed_fn="$WIN_OUT/window.bed" \
  --include_all_ctgs \
  --output="$WIN_OUT"

echo "Done Clair3 window $NAME ($CHR:$((START + 1))-$END) -> $OUT/$WIN_OUT"
