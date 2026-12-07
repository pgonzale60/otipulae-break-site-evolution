#!/usr/bin/env bash
# 6a J3: Sniffles2 on remaining reads, one array task per GRS window (+/-10 kb).
#BSUB -J "cew1_6a_sniffles[1-12]"
#BSUB -q normal
#BSUB -n 2
#BSUB -M 12000
#BSUB -R "select[mem>12000] rusage[mem=12000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/sniffles_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/sniffles_%I.%J.err
set -euo pipefail

OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
SAM_IMG=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/samtools/1.20--h50ea8bc_0/quay.io-biocontainers-samtools-1.20--h50ea8bc_0-sha256:d0ebd10e887e3ddd02d071f1ca7b649dc90dc6fb99a5ffd0f5ebf8611a1f92cc.sif
SNF_IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/depot.galaxyproject.org-singularity-sniffles-2.8.0--pyhdfd78af_0.img
export SINGULARITY_TMPDIR=/tmp

cd "$OUT"
read -r CHR START END NAME < <(awk -v i="${LSB_JOBINDEX}" 'NR==i{print $1, $2, $3, $4}' partition/windows.bed)
[[ -n "${NAME:-}" ]] || { echo "No window for index ${LSB_JOBINDEX}" >&2; exit 1; }

WIN_DIR="sniffles/${NAME}"
mkdir -p "$WIN_DIR"
WIN_BAM="$WIN_DIR/${NAME}.remaining.bam"

singularity exec --cleanenv -B /lustre -B /software "$SAM_IMG" samtools view -b \
  -o "$WIN_BAM" "$OUT/partition/remaining.bam" "${CHR}:$((START + 1))-${END}"
singularity exec --cleanenv -B /lustre -B /software "$SAM_IMG" samtools index "$WIN_BAM"

singularity exec --cleanenv -B /lustre -B /software "$SNF_IMG" sniffles \
  --input "$WIN_BAM" \
  --vcf "$WIN_DIR/${NAME}.sv.vcf" \
  --reference "$OUT/ref/nxOscTipu1.1.primary.fa" \
  --threads "${LSB_DJOB_NUMPROC:-4}"

echo "Done Sniffles2 window $NAME -> $OUT/$WIN_DIR"
