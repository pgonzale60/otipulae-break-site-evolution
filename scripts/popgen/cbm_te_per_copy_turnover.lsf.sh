#!/usr/bin/env bash
# #98 analysis 9d: align the 20 isolate assemblies to nxOscTipu1.2 with the TE-control settings
# (minimap2 -x asm20 -c --eqx --secondary=no; keep primary, MAPQ >= 20, aligned_len >= 5 kb) and write alignment blocks + deletion gaps.
# Stage first into $D/inputs: genomes21.tsv and scripts/cbm_te_per_copy_turnover.py. Submit: bsub < this script.
#BSUB -J "te9d_aln[1-20]%7"
#BSUB -q yesterday
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/te_per_copy_9d/logs/aln.%J.%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/te_per_copy_9d/logs/aln.%J.%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/te_per_copy_9d
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/minimap2/2.28--he4a0461_1/quay.io-biocontainers-minimap2-2.28--he4a0461_1-sha256:c97a8030f7ef3112e4dac6ace59af9931aec0386725e3c3f3ec30abcda804bd9.sif
cd "$D"
mkdir -p aln
# genomes21.tsv: row 1 header, row 2 CEW1; isolate k (1..20) is row k + 2
read -r ISO FA < <(awk -F'\t' -v k="$((LSB_JOBINDEX + 2))" 'NR==k {print $2, $3}' inputs/genomes21.tsv)
echo "isolate $ISO genome $FA"
singularity exec -B /lustre:/lustre "$SIF" minimap2 -x asm20 -c --eqx --secondary=no -t 1 "$REF" "$FA" \
  | python3 inputs/cbm_te_per_copy_turnover.py paf "$ISO" "aln/$ISO"
echo DONE
