#!/usr/bin/env bash
# FIMO of the nxOscTipu1.1 foci_motif best motif (cbm_foci_motif/best_motif.meme) on nxOscTipu1.1 (control) and nxOscTipu1.2, then
# compare the top loci after lifting 1.1 -> 1.2 (cew1_fimo_compare.py).
#BSUB -J "cew1_fimo_1112"
#BSUB -q normal
#BSUB -n 2
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/fimo_1112.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/fimo_1112.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PG17=/lustre/scratch122/tol/teams/blaxter/users/pg17
TOLD=$PG17/tol_nematodes/Oscheius_tipulae
MEME_SIF=$PG17/singularity_cache/depot.galaxyproject.org-singularity-meme-5.5.9--pl5321he99cc7f_1.img
PY=$PG17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
MOTIF=$TOLD/analysis/nxOscTipu1.1/cbm_foci_motif/best_motif.meme
export SINGULARITY_TMPDIR=/tmp
cd "$OUT"; mkdir -p motif
for V in 1.1 1.2; do
  singularity exec --cleanenv -B /lustre "$MEME_SIF" fimo --text --thresh 1e-5 --verbosity 1 "$MOTIF" "ref/nxOscTipu$V.primary.fa" > "motif/fimo_$V.tsv"
  echo "fimo $V: $(grep -vc '^#' motif/fimo_$V.tsv) lines"
done
singularity exec --cleanenv -B /lustre "$PY" python3 scripts/cew1_fimo_compare.py ref/edits.tsv motif/fimo_1.1.tsv motif/fimo_1.2.tsv \
  "$TOLD/analysis/nxOscTipu1.1/cbm_foci_motif/foci_sites.tsv" motif/fimo_1112 40
echo DONE
