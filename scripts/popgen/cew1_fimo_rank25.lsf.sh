#!/usr/bin/env bash
# FIMO of the motif retrained on 1.2 hit-centred windows (motif/hit_meme_1.2/out/best_motif.meme) on nxOscTipu1.2; rank the 25 curated loci.
#BSUB -J "cew1_fimo_rank25"
#BSUB -q normal
#BSUB -n 1
#BSUB -M 4000
#BSUB -R "select[mem>4000] rusage[mem=4000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/fimo_rank25.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/fimo_rank25.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PG17=/lustre/scratch122/tol/teams/blaxter/users/pg17
MEME_SIF=$PG17/singularity_cache/depot.galaxyproject.org-singularity-meme-5.5.9--pl5321he99cc7f_1.img
cd "$OUT"
singularity exec --cleanenv -B /lustre "$MEME_SIF" fimo --text --thresh 1e-5 --verbosity 1 motif/hit_meme_1.2/out/best_motif.meme ref/nxOscTipu1.2.primary.fa > motif/fimo_1.2_retrained.tsv
python3 scripts/cew1_fimo_rank25.py motif/fimo_1.2_retrained.tsv endseq/peaks_v3/loci_1.2.tsv > motif/rank25_retrained.txt
python3 scripts/cew1_fimo_rank25.py motif/fimo_1.2.tsv endseq/peaks_v3/loci_1.2.tsv > motif/rank25_orig.txt
echo DONE
