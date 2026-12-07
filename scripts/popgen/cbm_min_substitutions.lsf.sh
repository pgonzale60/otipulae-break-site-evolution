#!/usr/bin/env bash
# Analysis 3 (#98): minimum substitutions to CBM strength on nxOscTipu1.2 (cbm_min_substitutions.py).
# Stage first: scripts/cbm_min_substitutions.py, min_subs/inputs/{nxOscTipu1.2.cbm_hit_r25.meme,site_ids.tsv,iv_2018770_alleles.tsv}
# (copies of configs/motifs/, results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv and of the
# allele table in results/UNFROZEN/popgen/break_motif_origin/min_substitutions/inputs/; extraction in its MANIFEST.yaml).
#BSUB -J "cbm_min_subs"
#BSUB -q normal
#BSUB -n 1
#BSUB -M 12000
#BSUB -R "select[mem>12000] rusage[mem=12000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/min_subs.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/min_subs.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
cd "$OUT"
python3 scripts/cbm_min_substitutions.py min_subs/inputs/nxOscTipu1.2.cbm_hit_r25.meme ref/nxOscTipu1.2.primary.fa \
  min_subs/inputs/site_ids.tsv min_subs/out min_subs/inputs/iv_2018770_alleles.tsv
echo DONE
