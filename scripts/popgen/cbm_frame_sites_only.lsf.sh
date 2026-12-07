#!/usr/bin/env bash
# #98 sensitivity frame: nxOscTipu1.1 plus only the five break-site corrections; rerun analysis 3
# (cbm_min_substitutions.py: site scores, thresholds, best non-site loci, minimum substitutions) on that genome.
# Stage as for cbm_frame_1p2.lsf.sh.
#BSUB -J "cbm_sites_only"
#BSUB -q normal
#BSUB -n 1
#BSUB -M 12000
#BSUB -R "select[mem>12000] rusage[mem=12000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/frame_1p2/logs/sites_only.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/frame_1p2/logs/sites_only.%J.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/frame_1p2
REF=$S/popgen_6a/ref
I=$D/inputs
cd "$D"
mkdir -p out/sites_only
python3 scripts/cbm_frame_1p2.py subset $REF/edits.tsv $REF/nxOscTipu1.1.primary.fa $I/site_ids.tsv \
  out/sites_only/nxOscTipu1.1_siteedits.fa out/sites_only/site_ids_siteedits.tsv
python3 scripts/cbm_min_substitutions.py $I/nxOscTipu1.2.cbm_hit_r25.meme out/sites_only/nxOscTipu1.1_siteedits.fa \
  out/sites_only/site_ids_siteedits.tsv out/sites_only/min_subs
rm out/sites_only/nxOscTipu1.1_siteedits.fa
echo DONE
