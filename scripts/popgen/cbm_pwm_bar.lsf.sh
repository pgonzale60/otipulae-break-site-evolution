#!/usr/bin/env bash
# #98 pwm_bar: min-substitution scan + nearest-site annotation for one PWM on Farm22.
# Submit (small request, one job per PWM):
#   bsub -q normal -n 1 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -J pwmbar_NAME -o logs/NAME.%J.out -e logs/NAME.%J.err \
#        "bash scripts/cbm_pwm_bar.lsf.sh NAME inputs/NAME.meme [EXTRA_BARS]"
# Run from $SCRATCH/Oscheius_tipulae/popgen_6a/pwm_bar with scripts/, inputs/{site_ids.tsv,alleles.tsv,NAME.meme}, ../ref/nxOscTipu1.2.primary.fa.
set -euo pipefail
NAME=$1; MEME=$2; export CBM_EXTRA_BARS=${3:-}; export CBM_LIST_K=${CBM_LIST_K:-3}
GENOME=../ref/nxOscTipu1.2.primary.fa
python3 scripts/cbm_min_substitutions.py "$MEME" "$GENOME" inputs/site_ids.tsv "out/$NAME" inputs/alleles.tsv
python3 scripts/cbm_pwm_bar_nearest.py "$MEME" "$GENOME" inputs/site_ids.tsv "out/$NAME/listed_windows.tsv" "out/$NAME/listed_windows_annot.tsv"
echo DONE
