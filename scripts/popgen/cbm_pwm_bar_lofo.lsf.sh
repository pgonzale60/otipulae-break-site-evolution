#!/usr/bin/env bash
# #98 pwm_bar d: LOFO negatives scan. Run from $SCRATCH/Oscheius_tipulae/popgen_6a/pwm_bar (scripts/, lofo/, inputs/site_ids.tsv).
#   bsub -q normal -n 1 -M 3000 -R "select[mem>3000] rusage[mem=3000]" -J lofo_SCHEME_WIDTH -o logs/lofo_SCHEME_WIDTH.%J.out -e logs/lofo_SCHEME_WIDTH.%J.err \
#        "bash scripts/cbm_pwm_bar_lofo.lsf.sh SCHEME_WIDTH"        e.g. flank_w33
set -euo pipefail
python3 scripts/cbm_pwm_bar_lofo.py "lofo/$1" ../ref/nxOscTipu1.2.primary.fa inputs/site_ids.tsv "out/lofo_$1.tsv"
echo DONE
