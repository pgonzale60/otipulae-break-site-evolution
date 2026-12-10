#!/usr/bin/env bash
# MEME grid (foci_motif.py, issue #154: four configs, largest gap wins) trained on FIMO-hit-centred windows of the 12 break sites.
# Task 1 = nxOscTipu1.1 control, task 2 = nxOscTipu1.2. Sites come from motif/fimo_1112.top_loci.tsv (cew1_hit_foci.py).
# Depth windows, segments and core baseline are the nxOscTipu1.1 pde_reconnaissance files for both (positions shift by <= 317 bp on 1.2;
# replace the depth with mosdepth of the 1.2 ONT BAM when available).
#BSUB -J "cew1_hit_meme[1-2]"
#BSUB -q normal
#BSUB -n 8
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/hit_meme_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/hit_meme_%I.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PG17=/lustre/scratch122/tol/teams/blaxter/users/pg17
TOLD=$PG17/tol_nematodes/Oscheius_tipulae
REC=$TOLD/analysis/nxOscTipu1.1/pdefinisher/pde_reconnaissance
MEME_SIF=$PG17/singularity_cache/depot.galaxyproject.org-singularity-meme-5.5.9--pl5321he99cc7f_1.img
export SINGULARITY_TMPDIR=/tmp
cd "$OUT"
if [[ "$LSB_JOBINDEX" == 1 ]]; then V=1.1; else V=1.2; fi
D=motif/hit_meme_$V
rm -rf "$D"; mkdir -p "$D"
python3 scripts/cew1_hit_foci.py motif/fimo_1112.top_loci.tsv "$V" "$D/hit_foci_S2G.tsv"
python3 scripts/foci_motif.py \
  --assembly-id "nxOscTipu${V}_hit" \
  --genome "ref/nxOscTipu$V.primary.fa" \
  --s2g "$D/hit_foci_S2G.tsv" \
  --segments "$REC/nxOscTipu1.1.pde_segments.bed" \
  --depth "$REC/nxOscTipu1.1.regions.bed.gz" \
  --grs-summary "$REC/nxOscTipu1.1.final.grs_summary.tsv" \
  --outdir "$D/out" --workdir "$D/work" \
  --meme "singularity exec -B /lustre $MEME_SIF meme" \
  --threads 8 --code-version "$(cat scripts/foci_motif.version)"
echo DONE
