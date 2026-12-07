#!/usr/bin/env bash
# #98 frame unification: move the GBE draft's nxOscTipu1.1 results onto nxOscTipu1.2 and the 1.2 PWM (cbm_frame_1p2.py).
# Stage first into $D/inputs: nxOscTipu1.2.cbm_hit_r25.meme, thresholds.tsv, site_ids.tsv, site_consensus_reads.tsv,
# genomes21.tsv, grs_intervals.bed, plus scripts/{cbm_frame_1p2.py,cbm_min_substitutions.py,cew1_non_telomeric_grs.py}.
#BSUB -J "cbm_frame_1p2"
#BSUB -q normal
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/frame_1p2/logs/frame.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/frame_1p2/logs/frame.%J.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/frame_1p2
REF=$S/popgen_6a/ref
I=$D/inputs
cd "$D"
mkdir -p out
P="python3 scripts/cbm_frame_1p2.py"
$P grs $REF/edits.tsv $I/grs_intervals.bed $REF/nxOscTipu1.2.primary.fa.fai out/grs_intervals_1p2.bed
gzip -c $REF/nxOscTipu1.2.primary.fa > out/nxOscTipu1.2.primary.fa.gz
python3 scripts/cew1_non_telomeric_grs.py --fasta out/nxOscTipu1.2.primary.fa.gz --bed out/grs_intervals_1p2.bed \
  --out out/grs_non_telomeric_1p2.tsv
rm out/nxOscTipu1.2.primary.fa.gz
$P te $I/nxOscTipu1.2.cbm_hit_r25.meme $I/thresholds.tsv $S/te_poly_control/out/te_svs.fa out/te_svs_1p2.tsv
$P panscan $I/nxOscTipu1.2.cbm_hit_r25.meme $I/thresholds.tsv $REF/edits.tsv $REF/nxOscTipu1.2.primary.fa \
  $I/site_ids.tsv $I/site_consensus_reads.tsv out/panscan_1p2.tsv
$P genomes $I/nxOscTipu1.2.cbm_hit_r25.meme $I/thresholds.tsv $REF/nxOscTipu1.2.primary.fa $I/site_ids.tsv \
  $I/genomes21.tsv out/genome_loci_1p2.tsv
echo DONE
