#!/usr/bin/env bash
# Genome depth per panel sample from the FASTQ the cbmdiscovery run used (#98 analysis 1).
# bsub < cbm_panel_fastq_depth.lsf.sh ; one array element per samplesheet row. Output: $S/site_map/depth/<sample>.tsv
#BSUB -J cbmdepth[1-43]
#BSUB -q normal
#BSUB -n 1
#BSUB -M 2000
#BSUB -R "select[mem>2000] rusage[mem=2000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/cbmdiscovery_stage1/site_map/depth/%J.%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/cbmdiscovery_stage1/site_map/depth/%J.%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/cbmdiscovery_stage1
O=$S/site_map/depth
mkdir -p "$O"
row=$(sed -n "$((LSB_JOBINDEX + 1))p" "$S/samplesheet.csv")
IFS=, read -r sample species tolid platform r1 r2 <<< "$row"
{
  printf 'sample\treads\tbases\n'
  for f in "$r1" "$r2"; do
    [ -n "$f" ] || continue
    zcat "$f" | awk -v s="$sample" 'NR%4==2{n++; b+=length($0)} END{printf "%s\t%d\t%d\n", s, n, b}'
  done | awk -F'\t' -v s="$sample" '{n+=$2; b+=$3} END{printf "%s\t%d\t%d\n", s, n, b}'
} > "$O/$sample.tsv"
