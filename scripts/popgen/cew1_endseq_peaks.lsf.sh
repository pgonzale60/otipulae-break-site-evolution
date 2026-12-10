#!/usr/bin/env bash
# END-seq peaks v3 on endseq/fivep_all (cew1_endseq_peaks.py); loci list from endseq/loci_counts.tsv.
#BSUB -J "cew1_endseq_peaks"
#BSUB -q normal
#BSUB -n 1
#BSUB -M 48000
#BSUB -R "select[mem>48000] rusage[mem=48000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_peaks.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/endseq_peaks.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PY_SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
cd "$OUT/endseq"
mkdir -p peaks
awk -F'\t' 'BEGIN{OFS="\t";print "locus","class","contig","mid_1.2"} NR>1 && !s[$1]++{print $1,$2,$3,$5}' loci_counts.tsv > peaks/loci_1.2.tsv
singularity exec --cleanenv -B /lustre "$PY_SIF" python3 "$OUT/scripts/cew1_endseq_peaks.py" fivep_all "$OUT/ref/nxOscTipu1.2.primary.fa" "$OUT/scripts/cew1_endseq_run_meta.tsv" peaks/loci_1.2.tsv peaks/endseq_nxOscTipu1.2
echo DONE
