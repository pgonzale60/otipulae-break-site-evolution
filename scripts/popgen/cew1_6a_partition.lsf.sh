#!/usr/bin/env bash
# 6a J1: GRS window extraction and healed/remaining read partition for CEW1 ONT.
# Windows: each GRS interval +/-10 kb, clipped to contig bounds.
#BSUB -J "cew1_6a_partition"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/partition.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/partition.%J.err
set -euo pipefail

TOL=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
BAM="$TOL/Oscheius_tipulae/analysis/coverage/minimap/ont/nxOscTipu1.1.ont.bam"
REF_GZ="$TOL/Oscheius_tipulae/assembly/curated/nxOscTipu1.1/nxOscTipu1.1.primary.fa.gz"
GRS_BED="$TOL/Oscheius_tipulae/analysis/nxOscTipu1.1/small_rna/qc/grs_intervals.bed"
IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
PY_SCRIPT="$OUT/scripts/cew1_6a_partition.py"
export SINGULARITY_TMPDIR=/tmp

run() { singularity exec --cleanenv -B /lustre -B /software "$IMG" "$@"; }

cd "$OUT"
mkdir -p partition ref

# TOL reference is bgzipped and read-only. Decompress a plain copy into scratch for Clair3 and Sniffles2.
REF="$OUT/ref/nxOscTipu1.1.primary.fa"
if [[ ! -s "$REF.fai" ]]; then
  zcat "$REF_GZ" > "$REF"
  run samtools faidx "$REF"
fi

run samtools view -H "$BAM" \
  | awk -F'\t' '$1=="@SQ"{sub("SN:","",$2); sub("LN:","",$3); print $2"\t"$3}' > partition/contigs.tsv
[[ -s partition/contigs.tsv ]] || { echo "No @SQ lines in $BAM" >&2; exit 1; }

awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR{ln[$1]=$2; next}
  { s=$2-10000; if (s<0) s=0; e=$3+10000; if (e>ln[$1]) e=ln[$1]; print $1,s,e,$4 }' \
  partition/contigs.tsv "$GRS_BED" > partition/windows.bed
cat partition/windows.bed

run samtools view -q 20 -F 2308 -L partition/windows.bed "$BAM" \
  | run python3 "$PY_SCRIPT" partition/contigs.tsv partition

run samtools view -b -N partition/healed.names -q 20 -F 2308 -L partition/windows.bed "$BAM" -o partition/healed.bam
run samtools view -b -N partition/remaining.names -q 20 -F 2308 -L partition/windows.bed "$BAM" -o partition/remaining.bam
run samtools index partition/remaining.bam

cat partition/summary.tsv
echo "Done partition -> $OUT/partition"
