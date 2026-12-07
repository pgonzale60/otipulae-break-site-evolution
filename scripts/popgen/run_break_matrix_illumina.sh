#!/usr/bin/env bash
# Break calls for all 42 Illumina-WGS O. tipulae isolates (#337), full-CEW1 caller (#333 / PR #307 rule).
# One LSF array task per isolate; index into break_matrix_strains42.txt (copied to $SRC).
# Per isolate:
#   1. telomere-read BAM vs CEW1: reused from t6_t7b_rerun/work where present (identical reads and
#      mapping), otherwise built here (Illumina telomere-containing reads, minimap2 -ax sr, -F 0x904).
#   2. caller -> per_strain/<ST>.calls.tsv
#   3. all Illumina reads vs CEW1 -> local depth at each canonical site (+/-100 bp, MAPQ >= 20)
#      and chromosome mean depth -> per_strain/<ST>.depth.tsv
# Submit (Farm22): mkdir -p $OUT/logs && bsub < run_break_matrix_illumina.sh
#BSUB -J "bmx[1-42]"
#BSUB -q normal
#BSUB -n 8
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/logs/bm_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/logs/bm_%I.err
set -euo pipefail

OUT="/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina"
SRC="$OUT/src"
BASE="/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data"
REUSE="${REUSE:-/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/t6_t7b_rerun/work}"
CEW1_FA="/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/p2c_flank_trees/cew1.fa"
MAP_IMG="/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img"
BED="$SRC/cew1_itr_blacklist_pm200bp.bed"

ST=$(sed -n "${LSB_JOBINDEX}p" "$SRC/break_matrix_strains42.txt")
IN="$BASE/$ST/illumina"
WD="$OUT/work/$ST"
mkdir -p "$WD" "$OUT/per_strain"
SING=(singularity exec --cleanenv -B /lustre "$MAP_IMG")
TELO_BAM="$WD/$ST.cew1.bam"

echo "isolate $ST  reads: $(ls "$IN"/*.fastq.gz | wc -l) files"

# 1. telomere-read BAM
if [[ -s "$REUSE/$ST/$ST.cew1.bam" ]]; then
    ln -sf "$REUSE/$ST/$ST.cew1.bam" "$TELO_BAM"
    ln -sf "$REUSE/$ST/$ST.cew1.bam.bai" "$TELO_BAM.bai"
    echo "reused telomere BAM from t6_t7b_rerun"
else
    TELO="$WD/$ST.telo.fa"
    zcat "$IN"/*.fastq.gz | awk 'NR%4==2' | grep -iE '(TTAGGC|GCCTAA){2,}' \
        | awk '{print ">"NR"\n"$0}' > "$TELO" || true
    "${SING[@]}" minimap2 -ax sr -t 4 "$CEW1_FA" "$TELO" \
        | "${SING[@]}" samtools view -b -F 0x904 - \
        | "${SING[@]}" samtools sort -o "$TELO_BAM" -
    "${SING[@]}" samtools index "$TELO_BAM"
    rm -f "$TELO"
fi

# 2. caller
python3 "$SRC/p2d_full_cew1_break_caller.py" --bam-spec "$ST=$TELO_BAM" \
    --blacklist-bed "$BED" --out-tsv "$OUT/per_strain/$ST.calls.tsv"

# 3. all reads vs CEW1 for local depth (one minimap2 run per read pair, merged)
FULL="$WD/$ST.full.bam"
parts=()
for r1 in "$IN"/*_1.fastq.gz; do
    r2="${r1%_1.fastq.gz}_2.fastq.gz"
    k=$(basename "$r1" _1.fastq.gz)
    test -s "$r2" || { echo "missing mate for $r1" >&2; exit 1; }
    part="$WD/$k.part.bam"
    "${SING[@]}" minimap2 -ax sr -t 6 -R "@RG\tID:$k\tSM:$ST\tPL:ILLUMINA" "$CEW1_FA" "$r1" "$r2" \
        | "${SING[@]}" samtools sort -@ 2 -o "$part" -
    parts+=("$part")
done
if (( ${#parts[@]} == 1 )); then
    mv "${parts[0]}" "$FULL"
else
    "${SING[@]}" samtools merge -f -@ 4 "$FULL" "${parts[@]}"
    rm -f "${parts[@]}"
fi
"${SING[@]}" samtools index "$FULL"

"${SING[@]}" samtools coverage -q 20 "$FULL" > "$WD/$ST.coverage.tsv"
awk -F'\t' -v OFS='\t' 'NR>1{split($2,a,"-"); print a[1], $3-101, $3+100, $2}' \
    "$OUT/per_strain/$ST.calls.tsv" > "$WD/canon.bed"
"${SING[@]}" samtools depth -a -Q 20 -b "$WD/canon.bed" "$FULL" > "$WD/$ST.canon_depth.txt"

python3 "$SRC/break_matrix.py" depth --calls "$OUT/per_strain/$ST.calls.tsv" \
    --coverage "$WD/$ST.coverage.tsv" --depth "$WD/$ST.canon_depth.txt" \
    --out "$OUT/per_strain/$ST.depth.tsv"

rm -f "$FULL" "$FULL.bai"
echo "done $ST"
