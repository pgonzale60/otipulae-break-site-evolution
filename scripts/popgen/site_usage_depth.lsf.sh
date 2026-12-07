#!/usr/bin/env bash
# #98: Illumina read depth in 1-kb windows over IV:30,000-45,000 and I:10,000-40,000 (nxOscTipu1.2) for the 42-isolate panel,
# plus chromosome mean depth (samtools coverage -q 20). One array task per isolate (index into break_matrix_strains42.txt).
# Submit from $S: mkdir -p depth_profile/logs && bsub < site_usage_depth.lsf.sh
#BSUB -J "su_depth[1-42]"
#BSUB -q normal
#BSUB -n 8
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/site_usage/depth_profile/logs/%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/site_usage/depth_profile/logs/%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/site_usage
BASE=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data
REF=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa
IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
SING=(singularity exec --cleanenv -B /lustre "$IMG")
ST=$(sed -n "${LSB_JOBINDEX}p" "$S/break_matrix_strains42.txt")
IN="$BASE/$ST/illumina"
WD="$S/depth_profile/work/$ST"
mkdir -p "$WD"
parts=()
for r1 in "$IN"/*_1.fastq.gz; do
  r2="${r1%_1.fastq.gz}_2.fastq.gz"; k=$(basename "$r1" _1.fastq.gz)
  test -s "$r2" || { echo "missing mate for $r1" >&2; exit 1; }
  "${SING[@]}" minimap2 -ax sr -t 6 -R "@RG\tID:$k\tSM:$ST\tPL:ILLUMINA" "$S/r1p2/nxOscTipu1.2.sr.mmi" "$r1" "$r2" \
     | "${SING[@]}" samtools sort -@ 2 -o "$WD/$k.part.bam" -
  parts+=("$WD/$k.part.bam")
done
FULL="$WD/$ST.full.bam"
if (( ${#parts[@]} == 1 )); then mv "${parts[0]}" "$FULL"; else "${SING[@]}" samtools merge -f -@ 4 "$FULL" "${parts[@]}"; rm -f "${parts[@]}"; fi
"${SING[@]}" samtools index "$FULL"
"${SING[@]}" samtools coverage -q 20 "$FULL" > "$S/depth_profile/$ST.coverage.tsv"
for R in IV:30001-45000 I:10001-40000; do
  "${SING[@]}" samtools depth -a -Q 20 -r "$R" "$FULL" > "$WD/q20.$R.txt"
  "${SING[@]}" samtools depth -a -Q 0 -r "$R" "$FULL" > "$WD/q0.$R.txt"
done
python3 "$S/site_usage_depth_windows.py" "$ST" "$WD" "$S/depth_profile/$ST.windows.tsv"
rm -rf "$WD"
echo "done $ST"
