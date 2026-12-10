#!/usr/bin/env bash
# #98 9b own-frame read check at the 12 canonical sites in each CEZ/DF isolate (array index = genomes21 row - 1).
# cbm_own_frame.py locate finds each site in the isolate's own verified_genome.fa from the CEW1 flank PAF, falling back
# to the isolate's contig ends aligned to nxOscTipu1.2 (ends.paf, minimap2 asm20) where the flank gives no motif; the
# isolate's registered ONT BAM on that assembly (no remapping) is read over each located region and classed by
# cbm_locus_healed.py: healed junctions, uncut spanning reads and per-position base counts at the target 33-mer
# +-TPAD bp. BAMS is a TSV (isolate, BAM) written from the registry at submit time:
#   python3 scripts/pde_registry.py read-artifacts --taxon Oscheius_tipulae --scope full_reads --kind bam \
#     | awk -F'\t' '$4 ~ /issue353_cbm_hunt\/ont_bam/ {print $1"\t"$4}' > bams.tsv
# Run from $D/own_frame with BAMS set: BAMS=$D/own_frame/bams.tsv bsub < cbm_own_frame.lsf.sh
#BSUB -J "cbm_own_frame[1-20]"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/own_frame/logs/%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/own_frame/logs/%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table
GEN=$S/issue353_cbm_hunt/genomes21.tsv
MEME=/lustre/scratch122/tol/teams/blaxter/users/pg17/workflows/otipulae-break-site-evolution/configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme
CEW1_FA=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
X=(singularity exec --cleanenv -B /lustre "$SIF")
export SINGULARITY_TMPDIR=/tmp
TPAD=10

IDX=$(( ${LSB_JOBINDEX:-1} + 1 ))   # skip CEW1 (row 1)
read -r _ ISO REF _ < <(awk -F'\t' -v i="$IDX" 'NR==i+1{print}' "$GEN")
ONT_BAM=$(awk -F'\t' -v i="$ISO" '$1==i{print $2}' "$BAMS")
[[ -s "$ONT_BAM" ]] || { echo "no registered ONT BAM for $ISO" >&2; exit 1; }
"${X[@]}" samtools view -H "$ONT_BAM" | grep -q "^@PG.*$REF" || { echo "$ONT_BAM not mapped to $REF" >&2; exit 1; }

O=$D/own_frame/$ISO
mkdir -p "$O"
cd "$O"
"${X[@]}" python3 "$D/own_frame/cbm_own_frame.py" ends "$REF" ends.fa
"${X[@]}" minimap2 -x asm20 -t 4 "$CEW1_FA" ends.fa > ends.paf 2> /dev/null
rm ends.fa
"${X[@]}" python3 "$D/own_frame/cbm_own_frame.py" locate "$MEME" "$D/variant_table.tsv" "$D/paf/$ISO.paf" ends.paf "$REF" \
  regions.tsv
rm -f ./*.targets.tsv ./*.junctions.tsv
while IFS=$'\t' read -r -u 3 SITE CONTIG _ _ _ _ _ _ T0 T1 _ _ _ LO HI; do
  "${X[@]}" samtools view -h -F 0x100 "$ONT_BAM" "$CONTIG:$LO-$HI" < /dev/null \
    | "${X[@]}" python3 "$D/own_frame/cbm_locus_healed.py" ont "$SITE" "$SITE:$(( T0 > TPAD ? T0 - TPAD : 1 ))-$(( T1 + TPAD ))"
done 3< <(tail -n +2 regions.tsv)
echo DONE "$ISO"
