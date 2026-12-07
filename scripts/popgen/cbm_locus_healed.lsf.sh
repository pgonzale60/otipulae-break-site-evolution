#!/usr/bin/env bash
# #98 9b: healed-read check at a motif locus in an isolate's own assembly (cbm_locus_healed.py).
# ONT: the registered full-read BAM of the isolate against its own verified_genome.fa (ONT_BAM, from the registry:
#   python3 scripts/pde_registry.py read-artifacts --taxon Oscheius_tipulae --isolate <ISO> --scope full_reads \
#     --kind bam --reference <REF from genomes21.tsv> --paths-only ). Its header must name REF; no remapping.
# Illumina: the pairs already pulled for the 2b/9b site windows (s6_isolate_alleles work dir), mapped here to the full
# assembly (minimap2 -Y keeps soft clips on supplementary alignments); no full Illumina BAM on this reference exists.
# Both are restricted to CONTIG:LO-HI and classed as healed junctions or uncut spanning reads at each target.
# Run from $D with ISO, ONT_BAM, CONTIG, LO, HI, TARGETS (space-separated NAME:START-END) set, e.g.
#   ISO=CEZ-047 ONT_BAM=<registered BAM> CONTIG='ENA|JASJZQ010000008|JASJZQ010000008.1' LO=40000 HI=65000 \
#   TARGETS='copy_53099:53099-53131 xl1_hal:52867-52899 fam10_50471:50471-50503' bsub < cbm_locus_healed.lsf.sh
#BSUB -J cbm_locus_healed
#BSUB -q normal
#BSUB -n 8
#BSUB -M 24000
#BSUB -R "select[mem>24000] rusage[mem=24000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/locus_healed/logs/%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/locus_healed/logs/%J.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table/locus_healed
GEN=$S/issue353_cbm_hunt/genomes21.tsv
GD=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/genomic_data
ILL=$S/s6_isolate_alleles/work/$ISO
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
X=(singularity exec --cleanenv -B /lustre "$SIF")
export SINGULARITY_TMPDIR=/tmp
REF=$(awk -F'\t' -v i="$ISO" '$2==i{print $3}' "$GEN")
O=$D/$ISO
mkdir -p "$O"
cd "$O"
REG="$CONTIG:$LO-$HI"
read -r -a TG <<< "$TARGETS"

"${X[@]}" samtools view -H "$ONT_BAM" | grep -q "^@PG.*$REF" || { echo "ONT_BAM not mapped to $REF" >&2; exit 1; }
ln -sf "$ONT_BAM" ont.bam
ln -sf "$ONT_BAM.bai" ont.bam.bai
if [[ ! -s ill.bam.bai ]]; then
  "${X[@]}" minimap2 -ax sr -Y -t 7 "$REF" "$ILL/f_1.fq.gz" "$ILL/f_2.fq.gz" \
    | "${X[@]}" samtools sort -@ 2 -m 1G -o ill.bam -
  "${X[@]}" samtools index ill.bam
fi

for s in ont ill; do
  "${X[@]}" samtools view -h -F 0x100 "$s.bam" "$REG" | python3 "$D/cbm_locus_healed.py" "$s" "$s" "${TG[@]}"
done
"${X[@]}" samtools faidx "$REF" "$REG" > region.fa
echo DONE "$ISO"
