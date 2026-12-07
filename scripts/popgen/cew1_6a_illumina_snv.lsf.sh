#!/usr/bin/env bash
# 6a J5: SNV calls and depth from the existing CEW1 Illumina BAM, GRS windows only, non-healed read pairs only.
# Healed pairs (either mate soft-clipped at a telomere-repeat junction away from a contig tip) are removed with
# cew1_6a_illumina_healed.py. Pair classification uses all mapped records in the windows (no MAPQ cut), so a pair
# is dropped when either mate is healed.
# BAM header lists the same contigs and lengths as nxOscTipu1.1; sequence identity not checked.
#BSUB -J "cew1_6a_illumina_snv"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/illumina_snv.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/illumina_snv.%J.err
set -euo pipefail

OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
BAM=/lustre/scratch122/tol/teams/blaxter/users/pg17/analyses/t7_detection_power/isolates/CEW1.full.cew1.bam
REF="$OUT/ref/nxOscTipu1.1.primary.fa"
WINDOWS="$OUT/partition/windows.bed"
CONTIGS="$OUT/partition/contigs.tsv"
PY_SCRIPT="$OUT/scripts/cew1_6a_illumina_healed.py"
PY_IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
BCF_IMG=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/bcftools/1.20--h8b25389_0/quay.io-biocontainers-bcftools-1.20--h8b25389_0-sha256:badc3a0c7af72a83e5761ab0e881aa84204694bdead003b47552cb283958f78d.sif
SAM_IMG=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/samtools/1.20--h50ea8bc_0/quay.io-biocontainers-samtools-1.20--h50ea8bc_0-sha256:d0ebd10e887e3ddd02d071f1ca7b649dc90dc6fb99a5ffd0f5ebf8611a1f92cc.sif
export SINGULARITY_TMPDIR=/tmp

run() { local img=$1; shift; singularity exec --cleanenv -B /lustre -B /software "$img" "$@"; }

cd "$OUT"
mkdir -p illumina_nonhealed_clip
cd illumina_nonhealed_clip

# 1. Classify read pairs in the windows (healed if either mate is healed; classifier keys on read name).
run "$SAM_IMG" samtools view -F 2308 -L "$WINDOWS" "$BAM" \
  | run "$PY_IMG" python3 "$PY_SCRIPT" "$CONTIGS" partition
cat partition/summary.tsv

# 2. Window BAM without healed pairs. -N ^FILE drops the listed names.
run "$SAM_IMG" samtools view -b -F 2308 -L "$WINDOWS" -N ^partition/healed.names "$BAM" -o nonhealed.bam
run "$SAM_IMG" samtools index nonhealed.bam
run "$SAM_IMG" samtools view -c nonhealed.bam > nonhealed.count
run "$SAM_IMG" samtools view -c -F 2308 -L "$WINDOWS" "$BAM" > window_all.count
echo "window records: all=$(cat window_all.count) nonhealed=$(cat nonhealed.count)"

# 3. SNVs in the windows: MAPQ >= 20, base quality >= 20, SNVs only, QUAL >= 30, depth 10-100.
run "$BCF_IMG" bcftools mpileup -Ou -f "$REF" -R "$WINDOWS" -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP nonhealed.bam \
  | run "$BCF_IMG" bcftools call -mv -Ou \
  | run "$BCF_IMG" bcftools view -v snps -i 'QUAL>=30 && INFO/DP>=10 && INFO/DP<=100' -Oz -o cew1_ill.nonhealed.snv.vcf.gz
run "$BCF_IMG" bcftools index -t cew1_ill.nonhealed.snv.vcf.gz
run "$BCF_IMG" bcftools stats cew1_ill.nonhealed.snv.vcf.gz > cew1_ill.nonhealed.snv.stats
run "$BCF_IMG" bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\n' cew1_ill.nonhealed.snv.vcf.gz > snv.tsv

# 4. Depth over each Sniffles2 SV region: all records, and MAPQ >= 20.
cat > sv_sites.bed <<'EOF'
II	20100	21500	II_DEL_20601_20692
II	22170	23170	II_INS_22671
X	11279134	11280210	X_INS_11279634_11279710
EOF
run "$SAM_IMG" samtools depth -a -b sv_sites.bed nonhealed.bam > sv_sites.depth.all.tsv
run "$SAM_IMG" samtools depth -a -Q 20 -b sv_sites.bed nonhealed.bam > sv_sites.depth.q20.tsv

echo "Done Illumina non-healed SNV -> $OUT/illumina_nonhealed_clip"
