#!/usr/bin/env bash
#BSUB -q normal
#BSUB -n 4
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
set -euo pipefail
source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
prov_start scripts/popgen/run_p2c_haplotype_remap.sh
: "${RUN_ID:?Set RUN_ID}"
: "${LSB_JOBINDEX:?Submit the strain indices 1..42}"

scripts="$PROV_REPO/scripts/popgen"
strains="$PROV_REPO/results/UNFROZEN/popgen/p2c_haplotype/strains.tsv"
IFS=$'\t' read -r strain acc reads_dir <<< "$(sed -n "$((LSB_JOBINDEX + 1))p" "$strains")"
[[ -n "$strain" && "$acc" != "-" ]] || { echo "No Illumina input for index $LSB_JOBINDEX" >&2; exit 1; }

base="${TOL:?}/Oscheius_tipulae/analysis/popgen_p2c_haplotype/$RUN_ID"
ref="$base/reference/p2c_reference.fa"
lengths="$base/reference/p2c_ref_lengths.tsv"
motifs="$base/reference/p2c_motif_loci.tsv"
out="$base/per_isolate"
tmp="$base/intermediate"
sidecar="$out/$strain.provenance.tsv"
[[ ! -s "$sidecar" ]] || exit 0
mkdir -p "$out" "$tmp"

map_img="${PG17:?}/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img"
map=(singularity exec --cleanenv -B /lustre -B /software "$map_img")
reads=("$reads_dir/${acc}_1.fastq.gz" "$reads_dir/${acc}_2.fastq.gz")
regions="$tmp/$strain.regions.bed"
bam="$tmp/$strain.bam"
pileup="$tmp/$strain.pileup.txt"
inputs=("$strains" "$scripts/p2c_haplotype_divergence.py" "$ref" "$ref.fai" "$lengths" "$motifs" "${reads[@]}")
for file in "$map_img" "${inputs[@]}"; do test -s "$file"; done

# Analysed positions: CEW1 chromosomes first 120 kb; carrier contigs full length (window_limits in the script).
awk -F'\t' 'NR>1{lim=($1 ~ /__/)? $2 : ($2<120000?$2:120000); print $1"\t0\t"lim}' "$lengths" > "$regions"

threads="${LSB_DJOB_NUMPROC:-4}"
"${map[@]}" minimap2 -ax sr --MD -t "$((threads - 2))" \
    -R "@RG\tID:$acc\tSM:$strain\tPL:ILLUMINA" "$ref" "${reads[@]}" |
    "${map[@]}" samtools view -b -F 0x904 -q 20 - |
    "${map[@]}" samtools sort -@ 2 -o "$bam" -
"${map[@]}" samtools index "$bam"

"${map[@]}" samtools view -h "$bam" |
    python3 "$scripts/p2c_haplotype_divergence.py" summarize --strain "$strain" \
        --motifs "$motifs" --motif-out "$out/$strain.motif.tsv"

"${map[@]}" samtools mpileup -B -q 20 -Q 20 -f "$ref" -l "$regions" "$bam" > "$pileup"

python3 "$scripts/p2c_haplotype_divergence.py" genotype --strain "$strain" \
    --pileup "$pileup" --lengths "$lengths" --out "$out/$strain.geno.tsv"

prov_write "$sidecar" "$map_img" "minimap2 2.28; samtools 1.x (mpileup); python3 stdlib" "${inputs[@]}" -- \
    "$out/$strain.geno.tsv" "$out/$strain.motif.tsv"
