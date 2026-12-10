#!/usr/bin/env bash
#BSUB -q normal
#BSUB -n 8
#BSUB -M 24000
#BSUB -R "select[mem>24000] rusage[mem=24000] span[hosts=1]"
set -euo pipefail

source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
prov_start scripts/popgen/run_strain_variant_phasing.sh

: "${RUN_ID:?Set RUN_ID}"
: "${RECON_RUN_ID:?Set RECON_RUN_ID}"
: "${LSB_JOBINDEX:?Submit as an LSF array in Phase 1 target order}"

registry="$PROV_REPO/registry/taxa/Oscheius_tipulae.json"
diagnose="$PROV_REPO/scripts/popgen/diagnose_insdc_ends.py"
row=$(python3 "$diagnose" list-targets --registry "$registry" --index "$LSB_JOBINDEX")
IFS=$'\t' read -r _ strain _ _ _ ont_acc ont_dir _ _ pre_ont_bam <<< "$row"

base="${TOL:?}/Oscheius_tipulae/analysis"
source_prefix="$base/popgen_prototype_cbms/$RECON_RUN_ID/per_isolate/$strain/$strain"
ref="${source_prefix}.verified_genome.fa"
recon_provenance="${source_prefix}.cbm_reconstruction.provenance.tsv"
out_dir="$base/popgen_strain_variants/$RUN_ID/per_isolate/$strain"
prefix="$out_dir/$strain"
sidecar="${prefix}.variant_phasing.provenance.tsv"
[[ ! -s "$sidecar" ]] || exit 0

map_container="${PG17:?}/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img"
clair_container="$PG17/singularity_cache/hkubal-clair3-v1.2.0.sif"
bcf_container="/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity/bcftools-1.20--h8b25389_0.img"
# The v1 image bundles the Guppy 3/4 R9.4.1 HAC model under its legacy name.
model=/opt/models/ont
inputs=("$registry" "$diagnose" "$ref" "$recon_provenance" "$map_container" "$bcf_container")
for path in "$clair_container" "${inputs[@]}"; do
    [[ -s "$path" ]] || { echo "Missing input: $path" >&2; exit 1; }
done
if [[ "$pre_ont_bam" == "-" ]]; then
    shopt -s nullglob
    ont_files=("$ont_dir/$ont_acc"*.fastq.gz)
    (( ${#ont_files[@]} > 0 )) || { echo "Missing ONT FASTQs for $strain" >&2; exit 1; }
else
    ont_files=("$pre_ont_bam")
fi
for path in "${ont_files[@]}"; do
    [[ -s "$path" ]] || { echo "Missing read input: $path" >&2; exit 1; }
done
inputs+=("${ont_files[@]}")

scratch="${SCRATCH:?}/Oscheius_tipulae/popgen_strain_variants/$RUN_ID/work/$strain"
mkdir -p "$scratch" "$out_dir"
work=$(mktemp -d "$scratch/attempt.XXXXXX")
map=(singularity exec --cleanenv -B /lustre -B /software "$map_container")
clair=(singularity exec --cleanenv -B /lustre -B /software "$clair_container")
bcf=(singularity exec --cleanenv -B /lustre -B /software "$bcf_container" bcftools)
threads="${LSB_DJOB_NUMPROC:-8}"
map_threads=$((threads > 3 ? threads - 3 : 1))
"${clair[@]}" test -s "$model/pileup.index"
"${clair[@]}" test -s "$model/full_alignment.index"

ln -s "$ref" "$work/reference.fa"
local_ref="$work/reference.fa"
"${map[@]}" samtools faidx "$local_ref"
bam="$work/ont.sorted.bam"
mapper=("${map[@]}" minimap2 -ax map-ont -Y -t "$map_threads"
        -R "@RG\tID:${strain}.ont\tSM:${strain}\tPL:ONT" "$local_ref")
if [[ "$pre_ont_bam" == "-" ]]; then
    "${mapper[@]}" "${ont_files[@]}" |
        "${map[@]}" samtools sort -m 1G -o "$bam" -
else
    "${map[@]}" samtools fastq -F 0x900 "$pre_ont_bam" |
        "${mapper[@]}" - |
        "${map[@]}" samtools sort -m 1G -o "$bam" -
fi
"${map[@]}" samtools index -@ "$map_threads" "$bam"

"${clair[@]}" /opt/bin/run_clair3.sh \
    --bam_fn="$bam" --ref_fn="$local_ref" --threads="$threads" --platform=ont \
    --model_path="$model" --sample_name="$strain" --include_all_ctgs \
    --enable_variant_calling_at_sequence_head_and_tail --qual=20 --remove_intermediate_dir \
    --output="$work/clair3"

raw="$work/$strain.clair3.vcf.gz"
cp "$work/clair3/merge_output.vcf.gz" "$raw"
"${bcf[@]}" index -t "$raw"
[[ "$("${bcf[@]}" query -l "$raw")" == "$strain" ]] || { echo "Unexpected VCF sample for $strain" >&2; exit 1; }

pass="$work/pass.vcf.gz"
"${bcf[@]}" view --apply-filters PASS -Oz -o "$pass" "$raw"
"${bcf[@]}" index -t "$pass"
phased="$work/$strain.phased.vcf.gz"
"${clair[@]}" whatshap phase --indels --tag PS --reference "$local_ref" \
    --output "$phased" "$pass" "$bam"
"${bcf[@]}" index -t "$phased"
[[ "$("${bcf[@]}" query -l "$phased")" == "$strain" ]]
[[ "$("${bcf[@]}" index -n "$pass")" == "$("${bcf[@]}" index -n "$phased")" ]]

stats="$work/$strain.phase_stats.tsv"
blocks="$work/$strain.phase_blocks.tsv"
"${clair[@]}" whatshap stats --tsv "$stats" --block-list "$blocks" "$phased"
outputs=()
for path in "$raw" "$raw.tbi" "$phased" "$phased.tbi" "$stats" "$blocks"; do
    final="$out_dir/$(basename "$path")"
    mv "$path" "$final"
    outputs+=("$final")
done
versions="$("${map[@]}" minimap2 --version); $("${map[@]}" samtools --version | sed -n '1p'); Clair3 v1.2.0 model $model; $("${clair[@]}" whatshap --version); $("${bcf[@]}" --version | sed -n '1p')"
prov_write "$sidecar" "$clair_container" "$versions" "${inputs[@]}" -- "${outputs[@]}"
rm -f "$bam" "$bam.bai"
