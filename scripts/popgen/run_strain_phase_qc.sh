#!/usr/bin/env bash
#BSUB -q normal
#BSUB -n 1
#BSUB -M 4000
#BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
set -euo pipefail
source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
prov_start scripts/popgen/run_strain_phase_qc.sh
: "${RUN_ID:?Set RUN_ID}"
: "${RECON_RUN_ID:?Set RECON_RUN_ID}"
: "${VARIANT_RUN_ID:?Set VARIANT_RUN_ID}"
: "${DIAG_RUN_ID:?Set DIAG_RUN_ID}"
: "${LSB_JOBINDEX:?Submit in Phase 1 target order}"

scripts="$PROV_REPO/scripts/popgen"
registry="$PROV_REPO/registry/taxa/Oscheius_tipulae.json"
row=$(python3 "$scripts/diagnose_insdc_ends.py" list-targets --registry "$registry" --index "$LSB_JOBINDEX")
IFS=$'\t' read -r _ strain assembly _ original _ _ ill_accession _ _ <<< "$row"
base="${TOL:?}/Oscheius_tipulae/analysis"
out="$base/popgen_strain_variant_qc/$RUN_ID/per_isolate/$strain"
work_root="${SCRATCH:?}/Oscheius_tipulae/popgen_strain_variant_qc/$RUN_ID/work/$strain"
sidecar="$out/qc.provenance.tsv"
[[ ! -s "$sidecar" ]] || exit 0
mkdir -p "$out" "$work_root"
work=$(mktemp -d "$work_root/attempt.XXXXXX")
recon="$base/popgen_prototype_cbms/$RECON_RUN_ID/per_isolate/$strain/$strain"
variant="$base/popgen_strain_variants/$VARIANT_RUN_ID/per_isolate/$strain/$strain"
diag="$base/popgen_insdc_end_diagnosis/$DIAG_RUN_ID/bam/$assembly"
container="${PG17:?}/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img"
tool=(singularity exec --cleanenv -B /lustre -B /software "$container")
illumina=()
if [[ "$ill_accession" != "-" ]]; then
    illumina=(--illumina "$diag.illumina.sorted.bam")
fi

variant_inputs=("$recon.verified_genome.fa" "$variant.phased.vcf.gz" "$variant.phase_blocks.tsv" "$variant.variant_phasing.provenance.tsv")
for path in "${variant_inputs[@]}"; do test -s "$path"; done
python3 "$scripts/summarize_strain_phase_qc.py" --strain "$strain" --fasta "${variant_inputs[0]}" \
    --vcf "${variant_inputs[1]}" --blocks "${variant_inputs[2]}" --outdir "$work/variants"
files=(strain.tsv snv_windows.tsv phase_blocks.tsv)
for file in "${files[@]}"; do mv "$work/variants/$file" "$out/$file"; done
inputs=("$registry" "$scripts/summarize_strain_phase_qc.py" "${variant_inputs[@]}")

# CEW1 depth needs its own source-assembly alignment handling and can be added later.
if [[ "$strain" != "CEW1" ]]; then
    "${tool[@]}" python3 "$scripts/screen_strain_copy_depth.py" --strain "$strain" --fasta "$original" \
        --ont "$diag.ont.sorted.bam" "${illumina[@]}" --outdir "$work/depth"
    depth_files=(depth_summary.tsv contig_depth.tsv depth_windows.tsv copy_depth_candidates.tsv)
    for file in "${depth_files[@]}"; do mv "$work/depth/$file" "$out/$file"; done
    files+=("${depth_files[@]}")
    inputs+=("$scripts/screen_strain_copy_depth.py" "$original" "$diag.ont.sorted.bam")
    if [[ "$ill_accession" != "-" ]]; then inputs+=("$diag.illumina.sorted.bam"); fi
fi

outputs=()
for file in "${files[@]}"; do outputs+=("$out/$file"); done
versions="$(python3 --version); $("${tool[@]}" samtools --version | sed -n '1p')"
prov_write "$sidecar" "$container" "$versions" "${inputs[@]}" -- "${outputs[@]}"
