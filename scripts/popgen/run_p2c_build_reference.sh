#!/usr/bin/env bash
#BSUB -q normal
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
set -euo pipefail
source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
prov_start scripts/popgen/run_p2c_build_reference.sh
: "${RUN_ID:?Set RUN_ID}"

scripts="$PROV_REPO/scripts/popgen"
spec="$PROV_REPO/results/UNFROZEN/popgen/p2c_haplotype/loci_spec.tsv"
meme="$PROV_REPO/configs/motifs/nxOscTipu1.1.sfe_foci_r50.meme"
cew1="${TOL:?}/Oscheius_tipulae/assembly/curated/nxOscTipu1.1/nxOscTipu1.1.primary.fa.gz"
base="${TOL}/Oscheius_tipulae/analysis/popgen_p2c_haplotype/$RUN_ID"
ref_dir="$base/reference"
mkdir -p "$ref_dir"

sources=("$cew1")
while IFS=$'\t' read -r kind _ _ _ _ source _; do
    [[ "$kind" == derived ]] && sources+=("$source")
done < <(tail -n +2 "$spec")
for f in "$spec" "$meme" "${sources[@]}"; do test -s "$f"; done

outputs=("$ref_dir/p2c_reference.fa" "$ref_dir/p2c_ref_lengths.tsv" "$ref_dir/p2c_motif_loci.tsv" "$ref_dir/p2c_reference.fa.fai")
python3 "$scripts/p2c_haplotype_divergence.py" build --cew1 "$cew1" --spec "$spec" --meme "$meme" \
    --out-fa "${outputs[0]}" --out-lengths "${outputs[1]}" --out-motifs "${outputs[2]}"
singularity exec --cleanenv -B /lustre "${PG17:?}/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img" samtools faidx "${outputs[0]}"
prov_write "$ref_dir/build.provenance.tsv" - "python3 stdlib" "$spec" "$meme" "${sources[@]}" -- "${outputs[@]}"
