#!/usr/bin/env bash
#BSUB -q normal
#BSUB -n 8
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o driver.out
#BSUB -e driver.err
set -euo pipefail

# Submit committed recipe on stdin; RUN_ID is required.
# Array index 1=CEW1, 2=CEW1_SYNTH_TRIM, 3=DF5062, 4=CEZ-274, 5=CEZ-119.
#   RUN_ID=run_... bsub -J "otip_proto_cbm[1-5]" < "$WF/otipulae-break-site-evolution/scripts/popgen/run_prototype_cbms.sh"
source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
prov_start scripts/popgen/run_prototype_cbms.sh

: "${RUN_ID:?Set RUN_ID}"
DIAG_RUN_ID="${DIAG_RUN_ID:-run_20261119T034205Z}"

script="${PROV_REPO}/scripts/popgen/reconstruct_prototype_cbms.py"
scaffold_script="${PROV_REPO}/scripts/popgen/scaffold_prototype_ends.py"
registry="${PROV_REPO}/registry/taxa/Oscheius_tipulae.json"
meme_file="${PROV_REPO}/configs/motifs/nxOscTipu1.1.meme.txt"

main_container="${PG17:?}/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img"
meme_container="${PG17:?}/singularity_cache/depot.galaxyproject.org-singularity-meme-5.5.9--pl5321he99cc7f_1.img"
flye_container="${PG17:?}/singularity_cache/depot.galaxyproject.org-singularity-flye-2.9.5--py39hdf45acc_1.img"
[[ -s "$main_container" ]] || { echo "Missing main container: $main_container" >&2; exit 1; }
[[ -s "$meme_container" ]] || { echo "Missing MEME container: $meme_container" >&2; exit 1; }
[[ -s "$flye_container" ]] || { echo "Missing Flye container: $flye_container" >&2; exit 1; }
[[ -s "$meme_file" ]] || { echo "Missing motif file: $meme_file" >&2; exit 1; }

target_args=()
case "${PANEL:-prototype}" in
    prototype) ;;
    cohort) target_args+=(--cohort) ;;
    *) echo "PANEL must be prototype or cohort" >&2; exit 1 ;;
esac
if [[ -n "${TARGET_ID:-}" ]]; then
    row=$(python3 "$script" list-prototype-targets --registry "$registry" "${target_args[@]}" --target "$TARGET_ID")
elif [[ -n "${LSB_JOBINDEX:-}" ]]; then
    row=$(python3 "$script" list-prototype-targets --registry "$registry" "${target_args[@]}" --index "$LSB_JOBINDEX")
else
    echo "Set TARGET_ID or submit as an LSF job array for PANEL" >&2
    exit 1
fi

IFS=$'\t' read -r idx target_id isolate_id assembly_id insdc_acc fasta_path ont_acc ont_dir ill_acc ill_dir pre_ont_bam <<< "$row"

out_dir="${TOL:?}/Oscheius_tipulae/analysis/popgen_prototype_cbms/${RUN_ID}"
out_sub="${out_dir}/per_isolate/${target_id}"
sidecar="${out_sub}/${target_id}.cbm_reconstruction.provenance.tsv"

if [[ -s "$sidecar" && "${FORCE:-0}" != "1" ]]; then
    echo "[SKIP] Provenance sidecar already exists for ${target_id}: ${sidecar}"
    exit 0
fi

diag_dir="${TOL}/Oscheius_tipulae/analysis/popgen_insdc_end_diagnosis/${DIAG_RUN_ID}"
diag_per_asm="${diag_dir}/per_assembly"
diag_bam_dir="${diag_dir}/bam"
cew1_breaks="${TOL}/Oscheius_tipulae/analysis/nxOscTipu1.1/cbm/nxOscTipu1.1.breaks_sites.bed.gz"

[[ -s "$fasta_path" ]] || { echo "Missing assembly FASTA: $fasta_path" >&2; exit 1; }

work_dir="${SCRATCH:?}/Oscheius_tipulae/popgen_prototype_cbms/${RUN_ID}/work/${target_id}"
mkdir -p "$out_sub" "$work_dir"

threads="${LSB_DJOB_NUMPROC:-8}"
tool=(singularity exec --cleanenv -B /lustre -B /software "$main_container")
meme_tool=(singularity exec --cleanenv -B /lustre -B /software "$meme_container")
flye_tool=(singularity exec --cleanenv -B /lustre -B /software "$flye_container")

raw_fa="${work_dir}/${target_id}.input.fa"
zcat "$fasta_path" > "${raw_fa}.tmp.$$" && mv "${raw_fa}.tmp.$$" "$raw_fa"

inputs=("$script" "$registry" "$meme_file" "$fasta_path" "$flye_container")

# Stage 1: prepare input assembly + Phase 1 diag/tracts TSVs
if [[ "$target_id" == "CEW1_SYNTH_TRIM" ]]; then
    [[ -s "$cew1_breaks" ]] || { echo "Missing CEW1 breaks BED: $cew1_breaks" >&2; exit 1; }
    inputs+=("$cew1_breaks")
    asm_fa="${work_dir}/${target_id}.synth.fa"
    diag_tsv="${work_dir}/${target_id}.end_diagnosis.tsv"
    tracts_tsv="${work_dir}/${target_id}.telomere_tracts.tsv"
    "${tool[@]}" python3 "$script" make-synth-cew1 \
        --cew1-fasta "$raw_fa" \
        --cew1-breaks-bed "$cew1_breaks" \
        --out-fasta "$asm_fa" \
        --out-diag-tsv "$diag_tsv" \
        --out-tracts-tsv "$tracts_tsv"
else
    asm_fa="$raw_fa"
    diag_tsv="${diag_per_asm}/${assembly_id}.end_diagnosis.tsv"
    tracts_tsv="${diag_per_asm}/${assembly_id}.telomere_tracts.tsv"
    [[ -s "$diag_tsv" ]] || { echo "Missing Phase 1 end_diagnosis.tsv: $diag_tsv" >&2; exit 1; }
    [[ -s "$tracts_tsv" ]] || { echo "Missing Phase 1 telomere_tracts.tsv: $tracts_tsv" >&2; exit 1; }
    inputs+=("$diag_tsv" "$tracts_tsv")
fi

# Stage 2: sanitize-assembly
san_fa="${work_dir}/${target_id}.sanitized.fa"
trim_plan="${out_sub}/${target_id}.trim_plan.json"
"${tool[@]}" python3 "$script" sanitize-assembly \
    --fasta "$asm_fa" \
    --end-diagnosis "$diag_tsv" \
    --telomere-tracts "$tracts_tsv" \
    --out-fasta "$san_fa" \
    --out-plan "$trim_plan"

has_nonzero_trim=$(python3 -c "import json; p=json.load(open('${trim_plan}')); print(1 if any(e['trim_d'] > 0 for e in p['ends'].values()) else 0)")

# Locate/prepare ONT & Illumina read sources
ont_fq_extract=""
if [[ "$target_id" == "CEW1_SYNTH_TRIM" ]]; then
    [[ -s "$pre_ont_bam" ]] || { echo "Missing CEW1 ONT BAM: $pre_ont_bam" >&2; exit 1; }
    inputs+=("$pre_ont_bam")
    ont_fq_extract="${work_dir}/${target_id}.ont.fastq.gz"
    "${tool[@]}" samtools view -@ "$threads" -s 42.20 -F 0x900 -u "$pre_ont_bam" | \
    "${tool[@]}" samtools fastq -@ "$threads" -0 "$ont_fq_extract" -
elif [[ "$pre_ont_bam" != "-" ]]; then
    [[ -s "$pre_ont_bam" ]] || { echo "Missing preexisting ONT BAM: $pre_ont_bam" >&2; exit 1; }
    inputs+=("$pre_ont_bam")
else
    ont_fqs=("${ont_dir}/${ont_acc}"*.fastq.gz)
    [[ ${#ont_fqs[@]} -ge 1 && -s "${ont_fqs[0]}" ]] || { echo "Missing ONT FASTQ in ${ont_dir} for ${ont_acc}" >&2; exit 1; }
    inputs+=("${ont_fqs[@]}")
fi

ill_r1=""
ill_r2=""
if [[ "$ill_acc" != "-" ]]; then
    ill_r1="${ill_dir}/${ill_acc}_1.fastq.gz"
    ill_r2="${ill_dir}/${ill_acc}_2.fastq.gz"
    [[ -s "$ill_r1" && -s "$ill_r2" ]] || { echo "Missing Illumina FASTQs: $ill_r1 $ill_r2" >&2; exit 1; }
    inputs+=("$ill_r1" "$ill_r2")
fi

map_ont_to_ref() {
    local ref="$1" out_bam="$2"
    if [[ -n "$ont_fq_extract" ]]; then
        "${tool[@]}" minimap2 -ax map-ont -Y -t "$threads" "$ref" "$ont_fq_extract" | \
        "${tool[@]}" samtools sort -@ "$threads" -o "${out_bam}.tmp.$$" -
    elif [[ "$pre_ont_bam" != "-" ]]; then
        "${tool[@]}" samtools fastq -@ "$threads" "$pre_ont_bam" | \
        "${tool[@]}" minimap2 -ax map-ont -Y -t "$threads" "$ref" - | \
        "${tool[@]}" samtools sort -@ "$threads" -o "${out_bam}.tmp.$$" -
    else
        "${tool[@]}" minimap2 -ax map-ont -Y -t "$threads" "$ref" "${ont_fqs[@]}" | \
        "${tool[@]}" samtools sort -@ "$threads" -o "${out_bam}.tmp.$$" -
    fi
    mv "${out_bam}.tmp.$$" "$out_bam"
    "${tool[@]}" samtools index -@ "$threads" "$out_bam"
}

map_ill_to_ref() {
    local ref="$1" r1="$2" r2="$3" out_bam="$4"
    "${tool[@]}" minimap2 -ax sr -t "$threads" "$ref" "$r1" "$r2" | \
    "${tool[@]}" samtools sort -@ "$threads" -o "${out_bam}.tmp.$$" -
    mv "${out_bam}.tmp.$$" "$out_bam"
    "${tool[@]}" samtools index -@ "$threads" "$out_bam"
}

# Stage 3: BAMs mapped to sanitized assembly for reconstruct-ends
p1_ont_bam="${diag_bam_dir}/${assembly_id}.ont.sorted.bam"
p1_ill_bam="${diag_bam_dir}/${assembly_id}.illumina.sorted.bam"

san_ill_bam=""
san_ill_args=()
if [[ "$target_id" == "CEW1" && "$has_nonzero_trim" == "0" ]]; then
    san_ont_bam="$pre_ont_bam"
elif [[ "$target_id" != "CEW1_SYNTH_TRIM" && "$has_nonzero_trim" == "0" && -s "${p1_ont_bam}.bai" ]]; then
    san_ont_bam="$p1_ont_bam"
else
    san_ont_bam="${work_dir}/${target_id}.san.ont.bam"
    map_ont_to_ref "$san_fa" "$san_ont_bam"
fi
if [[ -n "$ill_r1" ]]; then
    if [[ "$target_id" != "CEW1_SYNTH_TRIM" && "$has_nonzero_trim" == "0" && -s "${p1_ill_bam}.bai" ]]; then
        san_ill_bam="$p1_ill_bam"
    else
        san_ill_bam="${work_dir}/${target_id}.san.ill.bam"
        map_ill_to_ref "$san_fa" "$ill_r1" "$ill_r2" "$san_ill_bam"
    fi
    san_ill_args=(--illumina-bam "$san_ill_bam")
fi

# Stage 4A: reconstruct-ends
stage4a_genome="${work_dir}/${target_id}.stage4a.genome.fa"
stage4a_meta="${work_dir}/${target_id}.stage4a.recon_meta.json"
"${tool[@]}" python3 "$script" reconstruct-ends \
    --sanitized-fasta "$san_fa" \
    --trim-plan "$trim_plan" \
    --ont-bam "$san_ont_bam" \
    "${san_ill_args[@]}" \
    --out-verified-genome "$stage4a_genome" \
    --out-recon-meta "$stage4a_meta" \
    --work-dir "${work_dir}/recon_ends" \
    --meme-file "$meme_file"

# Stage 4B: germline ONT pool extraction, conditional Flye 2.9.5 --meta, and GRS extension
germ_ont_fq="${work_dir}/${target_id}.germline_ont_pool.fastq"
germ_stats_json="${work_dir}/${target_id}.germline_ont_pool.stats.json"
"${tool[@]}" python3 "$script" extract-germline-ont \
    --sanitized-fasta "$san_fa" \
    --trim-plan "$trim_plan" \
    --stage4a-genome "$stage4a_genome" \
    --stage4a-meta "$stage4a_meta" \
    --ont-bam "$san_ont_bam" \
    --out-fastq "$germ_ont_fq" \
    --out-stats-json "$germ_stats_json"

n_germ_pool=$(python3 -c "import json; print(json.load(open('${germ_stats_json}')).get('n_reads', 0))")
flye_asm="${work_dir}/flye_out/assembly.fasta"
if [[ "$n_germ_pool" -ge 10 ]]; then
    rm -rf "${work_dir}/flye_out"
    "${flye_tool[@]}" flye \
        --nano-raw "$germ_ont_fq" \
        --meta \
        --iterations 1 \
        --min-overlap 1500 \
        --threads "$threads" \
        --out-dir "${work_dir}/flye_out" || true
fi

ver_genome="${out_sub}/${target_id}.verified_genome.fa"
recon_meta="${out_sub}/${target_id}.recon_meta.json"
germ_asm_tsv="${out_sub}/${target_id}.germline_assembly_summary.tsv"
flye_args=()
if [[ -s "$flye_asm" ]]; then
    flye_args+=(--flye-assembly "$flye_asm")
fi
"${tool[@]}" python3 "$script" extend-germline-grs \
    --stage4a-genome "$stage4a_genome" \
    --stage4a-meta "$stage4a_meta" \
    --sanitized-fasta "$san_fa" \
    --germline-ont-fastq "$germ_ont_fq" \
    "${flye_args[@]}" \
    "${san_ill_args[@]}" \
    --meme-file "$meme_file" \
    --target-id "$target_id" \
    --out-verified-genome "$ver_genome" \
    --out-recon-meta "$recon_meta" \
    --out-summary-tsv "$germ_asm_tsv" \
    --work-dir "${work_dir}/ext_work" \
    --threads "$threads"

# Stage 4C: use synteny only after the same-isolate reconstruction and read walk.
scaffold_outputs=()
scaffold_join_count=0
if [[ "$target_id" != "CEW1" && "$target_id" != "CEW1_SYNTH_TRIM" ]]; then
    p1_paf="${diag_dir}/paf/${assembly_id}.vs_cew1.paf"
    [[ -s "$p1_paf" && -s "$p1_ont_bam" && -s "${p1_ont_bam}.bai" ]] || {
        echo "Missing Phase 1 synteny or indexed original ONT BAM for $assembly_id" >&2
        exit 1
    }
    inputs+=("$scaffold_script" "$p1_paf" "$p1_ont_bam")
    scaffold_agp="${out_sub}/${target_id}.synteny_scaffold.agp"
    scaffold_tsv="${out_sub}/${target_id}.synteny_scaffold.tsv"
    scaffold_fa="${work_dir}/${target_id}.scaffolded.fa"
    scaffold_meta="${work_dir}/${target_id}.scaffolded.json"
    within_isolate="${out_sub}/${target_id}.within_isolate.fa.gz"
    scaffold_join_count=$("${tool[@]}" python3 "$scaffold_script" \
        --fasta "$asm_fa" \
        --within-isolate-fasta "$ver_genome" \
        --recon-meta "$recon_meta" \
        --extension-summary "$germ_asm_tsv" \
        --end-diagnosis "$diag_tsv" \
        --cew1-paf "$p1_paf" \
        --ont-bam "$p1_ont_bam" \
        --out-fasta "$scaffold_fa" \
        --out-meta "$scaffold_meta" \
        --out-agp "$scaffold_agp" \
        --out-tsv "$scaffold_tsv")
    scaffold_outputs+=("$scaffold_agp" "$scaffold_tsv")
    if (( scaffold_join_count > 0 )); then
        gzip -c "$ver_genome" > "${within_isolate}.tmp.$$"
        mv "${within_isolate}.tmp.$$" "$within_isolate"
        mv "$scaffold_fa" "$ver_genome"
        mv "$scaffold_meta" "$recon_meta"
        scaffold_outputs+=("$within_isolate")
    else
        rm -f "$within_isolate"
    fi
fi

genome_changed=$(python3 -c "import json; m=json.load(open('${recon_meta}')); print(1 if any(e['trim_d'] > 0 or e.get('grs_tail_len', 0) > 0 or e.get('ext_added_bp', 0) > 0 for e in m['ends'].values()) else 0)")

# Stage 5: map reads to verified_genome.fa (or reuse if completely unmodified)
ver_ill_args=("${san_ill_args[@]}")
if [[ "$genome_changed" == "0" && "$scaffold_join_count" == "0" ]]; then
    ver_ont_bam="$san_ont_bam"
else
    ver_ont_bam="${work_dir}/${target_id}.ver.ont.bam"
    map_ont_to_ref "$ver_genome" "$ver_ont_bam"
    if [[ -n "$ill_r1" ]]; then
        ver_ill_bam="${work_dir}/${target_id}.ver.ill.bam"
        map_ill_to_ref "$ver_genome" "$ill_r1" "$ill_r2" "$ver_ill_bam"
        ver_ill_args=(--illumina-bam "$ver_ill_bam")
    fi
fi

rep_args=()
rep_bam=""
if [[ "$target_id" == "DF5062" ]]; then
    rep_r1="${TOL}/Oscheius_tipulae/genomic_data/DF5062/illumina/SRR21641108_1.fastq.gz"
    rep_r2="${TOL}/Oscheius_tipulae/genomic_data/DF5062/illumina/SRR21641108_2.fastq.gz"
    [[ -s "$rep_r1" && -s "$rep_r2" ]] || { echo "Missing DF5062 replicate FASTQs: $rep_r1 $rep_r2" >&2; exit 1; }
    inputs+=("$rep_r1" "$rep_r2")
    rep_bam="${work_dir}/${target_id}.ver.rep_ill.bam"
    map_ill_to_ref "$ver_genome" "$rep_r1" "$rep_r2" "$rep_bam"
    rep_args+=(--replicate-illumina-bam "$rep_bam")
fi

# Stage 6: verify-ends
"${tool[@]}" python3 "$script" verify-ends \
    --verified-genome "$ver_genome" \
    --recon-meta "$recon_meta" \
    --ont-bam "$ver_ont_bam" \
    "${ver_ill_args[@]}" \
    "${rep_args[@]}" \
    --out-dir "$out_sub" \
    --target-id "$target_id"

# Stage 7: FIMO scan via meme_container
win_fa="${out_sub}/${target_id}.break_windows_501bp.fa"
fimo_tsv="${out_sub}/${target_id}.fimo.tsv"
"${meme_tool[@]}" fimo --text --thresh 1e-3 --bfile --motif-- --verbosity 1 "$meme_file" "$win_fa" > "${fimo_tsv}.tmp.$$"
mv "${fimo_tsv}.tmp.$$" "$fimo_tsv"

# Stage 8: finalize-cbms
"${tool[@]}" python3 "$script" finalize-cbms \
    --target-id "$target_id" \
    --out-dir "$out_sub" \
    --fimo-tsv "$fimo_tsv" \
    "${ver_ill_args[@]}" \
    "${rep_args[@]}" \
    --verified-genome "$ver_genome"

outputs=(
    "${out_sub}/${target_id}.cbm_reconstruction.tsv"
    "${out_sub}/${target_id}.verified_profiles.json.gz"
    "${out_sub}/${target_id}.break_windows_501bp.fa"
    "${out_sub}/${target_id}.verified_ends.fa"
    "${out_sub}/${target_id}.fimo.tsv"
    "${out_sub}/${target_id}.verified_genome.fa"
    "${germ_asm_tsv}"
)
for f in "${outputs[@]}"; do
    [[ -s "$f" ]] || { echo "Expected output missing or empty: $f" >&2; exit 1; }
done

# Clean large scratch BAMs/FASTQs and Stage 4A/4B intermediates
rm -rf "${work_dir}"/*.bam "${work_dir}"/*.bai "${work_dir}"/*.fastq "${work_dir}"/*.fastq.gz "${work_dir}"/*.fa "${work_dir}"/*.json "${work_dir}/recon_ends" "${work_dir}/flye_out" "${work_dir}/ext_work"

prov_write "$sidecar" "$main_container" "abpoa 1.5.7; minimap2 2.28-r1209; samtools 1.20; pysam 0.23.3; meme 5.5.9; flye 2.9.5" "${inputs[@]}" -- "${outputs[@]}"
echo "[DONE] [${idx}] ${target_id} (${assembly_id}) -> ${sidecar}"
