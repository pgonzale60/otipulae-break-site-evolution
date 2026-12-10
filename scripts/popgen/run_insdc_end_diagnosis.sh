#!/usr/bin/env bash
#BSUB -q normal
#BSUB -n 4
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o driver.out
#BSUB -e driver.err
set -euo pipefail

# Submit committed recipe on stdin; RUN_ID is required.
# Array index 1 = CEW1 control; 2..21 = 20 O. tipulae PRJNA974388 INSDC isolates.
#   RUN_ID=run_... bsub -J "otip_insdc_diag[1-21]%12" < "$WF/otipulae-break-site-evolution/scripts/popgen/run_insdc_end_diagnosis.sh"
source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
prov_start scripts/popgen/run_insdc_end_diagnosis.sh

: "${RUN_ID:?Set RUN_ID}"
script="${PROV_REPO}/scripts/popgen/diagnose_insdc_ends.py"
registry="${PROV_REPO}/registry/taxa/Oscheius_tipulae.json"
container="${PG17:?}/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_vsearch_python-1aa370c14225a820.img"
[[ -s "$container" ]] || { echo "Missing container: $container" >&2; exit 1; }

if [[ -n "${ISOLATE_ID:-}" ]]; then
    row=$(python3 "$script" list-targets --registry "$registry" --isolate "$ISOLATE_ID")
elif [[ -n "${LSB_JOBINDEX:-}" ]]; then
    row=$(python3 "$script" list-targets --registry "$registry" --index "$LSB_JOBINDEX")
else
    echo "Set ISOLATE_ID or submit as an LSF job array" >&2
    exit 1
fi

IFS=$'\t' read -r idx isolate_id assembly_id insdc_acc fasta_path ont_acc ont_dir ill_acc ill_dir pre_ont_bam <<< "$row"

out_dir="${TOL:?}/Oscheius_tipulae/analysis/popgen_insdc_end_diagnosis/${RUN_ID}"
per_asm="${out_dir}/per_assembly"
bam_dir="${out_dir}/bam"
paf_dir="${out_dir}/paf"
sidecar="${per_asm}/${assembly_id}.end_diagnosis.provenance.tsv"

if [[ -s "$sidecar" && "${FORCE:-0}" != "1" && "${REANALYZE:-0}" != "1" ]]; then
    echo "[SKIP] Provenance sidecar already exists for ${isolate_id} (${assembly_id}): ${sidecar}"
    exit 0
fi

cew1_fa_gz="${TOL}/Oscheius_tipulae/assembly/curated/nxOscTipu1.1/nxOscTipu1.1.primary.fa.gz"
cew1_breaks="${TOL}/Oscheius_tipulae/analysis/nxOscTipu1.1/cbm/nxOscTipu1.1.breaks_sites.bed.gz"
[[ -s "$fasta_path" ]] || { echo "Missing assembly FASTA: $fasta_path" >&2; exit 1; }
[[ -s "$cew1_fa_gz" ]] || { echo "Missing CEW1 FASTA: $cew1_fa_gz" >&2; exit 1; }
[[ -s "$cew1_breaks" ]] || { echo "Missing CEW1 breaks BED: $cew1_breaks" >&2; exit 1; }

work_dir="${SCRATCH:?}/Oscheius_tipulae/popgen_insdc_end_diagnosis/${RUN_ID}/work/${assembly_id}"
mkdir -p "$per_asm" "$bam_dir" "$paf_dir" "$work_dir"

threads="${LSB_DJOB_NUMPROC:-4}"
tool=(singularity exec --cleanenv -B /lustre -B /software "$container")

asm_fa="${work_dir}/${assembly_id}.fa"
zcat "$fasta_path" > "${asm_fa}.tmp.$$" && mv "${asm_fa}.tmp.$$" "$asm_fa"

if [[ "$isolate_id" == "CEW1" ]]; then
    cew1_fa="$asm_fa"
else
    cew1_fa="${work_dir}/nxOscTipu1.1.primary.fa"
    zcat "$cew1_fa_gz" > "${cew1_fa}.tmp.$$" && mv "${cew1_fa}.tmp.$$" "$cew1_fa"
fi
"${tool[@]}" samtools faidx "$cew1_fa"
cew1_fai="${cew1_fa}.fai"

inputs=("$script" "$registry" "$fasta_path" "$cew1_fa_gz" "$cew1_breaks")

# 1. PAF against CEW1 (unless CEW1 self-control)
paf_args=()
if [[ "$isolate_id" == "CEW1" ]]; then
    paf_args+=(--is-cew1-self)
else
    paf_path="${paf_dir}/${assembly_id}.vs_cew1.paf"
    if [[ ! -s "$paf_path" || "${FORCE:-0}" == "1" ]]; then
        "${tool[@]}" minimap2 -x asm5 -t "$threads" "$cew1_fa" "$asm_fa" > "${paf_path}.tmp.$$"
        mv "${paf_path}.tmp.$$" "$paf_path"
    fi
    paf_args+=(--cew1-paf "$paf_path")
fi

# 2. ONT BAM
if [[ "$pre_ont_bam" != "-" ]]; then
    [[ -s "$pre_ont_bam" ]] || { echo "Missing preexisting ONT BAM: $pre_ont_bam" >&2; exit 1; }
    ont_bam="$pre_ont_bam"
    inputs+=("$ont_bam")
else
    ont_fqs=("${ont_dir}/${ont_acc}"*.fastq.gz)
    [[ ${#ont_fqs[@]} -ge 1 && -s "${ont_fqs[0]}" ]] || { echo "Missing ONT FASTQ in ${ont_dir} for ${ont_acc}" >&2; exit 1; }
    ont_bam="${bam_dir}/${assembly_id}.ont.sorted.bam"
    if [[ ! -s "${ont_bam}.bai" || "${FORCE:-0}" == "1" ]]; then
        "${tool[@]}" minimap2 -ax map-ont -Y -t "$threads" "$asm_fa" "${ont_fqs[@]}" | \
        "${tool[@]}" samtools sort -@ "$threads" -o "${ont_bam}.tmp.$$" -
        mv "${ont_bam}.tmp.$$" "$ont_bam"
        "${tool[@]}" samtools index -@ "$threads" "$ont_bam"
    fi
    inputs+=("${ont_fqs[@]}")
fi

# 3. Illumina BAM (optional: CEZ-138 is ONT-only)
ill_args=()
if [[ "$ill_acc" != "-" ]]; then
    r1="${ill_dir}/${ill_acc}_1.fastq.gz"
    r2="${ill_dir}/${ill_acc}_2.fastq.gz"
    [[ -s "$r1" && -s "$r2" ]] || { echo "Missing Illumina FASTQs: $r1 $r2" >&2; exit 1; }
    ill_bam="${bam_dir}/${assembly_id}.illumina.sorted.bam"
    if [[ ! -s "${ill_bam}.bai" || "${FORCE:-0}" == "1" ]]; then
        "${tool[@]}" minimap2 -ax sr -t "$threads" "$asm_fa" "$r1" "$r2" | \
        "${tool[@]}" samtools sort -@ "$threads" -o "${ill_bam}.tmp.$$" -
        mv "${ill_bam}.tmp.$$" "$ill_bam"
        "${tool[@]}" samtools index -@ "$threads" "$ill_bam"
    fi
    ill_args+=(--illumina-bam "$ill_bam")
    inputs+=("$r1" "$r2")
fi

# 4. Run end diagnosis
"${tool[@]}" python3 "$script" analyze \
    --isolate "$isolate_id" \
    --assembly-id "$assembly_id" \
    --fasta "$asm_fa" \
    --cew1-breaks-bed "$cew1_breaks" \
    --cew1-fai "$cew1_fai" \
    --ont-bam "$ont_bam" \
    --out-dir "$per_asm" \
    "${paf_args[@]}" \
    "${ill_args[@]}"

outputs=(
    "${per_asm}/${assembly_id}.end_diagnosis.tsv"
    "${per_asm}/${assembly_id}.telomere_tracts.tsv"
    "${per_asm}/${assembly_id}.contigs_audit.tsv"
    "${per_asm}/${assembly_id}.end_profiles.json.gz"
)
for f in "${outputs[@]}"; do
    [[ -s "$f" ]] || { echo "Expected output missing or empty: $f" >&2; exit 1; }
done

rm -f "$work_dir"/*.fa "$work_dir"/*.fai

prov_write "$sidecar" "$container" "minimap2 2.28-r1209; samtools 1.21; pysam 0.23.3" "${inputs[@]}" -- "${outputs[@]}"
echo "[DONE] [${idx}] ${isolate_id} (${assembly_id}) -> ${sidecar}"
