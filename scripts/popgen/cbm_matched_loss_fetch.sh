#!/usr/bin/env bash
# Stream targeted genotype counts from existing, indexed Farm22 ONT BAMs.
# Usage: cbm_matched_loss_fetch.sh CATALOG.tsv BAM_MANIFEST.tsv OUTPUT_DIR
# Manifest columns: isolate, frame (11, 12 or native), BAM, index, expected BAM header token.
# Native mode takes cbm_native_loss.py's projected table and a sixth manifest column for the native reference.
set -euo pipefail
catalog=${1:?catalog TSV required}
bams=${2:?BAM manifest TSV required}
out=${3:?output directory required}
scripts=$(cd "$(dirname "$0")" && pwd)
encode() { gzip -c "$1" | base64 | tr -d '\n'; }
code_payload=$(encode "$scripts/cbm_matched_loss_calls.py")
catalog_payload=$(encode "$catalog")
bam_payload=$(encode "$bams")
mkdir -p "$out"

f22 "
set -euo pipefail
tmp=\$(mktemp -d)
trap 'rm -r -- \"\$tmp\"' EXIT
printf '%s' '$catalog_payload' | base64 -d | gzip -dc > \"\$tmp/catalog.tsv\"
printf '%s' '$bam_payload' | base64 -d | gzip -dc > \"\$tmp/bams.tsv\"
program=\$(printf '%s' '$code_payload' | base64 -d | gzip -dc)
image=\"\$PG17/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img\"
sam=(singularity exec -B /lustre -B /tmp \"\$image\" samtools)
\"\${sam[@]}\" --version | head -n 1 >&2
while IFS=\$(printf '\\t') read -r isolate frame bam index header_token reference; do
    test -s \"\$bam\" && test -s \"\$index\" || exit 1
    \"\${sam[@]}\" view -H \"\$bam\" > \"\$tmp/header.sam\"
    grep -F -- \"\$header_token\" \"\$tmp/header.sam\" >&2
    if [ \"\$frame\" = native ]; then
        test -n \"\$reference\"
        grep -Fq -- \"\$reference\" \"\$tmp/header.sam\"
        printf 'locus\\tchrom\\tstart12\\tend12\\n' > \"\$tmp/sample.tsv\"
        awk -F '\\t' -v i=\"\$isolate\" '\$1==i && length(\$6)>0 {printf \"%s\\t%s\\t%d\\t%d\\n\",\$2,\$6,\$7,\$8}' \"\$tmp/catalog.tsv\" >> \"\$tmp/sample.tsv\"
        awk -F '\\t' 'NR>1 {printf \"%s\\t%d\\t%d\\n\",\$2,\$3,\$4}' \"\$tmp/sample.tsv\" > \"\$tmp/targets.bed\"
        frame=12
    else
        grep -Fq -- \"nxOscTipu1.\${frame:1}.primary.fa\" \"\$tmp/header.sam\"
        if [ \"\$frame\" = 11 ]; then start=6; stop=7; else start=8; stop=9; fi
        cp \"\$tmp/catalog.tsv\" \"\$tmp/sample.tsv\"
        awk -F '\\t' -v s=\"\$start\" -v e=\"\$stop\" 'NR>1{printf \"%s\\t%d\\t%d\\n\",\$4,\$s,\$e}' \"\$tmp/catalog.tsv\" > \"\$tmp/targets.bed\"
    fi
    printf '@@%s\\n' \"\$isolate\"
    \"\${sam[@]}\" view -M -L \"\$tmp/targets.bed\" -F 3844 -q 20 \"\$bam\" | python3 -c \"\$program\" \"\$tmp/sample.tsv\" \"\$isolate\" \"\$frame\"
done < <(tail -n +2 \"\$tmp/bams.tsv\")
" > "$out/calls.stream.part" 2> "$out/fetch.log"

# Publish each result only after the entire stream completes successfully.
awk -v out="$out" '/^@@/ {if (name) close(out "/" name ".tsv"); name=substr($0,3); next} {print > (out "/" name ".tsv")}' "$out/calls.stream.part"
mv "$out/calls.stream.part" "$out/calls.stream.tsv"
