#!/usr/bin/env bash
# #98 9b: where is a CBM family cut, and on which side does the telomere go? (cbm_family_heal.py). One array task per
# isolate with ONT reads in genomes21.tsv (row LSB_JOBINDEX among those). Reads carrying a kept half of the family's
# 33-mer, or a telomere at an end, are pulled from the ONT fastqs, scanned (cbm_clip_assembly.py scan: PWM hits and
# both halves next to telomere), mapped to nxOscTipu1.2 (minimap2 map-ont, no secondary) and classified per event;
# existing reads.fa, scan.tsv and reads.paf are reused. Outputs in <farm22_dir>/family_heal/<FAMILY>/<ISO>/. Scripts
# (cbm_family_heal.py, cbm_clip_assembly.py, cbm_own_frame.py) are read from $D/family_heal.
#   FAMILY=FAM10 bsub -J "cbm_fam_heal[1-20]" -q yesterday < cbm_family_heal.lsf.sh   (from $D/family_heal)
#BSUB -q normal
#BSUB -n 3
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/family_heal/logs/%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/family_heal/logs/%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
GEN=$S/issue353_cbm_hunt/genomes21.tsv
MEME=/lustre/scratch122/tol/teams/blaxter/users/pg17/workflows/otipulae-break-site-evolution/configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
X=(singularity exec --cleanenv -B /lustre "$SIF")
P=$D/family_heal
export SINGULARITY_TMPDIR=/tmp

read -r ISO ONT_DIR < <(awk -F'\t' -v k="${LSB_JOBINDEX:-1}" 'NR>1 && $4!="-" {n++; if (n==k) print $2, $4}' "$GEN")
shopt -s nullglob
fqs=("$ONT_DIR"/*.fastq.gz)
(( ${#fqs[@]} > 0 )) || { echo "no ONT reads for $ISO in $ONT_DIR" >&2; exit 1; }
SITE=$(awk -F'\t' -v f="$FAMILY" '$4==f {print $1; exit}' "$D/variant_table.tsv")

O=$P/$FAMILY/$ISO
mkdir -p "$O"
cd "$O"
[[ -s reads.fa ]] || "${X[@]}" python3 "$P/cbm_family_heal.py" pull "$D/variant_table.tsv" "$FAMILY" reads.fa "${fqs[@]}"
echo "$ISO: $(grep -c '>' reads.fa) reads pulled"
[[ -s scan.tsv ]] || "${X[@]}" python3 "$P/cbm_clip_assembly.py" scan "$MEME" "$D/variant_table.tsv" "$SITE" reads.fa \
  /dev/null scan.tsv
[[ -s reads.paf ]] || "${X[@]}" minimap2 -x map-ont --secondary=no -t 3 "$REF" reads.fa > reads.paf
"${X[@]}" python3 "$P/cbm_family_heal.py" classify "$ISO" "$D/variant_table.tsv" "$FAMILY" scan.tsv reads.paf \
  "$FAMILY.events.tsv"
echo DONE "$ISO"
