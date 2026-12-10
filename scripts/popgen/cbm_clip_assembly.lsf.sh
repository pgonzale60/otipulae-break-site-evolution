#!/usr/bin/env bash
# #98 9b: assemble the non-CEW1 sequence beyond a chromosome-end junction (cbm_end_junction.py) and scan it with the
# CBM PWM. Needs the cbm_site_relaxed.lsf.sh outputs of the same ISOS and SITE: <ISO>.<SITE>.bam and <SITE>.ends.tsv.
# Reads whose outer clip starts at the junction with the most reads are fetched whole from the ONT fastqs
# (cbm_clip_assembly.py names/fetch; an existing reads.fa is reused), assembled with Flye (--nano-raw; fallbacks
# below), aligned to nxOscTipu1.2 (minimap2 asm20) and scanned (cbm_clip_assembly.py scan) into
# <SITE>.clip_scan.tsv. Outputs in <farm22_dir>/relaxed/<ISO>/clipasm.
# Scripts (cbm_clip_assembly.py, cbm_own_frame.py) are read from $D/relaxed.
#   ISOS=CEZ-047,... SITE=I-L.1 bsub -J "cbm_clip_asm[1-8]" -q yesterday < cbm_clip_assembly.lsf.sh   (from $D/relaxed)
#BSUB -q normal
#BSUB -n 3
#BSUB -M 12000
#BSUB -R "select[mem>12000] rusage[mem=12000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/relaxed/logs/%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/relaxed/logs/%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
GEN=$S/issue353_cbm_hunt/genomes21.tsv
MEME=/lustre/scratch122/tol/teams/blaxter/users/pg17/workflows/otipulae-break-site-evolution/configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
FLYE=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/depot.galaxyproject.org-singularity-flye-2.9.5--py39hdf45acc_1.img
RACON=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/racon-1.5.0--h077b44d_8.sif
RACON_ROUNDS=2
X=(singularity exec --cleanenv -B /lustre "$SIF")
export SINGULARITY_TMPDIR=/tmp

IFS=, read -r -a ISO_LIST <<< "$ISOS"
ISO=${ISO_LIST[$(( ${LSB_JOBINDEX:-1} - 1 ))]}
ONT_DIR=$(awk -F'\t' -v i="$ISO" '$2==i{print $4}' "$GEN")
shopt -s nullglob
fqs=("$ONT_DIR"/*.fastq.gz)
(( ${#fqs[@]} > 0 )) || { echo "no ONT reads for $ISO in $ONT_DIR" >&2; exit 1; }

O=$D/relaxed/$ISO/clipasm
mkdir -p "$O"
cd "$O"
"${X[@]}" samtools view "../$ISO.$SITE.bam" | "${X[@]}" python3 "$D/relaxed/cbm_clip_assembly.py" names "../$SITE.ends.tsv" names.txt
[[ -s reads.fa ]] || "${X[@]}" python3 "$D/relaxed/cbm_clip_assembly.py" fetch names.txt reads.fa "${fqs[@]}"
echo "$ISO: $(wc -l < names.txt) junction reads, $(grep -c '>' reads.fa) fetched"
# Flye's default mode can drop every contig of a small read set; then --meta, then (DF5062: no contigs either way)
# the read with the longest outer clip polished by the others (racon, RACON_ROUNDS rounds) as flye/assembly.fasta.
# An existing flye/assembly.fasta is reused.
if [[ ! -s flye/assembly.fasta ]]; then
rm -rf flye
singularity exec --cleanenv -B /lustre "$FLYE" flye --nano-raw reads.fa --out-dir flye -t 3 --min-overlap 1000 || {
  rm -rf flye
  singularity exec --cleanenv -B /lustre "$FLYE" flye --nano-raw reads.fa --out-dir flye -t 3 --min-overlap 1000 \
    --meta
} || {
  rm -rf flye && mkdir flye
  # renamed: racon rejects a target whose name is also a read with different (polished) sequence
  "${X[@]}" samtools faidx reads.fa "$(head -1 names.txt)" | sed '1s/.*/>contig_1/' > flye/backbone.fa
  for r in $(seq "$RACON_ROUNDS"); do
    "${X[@]}" minimap2 -x map-ont -t 3 flye/backbone.fa reads.fa > flye/racon.paf
    singularity exec --cleanenv -B /lustre "$RACON" racon -u -t 3 reads.fa flye/racon.paf flye/backbone.fa \
      > flye/polished.fa
    sed '1s/.*/>contig_1/' flye/polished.fa > flye/backbone.fa
    echo "racon round $r"
  done
  cp flye/backbone.fa flye/assembly.fasta
}
fi
"${X[@]}" minimap2 -x asm20 "$REF" flye/assembly.fasta > assembly.paf
"${X[@]}" python3 "$D/relaxed/cbm_clip_assembly.py" scan "$MEME" "$D/variant_table.tsv" "$SITE" flye/assembly.fasta \
  assembly.paf "$SITE.clip_scan.tsv"
# every junction read on its own: how many end in telomere at a kept motif half, how many carry an intact site
"${X[@]}" python3 "$D/relaxed/cbm_clip_assembly.py" scan "$MEME" "$D/variant_table.tsv" "$SITE" reads.fa /dev/null \
  "$SITE.read_scan.tsv"
"${X[@]}" python3 "$D/relaxed/cbm_clip_assembly.py" tally "$ISO" "$SITE.read_scan.tsv" > "$SITE.read_tally.tsv"
echo DONE "$ISO"
