#!/usr/bin/env bash
# #98 9b: ONT reads of an isolate mapped to nxOscTipu1.2 at any MAPQ around one CEW1 CBM site, for sites the
# MAPQ >= 20 ONT layer (cbm_site_ont.lsf.sh) and the own-assembly layer (cbm_own_frame.lsf.sh) leave unplaced.
# All reads are mapped (minimap2 map-ont); mapped alignments, secondary included, within site +-WIN bp are kept in
# <ISO>.<SITE>.bam. Primary and supplementary alignments over site +-WIN are read twice: cbm_locus_healed.py
# (healed junctions, uncut spanning reads and base counts over the 33-mer +-TPAD bp) and cbm_end_junction.py
# (reads at the site and the chromosome-end junctions near it, <SITE>.ends.tsv); all at any MAPQ and at MAPQ >= 20.
# ISOS: comma-separated isolates (array index i = i-th isolate); SITE: a site of variant_table.tsv.
# Scripts are read from $D/relaxed.
#   ISOS=CEZ-047,... SITE=I-L.1 bsub -J "cbm_site_relaxed[1-8]" -q yesterday < cbm_site_relaxed.lsf.sh   (from $D/relaxed)
#BSUB -q normal
#BSUB -n 7
#BSUB -M 24000
#BSUB -R "select[mem>24000] rusage[mem=24000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/relaxed/logs/%J_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/relaxed/logs/%J_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
GEN=$S/issue353_cbm_hunt/genomes21.tsv
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
X=(singularity exec --cleanenv -B /lustre "$SIF")
export SINGULARITY_TMPDIR=/tmp
WIN=30000
TPAD=10

IFS=, read -r -a ISO_LIST <<< "$ISOS"
ISO=${ISO_LIST[$(( ${LSB_JOBINDEX:-1} - 1 ))]}
ONT_DIR=$(awk -F'\t' -v i="$ISO" '$2==i{print $4}' "$GEN")
shopt -s nullglob
fqs=("$ONT_DIR"/*.fastq.gz)
(( ${#fqs[@]} > 0 )) || { echo "no ONT reads for $ISO in $ONT_DIR" >&2; exit 1; }
read -r C END P SEQ < <(awk -F'\t' -v s="$SITE" '!/^#/ && $1==s{split($2,a,"-"); print a[1], a[2], $6, $8}' "$D/variant_table.tsv")
[[ -n "$P" ]] || { echo "site $SITE not in variant_table.tsv" >&2; exit 1; }
LO=$(( P > WIN ? P - WIN : 1 )); HI=$(( P + 32 + WIN ))

O=$D/relaxed/$ISO
mkdir -p "$O"
cd "$O"
printf "%s\t%d\t%d\n" "$C" "$(( LO - 1 ))" "$HI" > window.bed
"${X[@]}" minimap2 -ax map-ont -t 6 "$REF" "${fqs[@]}" \
  | "${X[@]}" samtools view -u -F 0x4 -L window.bed - \
  | "${X[@]}" samtools sort -@ 2 -m 1G -o "$ISO.$SITE.bam" -
"${X[@]}" samtools index "$ISO.$SITE.bam"
"${X[@]}" samtools view -h -F 0x100 "$ISO.$SITE.bam" "$C:$LO-$HI" \
  | "${X[@]}" python3 "$D/relaxed/cbm_locus_healed.py" ont "$SITE" "$SITE:$(( P - TPAD ))-$(( P + 32 + TPAD ))"
"${X[@]}" samtools view -F 0x100 "$ISO.$SITE.bam" "$C:$LO-$HI" \
  | "${X[@]}" python3 "$D/relaxed/cbm_end_junction.py" "$ISO" "$SITE" "$END" "$P" "$SEQ" > "$SITE.ends.tsv"
echo DONE "$ISO"
