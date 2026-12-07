#!/usr/bin/env bash
# #98 Fig. 4 analogue, ONT pass: map each isolate's ONT reads to nxOscTipu1.2, keep MAPQ>=20 alignments in the
# 25 CEW1 CBM site windows (+-3 kb), then per site take reads aligned across site-200..site+33+200 (the motif
# with 200 bp of aligned sequence on both sides, so a healed read's telomere tail cannot stand in for the motif)
# and build their consensus over site+-40 bp. n_span1k counts reads that also cover +-1 kb (uncut molecules).
# sv lists each distinct deletion/insertion >= SV_MIN bp in the spanning reads that touches site+-40 bp, in
# nxOscTipu1.2 coordinates: D:<contig>:<first deleted base>-<last deleted base>:<len>:x<reads>, or
# I:<contig>:<base before insertion>:<len>:x<reads>; most-supported first, ';'-separated.
#BSUB -J "cbm_site_ont[1-20]"
#BSUB -q normal
#BSUB -n 8
#BSUB -M 24000
#BSUB -R "select[mem>24000] rusage[mem=24000] span[hosts=1] affinity[core(1)]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/logs/ont_%I.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/logs/ont_%I.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
GEN=$S/issue353_cbm_hunt/genomes21.tsv
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
X=(singularity exec --cleanenv -B /lustre "$SIF")
export SINGULARITY_TMPDIR=/tmp
SPAN=200
PADC=40
SV_MIN=50

IDX=$(( ${LSB_JOBINDEX:-1} + 1 ))   # skip CEW1 (row 1)
read -r _ ISO _ ONT_DIR _ < <(awk -F'\t' -v i="$IDX" 'NR==i+1{print}' "$GEN")
shopt -s nullglob
fqs=("$ONT_DIR"/*.fastq.gz)
(( ${#fqs[@]} > 0 )) || { echo "no ONT reads for $ISO in $ONT_DIR" >&2; exit 1; }

O=$D/ont/$ISO
mkdir -p "$O"
cd "$O"
# site table: site, contig, start1 (33-mer), from variant_table.tsv
awk -F'\t' '!/^#/ && $1!="site"{split($1,a,"-"); print $1"\t"a[1]"\t"$6}' "$D/variant_table.tsv" > sites.tsv
awk -F'\t' '{s=$3-3001; if(s<0)s=0; print $2"\t"s"\t"$3+32+3000}' sites.tsv > windows.bed

if [ ! -s "$ISO.sites.bam.bai" ]; then
  "${X[@]}" minimap2 -ax map-ont -t 7 "$REF" "${fqs[@]}" \
    | "${X[@]}" samtools view -u -q 20 -L windows.bed - \
    | "${X[@]}" samtools sort -@ 2 -m 1G -o "$ISO.sites.bam" -
  "${X[@]}" samtools index "$ISO.sites.bam"
fi

printf "isolate\tsite\tn_window\tn_span\tn_span1k\tsv\tconsensus\n" > ont_sites.tsv
while IFS=$'\t' read -r SITE C P; do
  s=$(( P - SPAN )); e=$(( P + 32 + SPAN ))
  nwin=$("${X[@]}" samtools view -c "$ISO.sites.bam" "$C:$(( P > 3000 ? P - 3000 : 1 ))-$(( P + 3032 ))")
  "${X[@]}" samtools view -b -F 0x900 -e "pos <= $s && endpos >= $e" -o "span.$SITE.bam" "$ISO.sites.bam" "$C:$P-$(( P + 32 ))"
  "${X[@]}" samtools index "span.$SITE.bam"
  nspan=$("${X[@]}" samtools view -c "span.$SITE.bam")
  n1k=$("${X[@]}" samtools view -c -e "pos <= $(( P - 1000 )) && endpos >= $(( P + 32 + 1000 ))" "span.$SITE.bam")
  cons=""
  if (( nspan > 0 )); then
    # empty when every spanning read carries a deletion over the window (grep -v then exits 1)
    cons=$("${X[@]}" samtools consensus -a -m simple -c 0.5 -d 1 --show-ins yes --show-del no \
             -r "$C:$(( P - PADC ))-$(( P + 32 + PADC ))" "span.$SITE.bam" | { grep -v '^>' || true; } | tr -d '\n')
  fi
  sv=$("${X[@]}" samtools view "span.$SITE.bam" | awk -v lo=$(( P - PADC )) -v hi=$(( P + 32 + PADC )) -v m="$SV_MIN" '
    { pos = $4; c = $6
      while (match(c, /^[0-9]+[MIDNSHP=X]/)) {
        n = substr(c, 1, RLENGTH - 1) + 0; op = substr(c, RLENGTH, 1); c = substr(c, RLENGTH + 1)
        if (op == "D" && n >= m && pos <= hi && pos + n - 1 >= lo) print "D:" $3 ":" pos "-" pos + n - 1 ":" n
        if (op == "I" && n >= m && pos - 1 >= lo && pos - 1 <= hi) print "I:" $3 ":" pos - 1 ":" n
        if (op ~ /[MD=XN]/) pos += n } }' | sort | uniq -c | sort -k1,1nr -k2,2 | awk '{printf "%s%s:x%s", (NR > 1 ? ";" : ""), $2, $1}')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$ISO" "$SITE" "$nwin" "$nspan" "$n1k" "$sv" "$cons" >> ont_sites.tsv
done < sites.tsv
cp ont_sites.tsv "$D/ont/$ISO.ont_sites.tsv"
echo "DONE $ISO"
