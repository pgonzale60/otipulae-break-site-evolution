#!/bin/bash
# Is the CEZ-047 culture mixed with CEZ-061? (#98). Submit from $SCRATCH/Oscheius_tipulae/cez047_mix_check with cez047_mix_check.py alongside:
#   bsub -J cez047_tally -q normal -n 1 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o logs/%J.out -e logs/%J.err "bash cez047_mix_check.lsf.sh"
set -euo pipefail
C=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers
BCF=$C/bcftools/1.20--h8b25389_0/quay.io-biocontainers-bcftools-1.20--h8b25389_0-sha256:badc3a0c7af72a83e5761ab0e881aa84204694bdead003b47552cb283958f78d.sif
bcf() { singularity exec -B /lustre "$BCF" bcftools "$@"; }
RUN=/lustre/scratch122/tol/teams/blaxter/users/pg17/analyses/popgen_lineage_pi_dstat/run_20261126T005224Z
VCF=$RUN/call_full/joint.vcf.gz
REF11=$SCRATCH/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.1.primary.fa
# Registered ONT alignments to nxOscTipu1.1 (pde_registry.py read-artifacts --scope full_reads --kind bam; minimap2 2.28 -ax map-ont)
ONT=$TOL/Oscheius_tipulae/analysis/delfies_ont/bam
mkdir -p out
cut -f1,2 "$REF11.fai" > out/sizes_1p1.tsv
bcf view -m2 -M2 -v snps -i 'QUAL>=30' "$VCF" | bcf query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP]\n' > out/snps.tsv
python3 cez047_mix_check.py select out/snps.tsv "$RUN/call_full/samples.txt" out/sizes_1p1.tsv out
printf 'set\tsample\tplatform\tsites_selected\tsites_ge5_reads\tref_reads\tdonor_allele_reads\tpooled_fraction\tmedian_site_fraction\tsites_with_donor_reads\n' > out/tally.tsv
for D in CEZ-061 CEZ-274; do
  cut -f1,2 out/sites_$D.tsv > out/T_$D.tsv
  for S in CEZ-047 CEZ-061 CEZ-274; do
    bcf mpileup -f "$REF11" -T out/T_$D.tsv -a AD -B -q 20 -Q 20 -d 10000 --skip-indels "$RUN/bam/$S.bam" 2>/dev/null \
      | bcf query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > out/ill_${D}_in_$S.tsv
    python3 cez047_mix_check.py tally "${D}_private" "$S" illumina out/ill_${D}_in_$S.tsv out/sites_$D.tsv >> out/tally.tsv
  done
  for S in CEZ-047 CEZ-061 CEZ-274; do
    bcf mpileup -f "$REF11" -T out/T_$D.tsv -a AD -B -q 20 -Q 10 -d 10000 --skip-indels "$ONT/$S.ont.sorted.bam" 2>/dev/null \
      | bcf query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > out/ont_${D}_in_$S.tsv
    python3 cez047_mix_check.py tally "${D}_private" "$S" ont out/ont_${D}_in_$S.tsv out/sites_$D.tsv >> out/tally.tsv
  done
done
cat out/tally.tsv
