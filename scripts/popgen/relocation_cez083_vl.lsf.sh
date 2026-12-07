#!/usr/bin/env bash
# #444 CEZ-083 V-L relocation tests, Farm22 side. One script, MODE selects the job; submit from the work dir
# $SCRATCH/Oscheius_tipulae/relocation_tests/cez083_vl (holds landmarks.json, queries.fa, ivr_slice.fa, mini_ref.fa,
# kmer_patterns.txt, ill.list, cez083_ctg5.fa, relocation_cez083_vl.py):
#   MODE=asm bsub -J r083asm[1-21]  -n 4 -M 8000  -R "select[mem>8000] rusage[mem=8000] span[hosts=1]" -q normal -o logs/asm_%I.out -e logs/asm_%I.err < relocation_cez083_vl.lsf.sh
#   MODE=ont bsub -J r083ont[1-20]  -n 8 -M 16000 -R "select[mem>16000] rusage[mem=16000] span[hosts=1]" -q normal -o logs/ont_%I.out -e logs/ont_%I.err < relocation_cez083_vl.lsf.sh
#   MODE=ill bsub -J r083ill[1-43]  -n 2 -M 4000  -R "select[mem>4000] rusage[mem=4000] span[hosts=1]" -q normal -o logs/ill_%I.out -e logs/ill_%I.err < relocation_cez083_vl.lsf.sh
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
T=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae
D=$S/relocation_tests/cez083_vl
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
X=(singularity exec --cleanenv -B /lustre "$SIF")
export SINGULARITY_TMPDIR=/tmp
cd "$D"
IDX=${LSB_JOBINDEX:-1}
case "${MODE:?MODE=asm|ont|ill}" in
  asm)   # CEZ-083 flank/block/IV-R queries vs every assembly (CEW1 = nxOscTipu1.2)
    read -r ISO G < <(awk -F'\t' -v i="$IDX" 'NR==i+1{print $2"\t"$3}' asm.genomes.tsv)
    mkdir -p paf paf/ivr
    "${X[@]}" minimap2 -x asm20 -k15 -w5 -c --cs --secondary=yes -N 20 -t 4 "$G" queries.fa > paf/$ISO.paf
    "${X[@]}" minimap2 -x asm20 -c --cs --secondary=no -t 4 "$G" ivr_slice.fa > paf/ivr/$ISO.paf
    ;;
  ont)   # all ONT reads of the isolate -> mini reference (CEZ-083 contig 0-30 kb + CEW1 V, IV-L, IV-R), keep mapped
    ISO=$(awk -F'\t' -v i="$IDX" 'NR==i+1{print $2}' ont.isolates.tsv)
    OD=$(awk -F'\t' -v i="$IDX" 'NR==i+1{print $4}' ont.isolates.tsv)
    mkdir -p ont_bam
    shopt -s nullglob
    fq=("$OD"/*.fastq.gz "$OD"/*.fq.gz "$OD"/*.fastq "$OD"/*.fq)
    (( ${#fq[@]} )) || { echo "no ONT reads $OD" >&2; exit 1; }
    zcat -f "${fq[@]}" | "${X[@]}" minimap2 -ax map-ont -t 8 --secondary=no -Y mini_ref.fa - 2>/dev/null \
      | "${X[@]}" samtools view -b -F 4 - | "${X[@]}" samtools sort -@ 4 -o ont_bam/$ISO.mini.bam -
    "${X[@]}" samtools index ont_bam/$ISO.mini.bam
    ;;
  ill)   # junction / continuity k-mer counts in all Illumina reads (both orientations, exact)
    ISO=$(sed -n "${IDX}p" ill.list)
    mkdir -p kmer_counts
    shopt -s nullglob
    fq=("$T/genomic_data/$ISO/illumina"/*.fastq.gz)
    (( ${#fq[@]} )) || { echo "no Illumina reads for $ISO" >&2; exit 1; }
    { zcat "${fq[@]}" | tee >(wc -l > kmer_counts/$ISO.lines) | grep -F -o -f kmer_patterns.txt | sort | uniq -c; } > kmer_counts/$ISO.raw || true
    sleep 2
    { echo "total_reads $(( $(cat kmer_counts/$ISO.lines) / 4 ))"; cat kmer_counts/$ISO.raw; } > kmer_counts/$ISO.counts.tsv
    ;;
esac
