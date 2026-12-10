#!/usr/bin/env bash
# 6b: independent DELFIES breakpoints on nxOscTipu1.2 from CEW1 WGS: task 1 = ONT, task 2 = Illumina.
# ONT reads are regenerated from the nxOscTipu1.1 ONT BAM (primary alignments incl. unmapped; no CEW1 ONT fastq is staged) and mapped
# with minimap2 -ax map-ont; Illumina SRR21641100 with minimap2 -ax sr (the presets of the 1.1 BAMs). DELFIES as in analysis/delfies_t2t.
#BSUB -J "cew1_wgs_delfies[1-2]"
#BSUB -q normal
#BSUB -n 16
#BSUB -M 48000
#BSUB -R "select[mem>48000] rusage[mem=48000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/wgs_delfies_%I.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/wgs_delfies_%I.%J.err
set -euo pipefail
OUT=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
TOLD=/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae
PG17=/lustre/scratch122/tol/teams/blaxter/users/pg17
PY=$PG17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
DELFIES_SIF=$PG17/singularity_cache/depot.galaxyproject.org-singularity-delfies-0.11.0--pyhdfd78af_0.img
REF=$OUT/ref/nxOscTipu1.2.primary.fa
export SINGULARITY_TMPDIR=/tmp
x() { singularity exec --cleanenv -B /lustre "$PY" "$@"; }
cd "$OUT"; mkdir -p wgs
if [[ "$LSB_JOBINDEX" == 1 ]]; then
  KIND=ont; BAM=wgs/CEW1.ont.nxOscTipu1.2.bam
  x samtools fastq -@ 4 -F 0x900 "$TOLD/analysis/coverage/minimap/ont/nxOscTipu1.1.ont.bam" \
    | x minimap2 -ax map-ont -t 12 "$REF" - | x samtools sort -@ 4 -o "$BAM" -
else
  KIND=illumina; BAM=wgs/CEW1.illumina.nxOscTipu1.2.bam
  x minimap2 -ax sr -t 12 "$REF" "$TOLD/genomic_data/CEW1/illumina/SRR21641100_1.fastq.gz" "$TOLD/genomic_data/CEW1/illumina/SRR21641100_2.fastq.gz" \
    | x samtools sort -@ 4 -o "$BAM" -
fi
x samtools index -@ 4 "$BAM"
x samtools flagstat "$BAM" > "${BAM%.bam}.flagstat"
mkdir -p "wgs/delfies_$KIND"
singularity exec --cleanenv -B /lustre "$DELFIES_SIF" delfies --threads 4 --sample_name "CEW1_$KIND" --telo_forward_seq TTAGGC "$REF" "$BAM" "wgs/delfies_$KIND"
echo "DONE $KIND"
