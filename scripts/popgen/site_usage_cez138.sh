#!/usr/bin/env bash
# CEZ-138 (late-registered Illumina, #98): the per-isolate short-read stages that the 42-isolate run did for the others.
#   remap1p2 -> ownasm (own assembly from genomes21.tsv) -> compare1p1 -> telomere reads vs the DF5110 assembly (round 6)
# Same commands as run_remap.sh / run_telo_df5110.sh on Farm22; requires stage 1 (work/CEZ-138/CEZ-138.cew1.bam).
# Submit: bsub < site_usage_cez138.sh
#BSUB -J su_cez138
#BSUB -q normal
#BSUB -n 4
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/site_usage/cez138.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/site_usage/cez138.%J.err
set -euo pipefail
ISO=CEZ-138
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/site_usage
W=$S/r1p2
REF=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa
IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
SING="singularity exec --cleanenv -B /lustre $IMG"
BAM=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/break_matrix_illumina/work/$ISO/$ISO.cew1.bam
cd $S
python3 site_usage_remap.py remap1p2 --isolate $ISO --bam $BAM --mmi $W/nxOscTipu1.2.sr.mmi --mmi-ref $REF --fai $REF.fai --sites site_ids.tsv --out-dir $W
echo remap done
FA=$(awk -F'\t' -v i=$ISO '$2==i{print $3}' genomes21.tsv)
[[ -s $FA.fai ]] && cp $FA.fai $W/own/$ISO.asm.fai || $SING samtools faidx $FA --fai-idx $W/own/$ISO.asm.fai
python3 site_usage_remap.py ownasm --isolate $ISO --asm $FA --asm-fai $W/own/$ISO.asm.fai --ref $REF --fai $REF.fai \
   --sites site_ids.tsv --inner $W/site_inner_flanks.fa --flanks $W/$ISO.flanks.fa --out-dir $W/own
echo own done
mkdir -p $W/cmp
python3 site_usage_remap.py compare1p1 --isolate $ISO --bam $BAM --r1p2 $W --sites-1p1 site_summary.tsv --out-dir $W/cmp
echo cmp done
cd $S/df5110reads; mkdir -p telo
$SING minimap2 -ax sr -N 5 -t 2 asm.mmi $W/$ISO.telo_reads.fa 2>/dev/null | python3 ../site_usage_df5110_reads.py $ISO telo/$ISO.tsv
echo ALL_DONE
