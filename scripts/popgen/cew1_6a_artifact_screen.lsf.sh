#BSUB -J cew1_6a_screen
#BSUB -q normal
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000]"
#BSUB -W 60
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/screen.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/logs/screen.%J.err
set -euo pipefail
D=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a
PI=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img
cp $D/partition/partition.tsv $D/ont_read_partition.tsv
singularity exec --cleanenv -B /lustre -B /software $PI python3 $D/scripts/cew1_6a_artifact_screen.py $D $D/ref/nxOscTipu1.1.primary.fa $D/illumina_nonhealed_clip/nonhealed.bam > $D/ref_artifact_candidates.tsv
echo screen-done
