#!/usr/bin/env bash
# #444 I-L/FAM10 test 1: ONT reads (registered own-assembly BAMs; CEW1 on nxOscTipu1.2) that fully span each interval in ont_span_queries.tsv.
# Stage in $D: ont_span_queries.tsv. Submit: bsub < relocation_il_fam10_ontspan.lsf.sh   (one task, seconds)
#BSUB -J il_ontspan
#BSUB -q normal
#BSUB -n 1
#BSUB -M 4000
#BSUB -R "select[mem>4000] rusage[mem=4000]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/il_fam10/logs/ontspan_%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/il_fam10/logs/ontspan_%J.err
set -euo pipefail
D=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/relocation_tests/il_fam10
IMG=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
SX="singularity exec -B /lustre $IMG"
cd "$D"
printf 'isolate\tcontig_in_bam\tstart\tend\tlabel\tn_spanning_primary\tn_spanning_mapq20\tn_overlapping_any\n' > out/ont_span.tsv
tail -n +2 ont_span_queries.tsv | while IFS=$'\t' read -r iso contig s e label bam; do
  full=$($SX samtools view -H "$bam" | awk -F'\t' -v c="$contig" '$1=="@SQ"{n=substr($2,4); if(n==c || index(n,"|" c "|")>0 || index(n, c)>0){print n; exit}}')
  $SX samtools view -F 0x904 "$bam" "$full:$s-$e" | python3 -c '
import re,sys
s,e=int(sys.argv[1]),int(sys.argv[2])
n=m=a=0
for l in sys.stdin:
    f=l.split("\t"); pos=int(f[3]); mq=int(f[4])
    end=pos-1+sum(int(x) for x,o in re.findall(r"(\d+)([MDN=X])",f[5]))
    a+=1
    if pos<=s and end>=e:
        n+=1; m+= mq>=20
print(n,m,a)' "$s" "$e" | { read -r n m a; printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$iso" "$full" "$s" "$e" "$label" "$n" "$m" "$a" >> out/ont_span.tsv; }
done
echo DONE >&2
