#!/usr/bin/env bash
# #98: is the Helitron/RTE nest that CEW1 carries inward of IV-L.1 (nxOscTipu1.1 IV:40,109-56,866, Earl Grey)
# present at the IV-L end of each of the 21 germline genomes? CEW1 IV:36,001-62,000 (nxOscTipu1.2) is cut into
# 1-kb tiles and aligned to every genome in genomes21.tsv (CEW1 row = nxOscTipu1.1, the control).
# Classification is done locally by ivl_te_nest.py from the PAFs.
# Run: bsub < ivl_te_nest.lsf.sh   (Farm22)
#BSUB -J ivl_te_nest
#BSUB -q normal
#BSUB -n 2
#BSUB -M 4000
#BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/clade_ivl_check/logs/%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/clade_ivl_check/logs/%J.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/clade_ivl_check
GEN=$S/issue353_cbm_hunt/genomes21.tsv
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
CB=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers
MM=$CB/minimap2/2.28--he4a0461_1/quay.io-biocontainers-minimap2-2.28--he4a0461_1-sha256:c97a8030f7ef3112e4dac6ace59af9931aec0386725e3c3f3ec30abcda804bd9.sif
ST=$CB/samtools/1.20--h50ea8bc_0/quay.io-biocontainers-samtools-1.20--h50ea8bc_0-sha256:d0ebd10e887e3ddd02d071f1ca7b649dc90dc6fb99a5ffd0f5ebf8611a1f92cc.sif
export SINGULARITY_TMPDIR=/tmp
cd "$D"
mkdir -p paf logs
singularity exec -B /lustre "$ST" samtools faidx "$REF" IV:36001-62000 > region.fa
python3 - <<'PY'
s = "".join(l.strip() for l in open("region.fa") if not l.startswith(">"))
with open("tiles.fa", "w") as f:
    for i in range(0, len(s) - 999, 1000):
        f.write(">IV_%d_%d\n%s\n" % (36001 + i, 36000 + i + 1000, s[i:i + 1000]))
    # retained flank between IV-L.1 (39,790) and the nest (40,109): marks the IV-L end even on contigs that stop near the break
    f.write(">IV_%d_%d\n%s\n" % (39810, 40100, s[39810 - 36001:40100 - 36000]))
PY
tail -n +2 "$GEN" | while IFS=$'\t' read -r _ iso fa _ _; do
  singularity exec -B /lustre "$MM" minimap2 -cx asm10 -N 10 -p 0.5 --secondary=yes "$fa" tiles.fa > "paf/$iso.tiles.paf" 2>/dev/null
  # telomere hexamers (TTAGGC/GCCTAA, overlapping) in the first and last 1 kb of every contig
  python3 - "$fa" > "paf/$iso.contig_ends.tsv" <<'PY'
import sys
def tel(s):
    s = s.upper()
    return sum(s.startswith(m, i) for i in range(len(s) - 5) for m in ("TTAGGC", "GCCTAA"))
name, seq = None, []
def emit():
    if name:
        s = "".join(seq)
        print(f"{name}\t{len(s)}\t{tel(s[:1000])}\t{tel(s[-1000:])}")
for line in open(sys.argv[1]):
    if line.startswith(">"):
        emit(); name, seq = line[1:].split()[0], []
    else:
        seq.append(line.strip())
emit()
PY
done
