#!/usr/bin/env bash
# #98 site x isolate alleles from the 20 non-CEW1 assemblies (cbm_isolate_sites.py, cbm_isolate_site_matrix.py).
# 1. CEW1 table: cbm_variant_table.py on nxOscTipu1.2.
# 2. Site-first: 1.5 kb CEW1 flanks of every site -> each assembly (paf/<iso>.paf); cbm_isolate_sites.py reads the
#    allele between contiguous flanks (isolate_sites.tsv).
# 3. Locus-first: 1.5 kb flanks of every isolate PWM locus (frame_1p2/genome_loci_1p2.tsv) -> nxOscTipu1.2
#    (locus_flanks.paf).
# Stage into $D: cbm_variant_table.py, cbm_isolate_sites.py, genome_loci_1p2.tsv. (Originally run as LSF 134159 and
# 135566 with the same commands.)
#BSUB -J "cbm_iso_sites"
#BSUB -q normal
#BSUB -n 4
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/logs/iso.%J.out
#BSUB -e /lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae/popgen_6a/cbm_variant_table/logs/iso.%J.err
set -euo pipefail
S=/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/Oscheius_tipulae
D=$S/popgen_6a/cbm_variant_table
REF=$S/popgen_6a/ref/nxOscTipu1.2.primary.fa
MEME=$S/popgen_6a/min_subs/inputs/nxOscTipu1.2.cbm_hit_r25.meme
SITES=$S/popgen_6a/min_subs/inputs/site_ids.tsv
GEN=$S/issue353_cbm_hunt/genomes21.tsv
SIF=/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/community.wave.seqera.io-library-samtools_minimap2_python-c9b2a6b2ba2d6d79.img
MM=(singularity exec -B /lustre "$SIF" minimap2 -t 4 -c -x asm20 --secondary=yes -N 5)
export SINGULARITY_TMPDIR=/tmp
cd "$D"
mkdir -p paf
python3 cbm_variant_table.py "$MEME" "$REF" "$SITES" > variant_table.tsv

python3 - "$REF" variant_table.tsv genome_loci_1p2.tsv "$GEN" <<'EOF'
import csv, sys
def fasta(p):
    s, n, b = {}, None, []
    for l in open(p):
        if l[0] == ">":
            if n: s[n] = "".join(b).upper()
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    s[n] = "".join(b).upper()
    return s
ref = fasta(sys.argv[1])
with open("flanks.fa", "w") as out:
    for r in csv.DictReader((l for l in open(sys.argv[2]) if not l.startswith("#")), delimiter="\t"):
        g, s0 = ref[r["site"].split("-")[0]], int(r["start1"]) - 1
        out.write(f">{r['site']}|L\n{g[max(0, s0 - 1500):s0]}\n>{r['site']}|R\n{g[s0 + 33:s0 + 1533]}\n")
fa = {r["isolate"]: r["genome_fa"] for r in csv.DictReader(open(sys.argv[4]), delimiter="\t")}
loci = [r for r in csv.DictReader(open(sys.argv[3]), delimiter="\t") if r["isolate"] != "CEW1"]
with open("locus_flanks.fa", "w") as out:
    for iso in sorted({r["isolate"] for r in loci}):
        G = fasta(fa[iso])
        for r in (x for x in loci if x["isolate"] == iso):
            g, s0 = G[r["contig"]], int(r["start"]) - 1
            name = f"{iso}~{r['contig']}~{r['start']}"
            L, R = g[max(0, s0 - 1500):s0], g[s0 + 33:s0 + 1533]
            if len(L) >= 200: out.write(f">{name}~L\n{L}\n")
            if len(R) >= 200: out.write(f">{name}~R\n{R}\n")
EOF

tail -n +2 "$GEN" | while IFS=$'\t' read -r _ ISO FA _ _; do
  [ "$ISO" = CEW1 ] && continue
  "${MM[@]}" "$FA" flanks.fa > "paf/$ISO.paf"
done
python3 cbm_isolate_sites.py "$MEME" "$REF" variant_table.tsv "$GEN" paf 28.06 isolate_sites.tsv
"${MM[@]}" "$REF" locus_flanks.fa > locus_flanks.paf
echo DONE
