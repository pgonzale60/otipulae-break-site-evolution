#!/bin/bash
# Domain and Dfam checks of the FAM03 unit (#98). Farm22; run after cbm_fam03_structure.py (which writes orfs.faa).
# Usage: cbm_fam03_domains.sh OUT_DIR   (OUT_DIR holds orfs.faa; also receives pfam/, lib2/, rm/)
set -euo pipefail
O=$1
REF=$SCRATCH/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa
HMMER=$(ls /software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/hmmer/3.4--hdbdd923_1/*.sif | head -1)
EARLGREY=$PG17/singularity_cache/depot.galaxyproject.org-singularity-earlgrey-6.1.1--h9948957_0.img
PY=$PG17/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img
DFAM=/lustre/scratch122/tol/resources/dfam/3.9/families/FamDB

# Pfam-A (2022 copy kept with the pif1_evo freeze) on the six-frame ORFs
mkdir -p "$O/pfam"
if [ ! -f "$O/pfam/Pfam-A.hmm.h3m" ]; then
  zcat "$PG17/freeze/2022-02-17/data/multi/pif1_evo/hmmscan/Pfam-A.hmm.gz" > "$O/pfam/Pfam-A.hmm"
  singularity exec -B /lustre "$HMMER" hmmpress "$O/pfam/Pfam-A.hmm" > /dev/null
fi
singularity exec -B /lustre "$HMMER" hmmscan --noali --domE 1e-3 --cpu 4 --domtblout "$O/orfs.domtbl" "$O/pfam/Pfam-A.hmm" "$O/orfs.faa" > /dev/null

# RepeatMasker 4.1.8 (EarlGrey image) against the Dfam 3.9 nematode partitions, on I:9,000-21,000 (both FAM03 copies at I-L)
singularity exec -B /lustre "$PY" samtools faidx "$REF" I:9000-21000 | sed 's/>.*/>I_9k_21k/' > "$O/Iregion.fa"
rm -rf "$O/lib2" "$O/rm"; mkdir -p "$O/lib2" "$O/rm"
singularity exec -B /lustre "$EARLGREY" bash -c "cd /usr/local/share/RepeatMasker/Libraries && cp Artefacts.embl RMRBMeta.embl RMRB_spec_to_tax.json README.meta RepeatAnnotationData.pm RepeatMasker.lib RepeatPeps.lib $O/lib2/"
ln -s "$DFAM" "$O/lib2/famdb"
singularity exec -B /lustre -B /software "$EARLGREY" RepeatMasker -libdir "$O/lib2" -species nematoda -engine rmblast -pa 4 -dir "$O/rm" "$O/Iregion.fa"
