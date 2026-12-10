#!/usr/bin/env bash
# Farm22 step for #98 analysis 1. Writes under $S/site_map:
#   query.fa            cbmdiscovery PDE_BREAK_SITE windows and LOW_COHERENCE_JUNCTION anchors of all samples (~200 bp)
#   query_vs_1.2.{strict,relaxed}.paf   placement on nxOscTipu1.2 (minimap2 -x sr --secondary=yes -N 5 or 50; relaxed adds -k 11 -w 4 -m 20 -s 20; the sr preset alone sets --secondary=no and would hide multi-copy windows)
#   ownframe.tsv        windows of the assembled isolates placed on their own assembly and lifted to nxOscTipu1.2
#   sample_stats.tsv    per-sample run statistics
# Runs on the login node (under a minute). Usage: cbm_panel_map_windows.sh
set -euo pipefail
S=$SCRATCH/Oscheius_tipulae/cbmdiscovery_stage1
R=$S/results/Oscheius_tipulae/nxOscTipu1/analysis/cbmdiscovery
REF=$SCRATCH/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa
GENOMES=$WF/otipulae-break-site-evolution/results/UNFROZEN/popgen/break_motif_origin/cbm_hunt/inputs/genomes21.tsv
OUT=$S/site_map
SIF=/software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/minimap2/2.28--he4a0461_1/quay.io-biocontainers-minimap2-2.28--he4a0461_1-sha256:c97a8030f7ef3112e4dac6ace59af9931aec0386725e3c3f3ec30abcda804bd9.sif
MM="singularity exec -B /lustre $SIF minimap2"
mkdir -p "$OUT"
python3 - "$R" "$OUT/query.fa" <<'PY'
import csv, glob, os, sys
R, out = sys.argv[1:3]
o = open(out, "w")
for f in sorted(glob.glob(R + "/*.junction_catalog.tsv")):
    s = os.path.basename(f).split(".")[0]
    cat = {r["anchor_id"]: r for r in csv.DictReader(open(f), delimiter="\t")}
    # PDE windows: sequences and headers as written by cbmdiscovery
    for line in open(f"{R}/{s}.break_windows_300bp.fasta"):
        o.write(">" + s + "|" + line[1:] if line[0] == ">" else line)
    # low-coherence anchors: the candidate-anchor sequence
    keep = False
    for line in open(f"{R}/{s}.candidate_anchors.fasta"):
        if line[0] == ">":
            a = line[1:].split()[0]
            keep = a in cat and cat[a]["classification"] == "LOW_COHERENCE_JUNCTION"
            if keep:
                r = cat[a]
                o.write(">%s|%s class=LOW_COHERENCE_JUNCTION c_telo=%s c_germ=%s coherence=%s\n" % (s, a, r["c_telo"], r["c_germ"], r["coherence"]))
        elif keep:
            o.write(line)
PY
$MM -x sr --secondary=yes -c -N 5 -t 4 "$REF" "$OUT/query.fa" > "$OUT/query_vs_1.2.strict.paf" 2> "$OUT/minimap2.strict.err"
$MM -x sr --secondary=yes -k 11 -w 4 -m 20 -s 20 -N 50 -c -t 4 "$REF" "$OUT/query.fa" > "$OUT/query_vs_1.2.relaxed.paf" 2> "$OUT/minimap2.relaxed.err"
python3 "$(dirname "$(readlink -f "$0")")/cbm_panel_ownframe.py" "$OUT/query.fa" "$GENOMES" "$MM" "$REF" "$OUT/ownframe.tsv" 
python3 - "$R" "$OUT/sample_stats.tsv" <<'PY'
import csv, glob, json, os, sys
R, out = sys.argv[1:3]
with open(out, "w") as o:
    o.write("sample\tisolate\ttotal_reads_scanned\tfished_telomeric_reads\tmedian_c_soma\tmedian_c_germ\tn_breaks\tn_catalog_rows\n")
    for f in sorted(glob.glob(R + "/*.junction_catalog.tsv")):
        s = os.path.basename(f).split(".")[0]
        p = json.load(open(f"{R}/{s}.pass1_summary.json"))
        c = json.load(open(f"{R}/{s}.coverage_and_chromosome_census.json"))
        n = sum(1 for _ in csv.DictReader(open(f), delimiter="\t"))
        o.write("\t".join(map(str, [s, s.split("_")[0], p["total_reads_scanned"], p["fished_telomeric_reads"],
                                    c["median_c_soma"], c["median_c_germ"], c["n_breaks"], n])) + "\n")
PY
