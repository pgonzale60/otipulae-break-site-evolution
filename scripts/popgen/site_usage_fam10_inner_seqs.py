#!/usr/bin/env python3
"""Farm22: inner 400 bp (junction inward) of every FAM10 block in the own assemblies (fam10_anchor_list.tsv) -> fam10_block_inner.tsv.
usage: genomes21.tsv fai_dir anchor_list out.tsv  (fai_dir holds <ISO>.asm.fai from the ownasm step)"""
import csv, sys
import pysam
genomes = {r["isolate"]: r["genome_fa"] for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
rows = list(csv.DictReader(open(sys.argv[3]), delimiter="\t"))
with open(sys.argv[4], "w") as out:
    out.write("isolate\tcontig\tanchor_pos\tstrand\tinner_400bp\n")
    cache = {}
    for r in rows:
        iso = r["isolate"]
        if iso == "CEW1":
            continue
        if iso not in cache:
            cache[iso] = pysam.FastaFile(genomes[iso], filepath_index=f"{sys.argv[2]}/{iso}.asm.fai")
        fa = cache[iso]
        name = next(n for n in fa.references if n.split("|")[-1] == r["contig"])
        pos = int(r["anchor_pos"])
        if r["strand"] == "+":
            s = fa.fetch(name, max(0, pos), pos + 400).upper()
        else:
            s = fa.fetch(name, max(0, pos - 400), pos).upper().translate(COMP)[::-1]
        out.write(f"{iso}\t{r['contig']}\t{pos}\t{r['strand']}\t{s}\n")
