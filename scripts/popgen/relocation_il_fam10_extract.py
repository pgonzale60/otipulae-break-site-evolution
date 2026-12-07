#!/usr/bin/env python3
"""#444 I-L/FAM10 relocation tests, Farm22 step: pull each isolate's chromosome I left-end contig and V/IV left-end segments.

Usage: relocation_il_fam10_extract.py ISO GENOME_FA REF_REGIONS_FA OUTDIR
REF_REGIONS_FA holds nxOscTipu1.2 I:1-110000, V:10000-40000, IV:15000-40000 (samtools faidx names).
Writes OUTDIR/ISO.regions.paf (minimap2 -x asm20 --cs, assembly vs regions), ISO.il_end.fa (the contig carrying the
chr I left end, oriented with that end first, 30 kb padding) and ISO.vl_segments.fa (assembly segments aligned to the V/IV windows).
Stdlib only; needs minimap2 on PATH.
"""
import subprocess
import sys
from collections import defaultdict

PAD_IL = 30000
PAD_VL = 3000
MIN_ALN = 1000


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def main():
    iso, genome, regions, outdir = sys.argv[1:5]
    paf = f"{outdir}/{iso}.regions.paf"
    with open(paf, "w") as out:
        subprocess.run(
            ["minimap2", "-x", "asm20", "-c", "--cs", "-t", "4", regions, genome],
            stdout=out, check=True,
        )
    hits = []
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        hits.append((f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])))
    # hits: qname qlen qs qe strand tname ts te nmatch alnlen
    il = defaultdict(int)
    for h in hits:
        if h[5].startswith("I:") and h[9] >= MIN_ALN:
            il[h[0]] += h[8]
    best = max(il, key=il.get) if il else None
    contigs = dict(read_fasta(genome))
    with open(f"{outdir}/{iso}.il_end.fa", "w") as out:
        if best:
            hs = [h for h in hits if h[0] == best and h[5].startswith("I:") and h[9] >= MIN_ALN]
            strand = max(hs, key=lambda h: h[8])[4]
            lo = max(0, min(h[2] for h in hs) - PAD_IL)
            hi = min(len(contigs[best]), max(h[3] for h in hs) + PAD_IL)
            seq = contigs[best][lo:hi]
            if strand == "-":
                seq = revcomp(seq)
                oriented_start = len(contigs[best]) - hi  # contig coordinate (0-based, forward) of first base shown, on the reverse strand
            else:
                oriented_start = lo
            out.write(f">{iso}|{best}|strand={strand}|fwd_{lo}-{hi}|contig_len={len(contigs[best])}|oriented_offset={oriented_start}\n{seq}\n")
    seg = defaultdict(list)
    for h in hits:
        if (h[5].startswith("V:") or h[5].startswith("IV:")) and h[9] >= MIN_ALN:
            seg[(h[0], h[5])].append(h)
    with open(f"{outdir}/{iso}.vl_segments.fa", "w") as out:
        for (q, t), hs in sorted(seg.items()):
            lo = max(0, min(h[2] for h in hs) - PAD_VL)
            hi = min(len(contigs[q]), max(h[3] for h in hs) + PAD_VL)
            if hi - lo > 80000:
                continue
            out.write(f">{iso}|{q}|{t}|fwd_{lo}-{hi}|contig_len={len(contigs[q])}\n{contigs[q][lo:hi]}\n")
    print("DONE", iso, best, file=sys.stderr)


if __name__ == "__main__":
    main()
