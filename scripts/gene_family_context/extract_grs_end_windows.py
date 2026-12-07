"""Extract per-end windows from the nxOscTipu1.1 primary assembly (run on Farm22).

Reads the curated assembly and the GRS interval BED (small_rna/qc/grs_intervals.bed).
For each GRS interval two windows are written to stdout as FASTA:
  grs          : the GRS interval itself
  grs_pad50kb  : the GRS interval plus 50 kb of retained sequence on the inner side
                 (L ends extend rightward, R ends extend leftward), clipped to the contig
Per-window coordinates (0-based, half-open) are written to stderr as TSV.

Usage (Farm22):  cat extract_grs_end_windows.py | f22 "python3 -" > ends_windows.fa 2> ends_windows.tsv
"""
import gzip
import sys

FA = "/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/assembly/curated/nxOscTipu1.1/nxOscTipu1.1.primary.fa.gz"
BED = "/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/analysis/nxOscTipu1.1/small_rna/qc/grs_intervals.bed"
PAD = 50000

seqs = {}
name = None
with gzip.open(FA, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}

sys.stderr.write("end\tchrom\tgrs_start\tgrs_end\tpad_start\tpad_end\tcontig_len\n")
for line in open(BED):
    chrom, s, e, end = line.split()[:4]
    s, e = int(s), int(e)
    L = len(seqs[chrom])
    if end.endswith("_L"):
        ps, pe = s, min(L, e + PAD)
    else:
        ps, pe = max(0, s - PAD), e
    for kind, (a, b) in (("grs", (s, e)), ("grs_pad50kb", (ps, pe))):
        sys.stdout.write(f">{end}|{kind}|{chrom}:{a}-{b}\n{seqs[chrom][a:b]}\n")
    sys.stderr.write(f"{end}\t{chrom}\t{s}\t{e}\t{ps}\t{pe}\t{L}\n")
