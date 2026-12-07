#!/usr/bin/env python3
"""#98 III-L type D / degraded-motif artefact test, Farm22 step: ONT reads carrying the assembly allele vs the CEW1 allele.

Usage: relocation_iiil_alleles.py ALLELE_QUERIES_TSV OUT_TSV [K=15] [MINHIT=4]      (needs samtools on PATH; run inside the samtools container)
ALLELE_QUERIES_TSV columns: isolate contig region_start region_end asm_allele cew1_alleles(comma) label bam
For each row, every primary/supplementary ONT alignment overlapping the region on the isolate's own assembly is read (samtools view -F 0x104);
a read is `asm` if it holds >= MINHIT K-mers present only in the assembly allele window (and < MINHIT CEW1-only K-mers), `cew1` in the opposite case,
`both` if >= MINHIT of each, `neither` otherwise. `telomeric` reads (soft clip with >= 2 TTAGGC/GCCTAA units anywhere in the read ends) are tallied
separately: they are somatic healed reads and carry no germline allele information at the cut.
Stdlib only.
"""
import re
import subprocess
import sys

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def rc(s):
    return s.translate(COMP)[::-1]


def kmers(s, k):
    s = s.upper()
    return {s[i:i + k] for i in range(len(s) - k + 1)} | {rc(s)[i:i + k] for i in range(len(s) - k + 1)}


def main():
    q, out = sys.argv[1], sys.argv[2]
    k = int(sys.argv[3]) if len(sys.argv) > 3 else 15
    minhit = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    rows = [dict(zip(("isolate", "contig", "start", "end", "asm", "cew", "label", "bam"), l.rstrip("\n").split("\t"))) for l in open(q).read().splitlines()[1:]]
    with open(out, "w") as fh:
        fh.write("isolate\tlabel\tn_reads_region\tn_asm\tn_cew1\tn_both\tn_neither\tn_telomeric_clip\tasm_specific_kmers\tcew1_specific_kmers\tasm_reads\tcew1_reads\n")
        for r in rows:
            a = kmers(r["asm"], k)
            c = set()
            for w in r["cew"].split(","):
                c |= kmers(w, k)
            a_only, c_only = a - c, c - a
            sv = subprocess.run(["samtools", "view", "-F", "0x104", r["bam"], f"{r['contig']}:{r['start']}-{r['end']}"], capture_output=True, text=True, check=True).stdout
            seen = {}
            for line in sv.splitlines():
                f = line.split("\t")
                name, seq, cigar = f[0], f[9], f[5]
                ops = [(int(n), o) for n, o in CIG.findall(cigar)]
                lc = ops[0][0] if ops[0][1] == "S" else 0
                rcl = ops[-1][0] if ops[-1][1] == "S" else 0
                telo = (lc >= 12 and TELO.search(seq[:lc]) is not None) or (rcl >= 12 and TELO.search(seq[len(seq) - rcl:]) is not None)
                ks = {seq[i:i + k] for i in range(len(seq) - k + 1)} | {rc(seq)[i:i + k] for i in range(len(seq) - k + 1)}
                na, nc = len(ks & a_only), len(ks & c_only)
                prev = seen.get(name, (0, 0, False))
                seen[name] = (max(na, prev[0]), max(nc, prev[1]), telo or prev[2])
            cnt = {"asm": [], "cew1": [], "both": [], "neither": []}
            ntel = 0
            for name, (na, nc, telo) in seen.items():
                ntel += telo
                if na >= minhit and nc >= minhit:
                    cnt["both"].append(name)
                elif na >= minhit:
                    cnt["asm"].append(name)
                elif nc >= minhit:
                    cnt["cew1"].append(name)
                else:
                    cnt["neither"].append(name)
            fh.write(f"{r['isolate']}\t{r['label']}\t{len(seen)}\t{len(cnt['asm'])}\t{len(cnt['cew1'])}\t{len(cnt['both'])}\t{len(cnt['neither'])}\t{ntel}\t{len(a_only)}\t{len(c_only)}\t"
                     f"{','.join(cnt['asm'][:20])}\t{','.join(cnt['cew1'][:20])}\n")


if __name__ == "__main__":
    main()
