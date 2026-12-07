#!/usr/bin/env python3
"""#98 III-L relocation tests, Farm22 step: pull each isolate's chromosome III left-end contig and its telomere-healed ONT reads.

Usage: relocation_iiil_extract.py ISO GENOME_FA REF_REGIONS_FA ONT_BAM OUTDIR SAMTOOLS_PREFIX...
  (extra args = command prefix to run samtools, e.g. `singularity exec -B /lustre IMG`; may be empty)
REF_REGIONS_FA holds nxOscTipu1.2 III:1-120000 plus the first and last 100 kb of every chromosome.
Writes OUTDIR/ISO.regions.paf     minimap2 -x asm20 -c --cs, whole assembly vs regions
       OUTDIR/ISO.iiil_end.fa     the contig carrying III:1-120000, oriented so the III-L end is first, first END bp
       OUTDIR/ISO.iiil_end.tsv    contig, strand, contig length, orientation, length written
       OUTDIR/ISO.healed.tsv      ONT alignments in the extracted prefix with a >=12 bp soft clip holding >=2 telomere units
                                  (TTAGGC / GCCTAA), junction in oriented 1-based coordinates of the extracted contig
Stdlib only; needs minimap2 and samtools.
"""
import re
import subprocess
import sys
from collections import defaultdict

PAD = 60000
MIN_END = 150000
MAX_END = 400000
MIN_ALN = 1000
CLIP = 12
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    name, parts = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(parts)
            name, parts = line[1:].split()[0], []
        else:
            parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def main():
    iso, genome, regions, bam, outdir = sys.argv[1:6]
    sam = sys.argv[6:]
    paf = f"{outdir}/{iso}.regions.paf"
    with open(paf, "w") as out:
        subprocess.run(["minimap2", "-x", "asm20", "-c", "--cs", "-t", "4", regions, genome], stdout=out, check=True)
    score = defaultdict(int)
    hits = []
    for line in open(paf):
        f = line.split("\t")
        h = (f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[9]), int(f[10]))
        if h[5].startswith("III:1-") and h[7] >= MIN_ALN:
            score[h[0]] += h[6]
            hits.append(h)
    if not score:
        open(f"{outdir}/{iso}.iiil_end.fa", "w").close()
        open(f"{outdir}/{iso}.iiil_end.tsv", "w").write("isolate\tcontig\tstrand\tcontig_len\twritten\tfirst_iiil_oriented\n")
        print("NO_III_HITS", iso, file=sys.stderr)
        return
    best = max(score, key=score.get)
    hs = [h for h in hits if h[0] == best]
    strand = max(hs, key=lambda h: h[6])[4]
    contigs = dict(read_fasta(genome))
    seq, L = contigs[best], len(contigs[best])
    if strand == "-":
        seq = revcomp(seq)
        outer = min(L - h[3] for h in hs)
    else:
        outer = min(h[2] for h in hs)
    n = min(L, min(MAX_END, max(MIN_END, outer + PAD)))
    with open(f"{outdir}/{iso}.iiil_end.fa", "w") as fh:
        fh.write(f">{iso}|{best}|strand={strand}|contig_len={L}|oriented_first_{n}\n{seq[:n]}\n")
    with open(f"{outdir}/{iso}.iiil_end.tsv", "w") as fh:
        fh.write("isolate\tcontig\tstrand\tcontig_len\twritten\tfirst_iiil_oriented\n")
        fh.write(f"{iso}\t{best}\t{strand}\t{L}\t{n}\t{outer}\n")
    region = f"{best}:{1 if strand == '+' else L - n + 1}-{n if strand == '+' else L}"
    sv = subprocess.run(sam + ["samtools", "view", "-h", "-F", "0x104", bam, region], capture_output=True, text=True, check=True)
    with open(f"{outdir}/{iso}.healed.tsv", "w") as fh:
        fh.write("isolate\tread\tflag\tmapq\tside\tjunction_oriented\tclip_len\taln_start_oriented\taln_end_oriented\n")
        for line in sv.stdout.splitlines():
            if line.startswith("@"):
                continue
            f = line.split("\t")
            flag, pos, mapq, cigar, rseq = int(f[1]), int(f[3]), int(f[4]), f[5], f[9]
            if cigar == "*" or rseq == "*":
                continue
            ops = [(int(k), o) for k, o in CIG.findall(cigar)]
            lc = ops[0][0] if ops[0][1] == "S" else 0
            rc = ops[-1][0] if ops[-1][1] == "S" else 0
            ref_len = sum(k for k, o in ops if o in "MDN=X")
            a0, a1 = pos, pos + ref_len - 1  # forward 1-based
            if strand == "-":
                o0, o1 = L - a1 + 1, L - a0 + 1
            else:
                o0, o1 = a0, a1
            for side_fwd, clip in (("L", lc), ("R", rc)):
                if clip < CLIP:
                    continue
                cs = rseq[:clip] if side_fwd == "L" else rseq[len(rseq) - clip:]
                if not TELO.search(cs):
                    continue
                # junction = aligned base adjacent to the clip, forward 1-based -> oriented
                jf = a0 if side_fwd == "L" else a1
                j = L - jf + 1 if strand == "-" else jf
                # in oriented coordinates the clip lies distal (towards the tip) if its side is the low-oriented side
                clip_low = (side_fwd == "L") == (strand == "+")
                fh.write(f"{iso}\t{f[0]}\t{flag}\t{mapq}\t{'distal' if clip_low else 'proximal'}\t{j}\t{clip}\t{o0}\t{o1}\n")
    print("DONE", iso, best, strand, file=sys.stderr)


if __name__ == "__main__":
    main()
