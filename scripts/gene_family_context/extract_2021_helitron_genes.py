"""Extract CDS-translated proteins and genomic spans for 2021 (G3) helitron-like gene models.

Inputs (absolute, see MANIFEST): v3.3 proteinCoding GFF3 (Zenodo 4265461),
GenBank assembly GCA_013425905.1 genomic FASTA, and gene IDs.
Output: proteins FASTA, optional CDS nucleotide FASTA (4th arg), and a per-gene TSV.
"""
import gzip
import re
import sys
from collections import defaultdict

from Bio.Seq import Seq
from Bio import SeqIO

GFF = "/tmp/t5_src/pgonzale60-otipu_chrom_assem-97f9f89/analyses/annotation/oscheius_tipulae.local.v3_3.proteinCoding.gff3.gz"
FNA = "/tmp/t5_src/asm.fna.gz"
CHROM = {"I": "CP059028.1", "II": "CP059029.1", "III": "CP059030.1",
         "IV": "CP059031.1", "V": "CP059032.1", "X": "CP059033.1"}


def load_genome():
    with gzip.open(FNA, "rt") as fh:
        return {r.id: str(r.seq) for r in SeqIO.parse(fh, "fasta")}


def parse_gff(ids):
    """Return {transcript_id: {'chrom','strand','cds':[(s,e,phase)]}} for requested transcripts."""
    tx = {}
    with gzip.open(GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if f[2] == "mRNA" and attrs.get("ID") in ids:
                tx[attrs["ID"]] = {"chrom": f[0], "strand": f[6], "cds": []}
            elif f[2] == "CDS" and attrs.get("Parent") in ids:
                tx[attrs["Parent"]]["cds"].append((int(f[3]), int(f[4]), f[7]))
    return tx


def main(ids, out_faa, out_tsv, out_nt=None):
    genome = load_genome()
    tx = parse_gff(set(ids))
    rows = []
    nt_fh = open(out_nt, "w") if out_nt else None
    with open(out_faa, "w") as faa:
        for tid in ids:
            g = tx[tid]
            seq_id = CHROM[g["chrom"]]
            cds = sorted(g["cds"])
            nt = "".join(genome[seq_id][s - 1:e] for s, e, _ in cds)
            if g["strand"] == "-":
                nt = str(Seq(nt).reverse_complement())
            prot = str(Seq(nt[: len(nt) // 3 * 3]).translate(to_stop=False)).rstrip("*")
            rows.append((tid, g["chrom"], seq_id, cds[0][0], cds[-1][1], g["strand"],
                         len(nt), len(prot)))
            faa.write(f">{tid} {seq_id}:{cds[0][0]}-{cds[-1][1]}({g['strand']}) aa={len(prot)}\n{prot}\n")
            if nt_fh:
                nt_fh.write(f">{tid} {seq_id}:{cds[0][0]}-{cds[-1][1]}({g['strand']})\n{nt}\n")
    if nt_fh:
        nt_fh.close()
    with open(out_tsv, "w") as fh:
        fh.write("transcript_id\tgff_chrom\tassembly_seq\tstart\tend\tstrand\tcds_nt\tprotein_aa\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    ids = sys.argv[1].split(",")
    main(ids, sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
