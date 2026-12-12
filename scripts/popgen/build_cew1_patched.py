#!/usr/bin/env python3
"""Rebuild CEW1-patched, the study's analysis sequence, from the public CEW1 assembly GCA_013425905.1.

CEW1-patched is GCA_013425905.1 (nxOscTipu1.1) chromosomes I-X with the 995 corrections in EDITS applied.
It is not deposited anywhere; this script regenerates it byte for byte and checks the result against the
sha256 of the file used for every analysis. Internal scripts and tables call that file nxOscTipu1.2.primary.fa
(shorthand `1p2`); pass --out nxOscTipu1.2.primary.fa to reuse them unchanged.

Usage:
  build_cew1_patched.py [--insdc-fasta GCA_013425905.1.fa] [--edits EDITS_TSV] [--out CEW1-patched.primary.fa]

Without --insdc-fasta the six chromosomes are downloaded from the ENA browser API. A local FASTA may carry
INSDC accessions (CP059028.1 ... CP059033.1, ENA or NCBI headers) or chromosome names (I ... X); other records,
such as the mitochondrion, are ignored. Each input chromosome is checked against the sequence used in the study,
every reference allele is checked before it is replaced, and the output is checked against EXPECTED_SHA256.
Requires only the Python standard library. Writes OUT and OUT.fai; refuses to overwrite OUT.
"""
import argparse
import hashlib
import re
import sys
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_EDITS = REPO / "results/UNFROZEN/popgen/break_motif_origin/frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv"
ENA_FASTA = "https://www.ebi.ac.uk/ena/browser/api/fasta/{}"
LINE = 60

# accession -> (chromosome, md5 of the uppercase nxOscTipu1.1 sequence used in the study)
CHROMOSOMES = {
    "CP059028.1": ("I", "750419fdd834e7dfd68789005ff459cd"),
    "CP059029.1": ("II", "6f78e988ad7091e5a81a768a0f036ef0"),
    "CP059030.1": ("III", "0ee792cb045fc3d8ced6240677e6a031"),
    "CP059031.1": ("IV", "82686ceb4c188f1a339f76f63d3da7ac"),
    "CP059032.1": ("V", "8b177308270b393a56e3c92aa7a1f280"),
    "CP059033.1": ("X", "93b7e2b971bba82c032623ef81873dd7"),
}
EXPECTED_SHA256 = "7bbc821bde65e346c533361382d3a2c56b316f23beb7e6a363bf37758c1a2f09"
EXPECTED_EDITS_SHA256 = "c98af2161e45f1575a601b6c598246557cd6bfa4a20c1aa8b91664f54891623a"


def chromosome_of(header):
    """Map a FASTA header to I..X, or None for records outside the six chromosomes."""
    for acc, (name, _) in CHROMOSOMES.items():
        if re.search(rf"(^|[\s|>]){re.escape(acc)}(\s|$)", header):
            return name
    first = header[1:].split()[0] if len(header) > 1 else ""
    return first if first in {n for n, _ in CHROMOSOMES.values()} else None


def parse_fasta(lines):
    seqs, name, buf = {}, None, []
    for line in lines:
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = chromosome_of(line.rstrip("\n")), []
            if name in seqs:
                sys.exit(f"chromosome {name} appears twice in the input")
        elif name:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def load_insdc(path):
    if path:
        with open(path) as fh:
            return parse_fasta(fh)
    seqs = {}
    for acc in CHROMOSOMES:
        print(f"downloading {acc} from ENA", file=sys.stderr)
        with urllib.request.urlopen(ENA_FASTA.format(acc)) as r:
            seqs.update(parse_fasta(r.read().decode().splitlines(keepends=True)))
    return seqs


def load_edits(path):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != EXPECTED_EDITS_SHA256:
        sys.exit(f"{path} does not match the study's edit table (sha256 {EXPECTED_EDITS_SHA256})")
    edits = {}
    rows = data.decode().splitlines()
    for line in rows[1:]:
        contig, pos, ref, alt = line.split("\t")[:4]
        edits.setdefault(contig, []).append((int(pos), ref, alt))
    return edits


def apply(seq, edits, contig):
    """Apply 1-based VCF-style (pos, ref, alt) edits; reference alleles must match and edits must not overlap."""
    out, cursor = [], 0
    for pos, ref, alt in sorted(edits):
        i = pos - 1
        if i < cursor:
            sys.exit(f"overlapping edits at {contig}:{pos}")
        if seq[i:i + len(ref)] != ref:
            sys.exit(f"reference allele mismatch at {contig}:{pos}: expected {ref}, found {seq[i:i + len(ref)]}")
        out += [seq[cursor:i], alt]
        cursor = i + len(ref)
    out.append(seq[cursor:])
    return "".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--insdc-fasta", help="local GCA_013425905.1 FASTA (default: download from ENA)")
    ap.add_argument("--edits", default=DEFAULT_EDITS, help="correction table (default: the study's edits TSV)")
    ap.add_argument("--out", default="CEW1-patched.primary.fa")
    args = ap.parse_args()

    out = Path(args.out)
    if out.exists():
        sys.exit(f"{out} exists; refusing to overwrite")
    edits = load_edits(args.edits)
    seqs = load_insdc(args.insdc_fasta)

    order = [name for name, _ in CHROMOSOMES.values()]
    for acc, (name, want) in CHROMOSOMES.items():
        if name not in seqs:
            sys.exit(f"chromosome {name} ({acc}) missing from the input")
        seqs[name] = seqs[name].upper()
        if hashlib.md5(seqs[name].encode()).hexdigest() != want:
            sys.exit(f"chromosome {name} differs from the GCA_013425905.1 sequence used in the study")
    if set(edits) - set(order):
        sys.exit(f"edits on unknown contigs: {sorted(set(edits) - set(order))}")

    sha, fai, offset = hashlib.sha256(), [], 0
    with open(out, "w") as fh:
        for name in order:
            seq = apply(seqs[name], edits.get(name, []), name)
            block = f">{name}\n" + "".join(seq[i:i + LINE] + "\n" for i in range(0, len(seq), LINE))
            fh.write(block)
            sha.update(block.encode())
            fai.append(f"{name}\t{len(seq)}\t{offset + len(name) + 2}\t{LINE}\t{LINE + 1}\n")
            offset += len(block)

    if sha.hexdigest() != EXPECTED_SHA256:
        out.unlink()
        sys.exit(f"output sha256 {sha.hexdigest()} != expected {EXPECTED_SHA256}; removed {out}")
    Path(f"{out}.fai").write_text("".join(fai))
    print(f"{out}: sha256 {EXPECTED_SHA256} (matches the study's CEW1-patched)", file=sys.stderr)


if __name__ == "__main__":
    main()
