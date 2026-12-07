"""Protein-level relation of the 2021 (G3) helitron-like gene 9690_t to CEW1 12184_t and 11506_t
and to the OG0000081/OG0000007 members.

Steps: blastp (aa) of 9690_t and repo proteins vs the CEW1 polished proteome and vs OG members;
write the locus comparison. End presence is in grs_end_presence_2021.py.
Run after extract_2021_helitron_genes.py and the Farm22 OG extraction (see MANIFEST).
"""
import csv
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO

OUT = Path("results/UNFROZEN/gene_family_context/helitron_2021_relation")
WORK = Path("/tmp/t5_src")
REPO = Path("/Users/pgonzale60/Documents/research/PDE_origin")
LIB = REPO / "results/UNFROZEN/popgen/break_motif_origin/grs_character/te/inputs/earlgrey_combined_library.fasta"
REP_AA = REPO / "results/UNFROZEN/popgen/break_motif_origin/grs_character/te/inputs/representative.aa"
OG_FAA = WORK / "og_members.faa"
GENE_FAA = WORK / "probe.faa"
REPO_TE = REPO / "results/UNFROZEN/popgen/break_motif_origin/grs_character/te/inputs/gene_te_scores.tsv"  # 2021 proteins from extract_2021_helitron_genes.py

AA_MIN_ID = 30.0


def run_blast(prog, query, db, out, extra=()):
    cmd = [prog, "-query", query, "-db", db, "-outfmt",
           "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore",
           "-evalue", "1e-10", "-max_target_seqs", "5000", "-num_threads", "4", *extra]
    with open(out, "w") as fh:
        subprocess.run(cmd, stdout=fh, check=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # Protein comparisons
    pq = WORK / "q_aa.fa"
    seqs = []
    for rec in SeqIO.parse(GENE_FAA, "fasta"):
        seqs.append((rec.id.split()[0], str(rec.seq).rstrip("*")))
    with open(REP_AA) as fh:
        rep = [(r.id, str(r.seq)) for r in SeqIO.parse(fh, "fasta")]
    keep = {"12184_t", "11506_t", "9690_t"}
    for rid, rseq in rep:
        if rid in keep:
            seqs.append((f"repo_{rid}", rseq))
    with open(pq, "w") as fh:
        for n, s in seqs:
            fh.write(f">{n}\n{s}\n")
    Path(WORK / "cew1_proteome.faa").write_text("".join(f">{i}\n{s}\n" for i, s in rep))
    subprocess.run(["makeblastdb", "-in", str(WORK / "cew1_proteome.faa"), "-dbtype", "prot",
                    "-out", str(WORK / "cew1_prot")], check=True, stdout=subprocess.DEVNULL)
    run_blast("blastp", str(pq), str(WORK / "cew1_prot"), str(WORK / "blastp_proteome.tsv"))
    subprocess.run(["makeblastdb", "-in", str(OG_FAA), "-dbtype", "prot", "-out", str(WORK / "og_prot")],
                   check=True, stdout=subprocess.DEVNULL)
    run_blast("blastp", str(pq), str(WORK / "og_prot"), str(WORK / "blastp_og.tsv"))
    with open(OUT / "aa_hits_proteome.tsv", "w") as fh:
        fh.write(Path(WORK / "blastp_proteome.tsv").read_text())
    with open(OUT / "aa_hits_OG.tsv", "w") as fh:
        fh.write(Path(WORK / "blastp_og.tsv").read_text())
    write_comparison()


def load_repo_coords():
    coords = {}
    with open(REPO_TE) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            coords[r["transcript_id"]] = r
    return coords


def best_hits(path):
    best = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, s, pid, aln, bit = f[0], f[1], float(f[2]), int(f[3]), float(f[11])
            if q not in best or bit > best[q][3]:
                best[q] = (s, pid, aln, bit)
    return best


def write_comparison():
    coords = load_repo_coords()
    prot = best_hits(WORK / "blastp_proteome.tsv")
    og = best_hits(WORK / "blastp_og.tsv")
    twin = {"9690_t": "11506_t", "11506_t": "1497_t", "12184_t": "4877_t"}
    rows = []
    with open(WORK / "probe.tsv") as fh:
        probe = {r["transcript_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for tid in ["9690_t", "11506_t", "12184_t"]:
        p = probe[tid]
        s, pid, aln, _ = prot.get(tid, ("", 0, 0, 0))
        o_s, o_pid, o_aln, _ = og.get(tid, ("", 0, 0, 0))
        rows.append([f"2021:{tid}", "2021_GFF", p["gff_chrom"], p["start"], p["end"], p["strand"],
                     p["protein_aa"], s, pid, aln, o_s, o_pid, o_aln])
    for rid in ["12184_t", "11506_t"]:
        r = coords[rid]
        s, pid, aln, _ = prot.get(f"repo_{rid}", ("", 0, 0, 0))
        o_s, o_pid, o_aln, _ = og.get(f"repo_{rid}", ("", 0, 0, 0))
        rows.append([f"repo:{rid}", "CEW1_repo", r["chrom"], r["start"], r["end"], r["strand"],
                     r["cds_bp"], s, pid, aln, o_s, o_pid, o_aln])
    with open(OUT / "helitron_2021_comparison.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label", "annotation", "chrom", "start", "end", "strand", "cds_or_aa",
                    "best_proteome_hit", "best_hit_pident", "best_hit_aln_aa",
                    "best_OG_hit", "best_OG_pident", "best_OG_aln_aa"])
        w.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())
