"""Search each nxOscTipu1.1 GRS end window for the 2021 helitron-like gene 9690_t.

Inputs (WORK dir, produced by extract_2021_helitron_genes.py and extract_grs_end_windows.py):
  ends_windows.fa / ends_windows.tsv : per-end windows (grs, grs_pad50kb)
  probe_cds.fa, probe.faa            : 9690_t CDS (nt) and protein (aa)
Repo inputs:
  rnd-4_family-516 consensus (earlgrey library)
  repo_11506_t_interpro_domains.tsv  : InterProScan domains of CEW1 copy 11506_t
  aa_hits_proteome.tsv               : blastp 9690_t vs 11506_t (offset for coordinate map)

Calls: blastn (9690_t CDS, rnd-4) and tblastn (9690_t protein) vs each window, E <= 1e-10.
Presence call (blastn): aligned bp >= 200 at >= 70% identity.
tblastn: no length floor; hits reported with aa length and domain overlap.
"""
import csv
import subprocess
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

WORK = Path("/tmp/t5_src")
REPO = Path("/Users/pgonzale60/Documents/research/PDE_origin")
OUT = Path("results/UNFROZEN/gene_family_context/helitron_2021_relation")
LIB = REPO / "results/UNFROZEN/popgen/break_motif_origin/grs_character/te/inputs/earlgrey_combined_library.fasta"
DOMAINS = OUT / "repo_11506_t_interpro_domains.tsv"
BLASTP_PROT = OUT / "aa_hits_proteome.tsv"
WINDOWS = WORK / "ends_windows.fa"
NT_MIN_ALN = 200
NT_MIN_ID = 70.0
EVAL = "1e-10"
FMT = "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"

HELICASE_RE = ("helicase", "pif1", "deah")
REP_RE = ("replication", "rep ")


def write_queries():
    rnd4 = next(r for r in SeqIO.parse(LIB, "fasta") if r.id.startswith("rnd-4_family-516"))
    with open(WORK / "q_nt.fa", "w") as fh:
        fh.write(f">rnd-4_family-516\n{str(rnd4.seq)}\n")
        fh.write(">9690_t_CDS\n" + (WORK / "probe_cds.fa").read_text().split("\n", 1)[1])


def run(prog, query, out, extra=()):
    cmd = [prog, "-query", query, "-db", str(WORK / "windows_db"), "-evalue", EVAL,
           "-outfmt", FMT, "-max_target_seqs", "5000", "-num_threads", "4", *extra]
    with open(out, "w") as fh:
        subprocess.run(cmd, stdout=fh, check=True)


def window_meta(name):
    end, kind, loc = name.split("|")
    return end, kind, loc


def domain_class(desc):
    d = desc.lower()
    if any(k in d for k in HELICASE_RE):
        return "helicase"
    if any(k in d for k in REP_RE):
        return "Rep"
    return "other"


def load_domains():
    rows = []
    with open(DOMAINS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["start"].isdigit():
                rows.append(r)
    return rows


def domains_for(qs, qe, domains):
    """Map 9690_t aa interval to CEW1 11506_t coordinates (offset from blastp 9690_t vs 11506_t,
    both start at residue 1, so offset 0; end-to-end identity 98.9%, lengths 3895 vs 3908)."""
    hit = []
    for d in domains:
        ds, de = int(d["start"]), int(d["end"])
        if ds <= qe and de >= qs:
            hit.append(f"{d['analysis']}:{d['sig_acc']}({d['description']})")
    return hit


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    write_queries()
    subprocess.run(["makeblastdb", "-in", str(WINDOWS), "-dbtype", "nucl", "-out",
                    str(WORK / "windows_db")], check=True, stdout=subprocess.DEVNULL)
    run("blastn", str(WORK / "q_nt.fa"), WORK / "blastn_windows.tsv", extra=["-task", "blastn"])
    run("tblastn", str(WORK / "probe.faa"), WORK / "tblastn_windows.tsv", extra=["-db_gencode", "1"])

    # Per-window and per-end summaries
    windows = [w for w in SeqIO.parse(WINDOWS, "fasta")]
    end_of = {w.id: window_meta(w.id) for w in windows}
    ends = sorted({v[0] for v in end_of.values()}, key=lambda e: (e[:-2], e[-1]))
    domains = load_domains()

    nt = defaultdict(lambda: [0, 0.0])
    with open(WORK / "blastn_windows.tsv") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, s, pid, aln = f[0], f[1], float(f[2]), int(f[3])
            if pid < NT_MIN_ID or aln < 50:
                continue
            key = (q, s)
            nt[key][0] += aln
            nt[key][1] = max(nt[key][1], pid)

    with open(OUT / "nt_end_presence.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["query", "window", "end", "window_kind", "locus", "aligned_bp", "best_pident", "call"])
        for q in ["rnd-4_family-516", "9690_t_CDS"]:
            for wid, (end, kind, loc) in end_of.items():
                aln, pid = nt.get((q, wid), [0, 0.0])
                call = "PRESENT" if aln >= NT_MIN_ALN else "ABSENT"
                w.writerow([q, wid, end, kind, loc, aln, round(pid, 2), call])

    rows = []
    with open(WORK / "tblastn_windows.tsv") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, s, pid, aln, qlen, slen, qs, qe, ss, se, ev, bit = f
            qs, qe, aln = int(qs), int(qe), int(aln)
            end, kind, loc = end_of[s]
            doms = domains_for(min(qs, qe), max(qs, qe), domains)
            classes = sorted({domain_class(d.split("(", 1)[1].rstrip(")")) for d in doms}) if doms else ["none"]
            rows.append([s, end, kind, loc, float(pid), aln, qs, qe, ss, se, float(ev), float(bit),
                         "; ".join(classes), " | ".join(doms)])
    with open(OUT / "tblastn_9690_windows.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["window", "end", "window_kind", "locus", "pident", "aln_aa", "query_start", "query_end",
                    "sbj_start", "sbj_end", "evalue", "bitscore", "domain_classes", "domains_11506_t"])
        w.writerows(rows)

    summary = []
    for wid, (end, kind, loc) in end_of.items():
        hits = [r for r in rows if r[0] == wid]
        aa = sum(r[5] for r in hits)
        cls = sorted({c for r in hits for c in r[12].split("; ") if c and c != "none"})
        summary.append([end, kind, loc, len(hits), aa, "; ".join(cls) if cls else "none"])
    with open(OUT / "tblastn_9690_per_end.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["end", "window_kind", "locus", "n_hsp", "aligned_aa_sum", "domain_classes"])
        w.writerows(summary)


if __name__ == "__main__":
    main()
