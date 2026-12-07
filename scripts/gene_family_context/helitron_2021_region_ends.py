"""Reconcile the 2021 "helitron-like at 11 of 12 telomere extensions" claim with the 6 of 12 gene count.

The 2021 Figure 1A arcs (Gonzalez de la Rosa et al. 2021, G3) are blastn matches of the whole
IV-L region IV:10639-35254 (file Oscheius_tipulae_3.3_Pif_blast.circos.txt in
tolkit/otipu_chrom_assem), not of the 9690_t ORF (IV:10638-24616) alone. This script:
  1. maps every 2021 arc to a GRS end and splits its query span into ORF vs downstream part;
  2. repeats the search on nxOscTipu1.1 (same coordinates as the 2021 v3.3 assembly) with blastn
     and the presence filter of grs_end_presence_2021.py (HSP >= 50 bp at >= 70%, end PRESENT
     if summed aligned bp >= 200);
  3. places the CBM-bearing repeat (CEW1 copies from cew1_endunitA_copies_flank100.tsv, 100-bp flanks
     stripped) in the region by blastn and counts, per end, the matched region bp that fall on it.

Usage: python helitron_2021_region_ends.py <nxOscTipu1.1.primary.fa> <workdir>
"""

import csv
import subprocess
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path

OUT = Path("results/UNFROZEN/gene_family_context/helitron_2021_relation")
ENDS = OUT / "end_windows.tsv"
CBM_COPIES = Path(
    "results/UNFROZEN/popgen/break_motif_origin/t9_t4_sfe_blocks/inputs/cew1_endunitA_copies_flank100.tsv"
)
FLANK = 100
COMMIT = "f5d237ec01ca6fa9c85eb9f7d706e07a2ac9b114"
ARCS_URL = (
    f"https://raw.githubusercontent.com/tolkit/otipu_chrom_assem/{COMMIT}/"
    "analyses/circos/data/Oscheius_tipulae_3.3_Pif_blast.circos.txt"
)
REGION = ("IV", 10639, 35254)  # 2021 query, 1-based inclusive (Pif_blast self-arc)
ORF = (10638, 24616)  # 2021 9690_t CDS span, IV, minus strand
MIN_HSP, MIN_ID, MIN_SUM = 50, 70.0, 200
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"


def load_ends():
    with open(ENDS) as fh:
        return {
            r["end"]: (r["chrom"], int(r["grs_start0"]), int(r["grs_end"])) for r in csv.DictReader(fh, delimiter="\t")
        }


def end_of(ends, chrom, a, b):
    lo, hi = min(a, b), max(a, b)
    for e, (c, s, t) in ends.items():
        if c == chrom and lo <= t and hi > s:
            return e
    return None


def overlap(a, b, span):
    return max(0, min(b, span[1]) - max(a, span[0]) + 1) if span else 0


def split(qs, qe):
    orf = overlap(qs, qe, ORF)
    return orf, (qe - qs + 1) - orf


def summarise(hits, ends, rep):
    """hits: (end_or_None, chrom, s_lo, qs, qe, pident, aln); rep: CBM-repeat span in region coords.
    Returns per-end rows and non-GRS loci."""
    per = defaultdict(
        lambda: {"n": 0, "orf_bp": 0, "downstream_bp": 0, "rep_bp": 0, "aligned_bp": 0, "best_pident": 0.0}
    )
    other = defaultdict(lambda: [0, 0.0])
    for e, chrom, lo, qs, qe, pid, aln in hits:
        if e is None:
            o = other[(chrom, lo // 10000 * 10000)]
            o[0] += aln
            o[1] = max(o[1], pid or 0.0)
            continue
        orf, down = split(qs, qe)
        r = per[e]
        r["n"] += 1
        r["orf_bp"] += orf
        r["downstream_bp"] += down
        r["rep_bp"] += overlap(qs, qe, rep)
        r["aligned_bp"] += aln
        r["best_pident"] = max(r["best_pident"], pid or 0.0)
    return per, other


def arcs_2021(ends):
    text = urllib.request.urlopen(ARCS_URL).read().decode()
    hits = []
    for line in text.splitlines():
        f = line.split()
        if len(f) != 6:
            continue
        qs, qe, ts, te = map(int, (f[1], f[2], f[4], f[5]))
        chrom = f[3].replace("Otip_", "")
        if (chrom, qs, qe) == REGION:
            continue  # self arc
        hits.append((end_of(ends, chrom, ts, te), chrom, min(ts, te), qs, qe, None, qe - qs + 1))
    return hits


def cbm_repeat_in_region(work):
    """blastn the CEW1 CBM-bearing repeat copies against the region; return the hull of full-length hits."""
    q = work / "cbm_repeat.fa"
    with open(CBM_COPIES) as fh, open(q, "w") as out:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.write(f">{r['copy']}_{r['contig']}:{r['start']}-{r['end']}\n{r['seq_flank100'][FLANK:-FLANK]}\n")
    db = work / "region_db"
    subprocess.run(
        ["makeblastdb", "-in", str(work / "region_2021.fa"), "-dbtype", "nucl", "-out", str(db)],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    res = subprocess.run(
        ["blastn", "-task", "blastn", "-query", str(q), "-db", str(db), "-evalue", "1e-5", "-outfmt", FMT + " qlen"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    rows, full = [], []
    for line in res.splitlines():
        f = line.split("\t")
        qlen, aln = int(f[10]), int(f[3])
        s, e = sorted((int(f[6]) + REGION[1] - 1, int(f[7]) + REGION[1] - 1))
        rows.append([f[0], round(float(f[2]), 2), aln, qlen, f[4], f[5], REGION[0], s, e, f[8]])
        if aln >= 0.9 * qlen:
            full.append((s, e))
    with open(OUT / "region_2021_cbm_repeat_hits.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["cbm_repeat_copy", "pident", "aln_bp", "copy_len", "qstart", "qend", "chrom", "start", "end", "evalue"]
        )
        w.writerows(rows)
    return (min(s for s, _ in full), max(e for _, e in full)) if full else None


def blast_nx11(genome, work, ends):
    work.mkdir(parents=True, exist_ok=True)
    q = work / "region_2021.fa"
    with open(q, "w") as fh:
        subprocess.run(["samtools", "faidx", genome, f"{REGION[0]}:{REGION[1]}-{REGION[2]}"], stdout=fh, check=True)
    db = work / "nx11"
    subprocess.run(
        ["makeblastdb", "-in", genome, "-dbtype", "nucl", "-out", str(db)], check=True, stdout=subprocess.DEVNULL
    )
    out = work / "region_vs_genome.tsv"
    with open(out, "w") as fh:
        subprocess.run(
            [
                "blastn",
                "-task",
                "blastn",
                "-query",
                str(q),
                "-db",
                str(db),
                "-evalue",
                "1e-10",
                "-outfmt",
                FMT,
                "-max_target_seqs",
                "5000",
                "-num_threads",
                "8",
            ],
            stdout=fh,
            check=True,
        )
    hits = []
    for line in open(out):
        f = line.rstrip("\n").split("\t")
        pid, aln = float(f[2]), int(f[3])
        qs, qe = int(f[4]) + REGION[1] - 1, int(f[5]) + REGION[1] - 1
        chrom, ss, se = f[1], int(f[6]), int(f[7])
        if pid < MIN_ID or aln < MIN_HSP:
            continue
        if chrom == REGION[0] and min(ss, se) == qs and max(ss, se) == qe:
            continue  # self HSP
        hits.append((end_of(ends, chrom, ss, se), chrom, min(ss, se), qs, qe, pid, aln))
    return hits


def main():
    genome, work = sys.argv[1], Path(sys.argv[2])
    ends = load_ends()
    nx_hits = blast_nx11(genome, work, ends)
    rep = cbm_repeat_in_region(work)
    arc_per, arc_other = summarise(arcs_2021(ends), ends, rep)
    nx_per, nx_other = summarise(nx_hits, ends, rep)

    with open(OUT / "region_2021_end_presence.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "end",
                "arcs_2021_n",
                "arcs_2021_orf_bp",
                "arcs_2021_downstream_bp",
                "arcs_2021_cbm_repeat_bp",
                "nx11_hsps",
                "nx11_aligned_bp",
                "nx11_orf_bp",
                "nx11_downstream_bp",
                "nx11_cbm_repeat_bp",
                "nx11_best_pident",
                "region_call",
                "orf_call",
                "note",
            ]
        )
        for e in sorted(ends, key=lambda x: (x[:-2], x[-1])):
            a, n = arc_per.get(e), nx_per.get(e)
            source = e == REGION[0] + "_L"
            region = "SOURCE" if source else ("PRESENT" if n and n["aligned_bp"] >= MIN_SUM else "ABSENT")
            orf = "SOURCE" if source else ("PRESENT" if n and n["orf_bp"] >= MIN_SUM else "ABSENT")
            note = "query region lies here; hits are repeats within it" if source else ""
            w.writerow(
                [
                    e,
                    a["n"] if a else 0,
                    a["orf_bp"] if a else 0,
                    a["downstream_bp"] if a else 0,
                    a["rep_bp"] if a else 0,
                    n["n"] if n else 0,
                    n["aligned_bp"] if n else 0,
                    n["orf_bp"] if n else 0,
                    n["downstream_bp"] if n else 0,
                    n["rep_bp"] if n else 0,
                    round(n["best_pident"], 2) if n else 0.0,
                    region,
                    orf,
                    note,
                ]
            )

    with open(OUT / "region_2021_non_grs_hits.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["source", "chrom", "bin_start_10kb", "aligned_bp", "best_pident"])
        for src, other in (("arcs_2021", arc_other), ("nx11_blastn", nx_other)):
            for (c, b), (aln, pid) in sorted(other.items()):
                w.writerow([src, c, b, aln, round(pid, 2) if pid else "NA"])


if __name__ == "__main__":
    main()
