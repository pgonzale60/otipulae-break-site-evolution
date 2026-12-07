#!/usr/bin/env python3
"""Genome-wide TE insertion/deletion polymorphism control across 21 O. tipulae assemblies (#98).

Positive control for the zero-new-CBM-family finding (#353):
1. Aligns each of the 20 non-CEW1 germline-patched assemblies (post-#294) to CEW1
   with minimap2 (-x asm20 -c --eqx --secondary=no), keeping primary alignments
   with MAPQ >= 20 and aligned length >= 5 kb.
2. Extracts well-anchored insertion (INS) and deletion (DEL) SVs (200 bp - 20 kb,
   <= 5% N bases) directly from CIGAR strings.
3. Classifies TE-mediated SVs via blastn against the CEW1 Earl Grey combined TE
   library (>= 80% identity, >= 70% of SV length covered by a single TE family).
4. Clusters calls across isolates into distinct polymorphic TE loci, reporting
   counts by TE class, isolate, lineage, and within-CEZ polymorphism.
5. Scans all polymorphic TE SV sequences with FIMO (sfe_foci_r50) to test whether
   active TE insertions seed new CBMs (score >= 23.1743).
"""

from __future__ import annotations

import argparse
import csv
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

MIN_SV_LEN = 200
MAX_SV_LEN = 20_000
MIN_MAPQ = 20
MIN_ALN_LEN = 5_000
MAX_N_FRAC = 0.05
MIN_TE_PIDENT = 80.0
MIN_TE_COV = 0.70
CLUSTER_DIST = 50
CEW1_ENDSEQ_MIN = 23.1743
CEW1_CORE_MAX = 15.0092

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# CEW1 canonical GRS intervals (small_rna/qc/grs_intervals.bed)
CEW1_GRS_ENDS = {
    "I": (28_630, 10_621_847),
    "II": (39_912, 9_009_186),
    "III": (16_312, 9_213_613),
    "IV": (39_782, 11_183_954),
    "V": (30_663, 10_821_103),
    "X": (51_832, 9_858_541),
}
CEW1_CHR_LEN = {
    "I": 10_645_776,
    "II": 9_027_436,
    "III": 9_266_500,
    "IV": 11_189_171,
    "V": 10_839_127,
    "X": 10_006_289,
}


def revcomp(seq: str) -> str:
    return seq.translate(RC_TABLE)[::-1]


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            seqs[name] = "".join(chunks)
    return seqs


def merge_intervals(ivs: list[tuple[int, int]]) -> int:
    if not ivs:
        return 0
    ivs = sorted(ivs)
    total = 0
    cs, ce = ivs[0]
    for s, e in ivs[1:]:
        if s <= ce:
            if e > ce:
                ce = e
        else:
            total += ce - cs
            cs, ce = s, e
    total += ce - cs
    return total


def parse_te_class(family: str) -> str:
    if "#" in family:
        cls = family.split("#", 1)[1]
    else:
        return "Unknown"
    if cls.startswith("RC/Helitron") or cls == "Helitron":
        return "RC/Helitron"
    if cls.startswith("DNA"):
        return "DNA"
    if cls.startswith("LINE"):
        return "LINE"
    if cls.startswith("LTR"):
        return "LTR"
    if cls.startswith("SINE"):
        return "SINE"
    if cls.startswith("Unknown"):
        return "Unknown"
    return cls.split("/")[0]


def cew1_compartment(chrom: str, pos: int) -> str:
    if chrom not in CEW1_GRS_ENDS:
        return "other"
    left_brk, right_brk = CEW1_GRS_ENDS[chrom]
    clen = CEW1_CHR_LEN[chrom]
    if pos < left_brk or pos > right_brk:
        return "GRS"
    d_end = min(pos - left_brk, right_brk - pos)
    if d_end <= 200_000:
        return "subtelo_200kb"
    if d_end <= 1_000_000 or min(pos, clen - pos) <= 1_000_000:
        return "arm_1Mb"
    return "centre"


def extract_svs_from_isolate(
    isolate: str,
    iso_fa: Path,
    cew1_fa: Path,
    cew1_seqs: dict[str, str],
    minimap2_cmd: list[str],
    threads: int,
) -> list[dict]:
    iso_seqs = load_fasta(iso_fa)
    cmd = minimap2_cmd + [
        "-x", "asm20", "-c", "--eqx", "--secondary=no", "-t", str(threads),
        str(cew1_fa), str(iso_fa),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    svs: list[dict] = []
    idx = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        mapq = int(f[11])
        aln_len = int(f[10])
        if mapq < MIN_MAPQ or aln_len < MIN_ALN_LEN:
            continue
        # Primary only (tp:A:P)
        tp = None
        cigar = None
        for tag in f[12:]:
            if tag.startswith("tp:A:"):
                tp = tag[5:]
            elif tag.startswith("cg:Z:"):
                cigar = tag[5:]
        if tp != "P" or not cigar:
            continue
        qname, qlen, qs, qe, strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        tname, ts = f[5], int(f[7])
        if tname not in cew1_seqs or qname not in iso_seqs:
            continue
        qseq = iso_seqs[qname]
        tseq = cew1_seqs[tname]
        # Walk CIGAR in target-forward orientation; if strand == '-', query advances backwards from qe
        tpos = ts
        qpos = qs if strand == "+" else qe
        for m in CIGAR_RE.finditer(cigar):
            n = int(m.group(1))
            op = m.group(2)
            if op in ("M", "=", "X"):
                tpos += n
                qpos = qpos + n if strand == "+" else qpos - n
            elif op == "I":
                if strand == "+":
                    sub = qseq[qpos : qpos + n]
                    qpos += n
                else:
                    sub = revcomp(qseq[qpos - n : qpos])
                    qpos -= n
                if MIN_SV_LEN <= n <= MAX_SV_LEN:
                    n_cnt = sub.upper().count("N")
                    if n_cnt / n <= MAX_N_FRAC:
                        idx += 1
                        svs.append(dict(
                            sv_id=f"{isolate}_INS_{idx}",
                            isolate=isolate,
                            chrom=tname,
                            ref_pos=tpos,
                            sv_type="INS",
                            sv_len=n,
                            mapq=mapq,
                            seq=sub.upper(),
                        ))
            elif op == "D":
                if MIN_SV_LEN <= n <= MAX_SV_LEN:
                    sub = tseq[tpos : tpos + n]
                    n_cnt = sub.upper().count("N")
                    if len(sub) == n and n_cnt / n <= MAX_N_FRAC:
                        idx += 1
                        svs.append(dict(
                            sv_id=f"{isolate}_DEL_{idx}",
                            isolate=isolate,
                            chrom=tname,
                            ref_pos=tpos,
                            sv_type="DEL",
                            sv_len=n,
                            mapq=mapq,
                            seq=sub.upper(),
                        ))
                tpos += n
            elif op == "N":
                tpos += n
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"minimap2 failed for {isolate} with rc={proc.returncode}")
    return svs


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genomes-tsv", type=Path, required=True)
    ap.add_argument("--lineage-tsv", type=Path, required=True)
    ap.add_argument("--te-library", type=Path, required=True)
    ap.add_argument("--motif", type=Path, required=True)
    ap.add_argument("--bg0", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--minimap2-sif", type=str, required=True)
    ap.add_argument("--blast-sif", type=str, required=True)
    ap.add_argument("--fimo-bin", type=str, required=True)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    lineages: dict[str, str] = {}
    with args.lineage_tsv.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lineages[r["isolate"]] = r["lineage"]

    genomes: list[tuple[str, Path]] = []
    cew1_fa = None
    with args.genomes_tsv.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            iso = r["isolate"]
            fa = Path(r["genome_fa"])
            if iso == "CEW1":
                cew1_fa = fa
            else:
                genomes.append((iso, fa))
    assert cew1_fa is not None, "CEW1 not found in genomes-tsv"

    print(f"Loading CEW1 reference: {cew1_fa}", flush=True)
    cew1_seqs = load_fasta(cew1_fa)
    mm2_cmd = ["singularity", "exec", "-B", "/lustre:/lustre,/nfs:/nfs", args.minimap2_sif, "minimap2"]
    blast_prefix = ["singularity", "exec", "-B", "/lustre:/lustre,/nfs:/nfs", args.blast_sif]

    all_svs: list[dict] = []
    for iso, fa in genomes:
        iso_svs = extract_svs_from_isolate(iso, fa, cew1_fa, cew1_seqs, mm2_cmd, args.threads)
        n_ins = sum(1 for s in iso_svs if s["sv_type"] == "INS")
        n_del = len(iso_svs) - n_ins
        print(f"  {iso}: {len(iso_svs)} SVs (INS={n_ins}, DEL={n_del})", flush=True)
        all_svs.extend(iso_svs)

    sv_fa = args.out_dir / "all_svs.fa"
    with sv_fa.open("w") as fh:
        for s in all_svs:
            fh.write(f">{s['sv_id']}\n{s['seq']}\n")
    print(f"Total SVs extracted: {len(all_svs)}", flush=True)

    # BLASTN against Earl Grey TE library
    te_db = args.out_dir / "te_lib_db"
    subprocess.run(
        blast_prefix + ["makeblastdb", "-in", str(args.te_library), "-dbtype", "nucl", "-out", str(te_db)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    blast_out = args.out_dir / "svs_vs_te.tsv"
    subprocess.run(
        blast_prefix + [
            "blastn", "-task", "blastn", "-dust", "no", "-soft_masking", "false",
            "-query", str(sv_fa), "-db", str(te_db),
            "-perc_identity", str(MIN_TE_PIDENT), "-evalue", "1e-10",
            "-num_threads", str(args.threads),
            "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
            "-out", str(blast_out),
        ],
        check=True,
    )

    # Aggregate BLAST hits per SV
    by_sv_all: dict[str, list[tuple[int, int]]] = defaultdict(list)
    by_sv_fam: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    by_sv_fam_pident: dict[str, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    with blast_out.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, s, pid, qs, qe = f[0], f[1], float(f[2]), int(f[4]), int(f[5])
            lo, hi = (qs - 1, qe) if qs <= qe else (qe - 1, qs)
            by_sv_all[q].append((lo, hi))
            by_sv_fam[q][s].append((lo, hi))
            by_sv_fam_pident[q][s].append(pid)

    te_svs: list[dict] = []
    for s in all_svs:
        sid = s["sv_id"]
        L = s["sv_len"]
        tot_cov = merge_intervals(by_sv_all.get(sid, [])) / L
        best_fam, best_cov, best_pid = "", 0.0, 0.0
        for fam, ivs in by_sv_fam.get(sid, {}).items():
            cov = merge_intervals(ivs) / L
            if cov > best_cov:
                best_cov = cov
                best_fam = fam
                best_pid = statistics.mean(by_sv_fam_pident[sid][fam])
        s["total_te_cov"] = round(tot_cov, 4)
        s["best_family"] = best_fam
        s["best_fam_cov"] = round(best_cov, 4)
        s["best_pident"] = round(best_pid, 2)
        s["te_class"] = parse_te_class(best_fam) if best_fam else "none"
        s["is_te_sv"] = best_cov >= MIN_TE_COV
        if s["is_te_sv"]:
            te_svs.append(s)

    print(f"TE-mediated SVs (single-family cov >= {MIN_TE_COV}): {len(te_svs)} / {len(all_svs)}", flush=True)

    # FIMO CBM scan on all TE-mediated SV sequences
    te_fa = args.out_dir / "te_svs.fa"
    with te_fa.open("w") as fh:
        for s in te_svs:
            fh.write(f">{s['sv_id']}\n{s['seq']}\n")

    fimo_max: dict[str, tuple[float, str, str]] = {}
    if te_svs:
        fimo_proc = subprocess.run(
            [args.fimo_bin, "--text", "--thresh", "1e-4", "--bfile", str(args.bg0), str(args.motif), str(te_fa)],
            check=True, capture_output=True, text=True,
        )
        for line in fimo_proc.stdout.splitlines():
            if not line or line.startswith("#") or line.startswith("motif_id"):
                continue
            f = line.split("\t")
            sid = f[2]
            sc = float(f[6])
            mseq = f[9] if len(f) > 9 else ""
            strand = f[5]
            if sid not in fimo_max or sc > fimo_max[sid][0]:
                fimo_max[sid] = (sc, strand, mseq)

    cbm_hits: list[dict] = []
    for s in te_svs:
        sid = s["sv_id"]
        sc, strand, mseq = fimo_max.get(sid, (0.0, "", ""))
        s["max_fimo_score"] = round(sc, 4)
        s["fimo_seq"] = mseq
        s["compartment"] = cew1_compartment(s["chrom"], s["ref_pos"])
        if sc >= CEW1_CORE_MAX:
            cbm_hits.append(dict(
                sv_id=sid, isolate=s["isolate"], lineage=lineages.get(s["isolate"], "unknown"),
                chrom=s["chrom"], ref_pos=s["ref_pos"], compartment=s["compartment"],
                sv_type=s["sv_type"], sv_len=s["sv_len"],
                best_family=s["best_family"], te_class=s["te_class"],
                max_fimo_score=round(sc, 4), fimo_strand=strand, fimo_seq=mseq,
                above_endseq_min=(sc >= CEW1_ENDSEQ_MIN),
            ))

    # Cluster TE SVs into distinct polymorphic loci
    by_key: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for s in te_svs:
        by_key[(s["chrom"], s["sv_type"], s["best_family"])].append(s)

    loci: list[dict] = []
    locus_idx = 0
    for (chrom, sv_type, fam), items in sorted(by_key.items()):
        items.sort(key=lambda x: x["ref_pos"])
        clusters: list[list[dict]] = []
        for it in items:
            placed = False
            for cl in reversed(clusters):
                if it["ref_pos"] - cl[-1]["ref_pos"] <= CLUSTER_DIST:
                    med_l = statistics.median(x["sv_len"] for x in cl)
                    if min(it["sv_len"], med_l) / max(it["sv_len"], med_l) >= 0.8:
                        cl.append(it)
                        placed = True
                        break
                else:
                    break
            if not placed:
                clusters.append([it])
        for cl in clusters:
            locus_idx += 1
            isos = sorted({x["isolate"] for x in cl})
            lins = sorted({lineages.get(i, "unknown") for i in isos})
            n_cez = sum(1 for i in isos if i.startswith("CEZ-"))
            poly_cez = (1 <= n_cez <= 14)
            med_pos = int(statistics.median(x["ref_pos"] for x in cl))
            med_len = int(statistics.median(x["sv_len"] for x in cl))
            max_sc = max(x["max_fimo_score"] for x in cl)
            loci.append(dict(
                locus_id=f"TE_POLY_{locus_idx:05d}",
                chrom=chrom,
                ref_pos=med_pos,
                compartment=cew1_compartment(chrom, med_pos),
                sv_type=sv_type,
                median_len=med_len,
                best_family=fam,
                te_class=parse_te_class(fam),
                n_isolates=len(isos),
                isolates=";".join(isos),
                n_lineages=len(lins),
                lineages=";".join(lins),
                n_cez=n_cez,
                poly_within_cez=poly_cez,
                max_fimo_score=round(max_sc, 4),
                cbm_ge_endseq_min=(max_sc >= CEW1_ENDSEQ_MIN),
            ))

    # Per-isolate summary
    iso_rows: list[dict] = []
    for iso, _ in genomes:
        sub_all = [s for s in all_svs if s["isolate"] == iso]
        sub_te = [s for s in te_svs if s["isolate"] == iso]
        cls_cnt = Counter(s["te_class"] for s in sub_te)
        grs_hel = sum(1 for s in sub_te if any(k in s["best_family"] for k in ("12184_t", "11506_t", "rnd-4_family-516")))
        max_sc = max((s["max_fimo_score"] for s in sub_te), default=0.0)
        n_cbm = sum(1 for s in sub_te if s["max_fimo_score"] >= CEW1_ENDSEQ_MIN)
        iso_rows.append(dict(
            isolate=iso,
            lineage=lineages.get(iso, "unknown"),
            total_svs=len(sub_all),
            te_svs=len(sub_te),
            te_ins=sum(1 for s in sub_te if s["sv_type"] == "INS"),
            te_del=sum(1 for s in sub_te if s["sv_type"] == "DEL"),
            te_frac=round(len(sub_te) / len(sub_all), 4) if sub_all else 0.0,
            DNA=cls_cnt["DNA"],
            RC_Helitron=cls_cnt["RC/Helitron"],
            LINE=cls_cnt["LINE"],
            LTR=cls_cnt["LTR"],
            SINE=cls_cnt["SINE"],
            Unknown=cls_cnt["Unknown"],
            grs_helitron_fams=grs_hel,
            max_fimo_score=round(max_sc, 4),
            n_te_cbm_ge_23p17=n_cbm,
        ))

    # TE class summary over distinct loci
    cls_groups: dict[str, list[dict]] = defaultdict(list)
    for loc in loci:
        cls_groups[loc["te_class"]].append(loc)
    cls_rows: list[dict] = []
    for cls, clist in sorted(cls_groups.items(), key=lambda kv: -len(kv[1])):
        cls_rows.append(dict(
            te_class=cls,
            n_loci=len(clist),
            n_ins=sum(1 for x in clist if x["sv_type"] == "INS"),
            n_del=sum(1 for x in clist if x["sv_type"] == "DEL"),
            n_private=sum(1 for x in clist if x["n_isolates"] == 1),
            n_shared=sum(1 for x in clist if x["n_isolates"] > 1),
            n_poly_within_cez=sum(1 for x in clist if x["poly_within_cez"]),
            n_in_grs=sum(1 for x in clist if x["compartment"] == "GRS"),
            n_in_subtelo_200kb=sum(1 for x in clist if x["compartment"] == "subtelo_200kb"),
            median_len=int(statistics.median(x["median_len"] for x in clist)),
            max_fimo_score=round(max(x["max_fimo_score"] for x in clist), 4),
            n_cbm_ge_23p17=sum(1 for x in clist if x["cbm_ge_endseq_min"]),
        ))
    # Add TOTAL row
    if loci:
        cls_rows.append(dict(
            te_class="TOTAL",
            n_loci=len(loci),
            n_ins=sum(1 for x in loci if x["sv_type"] == "INS"),
            n_del=sum(1 for x in loci if x["sv_type"] == "DEL"),
            n_private=sum(1 for x in loci if x["n_isolates"] == 1),
            n_shared=sum(1 for x in loci if x["n_isolates"] > 1),
            n_poly_within_cez=sum(1 for x in loci if x["poly_within_cez"]),
            n_in_grs=sum(1 for x in loci if x["compartment"] == "GRS"),
            n_in_subtelo_200kb=sum(1 for x in loci if x["compartment"] == "subtelo_200kb"),
            median_len=int(statistics.median(x["median_len"] for x in loci)),
            max_fimo_score=round(max(x["max_fimo_score"] for x in loci), 4),
            n_cbm_ge_23p17=sum(1 for x in loci if x["cbm_ge_endseq_min"]),
        ))

    write_tsv(
        args.out_dir / "per_isolate_summary.tsv",
        iso_rows,
        ["isolate", "lineage", "total_svs", "te_svs", "te_ins", "te_del", "te_frac",
         "DNA", "RC_Helitron", "LINE", "LTR", "SINE", "Unknown", "grs_helitron_fams",
         "max_fimo_score", "n_te_cbm_ge_23p17"],
    )
    write_tsv(
        args.out_dir / "te_class_summary.tsv",
        cls_rows,
        ["te_class", "n_loci", "n_ins", "n_del", "n_private", "n_shared",
         "n_poly_within_cez", "n_in_grs", "n_in_subtelo_200kb", "median_len",
         "max_fimo_score", "n_cbm_ge_23p17"],
    )
    write_tsv(
        args.out_dir / "polymorphic_te_loci.tsv",
        loci,
        ["locus_id", "chrom", "ref_pos", "compartment", "sv_type", "median_len",
         "best_family", "te_class", "n_isolates", "isolates", "n_lineages",
         "lineages", "n_cez", "poly_within_cez", "max_fimo_score", "cbm_ge_endseq_min"],
    )
    write_tsv(
        args.out_dir / "cbm_in_te_svs.tsv",
        cbm_hits,
        ["sv_id", "isolate", "lineage", "chrom", "ref_pos", "compartment", "sv_type",
         "sv_len", "best_family", "te_class", "max_fimo_score", "fimo_strand",
         "fimo_seq", "above_endseq_min"],
    )
    print(f"DONE: {len(loci)} distinct polymorphic TE loci; {len(cbm_hits)} TE SVs with FIMO >= {CEW1_CORE_MAX}", flush=True)


if __name__ == "__main__":
    main()
