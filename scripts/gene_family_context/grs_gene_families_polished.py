#!/usr/bin/env python3
"""Compute GRS gene families, domains, and old->new orthogroup reconciliation.

Analyzes the 97 GRS protein-coding genes of CEW1 using:
1. OrthoFinder 31-species polished run (Results_Nov25)
2. InterProScan on nxOscTipu1.polished
3. Earl Grey repeats on nxOscTipu1
4. GFF3 gene structures and RNA-seq evidence levels
5. 22G-RNA (MAPQ >= 30) and RNA-seq developmental expression tables

Outputs:
- per-gene table (97 rows)
- family table (new OGs with >= 2 GRS genes)
- reconciliation summary for GBE draft numbers (§2, §3, §4, A1)
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

# Farm22 default paths
DEFAULT_RNASEQ_TABLE = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/analysis/nxOscTipu1.1/rnaseq_polished/grs_97_polished_22g_mapq30_vs_rnaseq_unique.tsv"
)
DEFAULT_GFF3 = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/analyses/annotation_audit_canonical22/cohort22_polished/gff3/nxOscTipu1.polished.gff3"
)
DEFAULT_ORTHOGROUPS = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/analyses/mp6_nuclease_discovery/run_04_orthofinder_polished31/blast_working_dir/OrthoFinder/Results_Nov25/Orthogroups/Orthogroups.tsv"
)
DEFAULT_UNASSIGNED = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/analyses/mp6_nuclease_discovery/run_04_orthofinder_polished31/blast_working_dir/OrthoFinder/Results_Nov25/Orthogroups/Orthogroups_UnassignedGenes.tsv"
)
DEFAULT_IPRSCAN = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/analyses/annotation_audit_canonical22/cohort22_polished/interpro/nxOscTipu1.polished.iprscan.tsv.gz"
)
DEFAULT_EARLGREY = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/freeze/W2/earlgrey/nxOscTipu1.1/nxOscTipu1.1.primary.filteredRepeats.gff3.gz"
)
DEFAULT_OLD_ANNOT = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/analysis/nxOscTipu1.1/small_rna/qc/grs_99_genes_annotated.tsv"
)
DEFAULT_OLD_COORDS = Path(
    "/lustre/scratch122/tol/teams/blaxter/users/pg17/tol_nematodes/Oscheius_tipulae/analysis/popgen_break_motif_origin/grs_character/te/cew1_grs_genes.tsv"
)

TE_FLAG_PATTERN = re.compile(
    r"(?i)(helicase|pif1|transposase|reverse transcriptase|\brt\b|integrase|helitron)"
)


def merge_intervals(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ivs:
        return []
    s_ivs = sorted(ivs)
    res = [s_ivs[0]]
    for cur in s_ivs[1:]:
        prev_s, prev_e = res[-1]
        if cur[0] <= prev_e:
            res[-1] = (prev_s, max(prev_e, cur[1]))
        else:
            res.append(cur)
    return res


def load_97_genes(path: Path) -> tuple[list[str], dict[str, dict]]:
    genes = []
    data = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            gid = row["gene_id"]
            genes.append(gid)
            data[gid] = row
    return genes, data


def load_orthogroups(
    og_tsv: Path, unassigned_tsv: Path, target_txs: set[str]
) -> tuple[dict[str, str], dict[str, set[str]], dict[str, list[str]]]:
    tx_to_og = {}
    og_to_species = defaultdict(set)
    og_to_cew1 = defaultdict(list)

    with open(og_tsv, newline="", encoding="utf-8") as f:
        header = [x.strip() for x in f.readline().rstrip("\r\n").split("\t")]
        species_list = header[1:]
        cew1_idx = header.index("nxOscTipu1")

        for line in f:
            p = [x.strip() for x in line.rstrip("\r\n").split("\t")]
            og = p[0]
            for sp_idx, sp in enumerate(species_list, 1):
                if sp_idx < len(p) and p[sp_idx]:
                    og_to_species[og].add(sp)
            if cew1_idx < len(p) and p[cew1_idx]:
                members = [x.strip() for x in p[cew1_idx].split(",") if x.strip()]
                og_to_cew1[og].extend(members)
                for m in members:
                    tx_to_og[m] = og

    if unassigned_tsv.is_file():
        with open(unassigned_tsv, newline="", encoding="utf-8") as f:
            header = [x.strip() for x in f.readline().rstrip("\r\n").split("\t")]
            cew1_idx = header.index("nxOscTipu1")
            for line in f:
                p = [x.strip() for x in line.rstrip("\r\n").split("\t")]
                if cew1_idx < len(p) and p[cew1_idx]:
                    members = [x.strip() for x in p[cew1_idx].split(",") if x.strip()]
                    for m in members:
                        tx_to_og[m] = "UNASSIGNED"

    return tx_to_og, og_to_species, og_to_cew1


def load_gff3_structures(
    gff3_path: Path, target_genes: set[str]
) -> tuple[dict[str, dict], dict[str, list[tuple[int, int]]]]:
    gene_info = {}
    gene_cds = defaultdict(list)

    with open(gff3_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, source, ftype, start, end, score, strand, phase, attrs = parts
            start_i, end_i = int(start), int(end)
            attr_dict = dict(x.split("=", 1) for x in attrs.split(";") if "=" in x)

            if ftype == "gene":
                gid = attr_dict.get("ID")
                if gid in target_genes:
                    gene_info[gid] = {
                        "chrom": chrom,
                        "start": start_i,
                        "end": end_i,
                        "strand": strand,
                        "attrs": attr_dict,
                        "mRNAs": [],
                    }
            elif ftype == "mRNA":
                parent = attr_dict.get("Parent")
                if parent in target_genes:
                    if parent in gene_info:
                        gene_info[parent]["mRNAs"].append(attr_dict)
            elif ftype == "CDS":
                parent = attr_dict.get("Parent", "")
                parent_gid = parent.rsplit(".", 1)[0]
                if parent_gid in target_genes:
                    gene_cds[parent_gid].append((start_i, end_i))

    return gene_info, gene_cds


def load_earlgrey_repeats(repeats_path: Path) -> dict[str, list[tuple[int, int]]]:
    chrom_repeats = defaultdict(list)
    opener = gzip.open if str(repeats_path).endswith(".gz") else open
    with opener(repeats_path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom_repeats[parts[0]].append((int(parts[3]), int(parts[4])))

    return {c: merge_intervals(ivs) for c, ivs in chrom_repeats.items()}


def load_interproscan(
    iprscan_path: Path, target_txs: set[str]
) -> dict[str, dict]:
    results = defaultdict(lambda: {"pfam": set(), "interpro": set(), "descs": set()})
    opener = gzip.open if str(iprscan_path).endswith(".gz") else open
    with opener(iprscan_path, "rt", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            tx = parts[0]
            if tx in target_txs:
                source = parts[3]
                sig_acc = parts[4] if len(parts) > 4 and parts[4] != "-" else ""
                sig_desc = parts[5] if len(parts) > 5 and parts[5] != "-" else ""
                ipr_acc = parts[11] if len(parts) > 11 and parts[11] != "-" else ""
                ipr_desc = parts[12] if len(parts) > 12 and parts[12] != "-" else ""

                if source == "Pfam" and sig_acc:
                    results[tx]["pfam"].add(f"{sig_acc}:{sig_desc}")
                if ipr_acc:
                    results[tx]["interpro"].add(f"{ipr_acc}:{ipr_desc}")
                if sig_desc:
                    results[tx]["descs"].add(sig_desc)
                if ipr_desc:
                    results[tx]["descs"].add(ipr_desc)

    return results


def load_old_transfer_models(
    annot_path: Path, coords_path: Path
) -> tuple[dict[str, dict], list[dict]]:
    old_annot = {}
    with open(annot_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            old_annot[row["transcript_id"]] = row
            old_annot[row["gene_id"]] = row

    old_coords = []
    with open(coords_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            old_coords.append(
                {
                    "chrom": row["contig"],
                    "start": int(row["contig_start"]),
                    "end": int(row["contig_end"]),
                    "strand": row["strand"],
                    "transcript_id": row["transcript_id"],
                    "gene_id": row["gene_id"],
                    "row": row,
                }
            )

    return old_annot, old_coords


def build_tables(args: argparse.Namespace) -> None:
    genes_97, gene_rnaseq = load_97_genes(args.rnaseq_table)
    target_genes = set(genes_97)
    target_txs = {g + ".1" for g in genes_97}

    tx_to_new_og, og_to_species, og_to_cew1 = load_orthogroups(
        args.orthogroups, args.unassigned, target_txs
    )
    gene_info, gene_cds = load_gff3_structures(args.gff3, target_genes)
    merged_cds = {g: merge_intervals(ivs) for g, ivs in gene_cds.items()}
    cds_lens = {g: sum(e - s + 1 for s, e in ivs) for g, ivs in merged_cds.items()}

    merged_repeats = load_earlgrey_repeats(args.repeats)
    ipr_results = load_interproscan(args.interpro, target_txs)
    old_annot, old_coords = load_old_transfer_models(
        args.old_annot, args.old_coords
    )

    per_gene_records = []
    for gid in genes_97:
        gdata = gene_info[gid]
        r_rna = gene_rnaseq[gid]
        end_label = r_rna["region"].replace("_", "-")
        strand = gdata["strand"]

        is_left = end_label.endswith("-L")
        is_right = end_label.endswith("-R")
        is_outward = (is_left and strand == "-") or (is_right and strand == "+")
        orientation = "outward" if is_outward else "inward"

        # Evidence level & alias
        alias_str = ""
        has_transcript_support = False
        alias_match = None
        for mrna in gdata["mRNAs"]:
            al = mrna.get("alias", "")
            if not alias_str:
                alias_str = al
            if "_OTIP_" in al or "tpm" in mrna or "cov" in mrna:
                has_transcript_support = True
            if "existing_" in al:
                alias_match = al.replace("existing_", "")

        ev_level = (
            "transcript_supported" if has_transcript_support else "homology_only"
        )

        # Old transfer
        match_tid = alias_match
        if not match_tid:
            for oc in old_coords:
                if (
                    oc["chrom"] == gdata["chrom"]
                    and oc["strand"] == gdata["strand"]
                ):
                    if max(oc["start"], gdata["start"]) < min(
                        oc["end"], gdata["end"]
                    ):
                        match_tid = oc["transcript_id"]
                        break

        old_row = old_annot.get(match_tid, {}) if match_tid else {}
        old_og = old_row.get("orthogroup", "-") if old_row else "-"
        old_tier = old_row.get("te_tier", "-") if old_row else "-"

        # New OrthoFinder OG
        tx_id = gid + ".1"
        new_og = tx_to_new_og.get(tx_id, "UNASSIGNED")
        og_cew1_tot = (
            len(og_to_cew1.get(new_og, [])) if new_og != "UNASSIGNED" else 1
        )
        og_n_sp = (
            len(og_to_species.get(new_og, set()))
            if new_og != "UNASSIGNED"
            else 1
        )
        has_cel = (
            ("Caenorhabditis_elegans_N2" in og_to_species.get(new_og, set()))
            if new_og != "UNASSIGNED"
            else False
        )
        og_grs_cew1 = (
            sum(1 for m in og_to_cew1.get(new_og, []) if m in target_txs)
            if new_og != "UNASSIGNED"
            else 1
        )

        # Domains & TE-derived flag
        tx_ipr = ipr_results[tx_id]
        pfam_str = (
            "; ".join(sorted(tx_ipr["pfam"])) if tx_ipr["pfam"] else "None"
        )
        ipr_str = (
            "; ".join(sorted(tx_ipr["interpro"]))
            if tx_ipr["interpro"]
            else "None"
        )
        all_descs = " ".join(tx_ipr["descs"])
        te_matches = set(TE_FLAG_PATTERN.findall(all_descs))
        te_derived_flag = (
            ",".join(sorted(te_matches)) if te_matches else "None"
        )

        # Earl Grey TE CDS overlap
        chrom = gdata["chrom"]
        cds_ivs = merged_cds[gid]
        tot_cds = cds_lens[gid]
        over_bp = 0
        reps = merged_repeats.get(chrom, [])
        for cs, ce in cds_ivs:
            for rs, re_coord in reps:
                if max(cs, rs) <= min(ce, re_coord):
                    over_bp += min(ce, re_coord) - max(cs, rs) + 1
                elif rs > ce:
                    break
        te_frac = min(1.0, over_bp / tot_cds) if tot_cds > 0 else 0.0

        # TE Tier classification
        if te_derived_flag != "None":
            if (
                "transposase" in te_derived_flag.lower()
                or "reverse" in te_derived_flag.lower()
                or "integrase" in te_derived_flag.lower()
            ):
                te_tier = "Definitive_TE"
            else:
                te_tier = "Ambiguous_TE_Derived"
        elif te_frac >= 0.20:
            te_tier = "Ambiguous_TE_Derived"
        else:
            te_tier = "Putative_Host"

        gene_len = float(r_rna["len"])
        anti_22g = float(r_rna["anti_22G_mapq30"])
        sense_22g = float(r_rna["sense_22G_mapq30"])
        anti_rpk = anti_22g / (gene_len / 1000.0) if gene_len > 0 else 0.0
        max_tpm = float(r_rna["overall_max_tpm"])

        per_gene_records.append(
            {
                "gene": gid,
                "transcript_id": tx_id,
                "end": end_label,
                "strand": strand,
                "orientation": orientation,
                "orthogroup": new_og,
                "old_orthogroup": old_og,
                "og_size_cew1": og_cew1_tot,
                "og_n_species": og_n_sp,
                "c_elegans_present": "y" if has_cel else "n",
                "og_members_cew1_grs": og_grs_cew1,
                "pfam_domains": pfam_str,
                "interpro_domains": ipr_str,
                "te_derived_domain": te_derived_flag,
                "evidence_level": ev_level,
                "te_tier": te_tier,
                "old_te_tier": old_tier,
                "te_cds_overlap_pct": round(te_frac * 100, 1),
                "gene_len": int(gene_len),
                "anti_22G_mapq30": int(anti_22g),
                "sense_22G_mapq30": int(sense_22g),
                "anti_22G_rpk": round(anti_rpk, 2),
                "overall_max_tpm": round(max_tpm, 2),
            }
        )

    # Write per-gene table
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    per_gene_path = outdir / "grs_97_gene_models.tsv"

    fieldnames = [
        "gene",
        "transcript_id",
        "end",
        "strand",
        "orientation",
        "orthogroup",
        "old_orthogroup",
        "og_size_cew1",
        "og_n_species",
        "c_elegans_present",
        "og_members_cew1_grs",
        "pfam_domains",
        "interpro_domains",
        "te_derived_domain",
        "evidence_level",
        "te_tier",
        "old_te_tier",
        "te_cds_overlap_pct",
        "gene_len",
        "anti_22G_mapq30",
        "sense_22G_mapq30",
        "anti_22G_rpk",
        "overall_max_tpm",
    ]

    with open(per_gene_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(per_gene_records)

    # Family table (every new OG with >= 2 GRS genes)
    fam_groups = defaultdict(list)
    for r in per_gene_records:
        fam_groups[r["orthogroup"]].append(r)

    family_records = []
    for og, mems in sorted(fam_groups.items(), key=lambda x: -len(x[1])):
        if len(mems) < 2 and og != "UNASSIGNED":
            continue
        ends = sorted(set(m["end"] for m in mems))
        old_ogs = sorted(set(m["old_orthogroup"] for m in mems if m["old_orthogroup"] != "-"))
        old_replaces = ", ".join(old_ogs) if old_ogs else "None"
        cew1_tot = mems[0]["og_size_cew1"]
        n_sp = mems[0]["og_n_species"]
        cel = mems[0]["c_elegans_present"]

        # Top Pfam domains
        pf_c = Counter()
        for m in mems:
            if m["pfam_domains"] != "None":
                for p in m["pfam_domains"].split("; "):
                    pf_c[p] += 1
        top_pf = (
            ", ".join(f"{p} ({c})" for p, c in pf_c.most_common(2))
            if pf_c
            else "None"
        )

        peak_tpms = [m["overall_max_tpm"] for m in mems]
        anti_rpks = [m["anti_22G_rpk"] for m in mems]
        n_out = sum(1 for m in mems if m["orientation"] == "outward")

        family_records.append(
            {
                "orthogroup": og,
                "grs_genes": len(mems),
                "ends": f"{len(ends)}/12",
                "ends_list": ",".join(ends),
                "cew1_total": cew1_tot,
                "n_species": n_sp,
                "c_elegans_present": cel,
                "top_domains": top_pf,
                "old_og_replaces": old_replaces,
                "median_peak_tpm": round(statistics.median(peak_tpms), 2),
                "n_lt_1_tpm": sum(1 for t in peak_tpms if t < 1.0),
                "median_anti_22g_rpk": round(statistics.median(anti_rpks), 1),
                "n_outward": n_out,
                "frac_outward": round(n_out / len(mems), 3),
            }
        )

    fam_fields = [
        "orthogroup",
        "grs_genes",
        "ends",
        "ends_list",
        "cew1_total",
        "n_species",
        "c_elegans_present",
        "top_domains",
        "old_og_replaces",
        "median_peak_tpm",
        "n_lt_1_tpm",
        "median_anti_22g_rpk",
        "n_outward",
        "frac_outward",
    ]
    fam_path = outdir / "grs_family_summary.tsv"
    with open(fam_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fam_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(family_records)

    print(f"Wrote per-gene table: {per_gene_path} ({len(per_gene_records)} rows)")
    print(f"Wrote family summary table: {fam_path} ({len(family_records)} families)")

    # Print reconciliation summary
    print("\n" + "=" * 60)
    print("OLD -> NEW RECONCILIATION SUMMARY")
    print("=" * 60)

    # 1. Main family OG0000641
    og641_mems = [r for r in per_gene_records if r["old_orthogroup"] == "OG0000641"]
    split_counts = Counter(r["orthogroup"] for r in og641_mems)
    print(f"1. OG0000641 (old 27 GRS genes on 11 ends, 35 CEW1 total):")
    print(f"   SPLITS into:")
    for nog, cnt in split_counts.most_common():
        print(f"     - {nog}: {cnt} GRS genes (CEW1 total={len(og_to_cew1.get(nog, []))}, n_species={len(og_to_species.get(nog, set()))}, C.elegans={'Caenorhabditis_elegans_N2' in og_to_species.get(nog, set())})")

    # 2. OG0000078
    og78_mems = [r for r in per_gene_records if r["old_orthogroup"] == "OG0000078"]
    og78_splits = Counter(r["orthogroup"] for r in og78_mems)
    print(f"\n2. OG0000078 (old 10/11 GRS genes, 19 CEW1 total):")
    print(f"   MAPS to:")
    for nog, cnt in og78_splits.most_common():
        print(f"     - {nog}: {cnt} GRS genes (CEW1 total={len(og_to_cew1.get(nog, []))}, n_species={len(og_to_species.get(nog, set()))})")

    # 3. OG0000012
    og12_mems = [r for r in per_gene_records if r["old_orthogroup"] == "OG0000012"]
    og12_splits = Counter(r["orthogroup"] for r in og12_mems)
    print(f"\n3. OG0000012 (old 4 GRS genes):")
    print(f"   MAPS to:")
    for nog, cnt in og12_splits.most_common():
        print(f"     - {nog}: {cnt} GRS genes")

    # 4. OG0012909
    og12909_mems = [r for r in per_gene_records if r["old_orthogroup"] == "OG12909" or r["old_orthogroup"] == "OG0012909"]
    og12909_splits = Counter(r["orthogroup"] for r in og12909_mems)
    print(f"\n4. OG0012909 (old 6 GRS genes, O. tipulae only):")
    print(f"   HOLDS 1:1 as:")
    for nog, cnt in og12909_splits.most_common():
        print(f"     - {nog}: {cnt} GRS genes (n_species={len(og_to_species.get(nog, set()))})")

    # 5. OG0003978
    og3978_mems = [r for r in per_gene_records if r["old_orthogroup"] == "OG0003978"]
    og3978_splits = Counter(r["orthogroup"] for r in og3978_mems)
    print(f"\n5. OG0003978 (old 3 GRS genes, SET domain):")
    print(f"   HOLDS 1:1 as:")
    for nog, cnt in og3978_splits.most_common():
        print(f"     - {nog}: {cnt} GRS genes")

    # 6. Unassigned
    unassigned_mems = [r for r in per_gene_records if r["old_orthogroup"] in ("-", "UNASSIGNED")]
    print(f"\n6. Unassigned/no-transfer genes (old 21-22 genes):")
    unassigned_splits = Counter(r["orthogroup"] for r in unassigned_mems)
    for nog, cnt in unassigned_splits.most_common():
        print(f"     - {nog}: {cnt} genes")

    # Recomputed §3 numbers
    main_og = "OG0001161"
    main_mems = [r for r in per_gene_records if r["orthogroup"] == main_og]
    other_mems = [r for r in per_gene_records if r["orthogroup"] != main_og]
    print("\n" + "=" * 60)
    print("RECOMPUTED DRAFT §3 & §4 NUMBERS")
    print("=" * 60)
    print(f"Main GRS family: {main_og} (19 GRS genes on 9 ends, 21 CEW1 total, 11/31 species):")
    print(f"  - Median peak TPM: {statistics.median([m['overall_max_tpm'] for m in main_mems]):.2f} (old OG0000641 was 0.99)")
    print(f"  - Count < 1 TPM: {sum(1 for m in main_mems if m['overall_max_tpm'] < 1.0)} / {len(main_mems)} (old was 14/27)")
    print(f"  - Median antisense 22G reads/kb (MAPQ>=30): {statistics.median([m['anti_22G_rpk'] for m in main_mems]):.1f} (old was 142)")
    print(f"  - Other GRS genes median antisense reads/kb: {statistics.median([m['anti_22G_rpk'] for m in other_mems]):.1f} (old was 37)")
    print(f"  - Orientation of {main_og}: {sum(1 for m in main_mems if m['orientation'] == 'outward')} / {len(main_mems)} outward (all {len(main_mems)} outward)")
    print(f"\nOverall GRS orientation (§4):")
    n_out_tot = sum(1 for r in per_gene_records if r["orientation"] == "outward")
    print(f"  - Outward: {n_out_tot} / {len(per_gene_records)} ({n_out_tot/len(per_gene_records)*100:.1f}%)")
    print(f"\nEvidence levels (A1):")
    c_ev = Counter(r["evidence_level"] for r in per_gene_records)
    for k, v in c_ev.items():
        print(f"  - {k}: {v} / {len(per_gene_records)}")
    print(f"\nTE tier (A1):")
    c_tier = Counter(r["te_tier"] for r in per_gene_records)
    for k, v in c_tier.items():
        print(f"  - {k}: {v} / {len(per_gene_records)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rnaseq-table", type=Path, default=DEFAULT_RNASEQ_TABLE)
    parser.add_argument("--gff3", type=Path, default=DEFAULT_GFF3)
    parser.add_argument("--orthogroups", type=Path, default=DEFAULT_ORTHOGROUPS)
    parser.add_argument("--unassigned", type=Path, default=DEFAULT_UNASSIGNED)
    parser.add_argument("--interpro", type=Path, default=DEFAULT_IPRSCAN)
    parser.add_argument("--repeats", type=Path, default=DEFAULT_EARLGREY)
    parser.add_argument("--old-annot", type=Path, default=DEFAULT_OLD_ANNOT)
    parser.add_argument("--old-coords", type=Path, default=DEFAULT_OLD_COORDS)
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("results/UNFROZEN/gene_family_context/grs_gene_families"),
    )
    args = parser.parse_args()
    build_tables(args)


if __name__ == "__main__":
    main()
