#!/usr/bin/env python3
"""Per (CEW1 break site, isolate) history table from existing outputs (#98 analysis 9a).

One row per (site_id, isolate) for the 25 CEW1 sites (site_ids.tsv) and every isolate in any source, plus the
outgroup JU75. Layers stay separate; nothing is newly computed except joins and 1.1 -> 1.2 lifts of usage
positions.

Sequence (layers 1-2):
  - asm_*: cbm_hunt core-spanning member in that isolate's assembly assigned to this site's seed (blastn on the
    seed 33-mer +-50 bp, >= 85% over >= 60 bp; post-#294 assembly pairing). No member = not found, not absent:
    most assemblies stop 0-20 kb into the GRS. 1.2 score = best frame_1p2 genome-scan locus within JOIN_BP;
    none listed = < 12. Assembly members are uncorrected ONT assemblies: low scores without read support are
    often assembly indels (cbm_hunt MANIFEST caveat).
  - reads_*: #347 Illumina read consensus at the CEW1 window (frame_1p2/panscan_1p2.tsv); callable = status
    conserved or variant_motif_retained. II-R.2 is excluded: its 1.1 window misses the 1.2 register.
  - reads2b_*: 2b read consensus (s6_strain_alleles) of reads spanning the site 33-mer +-20 bp with no telomere
    repeat, in CEW1 and the 23 Dockendorff strains. Unique sites use span20 (MAPQ >= 20); multi-copy sites use
    span20 when scored, else spanall (any MAPQ: a family-level allele).
  - iso9b_* / ilmn9b_* / ont9b_* / asm9b_refuted: 9b per-isolate site genotyping of the 20 CEZ/DF isolates
    (cbm_isolate_sites/site_isolate_long.tsv; cbm_isolate_site_matrix.py): matrix code and source, Illumina span20
    allele (MAPQ >= 20, no telomere), ONT spanning reads and their deletions >= 50 bp in nxOscTipu1.2 coordinates,
    and the motif positions where Illumina reads (germall, healed reads included) refute that isolate's assembly
    allele.
  - seq_call: CEW1 = intact_ref (the 25 sites define the threshold); else `deleted` (every >= 2 spanning ONT read
    lacks the site +-40 bp; 9b), #347 reads, 2b reads, 9b Illumina span20, 9b ONT allele in nxOscTipu1.2 or in the
    isolate's own assembly (equal to CEW1 or to an allele read elsewhere), the cbmdiscovery window,
    `cew1_partial_reads` (9b: Illumina or own-assembly ONT reads up to the cut, all CEW1; not
    over an unrefuted assembly allele >= weakest site),
    `asm_refuted` (9b reads refute the assembly allele), then assembly; seq_src names the source. intact = >=
    weakest site (28.06).
Usage (layer 3), each source kept as its own column:
  - use_matrix / use_t6: Illumina break matrix (42) and assembly-panel ONT/Illumina audit (21). Canonical sites take
    the end call; other sites count the top non-canonical position when it lifts to within USE_BP of the site.
  - use_cbmd: cbmdiscovery relaxed placement (unique site, or multi-copy family hit) per isolate (any library).
  - use_s6: Dockendorff Table S6 strain list for the S6 entry at this site (their 23 isolates + CEW1).
  - use_derived: derived_healed_carriers verdict both/full_switch with the derived position within USE_BP.
  - use_own_asm: healed junctions within 50 bp of an isolate-assembly locus whose reads carry this site's allele
    (cbm_isolate_sites/gains.tsv class nearest_site_allele_in_reads, locus_reads; cbm_locus_healed.py), and ONT
    healed junctions within 60 bp of the canonical site located in the isolate's own assembly (9b own layer:
    own_healed where own_kind is motif or motif_partial; positive only, entered at >= MIN_HEALED, since an assembly
    ending in the healed telomere hides healed reads), per read set (the larger count where both give ONT);
    positive at >= MIN_HEALED reads summed over sets.
  - use_call: used if any source is positive; not_detected if a source looked and saw nothing (not absence);
    unknown otherwise.
Copy layer: family and copies_in_25 from site_ids.tsv; for copies_in_25 > 1 the seed assignment of identical copies
is arbitrary, so per-site sequence and usage calls are family-level (copy_resolvable False).

Orthology layer (hal_*): site_relations/hal_lift states of each site (+-250 bp) lifted from CEW1 (nxOscTipu1.1
leaf) to every leaf of cohort.hal: both_sides (site and both flanks align), interior_only (retained side only:
the assembly ends or diverges before the site), fragment, multi_locus, unaligned. HAL leaves are relabelled to
their post-#294 isolates (HAL_LEAF); JU75 comes from leaf "DF5123". True DF5062 and unassembled isolates:
not_in_hal.

Window layer (cbmdiscovery): every panel break window (inputs/query.fa) is scored with the 1.2 PWM; its best 33-mer
(motif orientation) is compared with the 25 CEW1 site 33-mers (Hamming). A window placed at a site and scoring
>= 28.06 is a sequence source for that (site, isolate) (`intact_window`, after reads); lower window scores are not
used because a window can end inside the motif. Every window goes to windows.tsv with a category:
  at_site (relaxed placement at one of the 25 sites); off-site windows carrying a family motif (best 33-mer
  <= COPY_MM mismatches from a site 33-mer, or >= 28.06): family_multicopy (window placed at several CEW1 copies,
  which may include the site itself) or family_elsewhere (unique off-site or unplaced: a new position);
  motif_sub (12 to 28.06, no family); no_motif (< 12).
Off-site windows that carry a motif are collapsed by 33-mer into nonsite_motif_breaks.tsv (isolates, lineages,
own-assembly positions).

Outputs (out dir): site_history.tsv, coverage.tsv (per site: isolates with each layer known), isolates.tsv,
windows.tsv, nonsite_motif_breaks.tsv.
"""

import csv
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_frame_1p2 import COPY_MM, Lifter, Scorer, rc, write  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BMO = ROOT / "results/UNFROZEN/popgen/break_motif_origin"
MEME = ROOT / "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme"
EDITS = BMO / "frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv"
SRC = {
    "sites": BMO / "site_ids/site_ids.tsv",
    "panscan": BMO / "frame_1p2/panscan_1p2.tsv",
    "asm_members": BMO / "cbm_hunt/locus_x_isolate.tsv",
    "asm_scores_1p2": BMO / "frame_1p2/genome_loci_1p2.tsv",
    "genomes21": BMO / "cbm_hunt/inputs/genomes21.tsv",
    "matrix": BMO / "break_matrix_illumina/matrix_42x12.tsv",
    "t6": BMO / "t6_t7b_rerun/t6_252_break_calls.tsv",
    "cbmd_queries": BMO / "cbmdiscovery_panel/queries.tsv",
    "cbmd_samples": BMO / "cbmdiscovery_panel/isolate_recovery.tsv",
    "cbmd_windows": BMO / "cbmdiscovery_panel/inputs/query.fa",
    "cbmd_ownframe": BMO / "cbmdiscovery_panel/inputs/ownframe.tsv",
    "s6": BMO / "s6_reanalysis/s6_sites.tsv",
    "derived": BMO / "derived_healed_carriers/derived_healed_table.tsv",
    "alleles_2b": BMO / "s6_strain_alleles/strain_allele_scores.tsv",
    "hal_lift": BMO / "site_relations/hal_lift/lift_summary.tsv",
    "lineage": ROOT / "results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv",
    "isolate_sites": BMO / "cbm_isolate_sites/site_isolate_long.tsv",
    "gains9b": BMO / "cbm_isolate_sites/gains.tsv",
}
WEAKEST = 28.06            # min_substitutions/thresholds.tsv weakest_site
USE_BP = 100               # usage position within this of the site 33-mer start (1.2)
MIN_HEALED = 2             # own-assembly healed reads for a positive use_own_asm (as top_nc >= 2)
OUTGROUP = "JU75"
# cohort.hal (run_20261120T132620Z_tipulae_cactus_retry2) predates #294: its DF leaves carry the GenBank labels.
# Leaf -> isolate by contig prefix (HAL genomes/*.fa vs the post-#294 cbm_hunt assemblies); true DF5062 (JASJZC)
# is not in the HAL. Leaf "DF5123" (JASJYX) is JU75.
HAL_LEAF = {"DF5062": "DF5103", "DF5103": "DF5110", "DF5110": "DF5111", "DF5111": "DF5123", "DF5123": OUTGROUP}
CALLABLE = {"conserved", "variant_motif_retained"}
JOIN_BP = 20               # assembly member to genome-scan locus
OFF_REGISTER = {"II-R.2"}  # panscan window misses the 1.2 model register (frame_1p2 MANIFEST)
SCAN_MIN = 12              # frame_1p2 genome scan floor
SEQ_CALLS = ("intact_ref", "deleted", "intact_reads", "below_reads", "intact_ont", "below_ont", "intact_window",
             "cew1_partial_reads", "asm_refuted", "intact_asm", "below_asm", "unknown")


def rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def end_call_positive(call):
    return call.startswith("canonical")


def read_fa(path):
    seqs, k = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            seqs[k] = []
        elif k:
            seqs[k].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def windows(scorer, site_kmers, sample2iso, lineage):
    """Score every cbmdiscovery window; nearest CEW1 site 33-mer; category (module docstring)."""
    seqs = read_fa(SRC["cbmd_windows"])
    own = {r["query"]: r for r in rows(SRC["cbmd_ownframe"])}
    out = []
    for q in rows(SRC["cbmd_queries"]):
        key = f"{q['sample']}|{q['anchor']}"
        b = scorer.best(seqs[key])
        score, kmer = (round(b[0], 2), seqs[key][b[2]:b[2] + 33]) if b else (None, "")
        if b and b[1] == "-":
            kmer = rc(kmer)
        mm, near = min((sum(x != y for x, y in zip(kmer, k)), sid) for k, sid in site_kmers) if kmer else (None, "")
        if q["relaxed_site"]:
            cat = "at_site"
        elif score is not None and (mm <= COPY_MM or score >= WEAKEST):
            cat = "family_multicopy" if q["relaxed"] == "multi_copy" else "family_elsewhere"
        elif score is not None and score >= SCAN_MIN:
            cat = "motif_sub"
        else:
            cat = "no_motif"
        o = own.get(key, {})
        iso = sample2iso[q["sample"]]
        out.append({"sample": q["sample"], "isolate": iso, "lineage": lineage.get(iso, "NA"), "anchor": q["anchor"],
                    "class": q["class"], "c_telo": q["c_telo"], "c_germ": q["c_germ"], "coherence": q["coherence"],
                    "relaxed": q["relaxed"], "relaxed_site": q["relaxed_site"], "families_any_top": q["families_any_top"],
                    "own_status": o.get("own_status", ""), "own_locus": f"{o['own_contig']}:{o['own_start']}" if o.get("own_contig") else "",
                    "own_lift_cew1": f"{o['cew1_contig']}:{o['cew1_start']}" if o.get("cew1_contig") else "",
                    "window_bp": len(seqs[key]), "best_score_1p2": score, "best_kmer": kmer,
                    "nearest_site": near, "nearest_site_mm": mm, "category": cat})
    return out


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    lift = Lifter(EDITS)
    sites = rows(SRC["sites"])

    # 1.1 seed label (chrI-L_ref, chrI-L-a1, common_01) -> site_id, from the CEW1 rows of panscan_1p2
    pans = rows(SRC["panscan"])
    seed2site = {r["site_1p1"]: r["site_id"] for r in pans if r["isolate"] == "CEW1" and r["site_id"]}
    assert len(seed2site) == 25, len(seed2site)

    lineage = {r["isolate"]: r["lineage"] for r in rows(SRC["lineage"])}
    hal = {}
    for r in rows(SRC["hal_lift"]):
        if r["kind"] == "site":
            hal[(r["feature"], HAL_LEAF.get(r["leaf"], r["leaf"]))] = r
    asm_isolates = {r["isolate"] for r in rows(SRC["genomes21"])}
    matrix = rows(SRC["matrix"])
    t6 = rows(SRC["t6"])
    ill_isolates = {r["strain"] for r in matrix}
    sample2iso = {r["sample"]: r["isolate"] for r in rows(SRC["cbmd_samples"])}
    s6 = [r for r in rows(SRC["s6"]) if r["site_relation"] == "site"]
    s6_strains = set()
    for r in rows(SRC["s6"]):
        s6_strains.update(x for x in r["s6_strains"].split(",") if x)
    isolates = sorted(asm_isolates | ill_isolates | set(sample2iso.values()) | s6_strains)

    # sequence: assembly members. 1.2 score = best frame_1p2 genome-scan locus (all loci >= 12 in the 21 assemblies)
    # within JOIN_BP of the member; none listed means every 1.2 window there scores < 12. The member's own 33-mer is
    # the 1.1-model register and is not rescored. CEW1 members are on nxOscTipu1.1 and are replaced by the reference.
    scan = defaultdict(list)
    for r in rows(SRC["asm_scores_1p2"]):
        scan[(r["isolate"], r["contig"])].append((int(r["start"]), float(r["score_1p2"])))
    asm = defaultdict(list)
    for r in rows(SRC["asm_members"]):
        sid = seed2site.get(r["locus_id"])
        if sid is None or r["isolate"] == "CEW1":
            continue  # IV:2,018,770 de novo control family; CEW1 taken from nxOscTipu1.2
        near = [sc for p, sc in scan[(r["isolate"], r["chrom"])] if abs(p - int(r["start"])) <= JOIN_BP]
        score, src = (max(near), "genome_scan_1p2") if near else (None, "lt12_genome_scan_1p2")
        asm[(sid, r["isolate"])].append({**r, "score12": score, "score_src": src})
    reads = {(r["site_id"], r["isolate"]): r for r in pans if r["site_id"]}
    copies = {s["site_id"]: s["copies_in_25"] for s in sites}
    span = {(r["target"], r["isolate"], r["read_set"]): r for r in rows(SRC["alleles_2b"])
            if r["kind"] == "site" and r["read_set"] in ("span20", "spanall") and r["scored"] == "True"}
    reads2b = {}
    for sid, iso, rset in span:
        if rset == "span20" or (copies[sid] != "1" and (sid, iso, "span20") not in span):
            reads2b[(sid, iso)] = span[(sid, iso, rset)]
    iso9b = {(r["site"], r["isolate"]): r for r in rows(SRC["isolate_sites"])}

    # cbmdiscovery windows; CEW1 site 33-mers (motif orientation) from the frame_1p2 genome scan, matched by position
    cew1 = [r for r in rows(SRC["asm_scores_1p2"]) if r["isolate"] == "CEW1" and r["ge_weakest_site"] == "True"]
    site_kmers = [(r["kmer"], s["site_id"]) for s in sites for r in cew1
                  if r["contig"] == s["contig"] and abs(int(r["start"]) - int(s["pos_nxOscTipu1.2"])) <= 50]
    assert sorted(x for _, x in site_kmers) == sorted(s["site_id"] for s in sites), site_kmers
    wins = windows(Scorer(MEME), site_kmers, sample2iso, lineage)
    win_at = {}
    for w in wins:
        if w["category"] == "at_site" and w["best_score_1p2"] is not None:
            k = (w["relaxed_site"], w["isolate"])
            win_at[k] = max(win_at.get(k, -1e9), w["best_score_1p2"])

    # usage
    def end_usage(table, key):
        u = {}
        for r in table:
            iso, end = r[key], r["end"]
            chrom = end.split("-")[0]
            top = lift(chrom, int(r["top_nc_pos"])) if r["top_nc_pos"] not in ("", "0", "NA") else None
            for s in sites:
                if s["end"] != end:
                    continue
                if s["canonical"] == "True":
                    u[(s["site_id"], iso)] = r["call"]
                elif top is not None and abs(top - int(s["pos_nxOscTipu1.2"])) <= USE_BP:
                    u[(s["site_id"], iso)] = f"top_nc:{r['top_nc_cnt']}"
                else:
                    u[(s["site_id"], iso)] = "none"
        return u

    use_matrix, use_t6 = end_usage(matrix, "strain"), end_usage(t6, "strain")
    cbmd_iso = set(sample2iso.values())
    fam_of_site = {s["site_id"]: s["family"] for s in sites}
    use_cbmd = defaultdict(set)
    for q in rows(SRC["cbmd_queries"]):
        iso = sample2iso[q["sample"]]
        tag = "lowcoh" if q["class"] == "LOWCOH" else "unique"
        if q["relaxed"] == "unique" and q["relaxed_site"]:
            use_cbmd[(q["relaxed_site"], iso)].add(tag)
        elif q["relaxed"] == "multi_copy" and q["families_any_top"]:
            for f in q["families_any_top"].split(","):
                for sid, fam in fam_of_site.items():
                    if fam == f:
                        use_cbmd[(sid, iso)].add(f"family_{tag}")
    use_s6 = {}
    for r in s6:
        for x in r["s6_strains"].split(","):
            if x:
                use_s6[(r["site_id"], x)] = r["s6_name"]
    use_derived = defaultdict(set)
    for r in rows(SRC["derived"]):
        if r["verdict"] not in ("both", "full_switch") or r["derived_cew1_pos"] in ("", "NA"):
            continue
        end = r["allele"].split()[0]
        p = lift(end.split("-")[0], int(float(r["derived_cew1_pos"])))
        for s in sites:
            if s["end"] == end and abs(p - int(s["pos_nxOscTipu1.2"])) <= USE_BP:
                use_derived[(s["site_id"], r["carrier"])].add(r["verdict"])
    use_own = {}
    for r in rows(SRC["gains9b"]):
        if r["class"] == "nearest_site_allele_in_reads" and r["locus_reads"]:
            sets = dict(x.split(":", 1) for x in r["locus_reads"].split(","))
            use_own[(r["nearest_site"], r["isolate"])] = {s: int(v.split(";")[0].split("=")[1]) for s, v in sets.items()}
    # own-frame check at the located canonical site (9b own layer; same ONT reads as a gains locus there). Positive
    # only: an assembly that ends in the healed telomere lets healed reads align unclipped, so 0 is not "looked, none".
    for k, b in iso9b.items():
        if b.get("own_kind") in ("motif", "motif_partial") and int(b.get("own_healed") or 0) >= MIN_HEALED:
            o = use_own.setdefault(k, {})
            o["ont"] = max(o.get("ont", 0), int(b["own_healed"]))

    out_rows = []
    for s in sites:
        sid = s["site_id"]
        for iso in isolates + [OUTGROUP]:
            k = (sid, iso)
            a = sorted(asm.get(k, []), key=lambda m: -(m["score12"] if m["score12"] is not None else -1e9))
            best = a[0] if a else None
            rd = reads.get(k)
            r2 = reads2b.get(k)
            b9 = iso9b.get(k, {})
            code9 = b9.get("code", "")
            refuted = ";".join(f"{x}:{b9[f'{x}_contradicted']}" for x in ("asm", "locus")
                               if b9.get(f"{x}_contradicted"))
            if iso == "CEW1":
                seq_call, seq_src = "intact_ref", "reference"
            elif code9 == "D":
                seq_call, seq_src = "deleted", "ont_9b"
            elif rd and sid not in OFF_REGISTER and rd["status_1p1"] in CALLABLE and rd["consensus_score_1p2"]:
                rs = float(rd["consensus_score_1p2"])
                seq_call, seq_src = ("intact_reads" if rs >= WEAKEST else "below_reads"), "reads_347"
            elif r2:
                seq_call = "intact_reads" if float(r2["score"]) >= WEAKEST else "below_reads"
                seq_src = f"reads_2b_{r2['read_set']}"
            elif b9.get("ilmn_score"):
                seq_call = "intact_reads" if float(b9["ilmn_score"]) >= WEAKEST else "below_reads"
                seq_src = "reads_9b_span20"
            elif b9.get("call_src") in ("ont", "own") and b9.get("call_score"):
                seq_call = "intact_ont" if float(b9["call_score"]) >= WEAKEST else "below_ont"
                seq_src = "ont_9b" if b9["call_src"] == "ont" else "ont_own_9b"
            elif win_at.get(k, -1e9) >= WEAKEST:
                seq_call, seq_src = "intact_window", "cbmdiscovery"
            elif code9 == "h" and (refuted or not (best and best["score12"] is not None and best["score12"] >= WEAKEST)):
                seq_call = "cew1_partial_reads"
                seq_src = "reads_9b_germall" if b9.get("call_src") == "ilmn_germ" else "ont_own_9b"
            elif refuted:
                seq_call, seq_src = "asm_refuted", "reads_9b_germall"
            elif best:
                seq_call = "intact_asm" if best["score12"] is not None and best["score12"] >= WEAKEST else "below_asm"
                seq_src = "assembly"
            elif iso == OUTGROUP:
                seq_call, seq_src = "not_examined", ""
            else:
                seq_call, seq_src = "unknown", ""
            pos, neg = [], []
            m = use_matrix.get(k)
            if m is not None:
                (pos if end_call_positive(m) or (m.startswith("top_nc:") and int(m[7:]) >= 2) else neg).append("matrix")
            t = use_t6.get(k)
            if t is not None:
                (pos if end_call_positive(t) or (t.startswith("top_nc:") and int(t[7:]) >= 2) else neg).append("t6")
            c = use_cbmd.get(k)
            if c:
                pos.append("cbmd")
            elif iso in cbmd_iso:
                neg.append("cbmd")
            if k in use_s6:
                pos.append("s6")
            elif iso in s6_strains:
                neg.append("s6")
            if k in use_derived:
                pos.append("derived")
            o = use_own.get(k)
            if o is not None:
                (pos if sum(o.values()) >= MIN_HEALED else neg).append("own_asm")
            if iso == "CEW1":
                pos.append("endseq")
            use_call = "used" if pos else "not_detected" if neg else ("not_examined" if iso == OUTGROUP else "unknown")
            out_rows.append({
                "site_id": sid, "end": s["end"], "canonical": s["canonical"], "family": s["family"],
                "copies_in_25": s["copies_in_25"], "copy_resolvable": s["copies_in_25"] == "1",
                "isolate": iso, "lineage": "outgroup" if iso == OUTGROUP else lineage.get(iso, "NA"),
                "has_assembly": iso in asm_isolates, "has_illumina_panel": iso in ill_isolates,
                "hal_state": hal[k]["state"] if k in hal else ("not_in_hal" if iso != "CEW1" else "reference"),
                "hal_locus": f"{hal[k]['target_contig']}:{hal[k]['start']}" if k in hal and hal[k]["target_contig"] else "",
                "hal_dist_to_contig_end": hal[k]["dist_to_contig_end"] if k in hal else "",
                "asm_n_members": len(a),
                "asm_locus": f"{best['chrom']}:{best['start']}{best['strand']}" if best else "",
                "asm_seed_identity": best["seed_identity"] if best else "",
                "asm_score_1p2": best["score12"] if best else "",
                "asm_score_src": best["score_src"] if best else "",
                "asm_illumina_confirmed": best["illumina_seq_confirmed"] if best else "",
                "reads_status": rd["status_1p1"] if rd else "",
                "reads_n_mq20": rd["n_spanning_mq20"] if rd else "",
                "reads_score_1p2": rd["consensus_score_1p2"] if rd else "",
                "reads2b_set": r2["read_set"] if r2 else "",
                "reads2b_n": r2["n_reads"] if r2 else "",
                "reads2b_score_1p2": r2["score"] if r2 else "",
                "reads2b_kmer_differs": r2["kmer_differs_from_cew1"] if r2 else "",
                "window_score_1p2": round(win_at[k], 2) if k in win_at else "",
                "iso9b_code": code9, "iso9b_src": b9.get("call_src", ""),
                "ilmn9b_n": b9.get("ilmn_n", ""), "ilmn9b_score_1p2": b9.get("ilmn_score", ""),
                "ont9b_n_span": b9.get("ont_n_span", ""), "ont9b_deletion": b9.get("ont_sv", "") if code9 == "D" else "",
                "asm9b_refuted": refuted,
                "seq_call": seq_call, "seq_src": seq_src,
                "use_matrix": m or "", "use_t6": t or "",
                "use_cbmd": ",".join(sorted(c)) if c else ("none" if iso in cbmd_iso else ""),
                "use_s6": use_s6.get(k, "none" if iso in s6_strains else ""),
                "use_derived": ",".join(sorted(use_derived.get(k, ()))),
                "use_own_asm": ",".join(f"{s}:{n}" for s, n in sorted(o.items())) if o else "",
                "use_positive": ",".join(pos), "use_negative": ",".join(neg), "use_call": use_call,
            })
    write(out / "site_history.tsv", out_rows)

    cov = []
    panel = [r for r in out_rows if r["isolate"] != OUTGROUP]
    for s in sites:
        rs = [r for r in panel if r["site_id"] == s["site_id"]]
        n = defaultdict(int)
        for r in rs:
            n["seq_" + r["seq_call"]] += 1
            n["use_" + r["use_call"]] += 1
        cov.append({"site_id": s["site_id"], "canonical": s["canonical"], "family": s["family"],
                    "copies_in_25": s["copies_in_25"], "n_isolates": len(rs),
                    **{f"seq_{x}": n[f"seq_{x}"] for x in SEQ_CALLS},
                    **{f"use_{x}": n[f"use_{x}"] for x in ("used", "not_detected", "unknown")},
                    "outgroup": "not_examined"})
    write(out / "coverage.tsv", cov)
    write(out / "isolates.tsv", [{"isolate": i, "lineage": lineage.get(i, "NA"), "has_assembly": i in asm_isolates,
                                  "has_illumina_panel": i in ill_isolates, "in_cbmdiscovery": i in cbmd_iso,
                                  "dockendorff_s6": i in s6_strains} for i in isolates]
          + [{"isolate": OUTGROUP, "lineage": "outgroup", "has_assembly": "in cohort.hal as leaf DF5123",
              "has_illumina_panel": False, "in_cbmdiscovery": False, "dockendorff_s6": False}])
    write(out / "windows.tsv", wins)
    grp = defaultdict(list)
    for w in wins:
        if w["category"] in ("family_multicopy", "family_elsewhere", "motif_sub"):
            grp[w["best_kmer"]].append(w)
    write(out / "nonsite_motif_breaks.tsv", [{
        "best_kmer": k, "best_score_1p2": ws[0]["best_score_1p2"], "category": ws[0]["category"],
        "nearest_site": ws[0]["nearest_site"], "nearest_site_mm": ws[0]["nearest_site_mm"],
        "nearest_family": next(s["family"] for s in sites if s["site_id"] == ws[0]["nearest_site"]),
        "n_windows": len(ws), "isolates": ",".join(sorted({w["isolate"] for w in ws})),
        "n_isolates": len({w["isolate"] for w in ws}), "lineages": ",".join(sorted({w["lineage"] for w in ws})),
        "placements": ",".join(sorted({w["relaxed"] for w in ws})),
        "own_loci": ",".join(sorted({f"{w['isolate']}@{w['own_locus']}" for w in ws if w["own_locus"]})),
        "c_telo_max": max(int(w["c_telo"]) for w in ws),
    } for k, ws in sorted(grp.items(), key=lambda kv: -len({w["isolate"] for w in kv[1]}))])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else BMO / "site_history")
