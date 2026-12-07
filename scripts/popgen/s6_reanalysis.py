#!/usr/bin/env python3
"""Dockendorff et al. 2022 Table S6 (399 SFEs) on nxOscTipu1.2 and the 1.2 CBM PWM (#98 analysis 2).

Usage: s6_reanalysis.py S6_XLSX GENOME_1P2 [OUT_DIR]

Per S6 entry (four classes by name: ref = the 12 canonical sites, common, unique, lowFreq):
  - lift the nxOscTipu1.1 position (S6 `end`, 1-based) to 1.2 through the 995 corrections (cbm_frame_1p2.Lifter) and
    locate the S6 51-mer on 1.2 within +-SEARCH bp (exact or best Hamming, both strands);
  - best PWM window (scorer of cbm_min_substitutions.py) in the 51-mer alone and in +-FLANK bp of 1.2 around it,
    and the minimum substitutions from that region to the three thresholds of min_substitutions/thresholds.tsv;
  - nearest of the 25 CEW1 sites: `site` if within SITE_MATCH bp (S6 and site positions are both junctions; every one
    of the 25 has an S6 entry within 6 bp), `near_site` within NEAR bp (a distinct junction next to a site, whose
    flank holds the site's motif and whose panel hits include windows on the site), else `off`;
    and the closest site 33-mer by Hamming, both strands
    (a copy of that site's family if <= COPY_MM mismatches, as in cbm_frame_1p2.py);
  - GRS (lifted 1.1 GRS intervals, frame_1p2/grs_intervals_1p2.bed) or retained;
  - recurrence in the cbmdiscovery panel (43 samples, 42 isolates): samples with a window placed within SLACK bp,
    using the placement of cbm_panel_site_recovery.py (top set: matching bases >= RATIO x best, identity >= best
    - 0.02). `unique` = a PDE window with one top alignment there (relaxed: >= 80 bp at >= 75%); `any` = any top
    alignment of any window there, including multi-copy windows and LOW_COHERENCE_JUNCTION anchors;
  - chance overlap: the number of entries with a panel hit when every S6 position is shifted by each of SHIFTS bp on
    the same contig (mean over shifts);
  - Dockendorff's own FIMO overlap columns (`overlap_with_FIMO60` / `40`), as an independent motif call.

24 of the 42 panel isolates are Dockendorff's strains and the panel uses their WGS libraries (PRJNA882448), so
agreement on those is a method comparison on the same reads, not replication. The other 18 are independent.
"""
import collections
import csv
import os
import statistics
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_frame_1p2 import COPY_MM, W, Lifter, Scorer, rc, site_kmers, write  # noqa: E402
from cbm_min_substitutions import read_fasta  # noqa: E402
from t9_t4_sfe_blocks import read_s6  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BMO = ROOT / "results/UNFROZEN/popgen/break_motif_origin"
MEME = ROOT / "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme"
EDITS = BMO / "frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv"
GRS = BMO / "frame_1p2/grs_intervals_1p2.bed"
SITES = BMO / "site_ids/site_ids.tsv"
THRESH = BMO / "min_substitutions/thresholds.tsv"
PANEL = BMO / "cbmdiscovery_panel/inputs"
SEARCH = 200    # bp around the lifted position searched for the S6 51-mer
FLANK = 100     # bp each side of the located 51-mer scanned for the best window
SITE_MATCH = 10  # bp; S6 entry = one of the 25 sites
NEAR = 500      # bp; > SLACK + a ~200 bp panel window, so panel hits at `off` entries are not windows on a site
SLACK = 150     # bp; panel placement, as in cbm_panel_site_recovery.py
RATIO = 0.8
SHIFTS = (-10000, -5000, 5000, 10000)
CLASSES = ("ref", "common", "unique", "lowFreq")
META = {"SFE Name", "chr", "start", "end", "strand", "sequence (stranded)", "distance to the nearest Canonical SFEs",
        "closest chromosome end", "END-seq detected alternative site", "eliminated region", "overlap_with_FIMO60",
        "overlap_with_FIMO40"}


def s6_class(name):
    return "ref" if name.endswith("_ref") else name.rsplit("_", 1)[0]


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def locate(genome, contig, p, seq):
    """(start0, strand, mismatches) of the best match of seq within +-SEARCH of p (1-based) on 1.2."""
    lo = max(0, p - SEARCH - len(seq))
    ref = genome[contig][lo:p + SEARCH + len(seq)].upper()
    best = None
    for st, q in (("+", seq), ("-", rc(seq))):
        for i in range(len(ref) - len(q) + 1):
            h = hamming(ref[i:i + len(q)], q)
            if best is None or h < best[2]:
                best = (lo + i, st, h)
                if h == 0:
                    return best
    return best


def load_panel():
    """query -> sample, class; query -> top-set alignments (contig, start, end, unique?) under relaxed placement."""
    queries = {}
    for line in open(PANEL / "query.fa"):
        if line[0] == ">":
            q = line[1:].split()[0]
            queries[q] = {"sample": q.split("|")[0], "lowcoh": "class=LOW_COHERENCE_JUNCTION" in line}
    aln = collections.defaultdict(list)
    for line in open(PANEL / "query_vs_1.2.relaxed.paf"):
        f = line.split("\t")
        blk = int(f[10])
        if blk >= 80 and int(f[9]) / blk >= 0.75:
            aln[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[9]), int(f[9]) / blk))
    top = collections.defaultdict(list)   # contig -> [(start, end, sample, unique_pde)]
    for q, v in aln.items():
        best = max(v, key=lambda x: x[3])
        t = [x for x in v if x[3] >= RATIO * best[3] and x[4] >= best[4] - 0.02]
        for c, a, b, _, _ in t:
            top[c].append((a, b, queries[q]["sample"], len(t) == 1 and not queries[q]["lowcoh"]))
    isolate = {r["sample"]: r["isolate"] for r in csv.DictReader(open(PANEL / "sample_stats.tsv"), delimiter="\t")}
    return top, isolate


def panel_hits(top, contig, p):
    """samples with any top alignment / a unique PDE alignment within SLACK bp of p."""
    anyh, uniq = set(), set()
    for a, b, s, u in top.get(contig, ()):
        if a - SLACK <= p <= b + SLACK:
            anyh.add(s)
            if u:
                uniq.add(s)
    return anyh, uniq


def main(xlsx, genome_fa, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    genome = read_fasta(genome_fa)
    scorer, lift = Scorer(MEME), Lifter(EDITS)
    th = {r["threshold"]: float(r["score"]) for r in csv.DictReader(open(THRESH), delimiter="\t")}
    sites = site_kmers(scorer, genome, SITES)
    grs = collections.defaultdict(list)
    for line in open(GRS):
        c, a, b = line.split()[:3]
        grs[c].append((int(a), int(b)))
    top, isolate = load_panel()
    s6 = read_s6(xlsx)
    strains = [k for k in s6[0] if k not in META and k != "CEW1_germ"]
    assert len(s6) == 399 and len(strains) == 24, (len(s6), strains)
    s6_strains = set(strains)
    new_isolates = sorted(set(isolate.values()) - s6_strains)

    rows = []
    for r in s6:
        name, contig = r["SFE Name"], r["chr"].removeprefix("chr")
        seq = r["sequence (stranded)"].upper()
        p11 = int(float(r["end"]))
        p12 = lift(contig, p11)
        a0, st, mm = locate(genome, contig, p12, seq)
        region = genome[contig][max(0, a0 - FLANK):a0 + len(seq) + FLANK].upper()
        sc51 = scorer.best(seq)
        sc, sst, off = scorer.best(region)
        kmer = region[off:off + W]
        kmer = kmer if sst == "+" else rc(kmer)
        near = min((s for s in sites if s["contig"] == contig), key=lambda s: abs(int(s["pos_nxOscTipu1.2"]) - p12), default=None)
        dist = abs(int(near["pos_nxOscTipu1.2"]) - p12) if near else None
        cp = min(((min(hamming(kmer, s["kmer"]), hamming(rc(kmer), s["kmer"])), s["site_id"], s["family"]) for s in sites))
        vals = {k: float(r[k] or 0) for k in strains + ["CEW1_germ"]}
        pos_strains = [k for k in strains if vals[k] > 0]
        anyh, uniq = panel_hits(top, contig, p12)
        iso_any = {isolate[s] for s in anyh}
        null = [panel_hits(top, contig, p12 + d) for d in SHIFTS]
        rows.append({
            "s6_name": name, "class": s6_class(name), "contig": contig, "pos_nxOscTipu1.1": p11, "pos_nxOscTipu1.2": p12,
            "s6_51mer_on_1.2": f"{a0 + 1}{st}", "s6_51mer_mismatches": mm,
            "endseq_alternative": r["END-seq detected alternative site"], "eliminated_region": r["eliminated region"],
            "compartment": "grs" if any(a < p12 <= b for a, b in grs[contig]) else "retained",
            "nearest_site": near["site_id"] if near else "", "nearest_site_bp": dist,
            "site_relation": "site" if near and dist <= SITE_MATCH else "near_site" if near and dist <= NEAR else "off",
            "site_id": near["site_id"] if near and dist <= SITE_MATCH else "",
            "closest_site_kmer": cp[1], "closest_site_kmer_mismatches": cp[0],
            "copy_of_family": cp[2] if cp[0] <= COPY_MM else "",
            "s6_fimo60": bool((r["overlap_with_FIMO60"] or ".").strip(". ")),
            "s6_fimo40": bool((r["overlap_with_FIMO40"] or ".").strip(". ")),
            "score_51mer": round(sc51[0], 2) if sc51 else "", "score_flank": round(sc, 2), "best_kmer": kmer,
            "k_weakest_site": scorer.kmin_seq(region, th["weakest_site"]),
            "k_weakest_canonical": scorer.kmin_seq(region, th["weakest_canonical"]),
            "k_median_canonical": scorer.kmin_seq(region, th["median_canonical"]),
            "s6_n_strains": len(pos_strains), "s6_strains": ",".join(pos_strains),
            "s6_cew1_rpm": vals["CEW1"], "s6_cew1_germ_rpm": vals["CEW1_germ"], "s6_max_rpm": max(vals[k] for k in strains),
            "panel_isolates_any": len(iso_any), "panel_isolates_unique": len({isolate[s] for s in uniq}),
            "panel_new_isolates_any": len(iso_any - s6_strains),
            "panel_new_isolates_unique": len({isolate[s] for s in uniq} - s6_strains),
            "panel_s6strain_recovered": len(set(pos_strains) & iso_any),
            "panel_s6strain_recovered_unique": len(set(pos_strains) & {isolate[s] for s in uniq}),
            "panel_s6strain_extra": len((iso_any & s6_strains) - set(pos_strains)),
            "panel_isolates": ",".join(sorted(iso_any)),
            "null_any": [bool(a) for a, _ in null], "null_unique": [bool(u) for _, u in null],
        })
    nulls = [{k: r.pop(k) for k in ("null_any", "null_unique")} for r in rows]
    write(out / "s6_sites.tsv", rows)

    def shifted(idx, tier):
        """entries with a panel hit at the shifted positions, mean over SHIFTS"""
        return round(statistics.mean(sum(nulls[i][tier][j] for i in idx) for j in range(len(SHIFTS))), 1)

    # motif score and k describe the entry itself only for `off`: a near-site region includes the adjacent site's motif
    summ = []
    for cl in CLASSES + ("all",):
        for rel in ("site", "near_site", "off", "all"):
            idx = [i for i, r in enumerate(rows) if cl in ("all", r["class"]) and rel in ("all", r["site_relation"])]
            if not idx:
                continue
            g = [rows[i] for i in idx]
            summ.append({
                "class": cl, "site_relation": rel, "n": len(g),
                "s6_median_strains": statistics.median(r["s6_n_strains"] for r in g),
                "s6_51mer_exact_on_1.2": sum(r["s6_51mer_mismatches"] == 0 for r in g),
                "grs": sum(r["compartment"] == "grs" for r in g),
                "s6_fimo60": sum(r["s6_fimo60"] for r in g),
                "median_score": statistics.median(r["score_flank"] for r in g),
                "ge_weakest_site": sum(r["score_flank"] >= th["weakest_site"] for r in g),
                "max_score": max(r["score_flank"] for r in g),
                "copy_of_site_family": sum(bool(r["copy_of_family"]) for r in g),
                "k_le3": sum(r["k_weakest_site"] <= 3 for r in g),
                "median_k": statistics.median(r["k_weakest_site"] for r in g),
                "s6_strain_pairs": sum(r["s6_n_strains"] for r in g),
                "pairs_recovered_any": sum(r["panel_s6strain_recovered"] for r in g),
                "pairs_recovered_unique": sum(r["panel_s6strain_recovered_unique"] for r in g),
                "panel_hit_any": sum(r["panel_isolates_any"] > 0 for r in g),
                "panel_hit_any_shifted": shifted(idx, "null_any"),
                "panel_hit_unique": sum(r["panel_isolates_unique"] > 0 for r in g),
                "panel_hit_unique_shifted": shifted(idx, "null_unique"),
                "new_isolate_hit_unique": sum(r["panel_new_isolates_unique"] > 0 for r in g),
            })
    write(out / "class_summary.tsv", summ)

    s25 = []
    for s in sites:
        m = [r for r in rows if r["site_id"] == s["site_id"]]
        fam = [r for r in rows if r["copy_of_family"] == s["family"] and not r["site_id"]]
        s25.append({"site_id": s["site_id"], "family": s["family"], "canonical": s["canonical"],
                    "s6_entries": ",".join(f"{r['s6_name']}({r['nearest_site_bp']})" for r in m),
                    "s6_classes": ",".join(r["class"] for r in m),
                    "s6_max_strains": max((r["s6_n_strains"] for r in m), default=0),
                    "s6_cew1_germ_rpm": max((r["s6_cew1_germ_rpm"] for r in m), default=""),
                    "s6_family_copies_off_site": ",".join(r["s6_name"] for r in fam)})
    write(out / "sites25_vs_s6.tsv", s25)
    write(out / "common_to_sites.tsv", [{k: r[k] for k in ("s6_name", "contig", "pos_nxOscTipu1.2", "endseq_alternative",
                                                          "compartment", "s6_n_strains", "site_relation", "site_id", "nearest_site",
                                                          "nearest_site_bp", "copy_of_family", "closest_site_kmer",
                                                          "closest_site_kmer_mismatches", "score_flank", "k_weakest_site",
                                                          "s6_fimo60", "panel_isolates_unique", "panel_new_isolates_unique")}
                                        for r in rows if r["class"] == "common"])
    print(f"new isolates ({len(new_isolates)}): {','.join(new_isolates)}")
    for r in summ:
        print(r)


if __name__ == "__main__":
    main(*sys.argv[1:3], sys.argv[3] if len(sys.argv) > 3 else BMO / "s6_reanalysis")
