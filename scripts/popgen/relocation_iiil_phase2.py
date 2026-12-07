#!/usr/bin/env python3
"""#98 III-L phase 2 (local): Illumina probe classification, type D artefact verdicts, type A/B/C junction consensus scores.

Usage: relocation_iiil_phase2.py {arrangement|typed|consensus} OUTDIR     (uv run --with numpy; OUTDIR = relocation_tests/iiil)

arrangement  inputs/illumina_probe_counts/<isolate>.probe_counts.tsv (relocation_iiil_illumina.lsf.sh; il_fam10 `classify` counts, reads spanning
             the probe junction +-20 bp with <=2 mismatches) -> iiil_illumina_probe_counts.tsv (isolate x probe) and iiil_arrangement_by_isolate.tsv.
             Rules: a derived type (A CEZ-107, B DF5062, C DF5111, D deletion probes) is called at >=10 reads on its best probe; the CEW1 III-L.1 site
             probe is called at >=5 reads; `low_depth` = chromosome mean depth < 15x (matrix_42x12.tsv); otherwise `none_of_the_probes`.
typed        type D / degraded-motif artefact test: Illumina probe counts + ONT allele counts (inputs/ont_alleles.tsv) + the earlier site genotype
             (site_history.tsv, III-L.1 row) -> iiil_typeD_verdicts.tsv (real deletion / assembly artefact / unresolved).
consensus    inputs/cons_out/<isolate>.{pileup,junctions}.tsv (relocation_iiil_consensus.lsf.sh) -> iiil_junction_consensus.tsv, iiil_junction_consensus_sites.tsv.
"""
import csv
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from relocation_iiil import B, MATRIX, SITE_HISTORY, WEAKEST, W, Pwm, blast, read_fasta, revcomp  # noqa: E402

DERIVED_MIN, SITE_MIN, LOW_DEPTH = 10, 5, 15
SITE_IDS_TSV = f"{B}/site_ids/site_ids.tsv"
TYPE_OF = {"CEZ-107": "A", "DF5062": "B", "DF5111": "C"}
D_ISOLATES = ["CEZ-047", "CEZ-077", "CEZ-144", "CEZ-156", "CEZ-166"]
DEGRADED = ["CEZ-274", "DF5123"]


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def lineage_map():
    m = {}
    for r in tsv(SITE_HISTORY):
        m.setdefault(r["isolate"], r["lineage"])
    return m


def load_counts(out):
    d = f"{out}/inputs/illumina_probe_counts"
    counts = {}
    for f in sorted(os.listdir(d)):
        if f.endswith(".probe_counts.tsv"):
            counts[f.split(".")[0]] = {r["probe"]: int(r["n_spanning"]) for r in tsv(f"{d}/{f}")}
    return counts


def cmd_arrangement(out):
    counts = load_counts(out)
    probes = [r["probe"] for r in tsv(f"{out}/inputs/probes.tsv")]
    lin = lineage_map()
    depth = {r["strain"]: float(r["chrom_mean_depth"]) for r in tsv(MATRIX) if r["end"] == "III-L"}
    isolates = sorted(counts)
    with open(f"{out}/iiil_illumina_probe_counts.tsv", "w") as fh:
        fh.write("isolate\t" + "\t".join(probes) + "\n")
        for i in isolates:
            fh.write(i + "\t" + "\t".join(str(counts[i].get(p, 0)) for p in probes) + "\n")
    rows = []
    for i in isolates:
        c = counts[i]
        def best(prefix_iso, kind):
            ps = [p for p in probes if p.startswith(f"IIIL_{prefix_iso}_{kind}")]
            return max((c.get(p, 0) for p in ps), default=0)
        a, b, cc = best("CEZ-107", "collinear_start"), best("DF5062", "collinear_start"), best("DF5111", "collinear_start")
        dd = {d_: best(d_, "deletion") for d_ in D_ISOLATES}
        dbest = max(dd.values())
        site = c.get("IIIL_CEW1_III-L.1_site", 0)
        cont = max((c.get(p, 0) for p in probes if p.startswith("IIIL_CEW1_continuous_at_")), default=0)
        alle = {d_: c.get(f"IIIL_{d_}_site_allele", 0) for d_ in DEGRADED}
        calls = []
        if a >= DERIVED_MIN:
            calls.append("A_FAM10_tip")
        if b >= DERIVED_MIN:
            calls.append("B_X-L_mosaic")
        if cc >= DERIVED_MIN:
            calls.append("C_X-L_mosaic")
        dc = [f"D_{d_}" for d_, n in dd.items() if n >= DERIVED_MIN]
        calls += dc
        if site >= SITE_MIN:
            calls.append("CEW1_III-L.1_site")
        for d_, n in alle.items():
            if n >= DERIVED_MIN:
                calls.append(f"{d_}_degraded_allele")
        if depth.get(i, 99) < LOW_DEPTH and not calls:
            calls = ["low_depth"]
        if not calls:
            calls = ["none_of_the_probes"]
        rows.append({"isolate": i, "lineage": lin.get(i, "NA"), "chrom_mean_depth": depth.get(i, ""),
                     "A_CEZ-107_probe_max": a, "B_DF5062_probe_max": b, "C_DF5111_probe_max": cc,
                     "D_deletion_probe_max": dbest, "D_best_isolate_probe": max(dd, key=dd.get) if dbest else "",
                     "CEW1_III-L.1_site_reads": site, "CEW1_continuous_probe_max": cont,
                     "CEZ-274_allele": alle["CEZ-274"], "DF5123_allele": alle["DF5123"], "arrangement_call": ";".join(calls)})
    cols = list(rows[0])
    with open(f"{out}/iiil_arrangement_by_isolate.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    return rows


def cmd_typed(out):
    counts = load_counts(out)
    ont = {r["isolate"]: r for r in tsv(f"{out}/inputs/ont_alleles.tsv")} if os.path.exists(f"{out}/inputs/ont_alleles.tsv") else {}
    sh = {r["isolate"]: r for r in tsv(SITE_HISTORY) if r["site_id"] == "III-L.1"}
    rows = []
    for iso in D_ISOLATES + DEGRADED:
        c = counts.get(iso, {})
        probe_asm = max((n for p, n in c.items() if p.startswith(f"IIIL_{iso}_deletion") or p == f"IIIL_{iso}_site_allele"), default=0)
        cew = c.get("IIIL_CEW1_III-L.1_site", 0)
        # CEW1 allele of the deletion: reads that cross the deletion left edge with CEW1 sequence continuing into the deleted bases
        cont = [n for p, n in c.items() if p.startswith("IIIL_CEW1_continuous_at_")]
        o = ont.get(iso, {})
        o_asm, o_cew = int(o.get("n_asm", 0)), int(o.get("n_cew1", 0))
        s = sh.get(iso, {})
        refuted = bool(s.get("asm9b_refuted"))
        sg = f"{s.get('seq_call', '')}({s.get('reads_status', '')} {s.get('reads_n_mq20', '')} reads, window {s.get('window_score_1p2', '')}; asm_refuted={'yes' if refuted else 'no'})"
        illu_cew_ok, illu_asm_ok = cew >= SITE_MIN, probe_asm >= DERIVED_MIN
        ont_cew_ok, ont_asm_ok = o_cew >= 3, o_asm >= 3
        if (illu_cew_ok or ont_cew_ok) and not (probe_asm >= 3 or o_asm >= 3):
            v = "assembly_artefact"
        elif (illu_asm_ok or ont_asm_ok) and not (illu_cew_ok or ont_cew_ok):
            v = "real_deletion"
        else:
            v = "unresolved"
        rows.append({"isolate": iso, "claimed": o.get("label", ""), "illumina_assembly_allele_reads": probe_asm, "illumina_CEW1_site_reads": cew,
                     "illumina_CEW1_continuous_probe_max": max(cont, default=0),
                     "ont_reads_region": o.get("n_reads_region", ""), "ont_assembly_allele_reads": o_asm, "ont_CEW1_allele_reads": o_cew, "ont_both": o.get("n_both", ""),
                     "ont_telomeric_clip_reads": o.get("n_telomeric_clip", ""), "site_genotype_call": sg, "verdict": v,
                     "evidence_files": "iiil_illumina_probe_counts.tsv; inputs/ont_alleles.tsv; site_history/site_history.tsv (III-L.1 row)"})
    cols = list(rows[0])
    with open(f"{out}/iiil_typeD_verdicts.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    ver = {r["isolate"]: r["verdict"] for r in rows}
    ap = f"{out}/iiil_assemblies.tsv"
    arows = tsv(ap)
    ac = [c for c in arows[0] if c != "germline_check"] + ["germline_check"]
    with open(ap, "w") as fh:
        fh.write("\t".join(ac) + "\n")
        for r in arows:
            r["germline_check"] = ver.get(r["isolate"], "")
            fh.write("\t".join(r[c] for c in ac) + "\n")
    return rows


def consensus(counts_row, minDepth=3, minFrac=0.6):
    tot = sum(counts_row)
    if tot < minDepth:
        return "N", tot
    m = max(counts_row)
    return ("ACGT"[counts_row.index(m)] if m / tot >= minFrac else "N"), tot


def cmd_consensus(out):
    pwm = Pwm()
    sites = read_fasta(f"{out}/inputs/cew1_sites_pm200.fa")
    wins = read_fasta(f"{out}/inputs/junction_windows.fa")
    # motif-oriented best 33-mer of each CEW1 site (window within +-50 of the site)
    site33 = {}
    for n, sq in sites.items():
        r = pwm.best(sq.upper(), 150, 251)
        w = sq.upper()[r[2]:r[2] + W]
        site33[n.split("|")[0]] = (revcomp(w) if r[1] == "-" else w, n.split("|")[1], round(r[0], 2))
    sites_fa = f"{out}/inputs/cew1_sites_pm200.fa"
    rows, srows = [], []
    for iso in ("CEZ-107", "DF5062", "DF5111"):
        pf = f"{out}/inputs/cons_out/{iso}.pileup.tsv"
        if not os.path.exists(pf):
            continue
        pile = tsv(pf)
        wname = pile[0]["window"]
        jidx = int(re.search(r"_q(\d+)_", wname).group(1)) - 1 - max(0, int(re.search(r"_q(\d+)_", wname).group(1)) - 1 - 400)
        ref = "".join(r["ref"] for r in pile)
        jl = tsv(f"{out}/inputs/cons_out/{iso}.junctions.tsv")
        nums = jl[0]["n_reads"].split(",")
        n_all, n_across, n_healed = (int(x) for x in nums)
        def cons(cls):
            s, d = [], []
            for r in pile:
                cr = [int(r[f"{cls}_{b}"]) for b in "ACGT"]
                ch, t = consensus(cr)
                s.append(ch)
                d.append(t)
            return "".join(s), d
        cs = {k: cons(k) for k in ("across", "healed", "all")}
        # germline-configuration consensus (both halves); fall back to `all` per position where `across` has no call
        merged = "".join(a if a != "N" else (al if al != "N" and (i >= jidx or cs["across"][1][i] == 0) else "N")
                         for i, (a, al) in enumerate(zip(cs["across"][0], cs["all"][0])))
        lo, hi = jidx - 50, jidx + 50
        best = None
        for st in range(lo, hi - W + 2):
            w = merged[st:st + W]
            if "N" in w or st < 0:
                continue
            r = pwm.best(w)
            if r and (best is None or r[0] > best[0]):
                best = (r[0], r[1], st, r[3])
        ref_best = pwm.best(ref, max(0, lo), hi + 1)
        row = {"isolate": iso, "type": TYPE_OF[iso], "window": wname, "junction_idx0": jidx, "reads_all_across_healed": f"{n_all},{n_across},{n_healed}",
               "distal_assembly_bp_before_junction": jidx, "assembly_best33": ref[ref_best[2]:ref_best[2] + W] if ref_best else "",
               "assembly_score": round(ref_best[0], 2) if ref_best else "", "assembly_k": ref_best[3] if ref_best else ""}
        if best:
            st = best[2]
            w = merged[st:st + W]
            dep = [cs["across"][1][i] if cs["across"][0][i] != "N" else cs["all"][1][i] for i in range(st, st + W)]
            mw = revcomp(w) if best[1] == "-" else w
            row.update({"consensus_best33": w, "consensus_strand": best[1], "consensus_start_idx0": st, "consensus_offset_to_junction": st - jidx,
                        "consensus_score": round(best[0], 2), "consensus_k_to_28.06": best[3], "consensus_min_depth": min(dep), "consensus_median_depth": sorted(dep)[len(dep) // 2],
                        "consensus_vs_assembly_mismatches": sum(1 for x, y in zip(w, ref[st:st + W]) if x != y)})
            # same-window consensus excluding N: comparison to each CEW1 site's best 33-mer (motif orientation)
            hits = []
            for sid, (s33, fam, sc) in site33.items():
                mm = sum(1 for x, y in zip(mw, s33) if x != y)
            srows_local = []
            # BLASTN of the +-50 consensus flank against the 25 sites; per site, mismatches inside the 33-mer part of the query
            fl = merged[max(0, st - 50):st + W + 50].replace("N", "A")
            off = st - max(0, st - 50)
            bh = blast(f">c\n{fl}\n", sites_fa, ("-word_size", "7", "-evalue", "1e-3", "-max_target_seqs", "50"))
            bt = sorted({h["s"].split("|")[0]: h for h in sorted(bh, key=lambda h: h["bits"])}.values(), key=lambda h: -h["bits"])[:4]
            desc = []
            for h in bt:
                cov = mm = 0
                qp = h["qs"]
                for a_, b_ in zip(h["qseq"], h["sseq"]):
                    if a_ != "-":
                        if off < qp <= off + W:
                            cov += 1
                            mm += a_.upper() != b_.upper()
                        qp += 1
                    elif off < qp <= off + W:
                        mm += 1
                desc.append(f"{h['s'].split('|')[0]}({h['s'].split('|')[1]}) hsp {h['pid']:.1f}% over {h['len']}bp; 33-mer: {cov}/33 aligned, {mm + (W - cov)} mismatches/gaps/uncovered")
                srows.append({"isolate": iso, "type": TYPE_OF[iso], "site": h["s"].split("|")[0], "family": h["s"].split("|")[1], "site_best33_score": site33[h["s"].split("|")[0]][2],
                              "mismatches_of_33": mm + (W - cov), "identity": round(1 - (mm + (W - cov)) / W, 3)})
            row["blast_top"] = " | ".join(desc)
            row["best_site_by_33mer"] = f"{bt[0]['s'].split('|')[0]}" if bt else ""
        rows.append(row)
        with open(f"{out}/inputs/cons_out/{iso}.consensus_windows.txt", "w") as fh:
            fh.write(f"assembly  {ref[max(0, jidx - 60):jidx + 60]}\nacross    {cs['across'][0][max(0, jidx - 60):jidx + 60]}\nmerged    {merged[max(0, jidx - 60):jidx + 60]}\nhealed    {cs['healed'][0][max(0, jidx - 60):jidx + 60]}\njunction_index_in_window {min(jidx, 60)}\n")
    cols = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
    with open(f"{out}/iiil_junction_consensus.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with open(f"{out}/iiil_junction_consensus_sites.tsv", "w") as fh:
        fh.write("isolate\ttype\tsite\tfamily\tsite_best33_score\tmismatches_of_33\tidentity\n")
        for r in srows:
            fh.write("\t".join(str(r[k]) for k in ("isolate", "type", "site", "family", "site_best33_score", "mismatches_of_33", "identity")) + "\n")


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ("arrangement", "typed", "consensus", "cutprobes", "round3"):
        sys.exit(__doc__)
    {"arrangement": cmd_arrangement, "typed": cmd_typed, "consensus": cmd_consensus, "cutprobes": cmd_cutprobes, "round3": cmd_round3}[sys.argv[1]](sys.argv[2])



def cmd_cutprobes(out):
    """Round 3 inputs: cut-junction probes (distal | retained, 80 bp, junction at index 40) for A/B/C healed junctions and the CEW1 FAM03/FAM10 sites,
    inputs/probes3.{fa,tsv} (= probes.fa + cut probes) and inputs/ont_raw_targets.fa (assembly +-1000 bp around the B/C healed junction and 3 kb of
    CEW1 sequence distal of each FAM03 site, for the raw ONT scan)."""
    ref = read_fasta(f"{out}/inputs/ref_regions.fa")
    sites = read_fasta(f"{out}/inputs/cew1_sites_pm200.fa")
    wins = read_fasta(f"{out}/inputs/junction_windows.fa")
    site_end = {r["site_id"]: r["end"] for r in tsv(f"{B}/site_ids/site_ids.tsv")}
    rows = tsv(f"{out}/inputs/probes.tsv")
    fa = read_fasta(f"{out}/inputs/probes.fa")
    new = {}
    for w, sq in wins.items():
        if w.startswith("WIN_"):
            iso = w.split("_")[1]
            p = int(re.search(r"_q(\d+)_", w).group(1))
            start0 = max(0, p - 1 - 400)
            j = p - 1 - start0
            new[f"CUT_{TYPE_OF[iso]}_{iso}"] = (sq[j - 40:j + 40], f"assembly healed junction q{p} (distal 40 | retained 40)")
    for n, sq in sites.items():
        sid, fam = n.split("|")[:2]
        if fam in ("FAM03", "FAM10"):
            new[f"CUT_CEW1_{sid}"] = (sq[160:240].upper(), f"CEW1 {sid} cut position +-40 (forward strand)")
    for k, (sq, note) in new.items():
        fa[k] = sq
        rows.append({"probe": k, "kind": "cut_junction", "length": str(len(sq)), "junction_index0": "40", "isolate": "", "coordinates": "", "note": note})
    with open(f"{out}/inputs/probes3.fa", "w") as fh:
        for k, s in fa.items():
            fh.write(f">{k}\n{s}\n")
    cols = ["probe", "kind", "length", "junction_index0", "isolate", "coordinates", "note"]
    with open(f"{out}/inputs/probes3.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(r.get(c, "") for c in cols) + "\n")
    with open(f"{out}/inputs/ont_raw_targets.fa", "w") as fh:
        for w, sq in wins.items():
            if w.startswith("WIN_") and not w.startswith("WIN_CEZ"):
                p = int(re.search(r"_q(\d+)_", w).group(1))
                start0 = max(0, p - 1 - 400)
                j = p - 1 - start0
                fh.write(f">{w.replace('_pm400', '')}_jidx{min(1000, j)}\n{sq[:]}\n")
        # CEW1 distal windows: 3 kb distal of each FAM03 site (L end: lower coordinates; R end: higher), on the staged reference windows
        for r in tsv(SITE_IDS_TSV):
            if r["family"] != "FAM03":
                continue
            pos = int(r["pos_nxOscTipu1.2"])
            for wn, sq in ref.items():
                chrom, rng = wn.split(":")
                a, b = (int(x) for x in rng.split("-"))
                if chrom == r["contig"] and a <= pos - 3000 and pos + 3000 <= b:
                    off = pos - a
                    seg = sq[max(0, off - 3000):off] if site_end[r["site_id"]].endswith("L") else sq[off:off + 3000]
                    fh.write(f">DIST_{r['site_id']}\n{seg}\n")
                    break


def cmd_round3(out):
    """Round 3 tables: iiil_round3_probe_counts.tsv (strict/relaxed Illumina counts, 10 isolates), iiil_BC_intact_allele_scores.tsv (motif scores of the
    assembly chimera vs the CEW1-distal-half allele), iiil_healed_retained_halves.tsv (JU495 and others: healed Illumina reads vs B/C/FAM03 retained halves),
    iiil_ontraw_B_C.tsv (raw ONT read classes at the B/C healed junction), iiil_healed_mates.tsv (mates of healed reads at FAM03 sites)."""
    import glob
    pwm = Pwm()
    r3 = f"{out}/inputs/round3"
    res = defaultdict(dict)
    for f in sorted(glob.glob(f"{r3}/r3_out/*.counts.tsv")):
        iso = os.path.basename(f).split(".")[0]
        for r in tsv(f):
            res[r["probe"]][iso] = (r["n_spanning_strict"], r["n_spanning_relaxed"])
    isos = sorted({i for v in res.values() for i in v})
    with open(f"{out}/iiil_round3_probe_counts.tsv", "w") as fh:
        fh.write("probe\t" + "\t".join(f"{i}_strict\t{i}_relaxed" for i in isos) + "\n")
        for p, v in res.items():
            fh.write(p + "\t" + "\t".join(f"{v.get(i, ('0', '0'))[0]}\t{v.get(i, ('0', '0'))[1]}" for i in isos) + "\n")
    ref = read_fasta(f"{out}/inputs/ref_regions.fa")
    X = ref["X:1-100000"].upper()
    w = read_fasta(f"{out}/inputs/junction_windows.fa")
    Bw = [v for k, v in w.items() if k.startswith("WIN_DF5062")][0].upper()
    Cw = [v for k, v in w.items() if k.startswith("WIN_DF5111")][0].upper()
    rows = []
    for name, seq in (("CEW1_X-L.3", X[25062:25182]), ("B_assembly_chimera", Bw[340:460]), ("B_intact_allele (CEW1 X:25063-25119 + B retained half)", X[25062:25119] + Bw[401:464]),
                      ("C_assembly_chimera", Cw[340:460]), ("C_intact_allele (CEW1 X:25063-25119 + C retained half)", X[25062:25119] + Cw[400:463])):
        b = pwm.best(seq)
        rows.append((name, round(b[0], 2), b[3], b[1], seq[b[2]:b[2] + W]))
    with open(f"{out}/iiil_BC_intact_allele_scores.tsv", "w") as fh:
        fh.write("sequence\tscore\tk_to_28.06\tstrand\tbest33\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    # healed retained halves
    sp = {"I-L.3": ("I", 15131, "L"), "III-R.2": ("III", 9618094, "R"), "V-R.2": ("V", 10790669, "R"), "X-L.2": ("X", 46700, "L"), "X-L.3": ("X", 25122, "L"), "X-R.2": ("X", 11282658, "R")}
    def get(c, a0, b0):
        for n, s in ref.items():
            cc, rng = n.split(":")
            a, b = (int(x) for x in rng.split("-"))
            if cc == c and a <= a0 + 1 and b0 <= b:
                return s[a0 - (a - 1):b0 - (a - 1)].upper()
    refs = {s: (get(c, p, p + 120) if e == "L" else revcomp(get(c, p - 120, p))) for s, (c, p, e) in sp.items()}
    refs["B"], refs["C"] = Bw[401:521], Cw[400:520]
    def best(read, rf):
        o = []
        for s in range(-6, 7):
            a = read[max(0, -s):45]
            b = rf[max(0, s):max(0, s) + len(a)]
            if len(a) >= 30 and len(b) >= len(a):
                o.append(sum(x != y for x, y in zip(a, b)))
        return min(o) if o else 99
    tab = defaultdict(lambda: defaultdict(int))
    for l in open(f"{r3}/healed_retained_halves_raw.tsv"):
        iso, site, mq, seq = l.split()
        sc = {k: best(seq.upper(), v) for k, v in refs.items()}
        m = min(sc.values())
        key = "none(<=6mm)" if m > 6 else ("B_variant" if sc["B"] == m and sc["B"] < min(v for k, v in sc.items() if k != "B") else "FAM03_copies_or_C")
        tab[iso][key] += 1
    with open(f"{out}/iiil_healed_retained_halves.tsv", "w") as fh:
        fh.write("isolate\tB_variant(+1 A, CTAAG)\tFAM03_copies_or_C\tnone(<=6mm)\n")
        for iso, c in tab.items():
            fh.write(f"{iso}\t{c['B_variant']}\t{c['FAM03_copies_or_C']}\t{c['none(<=6mm)']}\n")
    with open(f"{out}/iiil_ontraw_B_C.tsv", "w") as fh:
        fh.write("isolate\tclass\tn_reads\n")
        for f in sorted(glob.glob(f"{r3}/ontraw_out/*.counts.tsv")):
            for r in tsv(f):
                fh.write(f"{r['isolate']}\t{r['class']}\t{r['n_reads']}\n")
    with open(f"{out}/iiil_healed_mates.tsv", "w") as fh:
        first = True
        for f in sorted(glob.glob(f"{r3}/mates_out/*.healed_mates.tsv")):
            for i, l in enumerate(open(f)):
                if i == 0 and not first:
                    continue
                fh.write(l)
            first = False


if __name__ == "__main__":
    main()
