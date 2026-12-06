#!/usr/bin/env python3
"""Hand-over tables for Figure 4B/4C (new end + intact source in one isolate) and Figure 6B (tree marks).

Reads only existing tables under results/UNFROZEN/popgen/break_motif_origin/ (plus the V/IV-L assembly
extracts and clip contigs already stored there); no parsimony is rerun. Writes to figure_inputs/handover/:
  fig4bc_new_end_and_source.tsv, fig4bc_strip_calls.tsv, fig6b_tree_marks.tsv
Run from the repository (worktree) root: python scripts/popgen/figure_handover/fig4bc_fig6b_handover.py
"""
import csv
import gzip
import re
from pathlib import Path

R = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = R / "figure_inputs/handover"
IL = R / "relocation_tests/il_fam10"
III = R / "relocation_tests/iiil"
SR = R / "relocation_tests/iiil_shortreads"
SH = R / "site_history"
CIS = R / "cbm_isolate_sites"

COMP = str.maketrans("ACGT", "TGCA")
FAM10_MOTIF = "ATATTTATGGTCTGGGCTTAGCCGAAACCCAAT"  # 33-mer, CEZ-107 III-L tip (iiil_junction_consensus.tsv), 35.86
FRAME_SHIFT = 16  # relocation 33-mer (V:21236-21268) starts 16 bp after the motif start of FAM10_MOTIF


def rc(s):
    return s.translate(COMP)[::-1]


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip().upper())
    if name is not None:
        yield name, "".join(buf)


def ham(a, b):
    return sum(x != y for x, y in zip(a, b))


def scan(seq, kmer, max_mm):
    """Placements of kmer (both strands, <= max_mm mismatches); (start1, end1, strand, mm); pigeonhole seeds."""
    L = len(kmer)
    n = max_mm + 1
    size = L // n
    hits = set()
    for strand, m in (("+", kmer), ("-", rc(kmer))):
        for c in range(n):
            off = c * size
            chunk = m[off:off + size]
            i = seq.find(chunk)
            while i != -1:
                st = i - off
                if 0 <= st <= len(seq) - L:
                    mm = ham(seq[st:st + L], m)
                    if mm <= max_mm:
                        hits.add((st + 1, st + L, strand, mm))
                i = seq.find(chunk, i + 1)
    return sorted(hits)


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow(["NA" if v is None or v == "" else v for v in r])


# ----------------------------------------------------------------------------------------------
# Figure 4B / 4C
# ----------------------------------------------------------------------------------------------
IL_REL = "relocation_tests/il_fam10/"
III_REL = "relocation_tests/iiil/"
SH_REL = "site_history/"
CIS_REL = "cbm_isolate_sites/"


def segment_hits(iso, motif, max_mm):
    """FAM10 motif placements in the isolate's V/IV-L assembly segments (il_fam10 extract); contig coords 1-based."""
    out = []
    for hdr, seq in fasta(IL / f"inputs/extract/{iso}.vl_segments.fa.gz"):
        parts = hdr.split("|")
        contig = "|".join(parts[1:4])
        m = re.search(r"fwd_(\d+)-(\d+)", hdr)
        lo = int(m.group(1))
        window = parts[4]
        for s, e, strand, mm in scan(seq, motif, max_mm):
            out.append((contig, lo + s, lo + e, strand, mm, window))
    return out


def site_history_row(site, iso):
    for r in tsv(SH / "site_history.tsv"):
        if r["site_id"] == site and r["isolate"] == iso:
            return r
    raise KeyError((site, iso))


def full_contig(name):
    return name if "." in name or "|" in name else f"ENA|{name}|{name}.1"


def build_fig4bc():
    il_asm = {r["isolate"]: r for r in tsv(IL / "il_arrangement_assemblies.tsv")}
    il_tsd = {r["carrier"]: r for r in tsv(IL / "il_junction_tsd.tsv")}
    il_cm = {r["isolate"]: r for r in tsv(IL / "il_source_copy_vs_move.tsv")}
    iii_asm = {r["isolate"]: r for r in tsv(III / "iiil_assemblies.tsv")}
    clusters = {}
    for r in tsv(III / "iiil_healed_clusters.tsv"):
        clusters.setdefault(r["iso"], []).append(r)
    cons = {r["isolate"]: r for r in tsv(III / "iiil_junction_consensus.tsv")}
    iii_cm = [r for r in tsv(III / "iiil_source_copy_vs_move.tsv")]
    sr = {r["isolate"]: r for r in tsv(SR / "iiil_isolate_summary.tsv")}
    rows = []

    def add(*r):
        rows.append(list(r))

    # ---------------- 4B: CEZ-047 (clip contig for the new end, assembly for the source) ----------------
    ref_v = dict(fasta(III / "inputs/cew1_sites_pm200.fa"))
    v_l4 = next(v for k, v in ref_v.items() if k.startswith("V-L.4|"))
    rel_33 = v_l4[200:233]  # relocation test 33-mer, V:21236-21268
    clip047 = next(s for _, s in fasta(CIS / "inputs/relaxed/CEZ-047/I-L.1.clip_contigs.fa"))
    h = [x for x in scan(clip047, rel_33, 4) if x[2] == "+"]
    assert len(h) == 1, h
    s_shift, e_shift, _, mm_shift = h[0]
    motif_start = s_shift - FRAME_SHIFT
    motif_end = motif_start + 32
    telo = [m for m in re.finditer(r"(?:TAAGCC){3,}", clip047[:e_shift]) if m.end() <= e_shift]
    telo_end = telo[-1].end()
    tsd047 = il_tsd["CEZ-047"]
    tally = tsv(CIS / "inputs/relaxed/CEZ-047/I-L.1.read_tally.tsv")[0]
    ends = [r for r in tsv(CIS / "inputs/relaxed/CEZ-047/I-L.1.ends.tsv") if r["pos"] == "32199"][0]
    add("4B", "CEZ-047", "I-L", "new_end_copy", "FAM10",
        "clip_contig_1 (CEZ-047 ONT clip contig of the I-L.1 end, not the germline assembly)", motif_start, motif_end, "+", "NA",
        f"Somatic end: telomere-like TAAGCC repeat runs to clip q{telo_end}, then the FAM10 retained half; the 33-mer in the CEW1 V-L.4 frame "
        f"(V:21236-21268 = CBM positions 17-33 + 16 bp) matches at clip q{s_shift}-{e_shift} ({mm_shift} mismatches), so the CBM frame starts at q{motif_start}; "
        f"only the retained half is present, CBM positions 1-17 are replaced by the telomere. ONT support: {ends['n_reads']} reads at junction I:32199 "
        f"({ends['n_mapq20']} MAPQ>=20, {ends['n_telo']} telomere-joined; retained-half mismatches {ends['ret_mm']}); healed reads at FAM10 positions 18-33 = {tally['healed_18_33']}. "
        f"Strand: CBM read with the telomere at q1 (left); '+' = same strand as CEW1 V-L.4. No motif score is tabulated for this retained half (NA). "
        f"The germline assembly does not hold this end: JASJZQ010000007 is {il_asm['CEZ-047']['I32199_state']}, class {il_asm['CEZ-047']['arrangement_class']}, no FAM10 33-mer outward of I:32199.",
        f"{CIS_REL}inputs/relaxed/CEZ-047/I-L.1.clip_contigs.fa (scan, <=4 mm); {CIS_REL}inputs/relaxed/CEZ-047/I-L.1.ends.tsv (isolate=CEZ-047, kind=junction, pos=32199); "
        f"{CIS_REL}inputs/relaxed/CEZ-047/I-L.1.read_tally.tsv; {IL_REL}il_arrangement_assemblies.tsv (isolate=CEZ-047)")
    add("4B", "CEZ-047", "I-L", "junction", "FAM10",
        "clip_contig_1", int(tsd047["right_flank_q"]), "NA", "NA", "NA",
        f"Outermost chr I block of the mosaic: I:{tsd047['right_flank_I_start']} (58 bp, {tsd047['right_flank_pident']}% identity, inside the I-L.1 block) starts at clip q{tsd047['right_flank_q']}; "
        f"read-level junction I:{tsd047['junction_read_coord_I']} = end of CEW1-mappable sequence (not the insertion junction; il_fam10 REPORT section 0). "
        f"Boundaries: {tsd047['boundaries']}; right-boundary microhomology {tsd047['right_junction_microhomology_bp']} bp; TSD untestable (one boundary). Coordinates nxOscTipu1.2 for I.",
        f"{IL_REL}il_junction_tsd.tsv (carrier=CEZ-047)")
    segs = segment_hits("CEZ-047", FAM10_MOTIF, 3)
    sh047 = site_history_row("V-L.4", "CEZ-047")
    primary = [s for s in segs if s[0].endswith("JASJZQ010000004.1") and s[4] == 0][0]
    assert f"{primary[0]}:{primary[1]}" in sh047["asm_locus"], (primary, sh047["asm_locus"])
    others = "; ".join(f"{s[0].split('|')[1]} {s[1]}-{s[2]}{s[3]} {s[4]}mm" for s in segs if s != primary)
    cm = [r for r in iii_cm if r["isolate"] == "CEZ-047" and r["source_site"] == "V-L.4"][0]
    add("4B", "CEZ-047", "V-L", "intact_source", "FAM10", primary[0], primary[1], primary[2], primary[3], sh047["asm_score_1p2"],
        f"Intact FAM10 33-mer ({primary[4]} mismatches to the CBM motif, score {sh047['asm_score_1p2']}) in V-L.4-type flank context: contig block q10727-14984 aligns CEW1 V:19140-23503 "
        f"(assembly block identity {cm['assembly_block_identity']}); V-L.2 and V-L.4 flanks are identical over +-40 bp, so this is family-level, NOT a unique donor "
        f"(V-L.2, V-L.4 and IV-L.3 copies are identical). ONT: {sh047['reads_n_mq20']} conserved MAPQ>=20 reads, {sh047['ont9b_n_span']} spanning reads, Illumina {sh047['ilmn9b_n']} reads; "
        f"family_heal intact FAM10 33-mer ONT reads {il_cm['CEZ-047']['ONT_reads_intact_FAM10_33mer_family_heal']}. Other exact placements in the V/IV-L segments (same assembly): {others}. "
        f"Strand '+' with the V-L contig orientation (tip at the contig start side of the V block).",
        f"{SH_REL}site_history.tsv (site_id=V-L.4, isolate=CEZ-047: asm_locus, asm_score_1p2, reads_n_mq20, ilmn9b_n, ont9b_n_span); {IL_REL}il_source_copy_vs_move.tsv (isolate=CEZ-047); "
        f"{IL_REL}inputs/extract/CEZ-047.vl_segments.fa.gz (motif scan, <=3 mm); {III_REL}iiil_source_copy_vs_move.tsv (CEZ-047, V-L.4)")

    # ---------------- 4B alternative: CEZ-156 (new end and source both in the germline assembly) ----------------
    a156 = il_asm["CEZ-156"]
    rel = int(a156["FAM10_33mer_hits_outward_40kb"].split("bp")[0])
    jq = int(a156["q_I32199_block_start"])
    f_start = jq - 1 - rel + 1 - FRAME_SHIFT  # 1-based start of the CBM frame
    seq156 = next(s for _, s in fasta(IL / "inputs/extract/CEZ-156.il_end.fa.gz"))
    assert ham(seq156[f_start - 1:f_start + 32], FAM10_MOTIF) <= 3, (f_start, seq156[f_start - 1:f_start + 32])
    mm156 = ham(seq156[f_start - 1:f_start + 32], FAM10_MOTIF)
    t156 = il_tsd["CEZ-156"]
    sh156 = site_history_row("V-L.4", "CEZ-156")
    segs156 = segment_hits("CEZ-156", FAM10_MOTIF, 3)
    p156 = [s for s in segs156 if s[0].endswith("JASJZI010000005.1") and s[4] == 0][0]
    o156 = "; ".join(f"{s[0].split('|')[1]} {s[1]}-{s[2]}{s[3]} {s[4]}mm" for s in segs156 if s != p156)
    add("4B_alt", "CEZ-156", "I-L", "new_end_copy", "FAM10", full_contig(a156["contig"]),
        f_start, f_start + 32, "+", "NA",
        f"Germline assembly contig {a156['contig']} (oriented +, chromosome tip at q1): FAM10 33-mer {rel} bp outward of the I:32199 block start (q{jq}), {mm156} mismatches to the CBM motif (no motif score tabulated: NA); "
        f"{il_cm['CEZ-156']['ONT_reads_intact_FAM10_33mer_family_heal']} intact FAM10 ONT reads and {il_cm['CEZ-156']['ONT_reads_telomere_joined_to_FAM10_positions_18_33_family_heal']} telomere-joined reads in the isolate (il_source_copy_vs_move). "
        f"Class {a156['arrangement_class']}. Use if the figure needs new end and source in one assembly (CEZ-047's new end exists only as a clip contig).",
        f"{IL_REL}il_arrangement_assemblies.tsv (isolate=CEZ-156: q_I32199_block_start, FAM10_33mer_hits_outward_40kb); {IL_REL}inputs/extract/CEZ-156.il_end.fa.gz; {IL_REL}il_source_copy_vs_move.tsv (isolate=CEZ-156)")
    add("4B_alt", "CEZ-156", "I-L", "junction", "FAM10", full_contig(a156["contig"]), jq, "NA", "+", "NA",
        f"I:32199 block starts at contig q{jq}; outermost chr I block I:{t156['right_flank_I_start']} ({t156['right_flank_pident']}%) at q{t156['right_flank_q']}; boundaries {t156['boundaries']}; microhomology 0 bp.",
        f"{IL_REL}il_arrangement_assemblies.tsv (isolate=CEZ-156); {IL_REL}il_junction_tsd.tsv (carrier=CEZ-156)")
    add("4B_alt", "CEZ-156", "V-L", "intact_source", "FAM10", p156[0], p156[1], p156[2], p156[3], sh156["asm_score_1p2"],
        f"Exact FAM10 33-mer in a V-L.4-type flank context (contig block aligned to V:10000-40000 window); family level, not a unique donor. ONT {sh156['reads_n_mq20']} conserved MAPQ>=20 reads, "
        f"{sh156['ont9b_n_span']} spanning, Illumina {sh156['ilmn9b_n']}. Other exact placements: {o156}.",
        f"{SH_REL}site_history.tsv (site_id=V-L.4, isolate=CEZ-156); {IL_REL}inputs/extract/CEZ-156.vl_segments.fa.gz (motif scan, <=3 mm)")

    # ---------------- 4B compact: junctions of the other carriers ----------------
    for iso in ("CEZ-138", "CEZ-263", "DF5062", "DF5103", "DF5111", "DF5123"):
        t = il_tsd[iso]
        contig = full_contig(il_asm[iso]["contig"]) if t["contig_source"] == "asm" else f"{t['contig_source']} contig (ONT; cbm_isolate_sites/inputs/relaxed/{iso}/I-L.1.clip_contigs.fa)"
        left = f"; left chr I block I:{t['left_flank_I_end']} ({t['left_flank_pident']}%) , insert {t['insert_length_bp']} bp" if t["left_flank_I_end"] else ""
        add("4B_compact", iso, "I-L", "junction", "FAM10", contig, int(t["right_flank_q"]), "NA", "NA", "NA",
            f"Read junction I:{t['junction_read_coord_I']}; outermost chr I block I:{t['right_flank_I_start']} ({t['right_flank_pident']}%) at q{t['right_flank_q']}{left}; {t['boundaries']}; microhomology {t['right_junction_microhomology_bp']} bp, TSD {t['tsd_len_bp'] or 'untestable/none'}.",
            f"{IL_REL}il_junction_tsd.tsv (carrier={iso})")

    # ---------------- 4C ----------------
    # CEZ-107
    a = iii_asm["CEZ-107"]
    c = [x for x in clusters["CEZ-107"] if x["pos"] == "104"][0]
    k = cons["CEZ-107"]
    sh107 = site_history_row("V-L.4", "CEZ-107")
    s107 = int(c["win_start"])
    add("4C", "CEZ-107", "III-L", "new_end_copy", "FAM10", a["end_contig"], s107, s107 + 32, c["strand"], c["score"],
        f"Germline contig starts with the FAM10 copy {s107 - 1} bp from the tip; healed (telomere-joined) ONT reads: {a['healed_reads']} at q{a['healed_main_junction_oriented']} ({a['healed_reads_mq20']} MAPQ>=20), break inside the CBM. "
        f"33-mer {c['motif']} = {c['fam']} (33/33 to V-L.4 and V-L.2, 3 mismatches to IV-L.3; BLAST {c['pid']}%). Illumina reads across/healed at the junction {k['reads_all_across_healed']} (all,across,healed). "
        f"Strand '+' = tip at contig start, same strand as CEW1 V-L.4.",
        f"{III_REL}iiil_healed_clusters.tsv (iso=CEZ-107, pos=104); {III_REL}iiil_assemblies.tsv (isolate=CEZ-107); {III_REL}iiil_junction_consensus.tsv (isolate=CEZ-107)")
    add("4C", "CEZ-107", "III-L", "junction", "FAM10", a["end_contig"], int(a["collinear_start_oriented"]), int(a["collinear_start_oriented"]), "+", "NA",
        f"CEW1 III collinearity resumes at contig q{a['collinear_start_oriented']} = CEW1 {a['collinear_start_CEW1']} (type A); CEW1 III:16304-16942 absent; {a['distal_content'].split(';')[0]}; "
        f"between break and collinear start 19.7 kb of non-III sequence. Coordinate III:16943 is the PAF target start; the CEW1 base is III:16,944 in 1-based terms (iiil REPORT section 8: assembly 'resumes at III:16944+') [INFERENCE: 0- vs 1-based].",
        f"{III_REL}iiil_assemblies.tsv (isolate=CEZ-107: collinear_start_oriented, collinear_start_CEW1); {III_REL}REPORT.md sections 2 and 8")
    add("4C", "CEZ-107", "V-L", "intact_source", "FAM10", "NA", "NA", "NA", "NA", sh107["reads_score_1p2"],
        f"V-L.4 called present_intact on READS only: {sh107['reads_n_mq20']} conserved MAPQ>=20 ONT reads, {sh107['ont9b_n_span']} spanning reads, {sh107['ilmn9b_n']} Illumina reads (score {sh107['reads_score_1p2']}); "
        f"no independent assembled copy: the only FAM10 placement (<=3 mm) in CEZ-107's V/IV-L segments is the III-L tip copy itself (site_history asm_locus for V-L.4 = {sh107['asm_locus']}); IV-L.3 deleted, V-L.2 no data. "
        f"Draw as read-supported intact, no assembly coordinate. Family level (V-L.2/V-L.4/IV-L.3 identical).",
        f"{SH_REL}site_history.tsv (site_id=V-L.4, isolate=CEZ-107); {III_REL}iiil_source_copy_vs_move.tsv (isolate=CEZ-107, source_site=V-L.4/V-L.2/IV-L.3); {IL_REL}inputs/extract/CEZ-107.vl_segments.fa.gz (scan)")
    # DF5062
    a = iii_asm["DF5062"]
    c = [x for x in clusters["DF5062"] if x["pos"] == "48771"][0]
    s_ = int(c["win_start"])
    add("4C", "DF5062", "III-L", "new_end_copy", "FAM03", a["end_contig"], s_, s_ + 32, c["strand"], "28.23",
        f"Healed ONT reads {a['healed_reads']} at q{a['healed_main_junction_oriented']}; type B, FAM03 X-L.2/X-L.3-type retained half. The assembly 33-mer {c['motif']} is a chimera (score {c['score']}, k={c['k']}); "
        f"score 28.23 (k=0) is the allele with the CEW1 distal half X:25063-25119 plus the B retained half, supported by 8 germline ONT reads vs 0 chimeric (REPORT section 7; 28.06 = CEW1 X-L.3). "
        f"Coordinates are the assembly window of the chimera. Strand '+'. 0 Illumina reads cross the junction (730/0/91 all/across/healed).",
        f"{III_REL}iiil_healed_clusters.tsv (iso=DF5062, pos=48771); {III_REL}iiil_BC_intact_allele_scores.tsv (B_intact_allele); {III_REL}iiil_junction_consensus.tsv (DF5062); {III_REL}REPORT.md section 7")
    add("4C", "DF5062", "III-L", "junction", "FAM03", a["end_contig"], int(a["collinear_start_oriented"]), int(a["collinear_start_oriented"]), "+", "NA",
        f"CEW1 III collinearity resumes at q{a['collinear_start_oriented']} = {a['collinear_start_CEW1']}; 2307 bp of CEW1 III absent; retained foreign block 24.0 kb (X-L-derived); ONT spanning reads 48.",
        f"{III_REL}iiil_assemblies.tsv (isolate=DF5062); {III_REL}iiil_tests.tsv (DF5062, ont_span_junction)")
    for site in ("X-L.2", "X-L.3"):
        r = site_history_row(site, "DF5062")
        cmr = [x for x in iii_cm if x["isolate"] == "DF5062" and x["source_site"] == site][0]
        add("4C", "DF5062", "X-L", "intact_source", "FAM03", "NA", "NA", "NA", "NA", r["reads2b_score_1p2"],
            f"{site} called present_intact at FAMILY level only: {r['reads2b_n']} ONT reads spanning the interval (any MAPQ, set {r['reads2b_set']}; score {r['reads2b_score_1p2']} = CEW1), 0 MAPQ>=20 reads "
            f"(reads_status {r['reads_status']}), no assembled copy (asm_n_members {r['asm_n_members']}); iiil_source_copy_vs_move state {cmr['state_in_isolate']}, ont_reads_status {cmr['ont_reads_status']}. "
            f"X-L.2/X-L.3 (tandem duplicate in CEW1) are identical, so the two rows are not separable; X-R.2 is also intact (7 spanning reads, 1 MAPQ>=20). "
            f"A Farm22 scan (not in a table) found no 33-mer within 6 mismatches of CEW1 X-L.3 anywhere in the DF5062 assembly, and the B retained half occurs only at the III-L tip: no assembly coordinate can be given.",
            f"{SH_REL}site_history.tsv (site_id={site}, isolate=DF5062); {III_REL}iiil_source_copy_vs_move.tsv (isolate=DF5062, source_site={site})")
    # DF5111
    a = iii_asm["DF5111"]
    c = [x for x in clusters["DF5111"] if x["pos"] == "6651"][0]
    s_ = int(c["win_start"])
    add("4C", "DF5111", "III-L", "new_end_copy", "FAM03-type block", a["end_contig"], s_, s_ + 32, c["strand"], c["score"],
        f"OPEN MARK: FAM03-type block, eliminated-side motif NOT recovered. Healed ONT reads {a['healed_reads']} at q{a['healed_main_junction_oriented']}; retained half FAM03 (X-L.3 type); "
        f"assembly 33-mer {c['motif']} is a chimera (score {c['score']}, k={c['k']}); with the CEW1 distal half the allele scores 28.23 but ONT is unresolved (2 chimera : 2 CEW1 : 11 both reads); "
        f"0 Illumina reads on the C cut probe; reads across/healed 322/0/7. Coordinates = chimeric assembly window.",
        f"{III_REL}iiil_healed_clusters.tsv (iso=DF5111, pos=6651); {III_REL}iiil_BC_intact_allele_scores.tsv; {III_REL}REPORT.md section 7")
    add("4C", "DF5111", "III-L", "junction", "FAM03-type block", a["end_contig"], int(a["collinear_start_oriented"]), int(a["collinear_start_oriented"]), "+", "NA",
        f"CEW1 III collinearity resumes at q{a['collinear_start_oriented']} = {a['collinear_start_CEW1']} (type C); 3062 bp of CEW1 III absent; retained block 10.4 kb (X-L and X-R blocks).",
        f"{III_REL}iiil_assemblies.tsv (isolate=DF5111)")
    add("4C", "DF5111", "X-L", "intact_source", "FAM03", "NA", "NA", "NA", "NA", "NA",
        "No source evidence: X-L.2, X-L.3, X-R.2, I-L.3, III-R.2, V-R.2 all no_data (no ONT coverage); copy-vs-move untestable. Draw no source lane.",
        f"{III_REL}iiil_source_copy_vs_move.tsv (isolate=DF5111)")
    # JU1094
    zs = [r for r in tsv(III / "iiil_zero_depth_verdicts.tsv") if r.get("isolate") == "JU1094"]
    tj = sr["JU1094"]
    add("4C", "JU1094", "III-L", "junction", "none", "III (nxOscTipu1.2; no assembly)", 16944, 16944, "NA", "-51.44",
        f"Telomere junction at III:16,944 (no CBM): 66 Illumina reads join a telomere repeat to III:16944 with 0-1 bp between CEW1 and the repeat (REPORT section 8); in the short-read slice run {tj['reads_at_16940_16948_left_telomere']} reads, {tj['n_mapq20_at_16940_16948']} MAPQ>=20 (iiil_isolate_summary). "
        f"No FAM10 half-site and no foreign sequence in the clips; best 33-mer around the junction scores -51.44 (k=11), i.e. no CBM. III:16944 is the base where CEZ-107's CEW1 block resumes (type A boundary). "
        f"CEW1's canonical III-L.1 cut is III:16303. Germline vs soma origin of the telomere is untestable with short reads.",
        f"{III_REL}REPORT.md section 8; {III_REL}iiil_zero_depth_verdicts.tsv (JU1094); {SR.relative_to(R)}/iiil_isolate_summary.tsv (isolate=JU1094)")
    hdr = ["panel", "isolate", "end", "element", "family", "contig", "start", "end_coord", "strand_to_telomere", "score", "evidence", "source"]
    write_tsv(OUT / "fig4bc_new_end_and_source.tsv", hdr, rows)
    return rows


def build_strip():
    il = tsv(IL / "il_arrangement_by_isolate.tsv")
    iii = {r["isolate"]: r for r in tsv(III / "iiil_arrangement_by_isolate.tsv")}
    pol = {r["isolate"]: r for r in tsv(III / "iiil_polarity.tsv")}
    sr = {r["isolate"]: r for r in tsv(SR / "iiil_isolate_summary.tsv")}
    rows = []
    for r in il:
        iso = r["isolate"]
        call = r["arrangement_call"]
        if call.startswith("FAM10_mosaic"):
            cls = "FAM10_mosaic"
            junction = re.search(r"I:(\d+)", call).group(1)
            n = max(int(r[k]) for k in ("mosaic_CEZ_type", "mosaic_DF5062_type", "mosaic_DF5103_type", "mosaic_DF5111_DF5123_type"))
        elif call.startswith("CEW1_continuous"):
            cls, junction, n = "CEW1_continuous", "32199", int(r["A_CEW1_continuous_I32199"])
        elif call.startswith("deletion"):
            cls, junction, n = "I-L.1_deletion_allele", "27253-32199", int(r["DEL_I27253_to_I32199"])
        else:
            cls, junction, n = ("NA_outgroup" if iso == "JU75" else "none"), "NA", 0
        i3 = iii[iso]
        c3 = i3["arrangement_call"]
        code = {"A_FAM10_tip": "A", "B_X-L_mosaic": "B", "C_X-L_mosaic": "C", "none_of_the_probes": "none", "CEW1_III-L.1_site": "none"}[c3]
        n3 = max(int(i3["A_CEZ-107_probe_max"]), int(i3["B_DF5062_probe_max"]), int(i3["C_DF5111_probe_max"]), int(i3["D_deletion_probe_max"]))
        if iso == "JU75":
            code = "NA"
        zero = pol.get(iso, {}).get("zero_depth", "NA")
        notes = []
        if c3 == "CEW1_III-L.1_site":
            notes.append(f"CEW1 III-L.1 site probe {i3['CEW1_III-L.1_site_reads']} reads (none of A/B/C)")
        if iso == "CEZ-144":
            notes.append("I-L: 30 CEZ-type + 12 deletion-allele reads; ONT 19 reads span the CEZ-type junction (il REPORT section 4)")
        if iso == "JU495":
            notes.append("III-L A: 46 reads; I-L DF5062-type 32 reads (+4 CEW1-continuous)")
        if iso == "JU1094":
            notes.append(f"III-L: none of A/B/C/D, but {sr['JU1094']['reads_at_16940_16948_left_telomere']} short-read slice reads (66 in the REPORT section 8 run) join a telomere to III:16,944")
        if iso == "JU75":
            notes.append("outgroup, not in the 43-isolate panel; probes uninformative (195 reads at I:28205 block but no I:32199 or A/B/C state)")
        if iso == "CEZ-138":
            notes.append("III-L end state missing in derived_events (no tree state); probe call none")
        if code == "none" and zero == "True":
            notes.append("zero Illumina depth at III-L.1: arrangement unassembled/unresolved, not canonical")
        rows.append([iso, r["lineage"], "outgroup" if iso == "JU75" else "panel", call, cls, junction, n, c3, code, n3,
                     i3["CEW1_III-L.1_site_reads"], zero, "; ".join(notes)])
    hdr = ["isolate", "lineage", "panel_status", "il_arrangement_call", "il_class", "il_junction_I", "il_supporting_reads",
           "iiil_arrangement_call", "iiil_probe_call", "iiil_probe_reads_max", "iiil_cew1_site_probe_reads", "iiil_zero_illumina_depth_at_III-L.1", "note"]
    write_tsv(OUT / "fig4bc_strip_calls.tsv", hdr, rows)
    return rows


# ----------------------------------------------------------------------------------------------
# Figure 6B
# ----------------------------------------------------------------------------------------------
class Node:
    def __init__(self, name):
        self.name, self.kids, self.parent = name, [], None

    def tips(self):
        return [self.name] if not self.kids else [t for k in self.kids for t in k.tips()]

    def walk(self):
        yield self
        for k in self.kids:
            yield from k.walk()


def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = []
            while True:
                kids.append(node())
                if s[pos] == ",":
                    pos += 1
                    continue
                assert s[pos] == ")"
                pos += 1
                break
            n = Node("")
            n.kids = kids
            for k in kids:
                k.parent = n
        else:
            n = Node("")
        m = re.match(r"([^:,()]*)(?::[0-9.eE+-]+)?", s[pos:])
        n.name = m.group(1)
        pos += m.end()
        return n

    return node()


def build_fig6b():
    root = parse_newick((SH / "analysis9/core.nwk").read_text())
    by_tips = {frozenset(n.tips()): n for n in root.walk()}
    by_name = {n.name: n for n in root.walk() if n.name}

    def label(tipset):
        n = by_tips[frozenset(tipset)]
        return n.name if n.name else "root"

    def mrca(tipset):
        tipset = set(tipset)
        n = by_name[next(iter(tipset))]
        while not tipset <= set(n.tips()):
            n = n.parent
        return n

    def desc(tipset):
        t = sorted(tipset)
        return f"{label(t)}[n={len(t)}" + (": " + ",".join(t) if len(t) <= 8 else "") + "]"

    summ = {(r["tree"], r["evidence"], r["site"]): r for r in tsv(SH / "analysis9/motif_tree_summary.tsv")}
    edges = {}
    for r in tsv(SH / "analysis9/motif_tree_edges.tsv"):
        edges.setdefault((r["tree"], r["evidence"], r["site"]), []).append(r)
    hist = {}
    for r in tsv(SH / "site_history.tsv"):
        hist[(r["site_id"], r["isolate"])] = r
    present_calls = {"intact_reads", "intact_ont"}

    def state(row):
        c = row["seq_call"]
        if c == "intact_ref":
            return 1
        if c == "deleted":
            return 0
        if row["copy_resolvable"] == "True" and c in present_calls:
            return 1
        return None

    rows = []
    sp_count = 0
    for site in ("IV-L.1", "IV-L.3", "V-L.1", "V-L.3"):
        sm = summ[("core", "read", site)]
        es = edges[("core", "read", site)]
        tips_ing = [t for t in root.tips() if t != "JU75"]
        st = {i: state(hist[(site, i)]) for i in tips_ing if (site, i) in hist}
        pres = sorted(i for i, v in st.items() if v == 1)
        dele = sorted(i for i, v in st.items() if v == 0)
        assert (len(pres), len(dele)) == (int(sm["present"]), int(sm["deleted"])), (site, len(pres), len(dele), sm)
        forced = [e for e in es if e["forced"] == "True"]
        tsets = [(e["direction"], set(e["descendants"].split(";"))) for e in es]
        for _, t in tsets:
            assert frozenset(t) in by_tips, (site, t)
        # robustness across the 7 trees
        per_tree = []
        for tr in ("core", "without_I", "without_II", "without_III", "without_IV", "without_V", "ingroup_midpoint"):
            s2 = summ[(tr, "read", site)]
            per_tree.append(f"{tr}:min={s2['minimum_changes']},root={s2['root_states']},edges={len(edges[(tr, 'read', site)])}")
        alt = " | ".join(f"{d}:{desc(t)}" for d, t in sorted(tsets, key=lambda x: (x[0], len(x[1]))))
        sp_count += 1
        ex = summ[("core", "expanded", site)]
        common = (f"read evidence (intact_reads/intact_ont/deleted/intact_ref): present {sm['present']} ({','.join(pres)}), deleted {sm['deleted']} ({','.join(dele)}), unresolved {sm['unresolved']}; "
                  f"expanded evidence: present {ex['present']}, deleted {ex['deleted']}, min {ex['minimum_changes']}, same edge count {len(edges[('core', 'expanded', site)])}. Trees ({'; '.join(per_tree)}).")
        if forced:
            f = forced[0]
            ft = set(f["descendants"].split(";"))
            rows.append(["site_presence", f"SP-{site}", "site_loss", site.rsplit(".", 1)[0], ";".join(sorted(ft)), "unique" if len(es) == 1 else "ambiguous",
                         "none" if len(es) == 1 else alt, "yes", "Forced loss: present at root in every optimal reconstruction (root_states=1, forced_edges=1). " + common,
                         "site_history/analysis9/motif_tree_summary.tsv (tree=core, evidence=read, site=%s); motif_tree_edges.tsv (same keys, forced=True); derived_events_by_arrangement.tsv (end=IV-L, state=IV-L.1 deletion (DF5123))" % site])
        else:
            gains = sorted((t for d, t in tsets if d == "gain"), key=len)
            losses = sorted((t for d, t in tsets if d == "loss"), key=len)
            bt = " | ".join(x for x in (
                ("gain:" + ";".join(sorted(gains[0]))) if gains else "",
                ("loss:" + ";".join(sorted(losses[0]))) if losses else "") if x)
            rows.append(["site_presence", f"SP-{site}", "site_state_change_unpolarised", site.rsplit(".", 1)[0], bt, "ambiguous", alt, "no",
                         f"One state change at an unresolved position and direction (min {sm['minimum_changes']}, root_states={sm['root_states']}): either a gain (root absent) on one of the nested edges leading to the present isolate(s) "
                         f"or a loss (root present) on one of the nested edges leading to the deleted isolates. branch_tips = the smallest candidate edge of each direction; all candidates (every edge changing in at least one optimal reconstruction) are in alternatives. " + common,
                         "site_history/analysis9/motif_tree_summary.tsv (tree=core, evidence=read, site=%s); motif_tree_edges.tsv (same keys)" % site])
    # ---- derived ends ----
    arr = tsv(SH / "derived_events/derived_events_by_arrangement.tsv")
    states = {}
    for r in tsv(SH / "derived_events/derived_events_states_by_isolate.tsv"):
        states.setdefault(r["end"], {})[r["isolate"]] = r["state"]
    de = []
    for r in arr:
        if r["class"] == "ancestral":
            continue
        clades = re.findall(r"\{([^}]*)\}", r["origin_clades"])
        assert len(clades) == int(r["min_origins"]), r
        for cl in clades:
            de.append((r, set(cl.split(","))))
    assert len(de) == 24, len(de)
    notes_cross = {("IV-L", "DF5123"): "Same tip edge as SP-IV-L.1 (forced loss); the two reconstructions overlap, they are not additive.",
                   ("V-L", "CEZ-061"): "CEZ-061 tip is the smallest loss candidate of SP-V-L.1 (nested chain), the derived-end analysis fixes root=canonical so the tip placement is unique there; overlaps SP-V-L.1, not additive."}
    idn = {}
    for r, cl in de:
        end = r["end"]
        stt = states[end]
        known = {i for i, s in stt.items() if s != "missing"}
        m = mrca(cl)
        mono = set(m.tips()) == cl
        # equivalent edges: every node whose known tips equal the carriers
        eq = [n for n in root.walk() if n.parent is not None and (set(n.tips()) & known) == cl and set(n.tips()) != {"JU75"}]
        eq = [n for n in eq if "JU75" not in n.tips()]
        key = r["state"]
        idn[key] = idn.get(key, 0) + 1
        eid = f"DE-{end}-{re.sub(r'[^A-Za-z0-9]+', '', key)[:24]}-{idn[key]}"
        lineages = r["lineages"]
        note = notes_cross.get((end, next(iter(cl))), "") if len(cl) == 1 else ""
        cls = r["class"]
        pol = "assumed"
        if key == "IV-L.1 deletion (DF5123)":
            pol = "yes"
        if mono and len(eq) == 1:
            branch = ";".join(sorted(m.tips()))
            placement, alts = "unique", "none"
            extra = f"Stem edge of {label(m.tips())} ({len(m.tips())} tip(s)); all other tips with data are in the other state."
        elif mono:
            branch = ";".join(sorted(m.tips()))
            placement = "ambiguous"
            alts = " | ".join(desc(n.tips()) for n in eq)
            extra = "Equivalent edges differ only by tips with missing data."
        else:
            # carriers not monophyletic: table solution = gain at the MRCA plus reversal(s)
            branch = ";".join(sorted(m.tips()))
            placement = "ambiguous"
            back = [n for n in root.walk() if n.parent is not None and set(n.tips()) < set(m.tips()) and not (set(n.tips()) & cl)]
            top_back = [n for n in back if not any(set(n.tips()) < set(o.tips()) for o in back)]
            alts = (f"(a) table solution: gain on {desc(m.tips())} + reversal (loss) on " + " & ".join(desc(n.tips()) for n in top_back) +
                    "; (b) independent gains on " + " & ".join(desc([c]) for c in sorted(cl)) + " (no reversal; same number of changes)")
            extra = (f"Carriers {sorted(cl)} are not a clade; MRCA {label(m.tips())} also holds non-carriers. reversals_in_min_solution={r['reversals_in_min_solution']}, origins_if_no_reversal={r['origins_if_no_reversal']} for the whole arrangement.")
        lin_txt = f"lineage {lineages}; " if len(clades_of(r)) == 1 else ""
        rows.append(["derived_end", eid, cls, end, branch, placement, alts, pol,
                     f"{key}; carriers {','.join(sorted(cl))}. {extra} Polarity: root fixed to canonical, JU75 has no call for this end (derived_events REPORT); direction is assumed, not outgroup-inferred. {note}".strip(),
                     f"site_history/derived_events/derived_events_by_arrangement.tsv (end={end}, state={key}, origin_clades); derived_events_states_by_isolate.tsv; analysis9/core.nwk"])
    # ---- shared flank haplotype annotation (not an event; kept out of the 4 / 24 counts) ----
    div = tsv(IL / "il_divergence.tsv")
    cez = {"CEZ-047", "CEZ-138", "CEZ-156", "CEZ-263"}
    sh = [float(x["identity_pct"]) for x in div if x["comparison"] == "carriers_sharing_J32199" and x["a"] in cez and x["b"] in cez]
    nc = [float(x["identity_pct"]) for x in div if x["comparison"] == "carrier_vs_noncarrier" and x["a"] in cez]
    assert len(sh) == 6 and min(sh) == 99.90 and max(sh) == 99.99, sh
    arr1 = [(r, cl) for r, cl in de if r["state"] == "FAM10 arr.1 (I:32,199)"]
    for n_, (r, cl) in enumerate(c_ for c_ in arr1 if c_[1] & cez):
        m = mrca(cl)
        carriers = sorted(cl)
        rows.append(["shared_flank_haplotype", f"HAP-I32199-{n_ + 1}", "annotation_not_event", "I-L", ";".join(sorted(m.tips())), "unique", "none", "NA",
                     f"CEZ carriers of the I:32,199 arrangement on this branch: {','.join(carriers)}. Flank I:28900-44318 (il_divergence.tsv, comparison=carriers_sharing_J32199) is {min(sh):.2f}-{max(sh):.2f}% identical "
                     f"among the four assembled CEZ carriers (CEZ-047, -138, -156, -263; 6 pairs) vs {min(nc):.2f}-{max(nc):.2f}% to CEZ/DF5110 non-carriers; CEZ-144 has no assembly (probe-called: 30 Illumina, 19 ONT reads), "
                     f"so it is on the tree branch but not in the identity range. DF5111/DF5123 are a separate arrangement (96.48-97.60% to the CEZ carriers). "
                     f"The haplotype sits on two branches of the core-SNP tree: one flank haplotype, two tree branches (the flank is a local haplotype, the tree is genome-wide).",
                     "relocation_tests/il_fam10/il_divergence.tsv (comparison=carriers_sharing_J32199, a,b in CEZ-047/-138/-156/-263); derived_events_by_arrangement.tsv (end=I-L, FAM10 arr.1 origin_clades); analysis9/core.nwk"])
    for r in rows:
        r[8] = r[8].replace("two", "two")
    return rows


def clades_of(r):
    return re.findall(r"\{([^}]*)\}", r["origin_clades"])


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    build_fig4bc()
    build_strip()
    rows = build_fig6b()
    hdr = ["reconstruction", "event_id", "class", "end", "branch_tips", "placement", "alternatives", "polarised", "note", "source"]
    write_tsv(OUT / "fig6b_tree_marks.tsv", hdr, rows)
    from collections import Counter
    print(Counter(r[0] for r in rows))
    print(Counter((r[0], r[2]) for r in rows))
