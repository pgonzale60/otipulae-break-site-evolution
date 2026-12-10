"""Unit and synthetic end-to-end tests for scripts/popgen/reconstruct_prototype_cbms.py."""

from __future__ import annotations

import gzip
import json
import sys
import types
from collections import defaultdict
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
POPGEN_DIR = REPO_ROOT / "scripts" / "popgen"
if str(POPGEN_DIR) not in sys.path:
    sys.path.insert(0, str(POPGEN_DIR))

from diagnose_insdc_ends import ALL_ENDS, CHROMS, load_fasta, load_targets  # noqa: E402
from reconstruct_prototype_cbms import (  # noqa: E402
    CBM_RECONSTRUCTION_COLUMNS,
    GERMLINE_ASSEMBLY_SUMMARY_COLUMNS,
    PHASE1_END_DIAG_COLUMNS,
    TELO_TRACTS_COLUMNS,
    _apply_sr_polish_with_unfrozen_junction,
    _is_foldback_extension,
    _is_somatic_core_chimera,
    _rank_candidate_clip,
    _recruit_illumina_reads,
    _run_regime_b_for_end,
    _trim_at_distal_telo,
    assign_cbm_grade,
    best_pwm_score_near_break,
    build_501bp_break_window,
    build_prototype_targets,
    classify_sanitize_end,
    cluster_reads_by_jaccard,
    compute_cbm_interval_illumina_metrics,
    extend_germline_grs,
    extract_germline_ont_pool,
    extract_oriented_clip_from_anchor,
    finalize_cbms,
    generate_synth_cew1,
    has_cbm_candidate_in_window,
    has_sequencing_adapter,
    is_chimeric_ont_clip,
    is_collinear_span_across_break,
    load_meme_log_odds,
    parse_fimo_hits,
    parse_sa_tag,
    pysam_pileup_polish,
    reconstruct_ends,
    revcomp,
    sanitize_assembly,
    select_best_fimo_hit,
    stitch_distal_tail,
    telomere_5mer_frac,
    verify_ends,
    write_fasta,
)


def _deterministic_dna(length: int, seed: int = 1) -> str:
    bases = "ACGT"
    out = []
    x = seed
    for _ in range(length):
        x = (1103515245 * x + 12345) & 0x7FFFFFFF
        out.append(bases[(x >> 16) & 3])
    return "".join(out)


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    rows: list[dict[str, str]] = []
    with open(path, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return header, rows


def test_list_prototype_targets_real_registry() -> None:
    registry = REPO_ROOT / "registry" / "taxa" / "Oscheius_tipulae.json"
    rows = build_prototype_targets(registry)
    assert len(rows) == 5
    assert [r["target_id"] for r in rows] == [
        "CEW1",
        "CEW1_SYNTH_TRIM",
        "DF5062",
        "CEZ-274",
        "CEZ-119",
    ]
    assert [r["idx"] for r in rows] == ["1", "2", "3", "4", "5"]
    # CEW1_SYNTH_TRIM reuses CEW1 reads/meta
    assert rows[1]["isolate_id"] == "CEW1"
    assert rows[1]["preexisting_ont_bam"] == rows[0]["preexisting_ont_bam"]
    assert rows[1]["illumina_accession"] == rows[0]["illumina_accession"]
    # DF5062 uses primary PRJNA974388 SRR24686397 (never SRR21641108)
    assert rows[2]["illumina_accession"] == "SRR24686397"
    assert rows[3]["isolate_id"] == "CEZ-274"
    assert rows[4]["isolate_id"] == "CEZ-119"



def test_cohort_targets_include_only_biological_isolates_in_phase1_order() -> None:
    registry = REPO_ROOT / "registry" / "taxa" / "Oscheius_tipulae.json"
    rows = build_prototype_targets(registry, cohort=True)
    phase1 = load_targets(registry)
    assert [(int(row["idx"]), row["target_id"], row["assembly_id"]) for row in rows] == [
        (target.idx, target.isolate_id, target.assembly_id) for target in phase1
    ]
    assert all(row["target_id"] == row["isolate_id"] for row in rows)
    assert next(row["illumina_accession"] for row in rows if row["target_id"] == "CEZ-138") == "SRR24686406"


def test_make_synth_cew1_and_roundtrip_sanitize(tmp_path: Path) -> None:
    # Build synthetic 6-chromosome CEW1 genome with 65 kb retained + L/R GRS ends
    cew1_seqs: dict[str, str] = {}
    retained_by_chr: dict[str, str] = {}
    bed_lines: list[str] = []
    for idx, chrom in enumerate(CHROMS):
        l_grs_len = 2000 + idx * 100
        r_grs_len = 2500 + idx * 100
        ret_len = 350_000
        l_grs = _deterministic_dna(l_grs_len, seed=100 + idx)
        # Pad retained boundaries with non-telomeric CC/GG so no hexamer straddles the exact cut
        ret = "CCCCCC" + _deterministic_dna(ret_len - 12, seed=200 + idx) + "GGGGGG"
        r_grs = _deterministic_dna(r_grs_len, seed=300 + idx)
        full = l_grs + ret + r_grs
        cew1_seqs[chrom] = full
        retained_by_chr[chrom] = ret
        bed_lines.append(f"{chrom}\t{l_grs_len}\t{l_grs_len + 1}\t{chrom}-L\n")
        bed_lines.append(f"{chrom}\t{l_grs_len + ret_len}\t{l_grs_len + ret_len + 1}\t{chrom}-R\n")

    cew1_fa = tmp_path / "cew1.fa"
    breaks_bed = tmp_path / "breaks.bed.gz"
    write_fasta(cew1_fa, cew1_seqs)
    with gzip.open(breaks_bed, "wt", encoding="utf-8") as fh:
        fh.writelines(bed_lines)

    synth_fa = tmp_path / "synth.fa"
    diag_tsv = tmp_path / "synth.end_diagnosis.tsv"
    tracts_tsv = tmp_path / "synth.telomere_tracts.tsv"
    generate_synth_cew1(cew1_fa, breaks_bed, synth_fa, diag_tsv, tracts_tsv)

    diag_hdr, diag_rows = _read_tsv(diag_tsv)
    tracts_hdr, tracts_rows = _read_tsv(tracts_tsv)
    assert tuple(diag_hdr) == PHASE1_END_DIAG_COLUMNS
    assert tuple(tracts_hdr) == TELO_TRACTS_COLUMNS
    assert len(diag_rows) == 12
    assert len(tracts_rows) >= 14  # 6 somatic telos + 4*2 palindromic foldbacks

    by_end = {r["end_label"]: r for r in diag_rows}
    for e in ("I-L", "II-R", "III-L", "IV-L", "V-L", "X-R"):
        assert by_end[e]["diagnosis_class"] == "SOMATIC_TELO_IN_ASM"
        assert int(by_end[e]["terminal_telo_len_bp"]) == 1000
    for e in ("I-R", "II-L", "V-R", "X-L"):
        assert by_end[e]["diagnosis_class"] == "INTERNAL_TELO_ARTIFACT"
        assert by_end[e]["internal_telo_subtype"] == "PALINDROMIC_FOLDBACK"
    for e in ("III-R", "IV-R"):
        assert by_end[e]["diagnosis_class"] == "SOMATIC_BREAK_NO_TELO"
        assert int(by_end[e]["terminal_telo_len_bp"]) == 0

    # Sanitize synth CEW1 and assert exact base-for-base recovery of all 6 retained chromosomes!
    san_fa = tmp_path / "sanitized.fa"
    plan_json = tmp_path / "trim_plan.json"
    plan = sanitize_assembly(synth_fa, diag_tsv, tracts_tsv, san_fa, plan_json)
    san_seqs = load_fasta(san_fa)
    for chrom in CHROMS:
        assert san_seqs[chrom] == retained_by_chr[chrom]

    assert plan["ends"]["I-L"]["regime"] == "TRIM_SOMATIC_TELO"
    assert plan["ends"]["I-L"]["trim_d"] == 1000
    assert plan["ends"]["I-R"]["regime"] == "TRIM_FOLDBACK"
    assert plan["ends"]["I-R"]["trim_d"] == 26_000
    assert plan["ends"]["II-L"]["regime"] == "TRIM_FOLDBACK"
    assert plan["ends"]["II-L"]["trim_d"] == 26_000
    assert plan["ends"]["III-R"]["regime"] == "CLEAN_TIP"
    assert plan["ends"]["III-R"]["trim_d"] == 0


def test_sanitize_start_end_residual_hex_and_real_phase1_cases(tmp_path: Path) -> None:
    # 1. Test residual hexamer <=12 bp inward on START and END, and >12 bp NOT extended
    body = _deterministic_dna(40_000, seed=77)
    # START: 500 bp GCCTAA + 4 bp TTTT + 18 bp GCCTAA (within <=12 bp inward -> trimmed +22 bp!)
    # END: 18 bp TTAGGC + 15 bp non-telo + 500 bp TTAGGC (>12 bp inward -> NOT trimmed past 500 bp!)
    ctg_seq = ("GCCTAA" * 83 + "GC") + "TTTT" + ("GCCTAA" * 3) + body + ("TTAGGC" * 3) + ("A" * 15) + ("TTAGGC" * 83 + "TTAG")
    untouched = _deterministic_dna(20_000, seed=88)

    fa_p = tmp_path / "asm.fa"
    write_fasta(fa_p, {"ctg1": ctg_seq, "ctg2": untouched})

    diag_p = tmp_path / "diag.tsv"
    tracts_p = tmp_path / "tracts.tsv"
    with open(diag_p, "wt", encoding="utf-8") as fh:
        fh.write("\t".join(PHASE1_END_DIAG_COLUMNS) + "\n")
        for idx, (elbl, tip, tlen) in enumerate([("I-L", "START", 500), ("I-R", "END", 500)]):
            row = {c: "0" for c in PHASE1_END_DIAG_COLUMNS}
            row.update(
                {
                    "isolate_id": "T1",
                    "assembly_id": "T1_ASM",
                    "chrom": "I",
                    "side": elbl.split("-")[1],
                    "end_label": elbl,
                    "diagnosis_class": "SOMATIC_TELO_IN_ASM",
                    "contig": "ctg1",
                    "contig_len": str(len(ctg_seq)),
                    "distal_tip": tip,
                    "has_terminal_telo": "True",
                    "terminal_telo_len_bp": str(tlen),
                    "internal_telo_subtype": "-",
                    "break_d": "-1",
                    "break_source": "-",
                }
            )
            fh.write("\t".join(row[c] for c in PHASE1_END_DIAG_COLUMNS) + "\n")
    with open(tracts_p, "wt", encoding="utf-8") as fh:
        fh.write("\t".join(TELO_TRACTS_COLUMNS) + "\n")

    san_p = tmp_path / "san.fa"
    plan_p = tmp_path / "plan.json"
    plan = sanitize_assembly(fa_p, diag_p, tracts_p, san_p, plan_p)
    assert plan["ends"]["I-L"]["trim_d"] == 522
    assert plan["ends"]["I-R"]["trim_d"] == 500
    san_seqs = load_fasta(san_p)
    assert san_seqs["ctg2"] == untouched
    assert san_seqs["ctg1"] == ctg_seq[522 : len(ctg_seq) - 500]

    # 2. Verify real Phase 1 classification logic against CEZ-274 & DF5062 edge cases
    raw_dir = Path("/Users/pgonzale60/Documents/research/PDE_origin/results/UNFROZEN/popgen/insdc_end_diagnosis/run_20261119T034205Z/raw")
    if raw_dir.is_dir():
        _, cez274_diag = _read_tsv(raw_dir / "CEZ-274_GCA_037178915.1.end_diagnosis.tsv")
        _, cez274_tr = _read_tsv(raw_dir / "CEZ-274_GCA_037178915.1.telomere_tracts.tsv")
        by_ctg_tr: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for tr in cez274_tr:
            by_ctg_tr[tr["contig"]].append(
                {
                    "start": int(tr["start"]),
                    "end": int(tr["end"]),
                    "strand": tr["strand"],
                    "tract_len": int(tr["tract_len"]),
                    "matched_bp": int(tr["matched_bp"]),
                    "density": float(tr["density"]),
                }
            )
        c274 = {d["end_label"]: d for d in cez274_diag}
        iv_l = classify_sanitize_end(c274["IV-L"], "A" * int(c274["IV-L"]["contig_len"]), by_ctg_tr[c274["IV-L"]["contig"]])
        assert iv_l["regime"] == "ALREADY_IN_ASM"
        assert iv_l["trim_d"] == 30123
        assert iv_l["updated_break_d"] == 22688

        iv_r = classify_sanitize_end(c274["IV-R"], "A" * int(c274["IV-R"]["contig_len"]), by_ctg_tr[c274["IV-R"]["contig"]])
        assert iv_r["regime"] == "ALREADY_IN_ASM"
        assert iv_r["trim_d"] == 0

        for fb_end in ("II-R", "III-R", "V-L"):
            r_fb = classify_sanitize_end(c274[fb_end], "A" * int(c274[fb_end]["contig_len"]), by_ctg_tr[c274[fb_end]["contig"]])
            assert r_fb["regime"] == "TRIM_FOLDBACK"

        _, df_diag = _read_tsv(raw_dir / "DF5062_GCA_037178875.1.end_diagnosis.tsv")
        _, df_tr = _read_tsv(raw_dir / "DF5062_GCA_037178875.1.telomere_tracts.tsv")
        df_by_ctg: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for tr in df_tr:
            df_by_ctg[tr["contig"]].append(
                {
                    "start": int(tr["start"]),
                    "end": int(tr["end"]),
                    "strand": tr["strand"],
                    "tract_len": int(tr["tract_len"]),
                    "matched_bp": int(tr["matched_bp"]),
                    "density": float(tr["density"]),
                }
            )
        df_map = {d["end_label"]: d for d in df_diag}
        iii_l = classify_sanitize_end(df_map["III-L"], "A" * int(df_map["III-L"]["contig_len"]), df_by_ctg[df_map["III-L"]["contig"]])
        assert iii_l["regime"] == "ALREADY_IN_ASM"
        assert iii_l["trim_d"] == 0
        assert iii_l["updated_break_d"] == 10250
        v_r = classify_sanitize_end(df_map["V-R"], "A" * int(df_map["V-R"]["contig_len"]), df_by_ctg[df_map["V-R"]["contig"]])
        assert v_r["regime"] == "ALREADY_IN_ASM"
        assert v_r["trim_d"] == 0


def test_anti_chimera_filters_and_jaccard_clustering() -> None:
    flank_2kb = _deterministic_dna(2000, seed=11)
    true_grs = _deterministic_dna(1200, seed=22) + ("TTAGGC" * 15)
    contig_lens = {"ctg1": 1_000_000, "ctg2": 1_000_000}

    # 0. Clean germline clip passes
    rej, reason = is_chimeric_ont_clip(true_grs, flank_2kb, "ctg1", 1_000_000, "END", "+", [], contig_lens)
    assert not rej and reason == "OK"

    # 1. Telomere-ligated chimera (proximal 24+ bp tract, either strand)
    telo_chim_pos = ("TTAGGC" * 5) + _deterministic_dna(500, seed=33)
    rej, reason = is_chimeric_ont_clip(telo_chim_pos, flank_2kb, "ctg1", 1_000_000, "END", "+", [], contig_lens)
    assert rej and reason == "PROXIMAL_TELO_TRACT"

    # Scattered hexamer density >= 0.35 in proximal 120 bp (e.g., 8 * 6 = 48 bp = 0.40)
    telo_dense = (("GCCTAA" + "AAAA") * 8) + _deterministic_dna(500, seed=44)
    rej, reason = is_chimeric_ont_clip(telo_dense, flank_2kb, "ctg1", 1_000_000, "END", "+", [], contig_lens)
    assert rej and reason in ("PROXIMAL_TELO_TRACT", "PROXIMAL_TELO_DENSITY")

    # 2a. SA opposite-strand foldback on same contig within 100 kb of tip
    sa_fb = parse_sa_tag("ctg1,950000,-,1500M,60,0;")
    rej, reason = is_chimeric_ont_clip(true_grs, flank_2kb, "ctg1", 1_000_000, "END", "+", sa_fb, contig_lens)
    assert rej and reason == "SA_SAME_CONTIG_OPP_STRAND_FOLDBACK"

    # 2b. K-mer palindromic foldback (>=30% 15-mers match revcomp of adjacent 2 kb flank)
    pal_clip = revcomp(flank_2kb[-500:]) + _deterministic_dna(200, seed=55)
    rej, reason = is_chimeric_ont_clip(pal_clip, flank_2kb, "ctg1", 1_000_000, "END", "+", [], contig_lens)
    assert rej and reason == "KMER_PALINDROMIC_FOLDBACK"

    # 3. SA deep-core chimera: rejected only if <=3 SA records, MAPQ>=40, ref_alen>=2000;
    # high-copy duplicons (sa >= 4) survive
    sa_core = parse_sa_tag("ctg2,400000,+,2200M,60,0;")
    rej, reason = is_chimeric_ont_clip(true_grs, flank_2kb, "ctg1", 1_000_000, "END", "+", sa_core, contig_lens)
    assert rej and reason == "SA_DEEP_CORE_CHIMERA"

    sa_duplicon = parse_sa_tag(
        "ctg2,400000,+,2200M,60,0;ctg2,410000,+,2200M,60,0;ctg2,420000,+,2200M,60,0;ctg2,430000,+,2200M,60,0;"
    )
    rej_dup, _ = is_chimeric_ont_clip(true_grs, flank_2kb, "ctg1", 1_000_000, "END", "+", sa_duplicon, contig_lens)
    assert not rej_dup

    # Jaccard clustering: 3 true reads + 1 unrelated chimera -> keeps 3, rejects 1
    r1 = true_grs
    r2 = true_grs[:450] + "A" + true_grs[451:]
    r3 = true_grs[:200] + "C" + true_grs[201:]
    outlier = _deterministic_dna(800, seed=999)
    kept, rej_idx = cluster_reads_by_jaccard([r1, outlier, r2, r3], min_jaccard=0.08)
    assert set(kept) == {0, 2, 3}
    assert rej_idx == [1]

    # Fix 6A: All singletons -> keeps 1 best candidate (preferring Illumina 15-mer match)
    s1 = _deterministic_dna(600, seed=101)
    s2 = _deterministic_dna(600, seed=202)
    s3 = _deterministic_dna(600, seed=303)
    kept_s, rej_s = cluster_reads_by_jaccard([s1, s2, s3], min_jaccard=0.08, ill_clips_oriented=[s2[:150]])
    assert kept_s == [1] and set(rej_s) == {0, 2}


def test_501bp_window_centering_npad_fimo_and_grading(tmp_path: Path) -> None:
    # START tip with short 100 bp GRS (<250 bp -> right N-padded!)
    # Forward contig: [100 bp GRS] + [500 bp retained]
    # Note: in retained->GRS orientation, revcomp(100 bp GRS) is on right (pos 251..350), N-padded 351..501!
    grs_start = _deterministic_dna(100, seed=12)
    ret_start = _deterministic_dna(500, seed=34)
    ctg_start = grs_start + ret_start
    win_start = build_501bp_break_window(ctg_start, "START", break_d=100)
    assert len(win_start) == 501
    assert win_start[:250] == revcomp(ret_start[:250])
    assert win_start[250:350] == revcomp(grs_start)
    assert win_start[350:] == "N" * 151

    # END tip with full >=251 bp GRS
    ret_end = _deterministic_dna(500, seed=56)
    grs_end = _deterministic_dna(400, seed=78)
    ctg_end = ret_end + grs_end
    win_end = build_501bp_break_window(ctg_end, "END", break_d=400)
    assert len(win_end) == 501
    assert win_end[:250] == ret_end[-250:]
    assert win_end[250:] == grs_end[:251]

    # FIMO hit selection: prefer hit within +-100 bp of 251 over stronger hit outside 100 bp
    fimo_p = tmp_path / "fimo.tsv"
    fimo_p.write_text(
        "motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\tmatched_sequence\n"
        "M1\tMEME-1\tT__I-L\t20\t48\t+\t28.0\t1e-12\t\tTTTAGGTTTTGGCTTAGCCCGAACCCAAA\n"
        "M1\tMEME-1\tT__I-L\t237\t265\t+\t20.0\t1e-09\t\tTTGTGGCTTAGGCCAAGCCGGAGCCCAAA\n"
        "M1\tMEME-1\tT__I-R\t30\t58\t-\t19.0\t2e-08\t1e-05\tTTTAGGTTTTGGCTTAGCCCGAACCCAAA\n",
        encoding="utf-8",
    )
    hits = parse_fimo_hits(fimo_p)
    best_il, out_il = select_best_fimo_hit(hits["T__I-L"])
    assert best_il is not None and not out_il and best_il["start"] == 237
    best_ir, out_ir = select_best_fimo_hit(hits["T__I-R"])
    assert best_ir is not None and out_ir and best_ir["start"] == 30

    # Grading checks (Fix 2 calibrated criteria)
    gold_row = {
        "cbm_found": True,
        "verified_break_d": 5000,
        "trapped_telo_near_break_bp": 0,
        "ver_ont_telo_clips": 6,
        "ver_ill_telo_clips": 6,
        "ver_ont_spanning": 10,
        "ver_ill_spanning": 15,
        "cbm_ill_min_depth": 20,
        "cbm_ill_max_alt_frac": 0.0,
        "cbm_offset_bp": 0,
        "cbm_score": 24.5,
        "cbm_pvalue": "1.2e-11",
        "verified_break_source": "TELO_CLIP+COV_DROP",
        "distal_germline_telo_bp": 500,
        "notes": "-",
    }
    assert assign_cbm_grade(gold_row) == "PASS_GOLD"
    # Partial GRS (distal_germline_telo_bp=0) with strong support still earns PASS_GOLD
    assert assign_cbm_grade(dict(gold_row, distal_germline_telo_bp=0)) == "PASS_GOLD"

    # PASS_SILVER: valid CBM but TELO_CLIP_ONLY or score in [10, 15) or offset in (50, 100]
    assert assign_cbm_grade(dict(gold_row, verified_break_source="TELO_CLIP_ONLY")) == "PASS_SILVER"
    assert assign_cbm_grade(dict(gold_row, cbm_score=12.0, cbm_pvalue="5e-5")) == "PASS_SILVER"
    assert assign_cbm_grade(dict(gold_row, cbm_offset_bp=75)) == "PASS_SILVER"

    # NEEDS_INSPECTION: negative/low score, high p-value, OUTSIDE_100BP, low clips, low spanning, high alt_frac
    assert assign_cbm_grade(dict(gold_row, trapped_telo_near_break_bp=48)) == "NEEDS_INSPECTION"
    assert assign_cbm_grade(dict(gold_row, cbm_found=False)) == "NEEDS_INSPECTION"
    assert assign_cbm_grade(dict(gold_row, cbm_score=-2.5)) == "NEEDS_INSPECTION"
    assert assign_cbm_grade(dict(gold_row, cbm_pvalue="5e-4")) == "NEEDS_INSPECTION"
    assert assign_cbm_grade(dict(gold_row, notes="OUTSIDE_100BP")) == "NEEDS_INSPECTION"
    assert assign_cbm_grade(dict(gold_row, ver_ont_telo_clips=2, ver_ill_telo_clips=1)) == "NEEDS_INSPECTION"
    assert assign_cbm_grade(dict(gold_row, cbm_ill_max_alt_frac=0.40)) == "NEEDS_INSPECTION"


def test_end_to_end_reconstruct_verify_finalize_with_mock_pysam(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """End-to-end START + END reconstruction, verification, and finalization with mock pysam & abpoa."""
    # Ground-truth chromosome: 4000 bp L-GRS + 30 kb retained + 4000 bp R-GRS
    # Real CBM embedded straddling both somatic breaks!
    cbm_core = "TTTTTTTAGGTTTGGGCTCGGCCGCAGCCAAAA"  # 33 bp canonical SFE (chrI-L_ref) matching DEFAULT_MEME_PATH
    l_telo = "GCCTAA" * 60
    r_telo = "TTAGGC" * 60
    l_grs_body = _deterministic_dna(3000, seed=401)
    r_grs_body = _deterministic_dna(3000, seed=402)
    ret_body = _deterministic_dna(30_000, seed=403)

    # Plant CBM straddling the break in retained->GRS orientation
    true_chr = (
        l_telo
        + l_grs_body
        + revcomp(cbm_core)
        + ret_body
        + cbm_core
        + r_grs_body
        + r_telo
    )
    l_grs_len = len(l_telo) + len(l_grs_body) + 15
    r_grs_len = 14 + len(r_grs_body) + len(r_telo)
    # Build sanitized contig = trimmed at exact breaks (0 somatic telo)
    san_chr = true_chr[l_grs_len : len(true_chr) - r_grs_len]

    san_fa = tmp_path / "san.fa"
    write_fasta(san_fa, {"I": san_chr})
    assert has_cbm_candidate_in_window(true_chr[l_grs_len - 250 : l_grs_len + 250])

    # Build trim_plan.json with I-L (START, CLEAN_TIP) and I-R (END, TRIM_SOMATIC_TELO) + rest UNASSIGNED
    ends_plan: dict[str, Any] = {}
    for elbl in ALL_ENDS:
        chrom, side = elbl.split("-")
        if elbl in ("I-L", "I-R"):
            ends_plan[elbl] = {
                "end_label": elbl,
                "chrom": "I",
                "side": side,
                "contig": "I",
                "distal_tip": "START" if side == "L" else "END",
                "orig_contig_len": len(san_chr) + 1000,
                "sanitized_contig_len": len(san_chr),
                "orig_diag_class": "SOMATIC_TELO_IN_ASM",
                "regime": "TRIM_SOMATIC_TELO" if side == "R" else "CLEAN_TIP",
                "trim_d": 1000 if side == "R" else 0,
                "foldback_max_d": 0,
                "large_int_telo_max_d": 0,
                "orig_break_d": -1,
                "updated_break_d": -1,
                "break_source": "-",
                "ont_telo_peak_d": 0,
                "ont_telo_peak_reads": 10,
                "ill_telo_peak_d": -1,
                "ill_telo_peak_reads": 0,
                "terminal_telo_len_bp": 1000 if side == "R" else 0,
                "cew1_break_grs_bp": l_grs_len if side == "L" else r_grs_len,
            }
        else:
            ends_plan[elbl] = {
                "end_label": elbl,
                "chrom": chrom,
                "side": side,
                "contig": "-",
                "distal_tip": "-",
                "orig_contig_len": 0,
                "sanitized_contig_len": 0,
                "orig_diag_class": "UNASSIGNED_OR_BROKEN",
                "regime": "UNASSIGNED",
                "trim_d": 0,
                "foldback_max_d": 0,
                "large_int_telo_max_d": 0,
                "orig_break_d": -1,
                "updated_break_d": -1,
                "break_source": "-",
                "ont_telo_peak_d": -1,
                "ont_telo_peak_reads": 0,
                "ill_telo_peak_d": -1,
                "ill_telo_peak_reads": 0,
                "terminal_telo_len_bp": 0,
                "cew1_break_grs_bp": -1,
            }
    plan_p = tmp_path / "trim_plan.json"
    plan_p.write_text(json.dumps({"isolate_id": "CEW1", "assembly_id": "SYNTH", "ends": ends_plan}), encoding="utf-8")

    # Build lightweight mock pysam module + mock abpoa/minimap2/samtools
    class _FakeRead:
        def __init__(
            self,
            qname: str,
            rs: int,
            re_pos: int,
            qseq: str,
            ct: list[tuple[int, int]],
            mq: int = 60,
            rev: bool = False,
            sa: str = "",
            unmapped: bool = False,
            proper: bool = True,
            mate_unmapped: bool = False,
        ) -> None:
            self.query_name = qname
            self.reference_start = rs
            self.reference_end = re_pos
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = mq
            self.is_reverse = rev
            self.is_unmapped = unmapped
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = proper
            self.mate_is_unmapped = mate_unmapped
            self._sa = sa

        def has_tag(self, k: str) -> bool:
            return k == "SA" and bool(self._sa)

        def get_tag(self, k: str) -> str:
            return self._sa

    san_ont_reads: list[_FakeRead] = []
    # Somatic TELO_CLIP reads at START & END of san_chr
    for i in range(6):
        san_ont_reads.append(_FakeRead(f"somaL_{i}", 0, 1000, ("GCCTAA" * 8) + san_chr[:1000], [(4, 48), (0, 1000)]))
        san_ont_reads.append(
            _FakeRead(f"somaR_{i}", len(san_chr) - 1000, len(san_chr), san_chr[-1000:] + ("TTAGGC" * 8), [(0, 1000), (4, 48)])
        )
    # 4 germline ONT reads at START and 4 at END (plus 1 telo-ligated chimera each!)
    l_grs_fwd = true_chr[:l_grs_len]
    r_grs_fwd = true_chr[len(true_chr) - r_grs_len :]
    for i in range(4):
        san_ont_reads.append(_FakeRead(f"germL_{i}", 0, 1000, l_grs_fwd + san_chr[:1000], [(4, len(l_grs_fwd)), (0, 1000)]))
        san_ont_reads.append(
            _FakeRead(f"germR_{i}", len(san_chr) - 1000, len(san_chr), san_chr[-1000:] + r_grs_fwd, [(0, 1000), (4, len(r_grs_fwd))])
        )
    san_ont_reads.append(
        _FakeRead("chimL", 0, 1000, _deterministic_dna(400, 91) + ("GCCTAA" * 6) + san_chr[:1000], [(4, 436), (0, 1000)])
    )
    san_ont_reads.append(
        _FakeRead("chimR", len(san_chr) - 1000, len(san_chr), san_chr[-1000:] + ("TTAGGC" * 6) + _deterministic_dna(400, 92), [(0, 1000), (4, 436)])
    )

    ver_ont_reads: list[_FakeRead] = []
    # Reads on true_chr (verified_genome): somatic TELO_CLIP at break + germline spanning reads + core reads for median depth
    for i in range(6):
        ver_ont_reads.append(
            _FakeRead(f"vsomaL_{i}", l_grs_len, l_grs_len + 1500, ("GCCTAA" * 8) + true_chr[l_grs_len : l_grs_len + 1500], [(4, 48), (0, 1500)])
        )
        ver_ont_reads.append(
            _FakeRead(f"vsomaR_{i}", len(true_chr) - r_grs_len - 1500, len(true_chr) - r_grs_len, true_chr[len(true_chr) - r_grs_len - 1500 : len(true_chr) - r_grs_len] + ("TTAGGC" * 8), [(0, 1500), (4, 48)])
        )
        ver_ont_reads.append(
            _FakeRead(f"vgermL_{i}", l_grs_len - 500, l_grs_len + 500, true_chr[l_grs_len - 500 : l_grs_len + 500], [(0, 1000)])
        )
        ver_ont_reads.append(
            _FakeRead(f"vgermR_{i}", len(true_chr) - r_grs_len - 500, len(true_chr) - r_grs_len + 500, true_chr[len(true_chr) - r_grs_len - 500 : len(true_chr) - r_grs_len + 500], [(0, 1000)])
        )
    # Uniform somatic depth across core of true_chr
    for pos in range(l_grs_len, len(true_chr) - r_grs_len, 500):
        for k in range(10):
            ver_ont_reads.append(_FakeRead(f"core_{pos}_{k}", pos, min(len(true_chr), pos + 500), "A" * 500, [(0, 500)]))

    ver_ill_reads: list[_FakeRead] = []
    for i in range(8):
        ver_ill_reads.append(
            _FakeRead(f"isomaL_{i}", l_grs_len, l_grs_len + 100, ("GCCTAA" * 4) + true_chr[l_grs_len : l_grs_len + 100], [(4, 24), (0, 100)])
        )
        ver_ill_reads.append(
            _FakeRead(f"isomaR_{i}", len(true_chr) - r_grs_len - 100, len(true_chr) - r_grs_len, true_chr[len(true_chr) - r_grs_len - 100 : len(true_chr) - r_grs_len] + ("TTAGGC" * 4), [(0, 100), (4, 24)])
        )
        ver_ill_reads.append(
            _FakeRead(f"igermL_{i}", l_grs_len - 40, l_grs_len + 40, true_chr[l_grs_len - 40 : l_grs_len + 40], [(0, 80)])
        )
        ver_ill_reads.append(
            _FakeRead(f"igermR_{i}", len(true_chr) - r_grs_len - 40, len(true_chr) - r_grs_len + 40, true_chr[len(true_chr) - r_grs_len - 40 : len(true_chr) - r_grs_len + 40], [(0, 80)])
        )
    for pos in range(l_grs_len + 100, len(true_chr) - r_grs_len - 100, 100):
        seq_slice = true_chr[pos : pos + 100]
        for k in range(10):
            ver_ill_reads.append(_FakeRead(f"icore_{pos}_{k}", pos, pos + len(seq_slice), seq_slice, [(0, len(seq_slice))]))

    san_ont_bam = tmp_path / "san.ont.bam"
    ver_ont_bam = tmp_path / "ver.ont.bam"
    ver_ill_bam = tmp_path / "ver.ill.bam"
    for p in (san_ont_bam, ver_ont_bam, ver_ill_bam):
        p.write_text("bam", encoding="utf-8")

    class _FakePileupRead:
        def __init__(self, aln: _FakeRead, qpos: int) -> None:
            self.alignment = aln
            self.is_del = False
            self.is_refskip = False
            self.query_position = qpos
            self.indel = 0

    class _FakePileupCol:
        def __init__(self, ref_pos: int, pileups: list[_FakePileupRead]) -> None:
            self.reference_pos = ref_pos
            self.pileups = pileups

    class _FakeAlignmentFile:
        def __init__(self, path: str, mode: str) -> None:
            self.path = str(path)
            if "san.ont" in self.path:
                self._reads = san_ont_reads
                self.references = ("I",)
                self.lengths = (len(san_chr),)
            elif "ver.ill" in self.path:
                self._reads = ver_ill_reads
                self.references = ("I",)
                self.lengths = (len(true_chr),)
            else:
                self._reads = ver_ont_reads
                self.references = ("I",)
                self.lengths = (len(true_chr),)

        def __enter__(self) -> "_FakeAlignmentFile":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, contig: str, start: int = 0, stop: int | None = None):
            if contig not in self.references:
                return []
            hi = stop if stop is not None else self.lengths[0]
            return [r for r in self._reads if r.reference_end > start and r.reference_start < hi]

        def pileup(self, contig: str, start: int = 0, stop: int = 0, **kwargs: Any):
            cols = []
            for p in range(start, stop):
                prs = []
                for r in self._reads:
                    if r.reference_start <= p < r.reference_end and r.cigartuples == [(0, r.reference_end - r.reference_start)]:
                        prs.append(_FakePileupRead(r, p - r.reference_start))
                if prs:
                    cols.append(_FakePileupCol(p, prs))
            return cols

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _FakeAlignmentFile  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)

    import reconstruct_prototype_cbms as rpc

    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))

    ver_genome_p = tmp_path / "verified_genome.fa"
    recon_meta_p = tmp_path / "recon_meta.json"
    meta = reconstruct_ends(
        sanitized_fasta=san_fa,
        trim_plan_path=plan_p,
        ont_bam=san_ont_bam,
        illumina_bam=None,
        out_verified_genome=ver_genome_p,
        out_recon_meta=recon_meta_p,
        work_dir=tmp_path / "recon_work",
        polish_ont_only=True,
    )
    assert meta["ends"]["I-L"]["recon_tier"] == "TIER1_ABPOA_ONT_ILL"
    assert meta["ends"]["I-L"]["n_germ_ont_raw"] == 5
    assert meta["ends"]["I-L"]["n_germ_ont_kept"] == 4
    assert meta["ends"]["I-L"]["n_germ_ont_rejected"] == 1
    assert meta["ends"]["I-R"]["recon_tier"] == "TIER1_ABPOA_ONT_ILL"
    assert meta["ends"]["I-R"]["n_germ_ont_kept"] == 4

    ver_seqs = load_fasta(ver_genome_p)
    assert ver_seqs["I"] == true_chr

    # Stitch check directly on >2500 bp guide clip
    core = true_chr[-r_grs_len : -r_grs_len + 2500]
    stitched = stitch_distal_tail(core, r_grs_fwd)
    assert stitched == r_grs_fwd

    # Run verify-ends
    out_dir = tmp_path / "out"
    prof = verify_ends(
        verified_genome=ver_genome_p,
        recon_meta_path=recon_meta_p,
        ont_bam=ver_ont_bam,
        illumina_bam=ver_ill_bam,
        replicate_illumina_bam=None,
        out_dir=out_dir,
        target_id="TEST_SYNTH",
    )
    assert prof["ends"]["I-L"]["verified_break_d"] == l_grs_len
    assert prof["ends"]["I-R"]["verified_break_d"] == r_grs_len
    assert prof["ends"]["I-L"]["ver_ont_spanning"] == 6
    assert prof["ends"]["I-L"]["ver_ill_spanning"] == 8
    assert prof["ends"]["I-L"]["distal_germline_telo_bp"] == len(l_telo)
    assert prof["ends"]["I-R"]["distal_germline_telo_bp"] == len(r_telo)
    assert prof["ends"]["I-L"]["replicate_ill_telo_clips"] == -1
    assert prof["ends"]["I-L"]["replicate_cbm_max_alt_frac"] == "NA"

    win_seqs = load_fasta(out_dir / "TEST_SYNTH.break_windows_501bp.fa")
    assert len(win_seqs) == 12
    assert len(win_seqs["TEST_SYNTH__I-L"]) == 501
    assert cbm_core in win_seqs["TEST_SYNTH__I-L"]
    assert cbm_core in win_seqs["TEST_SYNTH__I-R"]

    # Create FIMO output matching the planted CBM on I-L and I-R
    pos_l = win_seqs["TEST_SYNTH__I-L"].index(cbm_core) + 1
    pos_r = win_seqs["TEST_SYNTH__I-R"].index(cbm_core) + 1
    fimo_p = out_dir / "TEST_SYNTH.fimo.tsv"
    fimo_p.write_text(
        "motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\tmatched_sequence\n"
        f"M1\tMEME-1\tTEST_SYNTH__I-L\t{pos_l}\t{pos_l + 28}\t+\t24.5\t1.2e-11\t\t{cbm_core}\n"
        f"M1\tMEME-1\tTEST_SYNTH__I-R\t{pos_r}\t{pos_r + 28}\t+\t24.5\t1.2e-11\t\t{cbm_core}\n",
        encoding="utf-8",
    )

    rows = finalize_cbms(
        target_id="TEST_SYNTH",
        out_dir=out_dir,
        fimo_tsv=fimo_p,
        illumina_bam=ver_ill_bam,
        replicate_illumina_bam=None,
        verified_genome=ver_genome_p,
    )
    assert len(rows) == 12
    tsv_hdr, tsv_rows = _read_tsv(out_dir / "TEST_SYNTH.cbm_reconstruction.tsv")
    assert tuple(tsv_hdr) == CBM_RECONSTRUCTION_COLUMNS
    assert len(tsv_rows) == 12
    by_end = {r["end_label"]: r for r in tsv_rows}
    assert by_end["I-L"]["grade"] == "PASS_GOLD"
    assert by_end["I-R"]["grade"] == "PASS_GOLD"
    assert by_end["I-L"]["cbm_seq"] == cbm_core
    assert by_end["I-L"]["cbm_ill_min_depth"] == "8"
    assert by_end["I-L"]["cbm_ill_max_alt_frac"] == "0.0"
    assert by_end["II-L"]["cbm_found"] == "False"
    assert by_end["II-L"]["cbm_offset_bp"] == "NA"
    assert by_end["II-L"]["cbm_strand_vs_grs"] == "-"
    assert by_end["II-L"]["cbm_start_501"] == "0"
    assert by_end["II-L"]["grade"] == "NEEDS_INSPECTION"


def test_extract_oriented_clip_with_offset_anchor() -> None:
    # START: anchor_d = 100, read aligned 100..700 (600bp), clip 300bp left
    clip = _deterministic_dna(300, seed=55)
    aligned = _deterministic_dna(600, seed=56)
    ex = extract_oriented_clip_from_anchor(
        query_seq=clip + aligned,
        cigartuples=[(4, 300), (0, 600)],
        ref_start=100,
        ref_end=700,
        contig_len=10_000,
        distal_tip="START",
        anchor_d=100,
    )
    assert ex is not None
    assert ex[0] == 100 and ex[1] == revcomp(clip)

    # Read stopped 20 bp inward (ref_start=120, clip=320): should slice off 20 bp at anchor_d=100
    ex2 = extract_oriented_clip_from_anchor(
        query_seq=clip + _deterministic_dna(20, seed=57) + aligned,
        cigartuples=[(4, 320), (0, 600)],
        ref_start=120,
        ref_end=720,
        contig_len=10_000,
        distal_tip="START",
        anchor_d=100,
    )
    assert ex2 is not None
    assert ex2[0] == 120 and ex2[1] == revcomp(clip)


def test_verified_profiles_schema_two_pass_recovered_discordance_and_already_fallback(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Cover Two-Pass Somatic-Flank, RECOVERED_IN_TRIMMED_ASM, TWO_READ_DISCORDANCE, and ALREADY_IN_ASM fallback."""
    import reconstruct_prototype_cbms as rpc

    cbm_core = "TTGTGGCTTAGGCCAAGCCGGAGCCCAAA"
    body_1 = _deterministic_dna(15_000, seed=701)
    soma_flank = _deterministic_dna(600, seed=702)
    germ_grs = cbm_core + _deterministic_dna(800, seed=703) + ("TTAGGC" * 12)
    inward_art = _deterministic_dna(500, seed=704)

    # Contig A (I-R): TRUNCATED_BEFORE_BREAK -> Two-Pass Somatic-Flank (L_soma ~ 600)
    # Contig B (II-R): inward TELO_CLIP peak at 500 bp with spanning + valid CBM -> RECOVERED_IN_TRIMMED_ASM
    # Contig C (III-R): 2 discordant ONT reads -> TIER2_LOW_ONT_ILL + TWO_READ_DISCORDANCE
    # Contig D (IV-R): ALREADY_IN_ASM with 0 spanning and NO CBM -> repaired by Regime B (CHIMERIC_ASM_REPAIRED_BY_REGIME_B)
    ctg_a = body_1
    ctg_b = body_1[:-15] + cbm_core + inward_art[14:]
    ctg_c = _deterministic_dna(15_000, seed=705)
    ctg_d = _deterministic_dna(14_000, seed=706) + _deterministic_dna(2000, seed=707)

    san_fa = tmp_path / "san.fa"
    write_fasta(san_fa, {"A": ctg_a, "B": ctg_b, "C": ctg_c, "D": ctg_d})

    ends_plan: dict[str, Any] = {}
    for elbl in ALL_ENDS:
        chrom, side = elbl.split("-")
        ends_plan[elbl] = {
            "end_label": elbl,
            "chrom": chrom,
            "side": side,
            "contig": "-",
            "distal_tip": "-",
            "orig_contig_len": 0,
            "sanitized_contig_len": 0,
            "orig_diag_class": "UNASSIGNED_OR_BROKEN",
            "regime": "UNASSIGNED",
            "trim_d": 0,
            "foldback_max_d": 0,
            "large_int_telo_max_d": 0,
            "orig_break_d": -1,
            "updated_break_d": -1,
            "break_source": "-",
            "ont_telo_peak_d": -1,
            "ont_telo_peak_reads": 0,
            "ill_telo_peak_d": -1,
            "ill_telo_peak_reads": 0,
            "terminal_telo_len_bp": 0,
            "cew1_break_grs_bp": -1,
        }
    ends_plan["I-R"].update({"contig": "A", "distal_tip": "END", "orig_contig_len": len(ctg_a), "sanitized_contig_len": len(ctg_a), "orig_diag_class": "TRUNCATED_BEFORE_BREAK", "regime": "CLEAN_TIP"})
    ends_plan["II-R"].update({"contig": "B", "distal_tip": "END", "orig_contig_len": len(ctg_b), "sanitized_contig_len": len(ctg_b), "orig_diag_class": "INTERNAL_TELO_ARTIFACT", "regime": "TRIM_FOLDBACK"})
    ends_plan["III-R"].update({"contig": "C", "distal_tip": "END", "orig_contig_len": len(ctg_c), "sanitized_contig_len": len(ctg_c), "orig_diag_class": "SOMATIC_BREAK_NO_TELO", "regime": "CLEAN_TIP"})
    ends_plan["IV-R"].update({"contig": "D", "distal_tip": "END", "orig_contig_len": len(ctg_d), "sanitized_contig_len": len(ctg_d), "orig_diag_class": "GRS_PARTIAL_IN_ASM", "regime": "ALREADY_IN_ASM", "orig_break_d": 2000, "updated_break_d": 2000})

    plan_p = tmp_path / "plan.json"
    plan_p.write_text(json.dumps({"isolate_id": "T", "assembly_id": "T_ASM", "ends": ends_plan}), encoding="utf-8")

    class _MockRead:
        def __init__(self, qname: str, rs: int, re_pos: int, qseq: str, ct: list[tuple[int, int]]) -> None:
            self.query_name = qname
            self.reference_start = rs
            self.reference_end = re_pos
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60
            self.is_reverse = False
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = True
            self.mate_is_unmapped = False

        def has_tag(self, k: str) -> bool:
            return False

        def get_tag(self, k: str) -> str:
            return ""

    reads_by_ctg: dict[str, list[_MockRead]] = {
        "A": [
            _MockRead(f"a_s{i}", len(ctg_a) - 1000, len(ctg_a), ctg_a[-1000:] + soma_flank + ("TTAGGC" * 10), [(0, 1000), (4, len(soma_flank) + 60)])
            for i in range(4)
        ] + [
            _MockRead(f"a_g{i}", len(ctg_a) - 1000, len(ctg_a), ctg_a[-1000:] + soma_flank + germ_grs, [(0, 1000), (4, len(soma_flank) + len(germ_grs))])
            for i in range(3)
        ],
        "B": [
            _MockRead(f"b_s{i}", len(ctg_b) - 1500, len(ctg_b) - 500, ctg_b[-1500:-500] + ("TTAGGC" * 8), [(0, 1000), (4, 48)])
            for i in range(4)
        ] + [
            _MockRead(f"b_g{i}", len(ctg_b) - 1000, len(ctg_b), ctg_b[-1000:], [(0, 1000)])
            for i in range(2)
        ],
        "C": [
            _MockRead("c_1", len(ctg_c) - 1000, len(ctg_c), ctg_c[-1000:] + _deterministic_dna(1200, seed=801) + ("TTAGGC" * 15), [(0, 1000), (4, 1290)]),
            _MockRead("c_2", len(ctg_c) - 1000, len(ctg_c), ctg_c[-1000:] + _deterministic_dna(700, seed=802), [(0, 1000), (4, 700)]),
        ],
        "D": [
            _MockRead(f"d_g{i}", len(ctg_d) - 3000, len(ctg_d) - 2000, ctg_d[-3000:-2000] + germ_grs, [(0, 1000), (4, len(germ_grs))])
            for i in range(3)
        ],
    }

    class _MockSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("A", "B", "C", "D")
            self.lengths = (len(ctg_a), len(ctg_b), len(ctg_c), len(ctg_d))

        def __enter__(self) -> "_MockSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, ctg: str, start: int = 0, stop: int | None = None):
            return [r for r in reads_by_ctg.get(ctg, []) if r.reference_end > start and (stop is None or r.reference_start < stop)]

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _MockSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))

    bam_p = tmp_path / "ont.bam"
    bam_p.write_text("bam", encoding="utf-8")
    ver_fa = tmp_path / "ver.fa"
    meta_p = tmp_path / "meta.json"
    meta = reconstruct_ends(san_fa, plan_p, bam_p, None, ver_fa, meta_p, tmp_path / "w", polish_ont_only=True)

    assert "TWO_PASS_SOMATIC_FLANK" in meta["ends"]["I-R"]["notes"]
    assert meta["ends"]["I-R"]["recon_tier"] == "TIER1_ABPOA_ONT_ILL"
    assert meta["ends"]["II-R"]["recon_tier"] == "RECOVERED_IN_TRIMMED_ASM"
    assert meta["ends"]["III-R"]["recon_tier"] == "TIER2_LOW_ONT_ILL"
    assert "TWO_READ_DISCORDANCE" in meta["ends"]["III-R"]["notes"]
    assert "CHIMERIC_ASM_REPAIRED_BY_REGIME_B" in meta["ends"]["IV-R"]["notes"]

    # Also verify verified_profiles.json.gz schema keys via verify_ends
    out_dir = tmp_path / "vout"
    prof = verify_ends(ver_fa, meta_p, bam_p, None, None, out_dir, "T_TARGET")
    for top_k in ("target_id", "isolate_id", "assembly_id", "genome_median_ont_depth", "genome_median_ill_depth", "bin_bp", "ends"):
        assert top_k in prof
    for end_k in ("contig_len", "window_bp", "ont_rel_bins", "ill_rel_bins", "telo_tracts_in_window", "ont_telo_peaks", "ill_telo_peaks"):
        assert end_k in prof["ends"]["I-R"]
    for col in CBM_RECONSTRUCTION_COLUMNS:
        assert col in prof["ends"]["I-R"]


def test_v2_fixes_1_to_6_unit_coverage(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Focused unit tests covering Fixes 1-6 (v2 surgical improvements)."""
    import reconstruct_prototype_cbms as rpc

    # Fix 3: collinear span across break
    assert is_collinear_span_across_break([(0, 400)], ref_start=0, bpos=200, flank_bp=100)
    assert is_collinear_span_across_break([(0, 150), (1, 10), (0, 250)], ref_start=0, bpos=200, flank_bp=100)
    assert not is_collinear_span_across_break([(0, 150), (2, 25), (0, 250)], ref_start=0, bpos=200, flank_bp=100)
    assert not is_collinear_span_across_break(
        [(0, 140), (1, 18), (0, 20), (2, 18), (0, 220)], ref_start=0, bpos=200, flank_bp=100
    )
    assert not is_collinear_span_across_break([(0, 250)], ref_start=0, bpos=200, flank_bp=100)

    # Fix 3: load_meme_log_odds (bits scale) & best_pwm_score_near_break
    from sfe_motif import DEFAULT_SFE_MOTIF, SFE_FUNCTIONAL_SCORE, read_meme_width

    log_odds = load_meme_log_odds(DEFAULT_SFE_MOTIF)
    assert log_odds is not None and len(log_odds) == read_meme_width(DEFAULT_SFE_MOTIF)
    cbm_core = "TTTTTTTAGGTTTGGGCTCGGCCGCAGCCAAAA"
    pad = (501 - len(cbm_core)) // 2
    w501 = ("A" * pad) + cbm_core + ("C" * (501 - pad - len(cbm_core)))
    assert best_pwm_score_near_break(w501, log_odds, max_offset=50) >= SFE_FUNCTIONAL_SCORE
    assert best_pwm_score_near_break("A" * 501, log_odds, max_offset=50) < 12.0

    # Fix 4: telomere_5mer_frac & noisy ONT telomere rejection
    noisy_telo = "TTAGATTAGGTTTAGGCTTAGATTAGGCTTAGGTTTAGGCTTAGATTAGGTTTAGGCTTAGATTAGG" * 4
    assert telomere_5mer_frac(noisy_telo) >= 0.40
    flank_2kb = _deterministic_dna(2000, seed=901)
    rej_5m, reason_5m = is_chimeric_ont_clip(noisy_telo + _deterministic_dna(400, 902), flank_2kb, "c", 100_000, "END", "+", [], {"c": 100_000})
    assert rej_5m and "PROXIMAL_TELO" in reason_5m

    # Short real GRS (<=500 bp non-telomeric + distal telomere) survives prox200 check (Fix A)
    short_grs = _deterministic_dna(270, seed=903) + (noisy_telo * 3)
    rej_short, _ = is_chimeric_ont_clip(short_grs, flank_2kb, "c", 100_000, "END", "+", [], {"c": 100_000})
    assert not rej_short

    # Fix 5: adapter detection & _recruit_illumina_reads filtering
    assert has_sequencing_adapter("GGGGAGATCGGAAGAGCACAC")
    assert has_sequencing_adapter("ttttCTGTCTCTTATACACATCT")
    assert not has_sequencing_adapter(_deterministic_dna(100, seed=904))

    scan_mock = {
        "ill_raw_reads": [
            {
                "qname": "ad_read",
                "rs": 9900,
                "re": 9950,
                "d0": 50,
                "d1": 100,
                "is_reverse": False,
                "is_proper_pair": True,
                "mate_is_unmapped": False,
                "cigartuples": [(0, 50), (4, 30)],
                "qseq": ("A" * 50) + "AGATCGGAAGAGCACACGTCTGAACTCCAG",
            },
            {
                "qname": "soma_telo_read",
                "rs": 9900,
                "re": 9980,
                "d0": 20,
                "d1": 100,
                "is_reverse": False,
                "is_proper_pair": True,
                "mate_is_unmapped": False,
                "cigartuples": [(0, 80), (4, 24)],
                "qseq": ("C" * 80) + ("TTAGGC" * 4),
            },
            {
                "qname": "clean_germ",
                "rs": 9900,
                "re": 10000,
                "d0": 0,
                "d1": 100,
                "is_reverse": False,
                "is_proper_pair": True,
                "mate_is_unmapped": False,
                "cigartuples": [(0, 100), (4, 40)],
                "qseq": ("G" * 100) + _deterministic_dna(40, seed=905),
            },
        ],
        "ill_unmapped_by_qname": {},
    }
    ic, im, loc = _recruit_illumina_reads(scan_mock, contig_len=10_000, distal_tip="END", anchor_d=0)
    assert [qn for qn, _ in ic] == ["clean_germ"]
    assert [qn for qn, _ in loc] == ["clean_germ"]

    # Fix 5: unfrozen 30 bp junction splice helper
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("T" * 30, "G" * len(grs)))
    sf, gf, extra = _apply_sr_polish_with_unfrozen_junction("A" * 1000, "C" * 100, [("r", "A")], tmp_path, "u1", "")
    assert sf == "" and extra == 30 and gf == ("T" * 30) + ("G" * 100)
    sf2, gf2, extra2 = _apply_sr_polish_with_unfrozen_junction("A" * 1000, "C" * 100, [("r", "A")], tmp_path, "u2", "A" * 80)
    assert extra2 == 0 and sf2 == ("A" * 50) + ("T" * 30) and gf2 == "G" * 100

    # Fix 1: clean Illumina pileup metrics (excludes adapter, telo_clip, MAPQ<10, <=3bp clip-end, depth<3 -> NA)
    ctg_ref = "A" * 500
    class _PRead:
        def __init__(self, qname: str, qseq: str, ct: list[tuple[int, int]], mq: int = 60, rs: int = 200, re_pos: int = 300) -> None:
            self.query_name = qname
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = mq
            self.reference_start = rs
            self.reference_end = re_pos
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False

    class _PColEntry:
        def __init__(self, aln: _PRead, qpos: int) -> None:
            self.alignment = aln
            self.is_del = False
            self.is_refskip = False
            self.query_position = qpos

    class _PCol:
        def __init__(self, p: int, entries: list[_PColEntry]) -> None:
            self.reference_pos = p
            self.pileups = entries

    # Break at d=250 (pos=250 on END of len 500). CBM window [237..265] -> 0-based [236..265)
    clean_r = _PRead("clean1", "A" * 100, [(0, 100)], mq=60)
    clean_r2 = _PRead("clean2", "A" * 100, [(0, 100)], mq=60)
    clean_r3 = _PRead("clean3", "A" * 100, [(0, 100)], mq=60)
    telo_r = _PRead("telo", ("A" * 80) + ("TTAGGC" * 4), [(0, 80), (4, 24)], mq=60)
    ad_r = _PRead("ad", ("A" * 80) + "AGATCGGAAGAGTTTT", [(0, 96)], mq=60)
    low_mq = _PRead("lowmq", "C" * 100, [(0, 100)], mq=5)
    # Soft-clip boundary error right next to clip (qp=20, q_left=18 -> qp < q_left+3) -> must be excluded!
    edge_clip_r = _PRead("edge", ("G" * 18) + ("C" * 2) + ("A" * 80), [(4, 18), (0, 82)], mq=60)

    class _MockIllBam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("I",)

        def __enter__(self) -> "_MockIllBam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def pileup(self, contig: str, start: int = 0, stop: int = 0, **kwargs: Any):
            cols = []
            for p in range(start, stop):
                entries = [
                    _PColEntry(clean_r, 50),
                    _PColEntry(clean_r2, 50),
                    _PColEntry(clean_r3, 50),
                    _PColEntry(telo_r, 20),
                    _PColEntry(ad_r, 20),
                    _PColEntry(low_mq, 50),
                    _PColEntry(edge_clip_r, 19),  # qp=19 < 18+3=21 -> excluded!
                ]
                cols.append(_PCol(p, entries))
            return cols

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _MockIllBam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)

    bam_dummy = tmp_path / "ill_test.bam"
    bam_dummy.write_text("bam", encoding="utf-8")
    mn, md, maf = compute_cbm_interval_illumina_metrics(bam_dummy, "I", 500, "END", 250, 237, 265, ref_seq=ctg_ref)
    assert mn == 3 and md == 3.0 and maf == 0.0

    # When depth < 3 at all positions, max_alt_frac must be "NA"
    clean_r3.is_duplicate = True
    mn2, md2, maf2 = compute_cbm_interval_illumina_metrics(bam_dummy, "I", 500, "END", 250, 237, 265, ref_seq=ctg_ref)
    assert mn2 == 2 and md2 == 2.0 and maf2 == "NA"

    # Fix 4 + Fix 6C: Post-consensus REJECTED_TELO_CONSENSUS & TRIMMED_ZERO_DEPTH_ARTIFACT
    ctg_zd = _deterministic_dna(15_000, seed=910)
    zd_shift = 800
    germline_real = _deterministic_dna(900, seed=911) + ("TTAGGC" * 12)
    telo_cons_clip = ("TTAGGC" * 40) + _deterministic_dna(300, seed=912)

    class _ZDRead:
        def __init__(self, qname: str, rs: int, re_pos: int, qseq: str, ct: list[tuple[int, int]]) -> None:
            self.query_name = qname
            self.reference_start = rs
            self.reference_end = re_pos
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60
            self.is_reverse = False
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = True
            self.mate_is_unmapped = False

        def has_tag(self, k: str) -> bool:
            return False

        def get_tag(self, k: str) -> str:
            return ""

    zd_reads = [
        _ZDRead(f"zd_{i}", len(ctg_zd) - zd_shift - 1000, len(ctg_zd) - zd_shift, ctg_zd[-zd_shift - 1000 : -zd_shift] + germline_real, [(0, 1000), (4, len(germline_real))])
        for i in range(6)
    ]

    class _ZDSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("Z",)
            self.lengths = (len(ctg_zd),)

        def __enter__(self) -> "_ZDSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, ctg: str, start: int = 0, stop: int | None = None):
            return zd_reads

    fake_pysam2 = types.ModuleType("pysam")
    fake_pysam2.AlignmentFile = _ZDSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam2)
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))
    einfo_zd = {"end_label": "V-R", "contig": "Z", "distal_tip": "END"}
    res_zd = _run_regime_b_for_end(einfo_zd, ctg_zd, bam_dummy, None, tmp_path / "zd_w", polish_ont_only=True)
    assert f"TRIMMED_ZERO_DEPTH_ARTIFACT({zd_shift}bp)" in res_zd["notes"]
    assert res_zd["recon_tier"] == "TIER1_ABPOA_ONT_ILL"
    assert res_zd["extra_trim_d"] == zd_shift

    # Test post-consensus REJECTED_TELO_CONSENSUS gate when abpoa returns a telomere-contaminated sequence
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: ("A" * 1000) + telo_cons_clip)
    res_gate = _run_regime_b_for_end(einfo_zd, ctg_zd, bam_dummy, None, tmp_path / "gate_w", polish_ont_only=True)
    assert "REJECTED_TELO_CONSENSUS" in res_gate["notes"]
    assert res_gate["recon_tier"] == "NO_GERMLINE_READS"
    assert res_gate["grs_tail_oriented"] == ""
    assert res_gate["extra_trim_d"] == 0


def test_v3_fixes_a_to_d(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Focused tests for v3 Fixes A-D (short GRS, telomere decoys, germline Illumina isolation)."""
    import reconstruct_prototype_cbms as rpc

    # 1. Fix A: Short real GRS (270 bp non-telomeric + 900 bp distal telomere) passes,
    # while noisy proximal somatic telomere (0..200 bp) fails.
    flank_2kb = _deterministic_dna(2000, seed=1001)
    short_real_grs = _deterministic_dna(270, seed=1002) + ("TTAGGC" * 150)
    rej_real, reason_real = is_chimeric_ont_clip(
        short_real_grs, flank_2kb, "ctg1", 100_000, "END", "+", [], {"ctg1": 100_000}
    )
    assert not rej_real and reason_real == "OK"

    noisy_prox = ("TTAGGCTTAGATTAGGCTTAGGCTTAGATTAGG" * 6) + _deterministic_dna(400, seed=1003)
    rej_prox, _ = is_chimeric_ont_clip(
        noisy_prox, flank_2kb, "ctg1", 100_000, "END", "+", [], {"ctg1": 100_000}
    )
    assert rej_prox

    # 2. Fix B: pure-telomere decoys skipped in select_best_fimo_hit & best_pwm_score_near_break;
    # ALREADY_IN_ASM repair strictly requires regb_pwm_score >= 15.0 (no weak <15 replacement).
    telo_decoy_29 = "CTTAGGCTTAGGCTTAGGCTTAGGCTTAG"
    assert telomere_5mer_frac(telo_decoy_29) >= 0.65
    cbm_core = "TTGTGGCTTAGGCCAAGCCGGAGCCCAAA"
    fimo_hits = [
        {"start": 236, "stop": 264, "strand": "+", "score": 25.0, "pvalue": 1e-12, "qvalue": "NA", "matched_sequence": telo_decoy_29},
        {"start": 237, "stop": 265, "strand": "+", "score": 20.0, "pvalue": 1e-09, "qvalue": "NA", "matched_sequence": cbm_core},
    ]
    best_hit, _ = select_best_fimo_hit(fimo_hits)
    assert best_hit is not None and best_hit["matched_sequence"] == cbm_core
    best_only_decoy, _ = select_best_fimo_hit([fimo_hits[0]])
    assert best_only_decoy is None

    log_odds = load_meme_log_odds(REPO_ROOT / "configs" / "motifs" / "nxOscTipu1.1.sfe_foci_r50.meme")
    assert log_odds is not None
    w_decoy = ("A" * 236) + telo_decoy_29 + ("C" * 236)
    assert best_pwm_score_near_break(w_decoy, log_odds, max_offset=50) < 0.0

    # Test ALREADY_IN_ASM does NOT replace when Regime B gives weak <15.0 PWM score even with 0 spanning
    ctg_alr = _deterministic_dna(10_000, seed=1004)
    san_fa = tmp_path / "san.fa"
    write_fasta(san_fa, {"I": ctg_alr})
    ends_plan: dict[str, Any] = {}
    for elbl in ALL_ENDS:
        chrom, side = elbl.split("-")
        ends_plan[elbl] = {
            "end_label": elbl, "chrom": chrom, "side": side, "contig": "-", "distal_tip": "-",
            "orig_contig_len": 0, "sanitized_contig_len": 0, "orig_diag_class": "UNASSIGNED_OR_BROKEN",
            "regime": "UNASSIGNED", "trim_d": 0, "foldback_max_d": 0, "large_int_telo_max_d": 0,
            "orig_break_d": -1, "updated_break_d": -1, "break_source": "-", "ont_telo_peak_d": -1,
            "ont_telo_peak_reads": 0, "ill_telo_peak_d": -1, "ill_telo_peak_reads": 0,
            "terminal_telo_len_bp": 0, "cew1_break_grs_bp": -1,
        }
    ends_plan["I-R"].update({
        "contig": "I", "distal_tip": "END", "orig_contig_len": len(ctg_alr),
        "sanitized_contig_len": len(ctg_alr), "orig_diag_class": "GRS_PARTIAL_IN_ASM",
        "regime": "ALREADY_IN_ASM", "orig_break_d": 2000, "updated_break_d": 2000,
    })
    plan_p = tmp_path / "plan.json"
    plan_p.write_text(json.dumps({"isolate_id": "T", "assembly_id": "T", "ends": ends_plan}), encoding="utf-8")

    class _WeakRead:
        def __init__(self, qname: str, rs: int, re_pos: int, qseq: str, ct: list[tuple[int, int]]) -> None:
            self.query_name = qname
            self.reference_start = rs
            self.reference_end = re_pos
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60
            self.is_reverse = False
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = True
            self.mate_is_unmapped = False

        def has_tag(self, k: str) -> bool:
            return False

        def get_tag(self, k: str) -> str:
            return ""

    weak_grs = _deterministic_dna(600, seed=1005)
    weak_reads = [
        _WeakRead(f"wg_{i}", len(ctg_alr) - 3000, len(ctg_alr) - 2000, ctg_alr[-3000:-2000] + weak_grs, [(0, 1000), (4, len(weak_grs))])
        for i in range(4)
    ]

    class _WeakSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("I",)
            self.lengths = (len(ctg_alr),)

        def __enter__(self) -> "_WeakSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, ctg: str, start: int = 0, stop: int | None = None):
            return weak_reads

    fake_pysam_w = types.ModuleType("pysam")
    fake_pysam_w.AlignmentFile = _WeakSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam_w)
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))

    bam_p = tmp_path / "weak.bam"
    bam_p.write_text("bam", encoding="utf-8")
    meta_weak = reconstruct_ends(
        san_fa, plan_p, bam_p, None, tmp_path / "vw.fa", tmp_path / "mw.json", tmp_path / "ww", polish_ont_only=True
    )
    assert meta_weak["ends"]["I-R"]["recon_tier"] == "ALREADY_IN_ASM"
    assert "CHIMERIC_ASM_REPAIRED_BY_REGIME_B" not in meta_weak["ends"]["I-R"]["notes"]

    # 3. Fix C: compute_cbm_interval_illumina_metrics isolates germline-spanning reads (>=10 bp past b):
    # 44 unclipped somatic 'T' reads ending at b do NOT inflate max_alt_frac over 30 'C' germline reads (0.0).
    ctg_ref = ("C" * 500)
    class _SpanRead:
        def __init__(self, qname: str, qseq: str, ct: list[tuple[int, int]], rs: int, re_pos: int) -> None:
            self.query_name = qname
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60
            self.reference_start = rs
            self.reference_end = re_pos
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False

    class _SpanEntry:
        def __init__(self, aln: _SpanRead, qpos: int) -> None:
            self.alignment = aln
            self.is_del = False
            self.is_refskip = False
            self.query_position = qpos

    class _SpanCol:
        def __init__(self, p: int, entries: list[_SpanEntry]) -> None:
            self.reference_pos = p
            self.pileups = entries

    # END break at d=250 -> b = 250. CBM interval [236..265).
    germ_span_reads = [_SpanRead(f"gs_{i}", "C" * 100, [(0, 100)], rs=200, re_pos=300) for i in range(30)]
    soma_end_reads = [_SpanRead(f"se_{i}", "T" * 100, [(0, 100)], rs=150, re_pos=250) for i in range(44)]

    class _SpanSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("I",)

        def __enter__(self) -> "_SpanSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def pileup(self, contig: str, start: int = 0, stop: int = 0, **kwargs: Any):
            cols = []
            for p in range(start, stop):
                entries = [_SpanEntry(r, p - r.reference_start) for r in germ_span_reads]
                if p < 250:
                    entries.extend(_SpanEntry(r, p - r.reference_start) for r in soma_end_reads)
                cols.append(_SpanCol(p, entries))
            return cols

    fake_pysam_sp = types.ModuleType("pysam")
    fake_pysam_sp.AlignmentFile = _SpanSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam_sp)

    mn_sp, md_sp, maf_sp = compute_cbm_interval_illumina_metrics(bam_p, "I", 500, "END", 250, 237, 265, ref_seq=ctg_ref)
    assert mn_sp == 30 and md_sp == 30.0 and maf_sp == 0.0

    # 4. Fix C: pysam_pileup_polish(..., adaptive_sr=True, break_idx=...) skips somatic reads ending at break_idx
    # and preserves 'C' at break_idx (instead of letting somatic 'T' reads overwrite/delete 'C').
    draft = ("A" * 100) + "C" + ("A" * 50)
    b_idx = 100
    germ_pol_reads = [_SpanRead(f"gp_{i}", "A" * 20 + "C" + "A" * 30, [(0, 51)], rs=80, re_pos=131) for i in range(3)]
    soma_pol_reads = [_SpanRead(f"sp_{i}", "A" * 20 + "T", [(0, 21)], rs=80, re_pos=101) for i in range(15)]

    class _PolSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("draft_end",)

        def __enter__(self) -> "_PolSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def pileup(self, contig: str, start: int = 0, stop: int = 0, **kwargs: Any):
            cols = []
            for p in range(start, stop):
                entries = []
                for r in germ_pol_reads + soma_pol_reads:
                    if r.reference_start <= p < r.reference_end:
                        e = _SpanEntry(r, p - r.reference_start)
                        e.indel = 0
                        entries.append(e)
                if entries:
                    cols.append(_SpanCol(p, entries))
            return cols

    fake_pysam_pol = types.ModuleType("pysam")
    fake_pysam_pol.AlignmentFile = _PolSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam_pol)

    polished = pysam_pileup_polish(
        draft_seq=draft,
        bam_path=bam_p,
        contig_name="draft_end",
        freeze_prefix_len=70,
        min_depth=3,
        major_af=0.70,
        adaptive_sr=True,
        break_idx=b_idx,
    )
    assert polished[b_idx] == "C"


def test_v4_fix1_ranking_and_two_read_discordance(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify _rank_candidate_clip, Jaccard singleton tie-breaking, and TWO_READ_DISCORDANCE ranking."""
    import reconstruct_prototype_cbms as rpc

    log_odds = load_meme_log_odds(REPO_ROOT / "configs" / "motifs" / "nxOscTipu1.1.sfe_foci_r50.meme")
    assert log_odds is not None
    cbm_core = "TTGTGGCTTAGGCCAAGCCGGAGCCCAAA"
    anchor_250 = _deterministic_dna(236, seed=1101) + cbm_core[:14]
    cbm_clip = cbm_core[14:] + _deterministic_dna(600, seed=1102)
    telo_clip = ("TTAGGC" * 20) + _deterministic_dna(1500, seed=1103)
    longer_non_cbm = _deterministic_dna(1800, seed=1104)

    # _rank_candidate_clip prefers clean CBM clip over longer non-CBM clip and telo-contaminated clip
    r_cbm = _rank_candidate_clip(cbm_clip, set(), anchor_250=anchor_250, log_odds=log_odds)
    r_long = _rank_candidate_clip(longer_non_cbm, set(), anchor_250=anchor_250, log_odds=log_odds)
    r_telo = _rank_candidate_clip(telo_clip, set(), anchor_250=anchor_250, log_odds=log_odds)
    assert r_cbm > r_long > r_telo
    assert r_cbm[0] == 1 and r_cbm[2] == 1
    assert r_telo[0] == 0

    # Singleton fallback in cluster_reads_by_jaccard uses _rank_candidate_clip with anchor_250 + log_odds
    kept, rej = cluster_reads_by_jaccard(
        [longer_non_cbm, telo_clip, cbm_clip],
        min_jaccard=0.08,
        anchor_250=anchor_250,
        log_odds=log_odds,
    )
    assert kept == [2] and set(rej) == {0, 1}

    # TWO_READ_DISCORDANCE in _run_regime_b_for_end picks clean CBM clip over longer discordant clip
    ctg = _deterministic_dna(14_000, seed=1105) + anchor_250
    class _DiscRead:
        def __init__(self, qname: str, qseq: str, ct: list[tuple[int, int]]) -> None:
            self.query_name = qname
            self.reference_start = len(ctg) - 1000
            self.reference_end = len(ctg)
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60
            self.is_reverse = False
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = True
            self.mate_is_unmapped = False

        def has_tag(self, k: str) -> bool:
            return False

        def get_tag(self, k: str) -> str:
            return ""

    disc_reads = [
        _DiscRead("d1", ctg[-1000:] + longer_non_cbm, [(0, 1000), (4, len(longer_non_cbm))]),
        _DiscRead("d2", ctg[-1000:] + cbm_clip, [(0, 1000), (4, len(cbm_clip))]),
    ]

    class _DiscSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("I",)
            self.lengths = (len(ctg),)

        def __enter__(self) -> "_DiscSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, contig: str, start: int = 0, stop: int | None = None):
            return disc_reads

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _DiscSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))

    bam_p = tmp_path / "disc.bam"
    bam_p.write_text("bam", encoding="utf-8")
    res = _run_regime_b_for_end(
        {"end_label": "I-R", "contig": "I", "distal_tip": "END"},
        ctg,
        bam_p,
        None,
        tmp_path / "disc_w",
        polish_ont_only=True,
        log_odds=log_odds,
    )
    assert res["recon_tier"] == "TIER2_LOW_ONT_ILL"
    assert "TWO_READ_DISCORDANCE" in res["notes"]
    assert res["grs_tail_oriented"] == cbm_clip


def test_v4_fix2_grs_complete_in_asm_preserved() -> None:
    """Verify GRS_COMPLETE_IN_ASM with COV_DROP_ONLY is kept as ALREADY_IN_ASM without trimming."""
    diag_row = {
        "end_label": "III-L",
        "chrom": "III",
        "side": "L",
        "contig": "ctg3",
        "distal_tip": "START",
        "diagnosis_class": "GRS_COMPLETE_IN_ASM",
        "terminal_telo_len_bp": "9192",
        "internal_telo_subtype": "-",
        "break_d": "10250",
        "break_source": "COV_DROP_ONLY",
        "ont_telo_peak_d": "10250",
        "ont_telo_peak_reads": "2",
        "ill_telo_peak_d": "-1",
        "ill_telo_peak_reads": "0",
        "cew1_break_grs_bp": "10250",
    }
    res = classify_sanitize_end(diag_row, "A" * 500_000, [])
    assert res["regime"] == "ALREADY_IN_ASM"
    assert res["trim_d"] == 0
    assert res["updated_break_d"] == 10250

    # If break_d <= foldback_max_d + 1000, foldback trim takes precedence
    fb_tracts = [
        {"start": 9300, "end": 9500, "strand": "-", "tract_len": 200, "matched_bp": 190, "density": 0.95},
        {"start": 9550, "end": 9750, "strand": "+", "tract_len": 200, "matched_bp": 190, "density": 0.95},
    ]
    diag_fb = dict(diag_row, internal_telo_subtype="PALINDROMIC_FOLDBACK")
    res_fb = classify_sanitize_end(diag_fb, "A" * 500_000, fb_tracts)
    assert res_fb["regime"] == "TRIM_FOLDBACK"
    assert res_fb["trim_d"] == 9750


def test_v4_fix3_allow_depth1_sr_polishing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify allow_depth1_sr applies depth=1 HQ calls only for pos >= break_idx (protecting somatic anchor)."""
    draft = ("A" * 50) + "G" + ("A" * 20) + "G" + ("A" * 16) + "G" + ("A" * 10)
    # pos 50 (< break_idx=71): somatic anchor -> MUST remain 'G' even with allow_depth1_sr=True
    # pos 71 (break_idx=71): read ends at break_idx -> excluded by Fix C
    # pos 88 (>= break_idx=71, outside break_zone): depth=1, MQ=30, qual=30 -> fixed to 'C' ONLY when allow_depth1_sr=True
    class _QRead:
        def __init__(self, qname: str, qseq: str, quals: list[int], rs: int, re_pos: int, mq: int = 30) -> None:
            self.query_name = qname
            self.query_sequence = qseq
            self.query_qualities = quals
            self.cigartuples = [(0, len(qseq))]
            self.mapping_quality = mq
            self.reference_start = rs
            self.reference_end = re_pos
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False

    class _QEntry:
        def __init__(self, aln: _QRead, qpos: int, indel: int = 0) -> None:
            self.alignment = aln
            self.is_del = False
            self.is_refskip = False
            self.query_position = qpos
            self.indel = indel

    class _QCol:
        def __init__(self, p: int, entries: list[_QEntry]) -> None:
            self.reference_pos = p
            self.pileups = entries

    r_hq_soma = _QRead("hq_soma", "C" * 30, [30] * 30, rs=40, re_pos=70, mq=30)
    r_lowq = _QRead("lowq", "T" * 10, [18] * 10, rs=75, re_pos=85, mq=30)
    r_brk = _QRead("brk", "T" * 12, [35] * 12, rs=60, re_pos=72, mq=30)
    r_hq_grs = _QRead("hq_grs", "C" * 12, [32] * 12, rs=86, re_pos=98, mq=30)

    class _QSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("draft_end",)

        def __enter__(self) -> "_QSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def pileup(self, contig: str, start: int = 0, stop: int = 0, **kwargs: Any):
            cols = []
            for p in range(start, stop):
                entries = []
                for r in (r_hq_soma, r_lowq, r_brk, r_hq_grs):
                    if r.reference_start <= p < r.reference_end:
                        entries.append(_QEntry(r, p - r.reference_start))
                if entries:
                    cols.append(_QCol(p, entries))
            return cols

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _QSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)

    bam_p = tmp_path / "sr.bam"
    bam_p.write_text("bam", encoding="utf-8")

    # allow_depth1_sr=False (TIER1 behavior): pos 50 and pos 88 untouched
    pol_off = pysam_pileup_polish(
        draft, bam_p, "draft_end", freeze_prefix_len=20, min_depth=3, major_af=0.70,
        adaptive_sr=True, break_idx=71, allow_depth1_sr=False,
    )
    assert pol_off[50] == "G"
    assert pol_off[88] == "G"

    # allow_depth1_sr=True (TIER2 behavior): somatic anchor pos 50 PROTECTED ('G'), GRS pos 88 fixed to 'C',
    # pos 71 (break zone) & pos 78 (low qual) untouched
    pol_on = pysam_pileup_polish(
        draft, bam_p, "draft_end", freeze_prefix_len=20, min_depth=3, major_af=0.70,
        adaptive_sr=True, break_idx=71, allow_depth1_sr=True,
    )
    assert pol_on[50] == "G"
    assert pol_on[71] == "G"
    assert pol_on[78] == "A"
    assert pol_on[88] == "C"


def test_v4_fix4_and_extract_germline_ont_pool(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify Fix 4 break metadata in reconstruct_ends and Stage 4B extract_germline_ont_pool."""
    import reconstruct_prototype_cbms as rpc

    # Build a synthetic genome:
    # - ctg1 (I-R): ALREADY_IN_ASM complete with distal (+) telomere (2000 bp GRS ending in TTAGGC*40)
    # - ctg2 (II-R): partial GRS (600 bp, NO distal telomere)
    cbm_core = "TTGTGGCTTAGGCCAAGCCGGAGCCCAAA"
    soma1 = _deterministic_dna(15_000, seed=1201) + cbm_core[:14]
    grs1_complete = cbm_core[14:] + _deterministic_dna(1745, seed=1202) + ("TTAGGC" * 40)
    ctg1 = soma1 + grs1_complete
    soma2 = _deterministic_dna(15_000, seed=1203)
    ctg2_san = soma2
    grs2_partial = _deterministic_dna(800, seed=1204)

    san_fa = tmp_path / "san.fa"
    write_fasta(san_fa, {"ctg1": ctg1, "ctg2": ctg2_san})

    ends_plan: dict[str, Any] = {}
    for elbl in ALL_ENDS:
        chrom, side = elbl.split("-")
        ends_plan[elbl] = {
            "end_label": elbl, "chrom": chrom, "side": side, "contig": "-", "distal_tip": "-",
            "orig_contig_len": 0, "sanitized_contig_len": 0, "orig_diag_class": "UNASSIGNED_OR_BROKEN",
            "regime": "UNASSIGNED", "trim_d": 0, "foldback_max_d": 0, "large_int_telo_max_d": 0,
            "orig_break_d": -1, "updated_break_d": -1, "break_source": "-", "ont_telo_peak_d": -1,
            "ont_telo_peak_reads": 0, "ill_telo_peak_d": -1, "ill_telo_peak_reads": 0,
            "terminal_telo_len_bp": 0, "cew1_break_grs_bp": -1,
        }
    ends_plan["I-R"].update({
        "contig": "ctg1", "distal_tip": "END", "orig_contig_len": len(ctg1),
        "sanitized_contig_len": len(ctg1), "orig_diag_class": "GRS_COMPLETE_IN_ASM",
        "regime": "ALREADY_IN_ASM", "orig_break_d": len(grs1_complete), "updated_break_d": len(grs1_complete),
    })
    ends_plan["II-R"].update({
        "contig": "ctg2", "distal_tip": "END", "orig_contig_len": len(ctg2_san),
        "sanitized_contig_len": len(ctg2_san), "orig_diag_class": "SOMATIC_BREAK_NO_TELO",
        "regime": "CLEAN_TIP",
    })
    plan_p = tmp_path / "plan.json"
    plan_p.write_text(json.dumps({"isolate_id": "T4", "assembly_id": "T4_ASM", "ends": ends_plan}), encoding="utf-8")

    class _BamRead:
        def __init__(
            self, qname: str, ctg: str, rs: int, re_pos: int, qseq: str, ct: list[tuple[int, int]],
            unmapped: bool = False, quals: list[int] | None = None,
        ) -> None:
            self.query_name = qname
            self.reference_name = ctg
            self.reference_start = rs
            self.reference_end = re_pos
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60 if not unmapped else 0
            self.is_reverse = False
            self.is_unmapped = unmapped
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = True
            self.mate_is_unmapped = False
            self.query_qualities = quals

        def has_tag(self, k: str) -> bool:
            return False

        def get_tag(self, k: str) -> str:
            return ""

    # Reads for reconstruct_ends + extract_germline_ont_pool
    all_reads = [
        # Spanning reads for I-R (so ALREADY_IN_ASM is kept)
        _BamRead("span1_1", "ctg1", len(soma1) - 300, len(soma1) + 300, ctg1[len(soma1) - 300 : len(soma1) + 300], [(0, 600)]),
        # Somatic TELO_CLIP reads at ctg2 tip (>=5 for standard Regime B; all must be EXCLUDED from germline pool)
        *[
            _BamRead(f"soma_telo_{i}", "ctg2", len(ctg2_san) - 1000, len(ctg2_san), ctg2_san[-1000:] + ("TTAGGC" * 20), [(0, 1000), (4, 120)])
            for i in range(5)
        ],
        # Non-telo outward clip >=200 bp at ctg2 tip (must be INCLUDED)
        _BamRead("germ2_0", "ctg2", len(ctg2_san) - 1000, len(ctg2_san), ctg2_san[-1000:] + grs2_partial, [(0, 1000), (4, len(grs2_partial))], quals=[30] * (1000 + len(grs2_partial))),
        _BamRead("germ2_1", "ctg2", len(ctg2_san) - 1000, len(ctg2_san), ctg2_san[-1000:] + grs2_partial, [(0, 1000), (4, len(grs2_partial))]),
        _BamRead("germ2_2", "ctg2", len(ctg2_san) - 1000, len(ctg2_san), ctg2_san[-1000:] + grs2_partial, [(0, 1000), (4, len(grs2_partial))]),
        # Unmapped germline read (must be INCLUDED)
        _BamRead("unmap_germ", "*", -1, 0, _deterministic_dna(1500, seed=1205), [], unmapped=True),
        # Pure telomere unmapped read (must be EXCLUDED)
        _BamRead("pure_telo", "*", -1, 0, "TTAGGC" * 250, [], unmapped=True),
        # Low aligned_frac (<0.50) read (must be INCLUDED)
        _BamRead("low_aln", "ctg1", 50_000 - 45_000, 50_000 - 44_500, _deterministic_dna(1500, seed=1206), [(0, 500), (4, 1000)]),
        # Tip-anchor read within 25 kb of ctg2 (must be INCLUDED up to max_tip_soma_reads)
        _BamRead("tip_anc", "ctg2", len(ctg2_san) - 3000, len(ctg2_san) - 1200, ctg2_san[-3000:-1200], [(0, 1800)]),
    ]

    class _PoolSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("ctg1", "ctg2")
            self.lengths = (len(ctg1), len(ctg2_san))

        def __enter__(self) -> "_PoolSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, contig: str | None = None, start: int = 0, stop: int | None = None, until_eof: bool = False):
            if until_eof or contig is None:
                return list(all_reads)
            return [r for r in all_reads if r.reference_name == contig and r.reference_end > start and (stop is None or r.reference_start < stop)]

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _PoolSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))

    bam_p = tmp_path / "ont.bam"
    bam_p.write_text("bam", encoding="utf-8")
    s4_fa = tmp_path / "s4.fa"
    s4_meta_p = tmp_path / "s4.meta.json"
    meta = reconstruct_ends(san_fa, plan_p, bam_p, None, s4_fa, s4_meta_p, tmp_path / "s4w", polish_ont_only=True)

    # Fix 4 checks
    assert meta["ends"]["I-R"]["somatic_flank_added_bp"] == 0
    assert meta["ends"]["I-R"]["grs_added_bp"] == len(grs1_complete)
    assert meta["ends"]["II-R"]["somatic_flank_added_bp"] == 0
    assert meta["ends"]["II-R"]["grs_added_bp"] == len(grs2_partial)
    assert meta["ends"]["III-L"]["grs_added_bp"] == 0

    # Stage 4B extract_germline_ont_pool: I-R is complete, II-R needs extension
    out_fq = tmp_path / "pool.fq"
    out_stats = tmp_path / "pool.stats.json"
    stats = extract_germline_ont_pool(san_fa, plan_p, s4_fa, s4_meta_p, bam_p, out_fq, out_stats, min_read_len=1000, max_tip_soma_reads=250)
    assert stats["skipped_all_complete"] is False
    assert stats["needing_ends"] == ["II-R"]
    fq_lines = [ln for ln in out_fq.read_text(encoding="utf-8").splitlines() if ln.startswith("@")]
    fq_names = {ln[1:] for ln in fq_lines}
    assert {"germ2_0", "germ2_1", "germ2_2", "unmap_germ", "low_aln", "tip_anc"}.issubset(fq_names)
    assert all(f"soma_telo_{i}" not in fq_names for i in range(5))
    assert "pure_telo" not in fq_names

    # If all mapped ends are complete (remove II-R from s4_meta), skips immediately
    s4_meta_complete = json.loads(s4_meta_p.read_text(encoding="utf-8"))
    s4_meta_complete["ends"]["II-R"] = dict(s4_meta_complete["ends"]["III-L"], end_label="II-R")
    s4_meta_comp_p = tmp_path / "s4.comp.meta.json"
    s4_meta_comp_p.write_text(json.dumps(s4_meta_complete), encoding="utf-8")
    out_fq2 = tmp_path / "pool2.fq"
    out_stats2 = tmp_path / "pool2.stats.json"
    stats2 = extract_germline_ont_pool(san_fa, plan_p, s4_fa, s4_meta_comp_p, bam_p, out_fq2, out_stats2)
    assert stats2 == {"skipped_all_complete": True, "n_reads": 0, "total_bp": 0, "needing_ends": []}
    assert out_fq2.read_text(encoding="utf-8") == ""


def test_v4_extend_germline_grs_mode1_mode1b_mode2_and_anti_chimera(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test Stage 4B extend_germline_grs: Mode 1 Flye, Mode 1B ONT walk, Mode 2 Flye rescue, and anti-chimera/foldback."""
    import reconstruct_prototype_cbms as rpc

    # Anti-chimera & foldback unit checks (using real minimap2 on tiny sequences + pure python foldback/trim)
    soma_flank = _deterministic_dna(10_000, seed=1301)
    assert _is_foldback_extension(("GCCTAA" * 6) + _deterministic_dna(600, seed=1302), soma_flank)
    assert _is_foldback_extension(revcomp(soma_flank[-2000:]) + _deterministic_dna(500, seed=1303), soma_flank)
    assert not _is_foldback_extension(_deterministic_dna(1200, seed=1304), soma_flank)

    # _trim_at_distal_telo: interstitial 180bp tract + 400bp GRS is NOT truncated;
    # >=1500bp tract + 400bp junk OR <=300bp trailing junk (>200bp) IS trimmed
    interstitial_seq = _deterministic_dna(800, seed=1305) + ("TTAGGC" * 30) + _deterministic_dna(400, seed=1306)
    trimmed_int, reached_int = _trim_at_distal_telo(interstitial_seq)
    assert not reached_int and trimmed_int == interstitial_seq

    distal_250_seq = _deterministic_dna(800, seed=1305) + ("TTAGGC" * 30) + _deterministic_dna(250, seed=1306)
    trimmed_250, reached_250 = _trim_at_distal_telo(distal_250_seq)
    assert reached_250 and trimmed_250 == distal_250_seq[: 800 + 180]

    long_telo_seq = _deterministic_dna(800, seed=1305) + ("TTAGGC" * 260) + _deterministic_dna(400, seed=1306)
    trimmed_long, reached_long = _trim_at_distal_telo(long_telo_seq)
    assert reached_long and trimmed_long == long_telo_seq[: 800 + 1560]

    # _is_somatic_core_chimera rejects >=2500 bp >=60% >=0.82-id match to somatic core (real minimap2)
    masked_fa = tmp_path / "masked.fa"
    core_seq = _deterministic_dna(4000, seed=1307)
    write_fasta(masked_fa, {"core": ("N" * 500) + core_seq + ("N" * 500)})
    assert _is_somatic_core_chimera(core_seq[:3000], masked_fa, tmp_path / "chim_w", "pos", threads=1)
    assert not _is_somatic_core_chimera(core_seq[:2000], masked_fa, tmp_path / "chim_w", "short", threads=1)
    assert not _is_somatic_core_chimera(_deterministic_dna(3000, seed=1308), masked_fa, tmp_path / "chim_w", "neg", threads=1)

    # End-to-end extend_germline_grs across:
    # - I-R (Mode 1 Flye hop -> reaches distal (+) telomere)
    # - II-R (Mode 1B ONT read-walk -> reaches distal (+) telomere)
    # - III-R (Mode 2 Flye rescue for NO_GERMLINE_READS)
    soma_a = _deterministic_dna(20_000, seed=1310)
    grs_a_p1 = _deterministic_dna(1200, seed=1311)
    grs_a_ext = _deterministic_dna(1500, seed=1312) + ("TTAGGC" * 30)
    flye_a = grs_a_p1[-900:] + grs_a_ext  # >= 2000 bp Flye contig overlapping partial GRS by 900 bp

    soma_b = _deterministic_dna(20_000, seed=1320)
    grs_b_p1 = _deterministic_dna(2200, seed=1321)
    grs_b_ext = _deterministic_dna(1200, seed=1322) + ("TTAGGC" * 30)
    ont_walk_read = grs_b_p1[-2000:] + grs_b_ext

    soma_c = _deterministic_dna(20_000, seed=1330)
    grs_c_ext = _deterministic_dna(1400, seed=1331) + ("TTAGGC" * 30)
    flye_c = soma_c[-2500:] + grs_c_ext  # >= 2000 bp overlap onto somatic tip

    san_fa = tmp_path / "san.fa"
    write_fasta(san_fa, {"A": soma_a, "B": soma_b, "C": soma_c})
    s4_fa = tmp_path / "s4.fa"
    write_fasta(s4_fa, {"A": soma_a + grs_a_p1, "B": soma_b + grs_b_p1, "C": soma_c})

    ends_meta: dict[str, Any] = {}
    for elbl in ALL_ENDS:
        chrom, side = elbl.split("-")
        ends_meta[elbl] = {
            "end_label": elbl, "chrom": chrom, "side": side, "contig": "-", "distal_tip": "-",
            "orig_contig_len": 0, "sanitized_contig_len": 0, "orig_diag_class": "UNASSIGNED_OR_BROKEN",
            "regime": "UNASSIGNED", "trim_d": 0, "extra_trim_d": 0, "grs_tail_len": 0,
            "somatic_flank_added_bp": 0, "grs_added_bp": 0, "recon_tier": "UNASSIGNED",
            "n_germ_ont_raw": 0, "n_germ_ont_kept": 0, "n_germ_ont_rejected": 0,
            "n_germ_ill_recruited": 0, "notes": "-",
        }
    ends_meta["I-R"].update({
        "contig": "A", "distal_tip": "END", "regime": "CLEAN_TIP",
        "recon_tier": "TIER1_ABPOA_ONT_ILL", "grs_tail_len": len(grs_a_p1), "grs_added_bp": len(grs_a_p1),
    })
    ends_meta["II-R"].update({
        "contig": "B", "distal_tip": "END", "regime": "CLEAN_TIP",
        "recon_tier": "TIER1_ABPOA_ONT_ILL", "grs_tail_len": len(grs_b_p1), "grs_added_bp": len(grs_b_p1),
    })
    ends_meta["III-R"].update({
        "contig": "C", "distal_tip": "END", "regime": "CLEAN_TIP",
        "recon_tier": "NO_GERMLINE_READS", "grs_tail_len": 0, "grs_added_bp": 0,
    })
    s4_meta_p = tmp_path / "s4.meta.json"
    s4_meta_p.write_text(json.dumps({"isolate_id": "T_EXT", "assembly_id": "T_EXT_ASM", "ends": ends_meta}), encoding="utf-8")

    flye_fa = tmp_path / "flye.fa"
    write_fasta(flye_fa, {"flye_a": flye_a, "flye_c": flye_c})

    fq_p = tmp_path / "germ.fq"
    fq_lines = []
    for i in range(3):
        fq_lines.append(f"@walk_{i}\n{ont_walk_read}\n+\n{'I' * len(ont_walk_read)}\n")
    fq_p.write_text("".join(fq_lines), encoding="utf-8")

    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_polish_walked_suffix_1pass", lambda anc, suf, reads, wd, tag, threads=8: suf)

    out_vg = tmp_path / "final.fa"
    out_meta = tmp_path / "final.meta.json"
    out_tsv = tmp_path / "summary.tsv"
    res_meta = extend_germline_grs(
        stage4a_genome=s4_fa,
        stage4a_meta_path=s4_meta_p,
        sanitized_fasta=san_fa,
        germline_ont_fastq=fq_p,
        flye_assembly=flye_fa,
        illumina_bam=None,
        meme_path=REPO_ROOT / "configs" / "motifs" / "nxOscTipu1.1.sfe_foci_r50.meme",
        out_verified_genome=out_vg,
        out_recon_meta=out_meta,
        out_summary_tsv=out_tsv,
        work_dir=tmp_path / "ext_w",
        threads=2,
        target_id="T_EXT",
    )

    final_seqs = load_fasta(out_vg)
    assert final_seqs["A"] == soma_a + grs_a_p1 + grs_a_ext
    assert final_seqs["B"] == soma_b + grs_b_p1 + grs_b_ext
    assert final_seqs["C"] == soma_c + grs_c_ext

    hdr, rows = _read_tsv(out_tsv)
    assert tuple(hdr) == GERMLINE_ASSEMBLY_SUMMARY_COLUMNS
    by_end = {r["end_label"]: r for r in rows}
    assert by_end["I-R"]["ext_source"] == "MODE1_FLYE"
    assert by_end["I-R"]["n_flye_hops"] == "1"
    assert by_end["I-R"]["reached_distal_telo"] == "True"
    assert by_end["II-R"]["ext_source"] == "MODE1_ONT_WALK"
    assert by_end["II-R"]["n_walk_hops"] == "1"
    assert by_end["II-R"]["reached_distal_telo"] == "True"
    assert by_end["III-R"]["ext_source"] == "MODE2_FLYE_RESCUE"
    assert by_end["III-R"]["n_flye_hops"] == "1"
    assert by_end["III-R"]["reached_distal_telo"] == "True"
    assert res_meta["ends"]["I-R"]["ext_added_bp"] == len(grs_a_ext)
    assert res_meta["ends"]["II-R"]["ext_added_bp"] == len(grs_b_ext)
    assert res_meta["ends"]["III-R"]["ext_added_bp"] == len(grs_c_ext)

    # Guard check: combined Stage 4B left+right trims exceeding contig length must raise ValueError
    short_ctg = _deterministic_dna(1500, seed=1340)
    short_s4_fa = tmp_path / "short_s4.fa"
    write_fasta(short_s4_fa, {"S": short_ctg})
    short_san_fa = tmp_path / "short_san.fa"
    write_fasta(short_san_fa, {"S": short_ctg})
    short_ends = {k: dict(v) for k, v in ends_meta.items()}
    short_ends["I-L"].update({"contig": "S", "distal_tip": "START", "regime": "CLEAN_TIP", "recon_tier": "TIER1_ABPOA_ONT_ILL", "grs_tail_len": 1000, "grs_added_bp": 1000})
    short_ends["I-R"].update({"contig": "S", "distal_tip": "END", "regime": "CLEAN_TIP", "recon_tier": "TIER1_ABPOA_ONT_ILL", "grs_tail_len": 1000, "grs_added_bp": 1000})
    short_ends["II-R"] = dict(ends_meta["III-L"], end_label="II-R")
    short_ends["III-R"] = dict(ends_meta["III-L"], end_label="III-R")
    short_meta_p = tmp_path / "short.meta.json"
    short_meta_p.write_text(json.dumps({"isolate_id": "T_S", "assembly_id": "T_S_ASM", "ends": short_ends}), encoding="utf-8")
    short_flye_fa = tmp_path / "short_flye.fa"
    write_fasta(
        short_flye_fa,
        {
            "fl_l": revcomp(_deterministic_dna(800, seed=1341)) + short_ctg[:1500],
            "fl_r": short_ctg[-1500:] + _deterministic_dna(800, seed=1342),
        },
    )
    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="Combined Stage 4B edits"):
        extend_germline_grs(
            stage4a_genome=short_s4_fa,
            stage4a_meta_path=short_meta_p,
            sanitized_fasta=short_san_fa,
            germline_ont_fastq=empty_fq,
            flye_assembly=short_flye_fa,
            out_verified_genome=tmp_path / "short_out.fa",
            out_recon_meta=tmp_path / "short_out.json",
            out_summary_tsv=tmp_path / "short_out.tsv",
            work_dir=tmp_path / "short_w",
            threads=1,
            target_id="T_S",
        )


def test_v4_1_xr_extension_and_stub_guard(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Cover v4.1 fixes 1-6: 100kb masking + 0.82 id, NM/clip ONT pooling, walk dedup/repeat-filter/guide, and stub-telo guard."""
    import reconstruct_prototype_cbms as rpc

    # Fix 1: _is_somatic_core_chimera ignores low-identity (<0.82) PAF hits
    masked_fa = tmp_path / "m.fa"
    write_fasta(masked_fa, {"c": "A" * 5000})
    monkeypatch.setattr(
        rpc,
        "_run_minimap2_paf",
        lambda *a, **kw: [
            {"qname": "ext", "qlen": 3000, "qstart": 0, "qend": 2800, "strand": "+", "tname": "c", "tlen": 5000, "tstart": 0, "tend": 2800, "nmatch": 1800, "alen": 2800, "mapq": 60}
        ],
    )
    assert not _is_somatic_core_chimera(_deterministic_dna(3000, seed=1401), masked_fa, tmp_path / "w1", "lowid")

    # Fix 2: extract_germline_ont_pool recruits <0.75 aligned, block_id < 0.82 (NM tag), and >=1kb non-telo clip
    ctg_s = _deterministic_dna(120_000, seed=1402)
    san_fa = tmp_path / "san.fa"
    write_fasta(san_fa, {"I": ctg_s})
    ends_p = {
        elbl: {
            "end_label": elbl, "chrom": elbl.split("-")[0], "side": elbl.split("-")[1],
            "contig": "-", "distal_tip": "-", "orig_contig_len": 0, "sanitized_contig_len": 0,
            "orig_diag_class": "UNASSIGNED_OR_BROKEN", "regime": "UNASSIGNED", "trim_d": 0,
            "foldback_max_d": 0, "large_int_telo_max_d": 0, "orig_break_d": -1, "updated_break_d": -1,
            "break_source": "-", "ont_telo_peak_d": -1, "ont_telo_peak_reads": 0,
            "ill_telo_peak_d": -1, "ill_telo_peak_reads": 0, "terminal_telo_len_bp": 0, "cew1_break_grs_bp": -1,
            "recon_tier": "UNASSIGNED", "grs_tail_len": 0, "grs_added_bp": 0, "notes": "-",
        }
        for elbl in ALL_ENDS
    }
    ends_p["I-R"].update({"contig": "I", "distal_tip": "END", "orig_contig_len": len(ctg_s), "sanitized_contig_len": len(ctg_s), "regime": "CLEAN_TIP", "recon_tier": "NO_GERMLINE_READS"})
    plan_p = tmp_path / "plan.json"
    plan_p.write_text(json.dumps({"isolate_id": "T41", "assembly_id": "T41", "ends": ends_p}), encoding="utf-8")

    class _V41Read:
        def __init__(self, qname: str, rs: int, re_pos: int, qseq: str, ct: list[tuple[int, int]], nm: int = 0) -> None:
            self.query_name = qname
            self.reference_name = "I"
            self.reference_start = rs
            self.reference_end = re_pos
            self.query_sequence = qseq
            self.cigartuples = ct
            self.mapping_quality = 60
            self.is_reverse = False
            self.is_unmapped = False
            self.is_secondary = False
            self.is_supplementary = False
            self.is_duplicate = False
            self.is_proper_pair = True
            self.mate_is_unmapped = False
            self.query_qualities = None
            self._nm = nm

        def has_tag(self, k: str) -> bool:
            return k == "NM" and self._nm > 0

        def get_tag(self, k: str) -> int:
            return self._nm

    pool_reads = [
        _V41Read("r_065", 40_000, 41_300, _deterministic_dna(2000, 1403), [(0, 1300), (4, 700)]),  # 0.65 < 0.75
        _V41Read("r_nm", 40_000, 42_000, _deterministic_dna(2000, 1404), [(0, 2000)], nm=500),   # block_id=0.75 < 0.82
        _V41Read("r_clip1k", 40_000, 44_000, _deterministic_dna(5200, 1405), [(0, 4000), (4, 1200)]),  # >=1000 non-telo clip
        _V41Read("r_core_clean", 40_000, 42_000, _deterministic_dna(2000, 1406), [(0, 2000)], nm=20),  # excluded (deep core, clean)
    ]

    class _V41Sam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("I",)
            self.lengths = (len(ctg_s),)

        def __enter__(self) -> "_V41Sam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, until_eof: bool = False):
            return list(pool_reads)

    fake_pysam = types.ModuleType("pysam")
    fake_pysam.AlignmentFile = _V41Sam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam)

    bam_p = tmp_path / "v41.bam"
    bam_p.write_text("bam", encoding="utf-8")
    fq_out = tmp_path / "v41.fq"
    stats_out = tmp_path / "v41.stats.json"
    st = extract_germline_ont_pool(san_fa, plan_p, san_fa, plan_p, bam_p, fq_out, stats_out, min_read_len=1000)
    assert st["n_low_aln"] == 3
    qnames_out = {ln[1:] for ln in fq_out.read_text(encoding="utf-8").splitlines() if ln.startswith("@")}
    assert qnames_out == {"r_065", "r_nm", "r_clip1k"}

    # Fix 6: ALREADY_IN_ASM NOT replaced by <500 bp trapped-telomere stub even if PWM >= 15.0
    cbm_core = "TTGTGGCTTAGGCCAAGCCGGAGCCCAAA"
    soma_stub = _deterministic_dna(14_000, seed=1410) + cbm_core[:14]
    asm_grs = _deterministic_dna(2000, seed=1411)
    ctg_stub = soma_stub + asm_grs
    san_stub_fa = tmp_path / "stub_san.fa"
    write_fasta(san_stub_fa, {"I": ctg_stub})
    ends_stub = {k: dict(v) for k, v in ends_p.items()}
    ends_stub["I-R"].update({
        "contig": "I", "distal_tip": "END", "orig_contig_len": len(ctg_stub),
        "sanitized_contig_len": len(ctg_stub), "orig_diag_class": "GRS_PARTIAL_IN_ASM",
        "regime": "ALREADY_IN_ASM", "orig_break_d": len(asm_grs), "updated_break_d": len(asm_grs),
    })
    plan_stub_p = tmp_path / "plan_stub.json"
    plan_stub_p.write_text(json.dumps({"isolate_id": "TS", "assembly_id": "TS", "ends": ends_stub}), encoding="utf-8")

    stub_tail = cbm_core[14:] + _deterministic_dna(200, seed=1412) + ("TTAGGC" * 15) + _deterministic_dna(100, seed=1413)
    stub_reads = [
        _V41Read(f"sg_{i}", len(soma_stub) - 1000, len(soma_stub), soma_stub[-1000:] + stub_tail, [(0, 1000), (4, len(stub_tail))])
        for i in range(4)
    ]

    class _StubSam:
        def __init__(self, path: str, mode: str) -> None:
            self.references = ("I",)
            self.lengths = (len(ctg_stub),)

        def __enter__(self) -> "_StubSam":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

        def fetch(self, ctg: str, start: int = 0, stop: int | None = None):
            return list(stub_reads)

    fake_pysam_stub = types.ModuleType("pysam")
    fake_pysam_stub.AlignmentFile = _StubSam  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pysam", fake_pysam_stub)
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_map_and_polish_2pass", lambda anc, grs, *a, **kw: ("", grs))

    stub_meta = reconstruct_ends(
        san_stub_fa,
        plan_stub_p,
        bam_p,
        None,
        tmp_path / "stub_out.fa",
        tmp_path / "stub_out.json",
        tmp_path / "stub_w",
        polish_ont_only=True,
        meme_path=REPO_ROOT / "configs" / "motifs" / "nxOscTipu1.1.sfe_foci_r50.meme",
    )
    assert stub_meta["ends"]["I-R"]["recon_tier"] == "ALREADY_IN_ASM"
    assert "CHIMERIC_ASM_REPAIRED_BY_REGIME_B" not in stub_meta["ends"]["I-R"]["notes"]
    assert "LOW_SPAN_OR_SCORE_CHECKED" in stub_meta["ends"]["I-R"]["notes"]

    # Fix 4: Step 1B multi-hop ONT walk repeat filter (<0.35 * max_ovl), dedup, & valid_guides check
    soma_w = _deterministic_dna(20_000, seed=1420)
    grs_w_p1 = _deterministic_dna(5000, seed=1421)
    ext_good = _deterministic_dna(1800, seed=1422) + ("TTAGGC" * 30)
    # 3 reads with 4500 bp overlap (max_ovl=4500 -> min_req_ovl=1575), plus 1 short 1550 bp repeat hit (filtered!),
    # plus 1 discordant >2500bp read that should NOT be chosen as guide
    r_walk_good = grs_w_p1[-4500:] + ext_good
    r_walk_long_bad_guide = grs_w_p1[-4500:] + ext_good[:600] + _deterministic_dna(3000, seed=1423)
    r_repeat_short = grs_w_p1[-1550:] + _deterministic_dna(800, seed=1424)

    san_w_fa = tmp_path / "w_san.fa"
    s4_w_fa = tmp_path / "w_s4.fa"
    write_fasta(san_w_fa, {"I": soma_w})
    write_fasta(s4_w_fa, {"I": soma_w + grs_w_p1})
    ends_w = {k: dict(v) for k, v in ends_p.items()}
    ends_w["I-R"].update({"contig": "I", "distal_tip": "END", "regime": "CLEAN_TIP", "recon_tier": "TIER1_ABPOA_ONT_ILL", "grs_tail_len": len(grs_w_p1), "grs_added_bp": len(grs_w_p1)})
    s4_w_meta = tmp_path / "w_s4.json"
    s4_w_meta.write_text(json.dumps({"isolate_id": "TW", "assembly_id": "TW", "ends": ends_w}), encoding="utf-8")

    fq_w = tmp_path / "w.fq"
    fq_w.write_text(
        f"@wg0\n{r_walk_good}\n+\n{'I' * len(r_walk_good)}\n"
        f"@wg1\n{r_walk_good}\n+\n{'I' * len(r_walk_good)}\n"
        f"@wg2\n{r_walk_good}\n+\n{'I' * len(r_walk_good)}\n"
        f"@wbad_guide\n{r_walk_long_bad_guide}\n+\n{'I' * len(r_walk_long_bad_guide)}\n"
        f"@wrep\n{r_repeat_short}\n+\n{'I' * len(r_repeat_short)}\n",
        encoding="utf-8",
    )

    def _mock_walk_paf(preset: str, ref_fa: Path, query_fa: Path, threads: int = 8, extra_args: tuple[str, ...] = ()):
        if "chim_q" in str(query_fa):
            return []
        tlen = len(load_fasta(ref_fa)["tip"])
        return [
            # Duplicate alignment for wg0 (smaller ovl should be deduped away)
            {"qname": "wg0", "qlen": len(r_walk_good), "qstart": 2000, "qend": 4500, "strand": "+", "tname": "tip", "tlen": tlen, "tstart": tlen - 2500, "tend": tlen, "nmatch": 2400, "alen": 2500, "mapq": 60},
            {"qname": "wg0", "qlen": len(r_walk_good), "qstart": 0, "qend": 4500, "strand": "+", "tname": "tip", "tlen": tlen, "tstart": tlen - 4500, "tend": tlen, "nmatch": 4400, "alen": 4500, "mapq": 60},
            {"qname": "wg1", "qlen": len(r_walk_good), "qstart": 0, "qend": 4500, "strand": "+", "tname": "tip", "tlen": tlen, "tstart": tlen - 4500, "tend": tlen, "nmatch": 4400, "alen": 4500, "mapq": 60},
            {"qname": "wg2", "qlen": len(r_walk_good), "qstart": 0, "qend": 4500, "strand": "+", "tname": "tip", "tlen": tlen, "tstart": tlen - 4500, "tend": tlen, "nmatch": 4400, "alen": 4500, "mapq": 60},
            {"qname": "wbad_guide", "qlen": len(r_walk_long_bad_guide), "qstart": 0, "qend": 4500, "strand": "+", "tname": "tip", "tlen": tlen, "tstart": tlen - 4500, "tend": tlen, "nmatch": 4400, "alen": 4500, "mapq": 60},
            {"qname": "wrep", "qlen": len(r_repeat_short), "qstart": 0, "qend": 1550, "strand": "+", "tname": "tip", "tlen": tlen, "tstart": tlen - 1550, "tend": tlen, "nmatch": 1500, "alen": 1550, "mapq": 60},
        ]

    monkeypatch.setattr(rpc, "_run_minimap2_paf", _mock_walk_paf)
    monkeypatch.setattr(rpc, "run_abpoa_consensus", lambda seqs, wd, tag: seqs[0])
    monkeypatch.setattr(rpc, "_polish_walked_suffix_1pass", lambda anc, suf, reads, wd, tag, threads=8: suf)

    w_out_fa = tmp_path / "w_out.fa"
    extend_germline_grs(
        stage4a_genome=s4_w_fa,
        stage4a_meta_path=s4_w_meta,
        sanitized_fasta=san_w_fa,
        germline_ont_fastq=fq_w,
        flye_assembly=None,
        out_verified_genome=w_out_fa,
        out_recon_meta=tmp_path / "w_out.json",
        out_summary_tsv=tmp_path / "w_out.tsv",
        work_dir=tmp_path / "w_work",
        threads=1,
        target_id="TW",
    )
    assert load_fasta(w_out_fa)["I"] == soma_w + grs_w_p1 + ext_good





