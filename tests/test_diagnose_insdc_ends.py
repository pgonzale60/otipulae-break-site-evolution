"""Unit tests for scripts/popgen/diagnose_insdc_ends.py."""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
POPGEN_DIR = REPO_ROOT / "scripts" / "popgen"
if str(POPGEN_DIR) not in sys.path:
    sys.path.insert(0, str(POPGEN_DIR))

from diagnose_insdc_ends import (  # noqa: E402
    classify_chromosome_end,
    detect_best_step_change,
    extract_distal_clip_slices,
    is_telo_clip,
    load_targets,
    scan_telomere_tracts,
)


def _deterministic_dna(length: int, seed: int = 1) -> str:
    bases = "ACGT"
    out = []
    x = seed
    for _ in range(length):
        x = (1103515245 * x + 12345) & 0x7FFFFFFF
        out.append(bases[(x >> 16) & 3])
    return "".join(out)


def test_scan_telomere_tracts_rotations_imperfect_and_decoys() -> None:
    # Exact + rotation (TAGGCT x 4 = 24 bp) at left tip, imperfect - strand at right tip
    body = _deterministic_dna(5000, seed=7)
    seq = ("TAGGCT" * 4) + body + ("GCCTAA" * 3 + "G" + "GCCTAA" * 3)
    tracts = scan_telomere_tracts(seq)
    assert len(tracts) == 2
    assert tracts[0]["strand"] == "+"
    assert tracts[0]["matched_bp"] >= 24
    assert tracts[0]["position_class"] == "TERMINAL_LEFT"
    assert tracts[1]["strand"] == "-"
    assert tracts[1]["matched_bp"] >= 36
    assert tracts[1]["position_class"] == "TERMINAL_RIGHT"

    # 18 bp minimum passes; 12 bp fails; GC decoy fails
    assert len(scan_telomere_tracts("TTAGGC" * 3)) == 1
    assert len(scan_telomere_tracts("TTAGGC" * 2)) == 0
    decoy = "GGGGCC" * 10 + "TTAGGG" * 10 + ("TTAGGC" + "A" * 25) * 4
    assert len(scan_telomere_tracts(decoy)) == 0


def test_scan_telomere_tracts_subterminal_and_deep_internal() -> None:
    seq = (
        _deterministic_dna(10_000, seed=11)
        + ("GCCTAA" * 5)
        + _deterministic_dna(250_000, seed=13)
        + ("TTAGGC" * 5)
        + _deterministic_dna(250_000, seed=17)
    )
    tracts = scan_telomere_tracts(seq)
    pos_classes = [t["position_class"] for t in tracts]
    assert "SUBTERMINAL_INTERNAL" in pos_classes
    assert "DEEP_INTERNAL" in pos_classes


def test_clip_orientation_start_and_end_excludes_chimeras() -> None:
    contig_len = 100_000
    foreign = _deterministic_dna(600, seed=101)
    grs = _deterministic_dna(800, seed=202)
    aligned = _deterministic_dna(500, seed=303)

    # 1) START tip: expected canonical telomere is "-" (GCCTAA)
    # 1a. Somatic telomere read
    seq_soma_start = ("GCCTAA" * 8) + aligned
    sl = extract_distal_clip_slices(seq_soma_start, [(4, 48), (0, 500)], 500, 1000, contig_len, "START")
    assert sl is not None
    d_clip, clen, prox, adj, outward = sl
    assert d_clip == 500 and clen == 48
    assert is_telo_clip(prox, adj, "-")
    assert not is_telo_clip(prox, adj, "+")

    # 1b. Telomere-ligated chimera at START (foreign + GCCTAA right next to aligned flank)
    seq_chim_start = foreign + ("GCCTAA" * 6) + aligned
    sl_c = extract_distal_clip_slices(seq_chim_start, [(4, 636), (0, 500)], 500, 1000, contig_len, "START")
    assert sl_c is not None
    _, _, prox_c, adj_c, _ = sl_c
    # Must classify as TELO_CLIP so it is NEVER counted as NON_TELO_CLIP
    assert is_telo_clip(prox_c, adj_c, "-")

    # 1c. Genuine germline read at START reaching distal germline telomere (GCCTAA at far left + 800bp GRS)
    seq_germ_start = ("GCCTAA" * 8) + grs + aligned
    sl_g = extract_distal_clip_slices(seq_germ_start, [(4, 848), (0, 500)], 500, 1000, contig_len, "START")
    assert sl_g is not None
    _, _, prox_g, adj_g, outward_g = sl_g
    assert not is_telo_clip(prox_g, adj_g, "-")
    assert len(scan_telomere_tracts(outward_g, min_matched_bp=18, min_density=0.50, allowed_strands=("-",))) == 1

    # 2) END tip: expected canonical telomere is "+" (TTAGGC)
    # 2a. Somatic telomere read
    seq_soma_end = aligned + ("TTAGGC" * 8)
    sl_e = extract_distal_clip_slices(seq_soma_end, [(0, 500), (4, 48)], contig_len - 1000, contig_len - 500, contig_len, "END")
    assert sl_e is not None
    d_clip_e, _, prox_e, adj_e, _ = sl_e
    assert d_clip_e == 500
    assert is_telo_clip(prox_e, adj_e, "+")

    # 2b. Telomere-ligated chimera at END (aligned + TTAGGC + foreign)
    seq_chim_end = aligned + ("TTAGGC" * 6) + foreign
    sl_ce = extract_distal_clip_slices(seq_chim_end, [(0, 500), (4, 636)], contig_len - 1000, contig_len - 500, contig_len, "END")
    assert sl_ce is not None
    assert is_telo_clip(sl_ce[2], sl_ce[3], "+")

    # 2c. Genuine germline read at END reaching distal germline telomere (aligned + 800bp GRS + TTAGGC at far right)
    seq_germ_end = aligned + grs + ("TTAGGC" * 8)
    sl_ge = extract_distal_clip_slices(seq_germ_end, [(0, 500), (4, 848)], contig_len - 1000, contig_len - 500, contig_len, "END")
    assert sl_ge is not None
    assert not is_telo_clip(sl_ge[2], sl_ge[3], "+")
    assert len(scan_telomere_tracts(sl_ge[4], min_matched_bp=18, min_density=0.50, allowed_strands=("+",))) == 1


def _make_end_inputs(
    n_bins: int = 400,
    ont_bins: list[float] | None = None,
    ont_all_bins: list[float] | None = None,
    ill_bins: list[float] | None = None,
    tracts: list[dict] | None = None,
    ont_telo: list[dict] | None = None,
    ont_nontelo: list[dict] | None = None,
    ill_telo: list[dict] | None = None,
    spans: list[tuple[int, int]] | None = None,
    chimeric: bool = False,
    contig: str = "ctg1",
):
    w = n_bins * 250
    spec = {
        "isolate_id": "TEST",
        "assembly_id": "TEST_ASM",
        "end_label": "I-L",
        "chrom": "I",
        "side": "L",
        "contig": contig,
        "contig_len": 1_000_000 if contig != "-" else 0,
        "distal_tip": "START" if contig != "-" else "-",
        "main_strand": "+" if contig != "-" else "-",
        "anchor_conf": "HIGH" if contig != "-" else "NONE",
        "distal_unaligned_overhang_bp": 0,
        "cew1_aligned_past_break_bp": 0,
        "chimeric_distal_fusion": chimeric,
        "distal_other_chr_hit": "-",
    }
    ont_end = None if contig == "-" else {
        "W": w,
        "bins_filt": ont_bins if ont_bins is not None else [50.0] * n_bins,
        "bins_all": ont_all_bins if ont_all_bins is not None else (ont_bins if ont_bins is not None else [50.0] * n_bins),
        "telo_events": ont_telo or [],
        "nontelo_events": ont_nontelo or [],
        "span_intervals": spans or [],
    }
    ill_end = None if (contig == "-" or ill_bins is None) else {
        "W": w,
        "bins_filt": ill_bins,
        "bins_all": ill_bins,
        "telo_events": ill_telo or [],
        "nontelo_events": [],
        "span_intervals": [],
    }
    return spec, tracts or [], ont_end, ill_end


def test_classify_all_eight_classes() -> None:
    # 1. UNASSIGNED_OR_BROKEN (missing contig and chimeric)
    spec, tr, oe, ie = _make_end_inputs(contig="-")
    assert classify_chromosome_end(spec, tr, oe, ie, 50.0, 50.0, 27183)[0]["diagnosis_class"] == "UNASSIGNED_OR_BROKEN"
    spec, tr, oe, ie = _make_end_inputs(chimeric=True)
    assert classify_chromosome_end(spec, tr, oe, ie, 50.0, 50.0, 27183)[0]["diagnosis_class"] == "UNASSIGNED_OR_BROKEN"

    # 2. GRS_COMPLETE_IN_ASM (terminal telomere + GRS low depth + break at 25 kb + distant non-artifact ITS)
    ont_grs = [8.0] * 100 + [50.0] * 300
    ill_grs = [6.0] * 100 + [50.0] * 300
    tr_grs = [
        {"start": 0, "end": 500, "strand": "-", "tract_len": 500, "matched_bp": 500, "density": 1.0},
        # True interstitial telomere inside GRS far from break (10 kb away) at low depth -> should NOT trigger artifact
        {"start": 10_000, "end": 10_042, "strand": "-", "tract_len": 42, "matched_bp": 42, "density": 1.0},
    ]
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=ont_grs,
        ill_bins=ill_grs,
        ont_telo=[{"d_clip": 25_000, "clip_len": 60}] * 5,
        spans=[(24_000, 26_000)] * 4,
    )
    row_comp, _ = classify_chromosome_end(spec, tr_grs, oe, ie, 50.0, 50.0, 27183)
    assert row_comp["diagnosis_class"] == "GRS_COMPLETE_IN_ASM"
    assert row_comp["has_any_internal_telo"] is True
    assert row_comp["break_d"] == 25_000

    # 3. GRS_PARTIAL_IN_ASM (internal break at 15 kb, NO terminal telomere)
    ont_part = [8.0] * 60 + [50.0] * 340
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=ont_part,
        ont_telo=[{"d_clip": 15_000, "clip_len": 60}] * 4,
        spans=[(14_000, 16_000)] * 3,
    )
    assert classify_chromosome_end(spec, [], oe, ie, 50.0, 0.0, 27183)[0]["diagnosis_class"] == "GRS_PARTIAL_IN_ASM"

    # 4. INTERNAL_TELO_ARTIFACT (internal telomere near break / high pileup)
    tr_art = [{"start": 14_800, "end": 14_920, "strand": "-", "tract_len": 120, "matched_bp": 120, "density": 1.0}]
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=ont_part,
        ont_telo=[{"d_clip": 15_000, "clip_len": 60}] * 4,
        spans=[(14_000, 16_000)] * 3,
    )
    assert classify_chromosome_end(spec, tr_art, oe, ie, 50.0, 0.0, 27183)[0]["diagnosis_class"] == "INTERNAL_TELO_ARTIFACT"

    # 5. SOMATIC_TELO_IN_ASM (terminal telomere + immediate somatic depth + germline NON_TELO_CLIP at edge)
    tr_som = [{"start": 0, "end": 300, "strand": "-", "tract_len": 300, "matched_bp": 300, "density": 1.0}]
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=[50.0] * 400,
        ont_nontelo=[{"d_clip": 305, "clip_len": 4000, "has_distal_germ_telo": True, "has_sa_tag": False}] * 3,
    )
    row_st, _ = classify_chromosome_end(spec, tr_som, oe, ie, 50.0, 0.0, 27183)
    assert row_st["diagnosis_class"] == "SOMATIC_TELO_IN_ASM"
    assert row_st["germ_nontelo_ont_clips_at_telo_or_tip"] == 3
    assert row_st["germ_nontelo_with_distal_telo"] == 3

    # 6. RDNA_OR_REPEAT_COMPLEX (no break, no terminal telomere, >= 3x depth)
    spec, _, oe, ie = _make_end_inputs(ont_bins=[250.0] * 120 + [50.0] * 280)
    assert classify_chromosome_end(spec, [], oe, ie, 50.0, 0.0, 27183)[0]["diagnosis_class"] == "RDNA_OR_REPEAT_COMPLEX"

    # 7. SOMATIC_BREAK_NO_TELO (no terminal telomere, tip TELO_CLIP peak)
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=[50.0] * 400,
        ont_telo=[{"d_clip": 10, "clip_len": 60}] * 5,
    )
    assert classify_chromosome_end(spec, [], oe, ie, 50.0, 0.0, 27183)[0]["diagnosis_class"] == "SOMATIC_BREAK_NO_TELO"

    # 8. TRUNCATED_BEFORE_BREAK (no terminal telomere, no tip TELO_CLIP)
    spec, _, oe, ie = _make_end_inputs(ont_bins=[50.0] * 400)
    assert classify_chromosome_end(spec, [], oe, ie, 50.0, 0.0, 27183)[0]["diagnosis_class"] == "TRUNCATED_BEFORE_BREAK"


def test_list_targets_real_registry() -> None:
    registry = REPO_ROOT / "registry" / "taxa" / "Oscheius_tipulae.json"
    rows = load_targets(registry)
    assert len(rows) == 21
    assert rows[0].idx == 1
    assert rows[0].isolate_id == "CEW1"
    assert rows[0].assembly_id == "nxOscTipu1.primary"
    assert rows[0].preexisting_ont_bam.endswith("nxOscTipu1.1.ont.bam")
    assert rows[0].illumina_accession == "SRR21641100"

    by_iso = {r.isolate_id: r for r in rows}
    assert by_iso["DF5062"].illumina_accession == "SRR24686397"
    assert by_iso["CEZ-138"].illumina_accession == "SRR24686406"
    assert by_iso["CEZ-138"].illumina_dir != "-"
    assert by_iso["CEZ-224"].insdc_accession == "GCA_037178965.1"


def test_foldback_large_internal_telo_and_edge_window() -> None:
    # 1. Palindromic fold-back with MAPQ=0 collapse: ont_rel drops while ont_all_rel stays somatic.
    ont_filt = [7.5] * 84 + [50.0] * 316
    ont_all = [42.5] * 84 + [50.0] * 316
    ont_rel = [x / 50.0 for x in ont_filt]
    ont_all_rel = [x / 50.0 for x in ont_all]
    assert detect_best_step_change(ont_rel, ont_all_rel, [], set(), min_d=500, max_d=95_000, bin_bp=250) is None

    tr_fb = [
        {"start": 20_400, "end": 21_000, "strand": "+", "tract_len": 600, "matched_bp": 600, "density": 1.0},
        {"start": 21_000, "end": 21_600, "strand": "-", "tract_len": 600, "matched_bp": 600, "density": 1.0},
    ]
    spec, _, oe, ie = _make_end_inputs(ont_bins=ont_filt, ont_all_bins=ont_all)
    row_fb, prof_fb = classify_chromosome_end(spec, tr_fb, oe, ie, 50.0, 0.0, 27183)
    assert row_fb["diagnosis_class"] == "INTERNAL_TELO_ARTIFACT"
    assert row_fb["internal_telo_subtype"] == "PALINDROMIC_FOLDBACK"
    assert prof_fb["internal_telo_subtype"] == "PALINDROMIC_FOLDBACK"

    # 2. Single-strand large internal telomere (>= 400 bp, no break) -> LARGE_INTERNAL_TELO
    tr_large = [{"start": 7400, "end": 8000, "strand": "+", "tract_len": 600, "matched_bp": 600, "density": 1.0}]
    spec, _, oe, ie = _make_end_inputs(ont_bins=[50.0] * 400)
    row_lg, _ = classify_chromosome_end(spec, tr_large, oe, ie, 50.0, 0.0, 27183)
    assert row_lg["diagnosis_class"] == "INTERNAL_TELO_ARTIFACT"
    assert row_lg["internal_telo_subtype"] == "LARGE_INTERNAL_TELO"

    # 3. 202 bp single-strand interstitial telomere inside true GRS -> stays GRS_COMPLETE_IN_ASM
    ont_grs = [8.0] * 240 + [50.0] * 160
    ill_grs = [6.0] * 240 + [50.0] * 160
    tr_its = [
        {"start": 0, "end": 500, "strand": "-", "tract_len": 500, "matched_bp": 500, "density": 1.0},
        {"start": 34_700, "end": 34_902, "strand": "+", "tract_len": 202, "matched_bp": 202, "density": 1.0},
    ]
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=ont_grs,
        ill_bins=ill_grs,
        ont_telo=[{"d_clip": 60_000, "clip_len": 60}] * 6,
        spans=[(59_000, 61_000)] * 5,
    )
    row_its, _ = classify_chromosome_end(spec, tr_its, oe, ie, 50.0, 50.0, 147653)
    assert row_its["diagnosis_class"] == "GRS_COMPLETE_IN_ASM"
    assert row_its["internal_telo_subtype"] == "-"

    # 4. Edge NON_TELO_CLIP reads 400 bp from terminal_end_d are counted (+/-500 bp window)
    tr_som = [{"start": 0, "end": 1000, "strand": "-", "tract_len": 1000, "matched_bp": 1000, "density": 1.0}]
    spec, _, oe, ie = _make_end_inputs(
        ont_bins=[50.0] * 400,
        ont_nontelo=[{"d_clip": 1400, "clip_len": 3500, "has_distal_germ_telo": True, "has_sa_tag": False}] * 4,
    )
    row_edge, _ = classify_chromosome_end(spec, tr_som, oe, ie, 50.0, 0.0, 27183)
    assert row_edge["diagnosis_class"] == "SOMATIC_TELO_IN_ASM"
    assert row_edge["germ_nontelo_ont_clips_at_telo_or_tip"] == 4

