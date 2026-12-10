"""Unit tests for the full-CEW1 telomere-healed somatic break-site caller."""

from pathlib import Path

from scripts.popgen.p2d_full_cew1_break_caller import (
    ClippedHit,
    classify_end_hits,
    has_junction_telomere,
    load_blacklist_bed,
)


def test_canonical_and_non_canonical_rules():
    hits = [ClippedHit(27184, 60, True) for _ in range(7)]
    res = classify_end_hits(hits, chrom="I", canon_pos=27184)
    assert res["call"] == "canonical"
    assert res["at_canon_mq20"] == 7

    # Non-canonical inward shift (e.g. JU1796 I-L at 28,763)
    nc_hits = [ClippedHit(28763, 60, True) for _ in range(18)]
    res_nc = classify_end_hits(nc_hits, chrom="I", canon_pos=27184)
    assert res_nc["call"] == "non-canonical"
    assert res_nc["top_nc_pos"] == 28750
    assert res_nc["top_nc_cnt"] == 18


def test_wrong_side_clip_excluded():
    # Proximal-side telomere clips must not trigger a retained-end call
    hits = [ClippedHit(20973, 60, False) for _ in range(12)]
    res = classify_end_hits(hits, chrom="I", canon_pos=27184)
    assert res["call"] == "unresolved"
    assert res["wrong_side_mq20"] == 12
    assert res["top_nc_cnt"] == 0


def test_blacklist_mask_suppresses_itr_peak(tmp_path: Path):
    bed = tmp_path / "mask.bed"
    bed.write_text("III\t12460\t12870\tITR_1\n")
    bl = load_blacklist_bed(bed)
    hits = [ClippedHit(12664, 60, True) for _ in range(10)]
    res = classify_end_hits(hits, chrom="III", canon_pos=16298, blacklist=bl)
    assert res["call"] == "unresolved"
    assert res["masked_hits_mq20"] == 10
    assert res["top_nc_cnt"] == 0


def test_dual_retained_end_call():
    # e.g. DF5062 IV-L: canonical 39,782 + alternative IV-L-a2 26,256
    hits = [ClippedHit(39782, 60, True) for _ in range(15)] + [
        ClippedHit(26256, 60, True) for _ in range(8)
    ]
    res = classify_end_hits(hits, chrom="IV", canon_pos=39782)
    assert res["call"] == "canonical_plus_alt"
    assert res["at_canon_mq20"] == 15
    assert res["top_nc_cnt"] == 8


def test_junction_proximal_strand_correct_telomere():
    # Real L-end healed clip (C-rich GCCTAA/AGCCTA across full clip)
    assert has_junction_telomere("AGCCTAAGCCTAAGCCTAAGCCTAA", "L")
    # Real R-end healed clip (G-rich TTAGGC across full clip)
    assert has_junction_telomere("TTAGGCTTAGGCTTAGGCTTAGGC", "R")
    # Real L-end clip with 1 mismatch in 4 units and 1 bp junction offset
    assert has_junction_telomere("GCCTAAGCCTATGCCTAAGCCTAAT", "L")
    # Pure (GCCTAA)n V:21,239 (common_24) clips from DF5062: >=12 bp pass, <12 bp fail
    v21239_clips = [
        "GCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
        "GCCTAAGCCTAAGCCTAAGCCTA",
        "GCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
        "GCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
        "GCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
        "GCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
        "AGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
        "CCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA",
    ]
    for clip in v21239_clips:
        assert has_junction_telomere(clip, "L")
    assert not has_junction_telomere("GCCTAAGCCTA", "L")  # 11 bp < 12 bp minimum

    # CEZ-138 ONT SV-clip artefact: telomere is 500 bp away from junction
    sv_clip = "GCCTAAGCCTAAGCCTAA" + ("A" * 500) + "TGTCTTCTCGCAATCCTTTATGACGTCTTTTCCCAG"
    assert not has_junction_telomere(sv_clip, "L")
    # X:54,422 polymorphic insertion (CEZ-107 / DF5103 wrong-strand & DF5110 2x GCCTAA at junction)
    xl54422_clip = "CGTCGAACGAACACTTAGGCTTAGGCTTGCTGGCTTAGGTCGCTGTCATGTTGCCCTAGAAGGGCCTAAGCTAAGTCTAAG"
    df5110_xl54422_clip = "CGTCGAACGAACACTTAGGCTTAGGCTTGCTGGCTTAGGTCGCTGTCATGTTGCCCTAGAAGGGCCTAAGCCTAAGCTAAGTCTAAG"
    assert not has_junction_telomere(xl54422_clip, "L")
    assert not has_junction_telomere(df5110_xl54422_clip, "L")
    # DF5062 V:21,141 polymorphic SV breakpoint (2x GCCTAA at junction + non-telomeric upstream DNA)
    df5062_v21141_long = "CCTATCTTTTAAAGGCCACTATGTAAGAGGTATGTAAAAACAATAGTAATAGACAAATGTGATATGATGCGATTGTCCTTAATGTATGTGCCTAAGCCTAAGAAGCCTAAG"
    df5062_v21141_short = "TAATTTATGTGCCTAAGCCTAAGAAGCCTAAG"
    assert not has_junction_telomere(df5062_v21141_long, "L")
    assert not has_junction_telomere(df5062_v21141_short, "L")
    # Remaining non-telomeric artefacts from #305 audit: CEZ-166 IV-L (offset=4), CEZ-166 X-L, DF5123 II-R
    assert not has_junction_telomere("ATGCAGCAAAGCTGCAATGAAGCCTAAGCAAGCCTAAGCCTAAGACAA", "L")
    assert not has_junction_telomere("TTGTCTTTACTTTATGTGCCTAAGCCTAAGC", "L")
    assert not has_junction_telomere("GGCTTAGGCTTAGGCACATAAAGTATGGACAATCGCATAAT", "R")


def test_issue305_recovered_true_healed_clips():
    # Failure class 1: Illumina TruSeq adapter at distal clip tip (CEZ-083 IV-R & CEZ-263 X-L)
    assert has_junction_telomere("TTAGGCTTAGGCAGATCGGAAGAGCACACGTCTGAACTCCAGTCACGT", "R")
    assert has_junction_telomere("TCCGATCTCCTAAGCCTAAGCCTAAGCCTAAGC", "L")
    # Failure class 2: Genuine >=4-unit telomere run with distal G-quadruplex phasing tail (CEZ-224 X-R)
    assert has_junction_telomere(
        "TAGGCTTAGGCTTAGGCTTAGGCTTAGGCTTAGGCTTAGGCTTGGGCGAGGGCGTGGGCGATGGCGAGGGCTG", "R"
    )
    # Failure class 3: Telomere-telomere foldback at distal tip after 4-unit junction run (DF5111 X-L)
    assert has_junction_telomere("TAGGCTTAGGCTTAGGCTTAGGCTTAGGCTAAGCCTAAGCCTAAGCCTAC", "L")
    # Failure class 4: True END-seq alternative (DF5062 IV-L 26,256 = chrIV-L-a2) with >=4-unit run + noisy tail
    assert has_junction_telomere(
        "ATCCCCAAGGATCAGCCTAACCATACGCCTAAGCACTAGCCTTAGCCTAAGCCTAAGCCTAAGCCTAAGCCTAAGCCTA", "L"
    )


def test_canonical_low_mapq_class():
    # >=5 canonical reads only at MAPQ < 20 -> canonical_low_mapq (not unresolved)
    hits = [ClippedHit(30663, 0, True) for _ in range(10)] + [
        ClippedHit(30663, 60, True) for _ in range(3)
    ]
    res = classify_end_hits(hits, chrom="V", canon_pos=30663)
    assert res["call"] == "canonical_low_mapq"
    assert res["at_canon_mq20"] == 3
    assert res["at_canon_all"] == 13

    # 1-4 canonical reads -> unresolved
    few = [ClippedHit(30663, 0, True) for _ in range(4)]
    res_few = classify_end_hits(few, chrom="V", canon_pos=30663)
    assert res_few["call"] == "unresolved"
