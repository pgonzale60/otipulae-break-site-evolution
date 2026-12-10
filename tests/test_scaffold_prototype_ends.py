"""Regression tests for the post-reconstruction prototype scaffold pass."""

import random
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "popgen"))

from diagnose_insdc_ends import PafRecord
from scaffold_prototype_ends import apply_joins, scan_candidates


def alignment(name, start, end, reverse, left_clip, right_clip, supplementary=False):
    return SimpleNamespace(
        query_name=name, reference_start=start, reference_end=end, is_reverse=reverse,
        cigartuples=[(5 if supplementary else 4, left_clip), (0, end - start),
                     (5 if supplementary else 4, right_clip)],
        is_secondary=False, is_supplementary=supplementary, mapping_quality=60,
        infer_read_length=lambda: left_clip + end - start + right_clip,
    )


class CandidateBam:
    def __init__(self, anchor, candidates, anchor_cut, candidate_cut, reverse_donor):
        self.alignments = {"core": [], **{name: [] for name in candidates}}
        for i in range(8):
            name = f"read{i}"
            read_reverse = i % 2 == 0
            self.alignments["core"].append(alignment(name, anchor_cut, anchor_cut + 1000, read_reverse, 2076, 100))
            for c in candidates:
                donor_start, donor_end = (candidate_cut, candidate_cut + 1000) if reverse_donor else (candidate_cut - 1000, candidate_cut)
                left_clip, right_clip = (2176, 0) if reverse_donor else (0, 2176)
                self.alignments[c].append(alignment(
                    name, donor_start, donor_end, read_reverse != reverse_donor, left_clip, right_clip, True,
                ))

    def fetch(self, name, start, end):
        return (a for a in self.alignments[name] if start < a.reference_end and a.reference_start < end)


@pytest.mark.parametrize("reverse_donor", [False, True])
def test_scaffolds_after_within_isolate_reconstruction(tmp_path, reverse_donor):
    original, working, diagnoses, meta, hits, bam = example(reverse_donor)
    rows = scan_candidates(original, working, diagnoses, meta, set(), hits, bam)
    assert len(rows) == 1
    join = rows[0]
    assert join["status"] == "JOINED"
    assert join["original_anchor_cut_0"] == 6300
    assert join["within_isolate_anchor_cut_0"] == 24_300
    assert join["split_reads"] == 8
    assert join["estimated_gap_bp"] == 1076
    assert join["gap_distal_d"] == 3000
    assert join["candidate_terminal_repeat"] is True
    agp = tmp_path / "test.agp"
    joined = apply_joins(working, rows, agp)
    assert set(joined) == {"core"}
    assert joined["core"] == "GCCTAA" * 500 + "N" * 1076 + working["core"][24_300:]
    assert agp.read_text().splitlines()[2].split("\t")[1:6] == ["3001", "4076", "2", "N", "1076"]


def example(reverse_donor=False, second_donor=False):
    rng = random.Random(19)
    core = "".join(rng.choices("ACGT", k=50_000))
    candidates = ["detached", "competitor"] if second_donor else ["detached"]
    donor = "CG" * 50 + "TTAGGC" * 500 if reverse_donor else "GCCTAA" * 500 + "CG" * 50
    original = {"core": core, **dict.fromkeys(candidates, donor)}
    working = {**original, "core": "A" * 18_000 + core + "ACGT"}
    diagnoses = [{
        "end_label": "IV-L", "chrom": "IV", "side": "L", "contig": "core", "distal_tip": "START",
        "diagnosis_class": "TRUNCATED_BEFORE_BREAK", "break_d": "-1", "break_source": "-",
    }]
    meta = {"ends": {"IV-L": {"grs_tail_len": 18_000, "notes": "TRUNCATED_BEYOND_READ_REACH"}}}
    hits = [PafRecord("core", len(core), 6300, 48_000, "+", "IV", 90_000, 32_500, 75_000, 41000, 42000, 60)]
    donor_cut = 100 if reverse_donor else 3000
    for name in candidates:
        hits.append(PafRecord(
            name, 3100, 100 if reverse_donor else 0, 3100 if reverse_donor else 3000,
            "-" if reverse_donor else "+", "IV", 90_000, 29_400, 32_400, 3000, 3000, 60,
        ))
    bam = CandidateBam(core, candidates, 6300, donor_cut, reverse_donor)
    return original, working, diagnoses, meta, hits, bam


def test_preserves_extended_ends_and_declines_competing_joins():
    original, working, diagnoses, meta, hits, bam = example(second_donor=True)
    rows = scan_candidates(original, working, diagnoses, meta, set(), hits, bam)
    assert [r["status"] for r in rows] == ["AMBIGUOUS", "AMBIGUOUS"]
    assert scan_candidates(original, working, diagnoses, meta, {"IV-L"}, hits, bam) == []
    meta["ends"]["IV-L"]["notes"] = "-"
    assert scan_candidates(original, working, diagnoses, meta, set(), hits, bam) == []
