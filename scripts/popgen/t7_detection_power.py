#!/usr/bin/env python3
"""T7 (#98, issue #327): detection power of the full-CEW1 break-site caller vs read depth.

Reuses the caller rule of p2d_full_cew1_break_caller.py (PR #302/#307) unchanged:
MAPQ >= 20, N_MIN = 5, +/-100 bp canonical window, telomere-side orientation.

Subcommands
  telo      write telomere-repeat reads (audit252 regex) to FASTA           [Farm22, host python3]
  isolate   per-end MAPQ>=20 depth (centre +/-1 kb, retained flank) and telomere-clipped hits
            from one isolate's telomere-only and full-read BAMs              [Farm22, host python3]
  power     subsample telomere-clipped reads at fixed depths (10 seeds) for eligible
            high-depth canonical sites and re-run the caller                 [Farm22, host python3]
  assemble  join audit252 calls with per-end depth; expected detection at each low-depth end
            (local, stdlib only)

Depth unit: mean MAPQ>=20 base depth of the isolate's own mapping (Illumina `sr` or ONT `map-ont`,
as in the audit252 run). Subsampling fraction f = d / D_ref, D_ref = isolate retained-flank depth.
Subsampling telomere reads with probability f equals subsampling all reads with probability f and
then selecting telomere reads, so the ladder is expressed in the same depth units.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import math
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p2d_full_cew1_break_caller import (  # noqa: E402  (caller rule reused unchanged)
    CEW1_CANONICAL_BREAKS,
    ClippedHit,
    classify_end_hits,
    has_junction_telomere,
    load_blacklist_bed,
)

DEPTHS_X = (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0)
N_SEEDS = 10
MIN_MAPQ = 20
N_MIN = 5
CENTRE_HALF_BP = 1000
FLANK_NEAR_BP = 5000
FLANK_FAR_BP = 50000
MIN_SOURCE_DEPTH_X = 20.0
TELO_RE = re.compile(r"(TTAGGC|GCCTAA){2,}")
ORDER = ("I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R")


def open_fastq(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def cmd_telo(a) -> None:
    """Telomere reads, same regex and idx naming as the audit252 extraction."""
    n_in = n_out = 0
    with open(a.out, "w") as out:
        for fq in a.reads:
            with open_fastq(fq) as fh:
                while True:
                    head = fh.readline()
                    if not head:
                        break
                    seq = fh.readline().strip()
                    fh.readline()
                    fh.readline()
                    n_in += 1
                    if TELO_RE.search(seq):
                        n_out += 1
                        out.write(f">{n_in}\n{seq}\n")
    print(f"telo: {n_out} of {n_in} reads", file=sys.stderr)


def wilson(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, centre - half), min(1.0, centre + half))


def mean_depth_mq20(bam, chrom: str, start: int, end: int) -> float:
    total = 0
    for aln in bam.fetch(chrom, start, end):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < MIN_MAPQ:
            continue
        for bs, be in aln.get_blocks():
            s, e = max(bs, start), min(be, end)
            if e > s:
                total += e - s
    return total / (end - start)


def end_windows(clen: int, side: str, dist: int):
    canon = dist if side == "L" else clen - dist
    centre = (max(0, canon - CENTRE_HALF_BP), min(clen, canon + CENTRE_HALF_BP))
    if side == "L":
        ref = (canon + FLANK_NEAR_BP, min(clen, canon + FLANK_FAR_BP))
    else:
        ref = (max(0, canon - FLANK_FAR_BP), canon - FLANK_NEAR_BP)
    return canon, centre, ref


def extract_named_hits(bam, chrom: str, side: str, min_clip_bp=12, max_junction_offset=3,
                       min_coverage=0.90, left_window_bp=100_000, right_window_bp=200_000):
    """Same clip/telomere logic as the caller's extract_end_hits_from_bam, keeping read names."""
    clen = bam.get_reference_length(chrom)
    start, end = (0, min(clen, left_window_bp)) if side == "L" else (max(0, clen - right_window_bp), clen)
    out = []
    for aln in bam.fetch(chrom, start, end):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or not aln.cigartuples:
            continue
        seq = aln.query_sequence or ""
        c0_op, c0_len = aln.cigartuples[0]
        c1_op, c1_len = aln.cigartuples[-1]
        left = c0_op == 4 and c0_len >= min_clip_bp and has_junction_telomere(
            seq[:c0_len], "L", min_clip_bp=min_clip_bp, max_junction_offset=max_junction_offset,
            min_coverage=min_coverage)
        right = c1_op == 4 and c1_len >= min_clip_bp and has_junction_telomere(
            seq[-c1_len:], "R", min_clip_bp=min_clip_bp, max_junction_offset=max_junction_offset,
            min_coverage=min_coverage)
        q, mq = aln.query_name, aln.mapping_quality
        if side == "L":
            if left:
                out.append((q, ClippedHit(aln.reference_start, mq, True)))
            if right:
                out.append((q, ClippedHit(aln.reference_end, mq, False)))
        else:
            if right:
                out.append((q, ClippedHit(aln.reference_end, mq, True)))
            if left:
                out.append((q, ClippedHit(aln.reference_start, mq, False)))
    return out


def cmd_isolate(a) -> None:
    import pysam

    full = pysam.AlignmentFile(a.full_bam, "rb")
    telo = pysam.AlignmentFile(a.telo_bam, "rb")
    bl = load_blacklist_bed(Path(a.blacklist)) if a.blacklist else None
    depth_rows, hit_rows = [], []
    for end in ORDER:
        chrom, side, dist = CEW1_CANONICAL_BREAKS[end]
        clen = full.get_reference_length(chrom)
        canon, centre, ref = end_windows(clen, side, dist)
        c_d = mean_depth_mq20(full, chrom, *centre)
        r_d = mean_depth_mq20(full, chrom, *ref)
        named = extract_named_hits(telo, chrom, side)
        res = classify_end_hits([h for _, h in named], chrom, canon, blacklist=bl)
        for q, h in named:
            hit_rows.append((end, q, h.pos, h.mapq, int(h.distal_side)))
        depth_rows.append({
            "strain": a.strain, "end": end, "chrom": chrom, "side": side, "canon_pos": canon,
            "clen": clen, "centre_start": centre[0], "centre_end": centre[1],
            "ref_start": ref[0], "ref_end": ref[1],
            "centre_mq20_x": f"{c_d:.4f}", "ref_mq20_x": f"{r_d:.4f}",
            "ratio_centre_to_ref": f"{(c_d / r_d) if r_d else float('nan'):.5f}",
            "at_canon_mq20": res["at_canon_mq20"], "at_canon_all": res["at_canon_all"],
            "top_nc_pos": res["top_nc_pos"], "top_nc_cnt": res["top_nc_cnt"],
            "wrong_side_mq20": res["wrong_side_mq20"], "masked_hits_mq20": res["masked_hits_mq20"],
            "call": res["call"],
        })
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cols = list(depth_rows[0].keys())
    with open(out / f"{a.strain}.end_depth.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(depth_rows)
    with open(out / f"{a.strain}.telo_hits.tsv", "w") as fh:
        fh.write("end\tqname\tpos\tmapq\tdistal\n")
        for r in hit_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"isolate {a.strain}: {len(hit_rows)} telomere-clipped hits", file=sys.stderr)


def read_tsv(path: Path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cmd_power(a) -> None:
    d_in = Path(a.in_dir)
    strains = sorted(p.name.replace(".end_depth.tsv", "") for p in d_in.glob("*.end_depth.tsv"))
    src = []
    for s in strains:
        ed = read_tsv(d_in / f"{s}.end_depth.tsv")
        d_ref = sum(float(r["ref_mq20_x"]) for r in ed) / len(ed)
        f1 = {r["end"]: int(r["at_canon_mq20"]) for r in ed}
        canon_map = {r["end"]: int(r["canon_pos"]) for r in ed}
        src.append((s, d_ref, f1, canon_map))
    eligible = [x for x in src if x[1] >= MIN_SOURCE_DEPTH_X]
    print(f"strains {len(src)}, eligible (ref depth >= {MIN_SOURCE_DEPTH_X}x) {len(eligible)}", file=sys.stderr)

    trial = defaultdict(lambda: [0, 0, 0])  # depth -> [n_trials, n_detected, sum_at_canon]
    rate_per_x = []
    site_tab = defaultdict(lambda: [0, 0, 0])  # (strain,end,depth) -> [n, det, sum]
    for s, d_ref, f1, canon_map in eligible:
        ends = [e for e in ORDER if f1.get(e, 0) >= N_MIN]
        for e in ends:
            rate_per_x.append(f1[e] / d_ref)
        hits = read_tsv_hits(d_in / f"{s}.telo_hits.tsv")
        names = sorted({h[1] for h in hits})
        idx = {n: i for i, n in enumerate(names)}
        for seed in range(1, a.n_seeds + 1):
            rng = random.Random(f"{s}|{seed}")
            u = [rng.random() for _ in names]
            for d in DEPTHS_X:
                f = d / d_ref
                per_end = defaultdict(list)
                for end, q, pos, mq, dist in hits:
                    if u[idx[q]] < f:
                        per_end[end].append(ClippedHit(pos, mq, bool(dist)))
                for e in ends:
                    chrom = CEW1_CANONICAL_BREAKS[e][0]
                    canon = canon_map[e]
                    res = classify_end_hits(per_end[e], chrom, canon)
                    det = int(res["at_canon_mq20"] >= N_MIN)
                    trial[d][0] += 1
                    trial[d][1] += det
                    trial[d][2] += res["at_canon_mq20"]
                    t = site_tab[(s, e, d)]
                    t[0] += 1
                    t[1] += det
                    t[2] += res["at_canon_mq20"]

    rate = sorted(rate_per_x)[len(rate_per_x) // 2] if rate_per_x else float("nan")
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "power_curve.tsv", "w", newline="") as fh:
        fh.write("depth_x\tn_trials\tn_detected\tp_detect\tci95_low_wilson\tci95_high_wilson\t"
                 "mean_at_canon_mq20\tpoisson_p_ge5_model\tn_sites\tn_strains\tn_seeds\n")
        for d in DEPTHS_X:
            n, k, sm = trial[d]
            lo, hi = wilson(k, n)
            lam = rate * d
            pois = 1 - sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(N_MIN))
            fh.write(f"{d}\t{n}\t{k}\t{k / n:.4f}\t{lo:.4f}\t{hi:.4f}\t{sm / n:.3f}\t{pois:.4f}\t"
                     f"{len(rate_per_x)}\t{len(eligible)}\t{a.n_seeds}\n")
    with open(out / "power_by_site.tsv", "w", newline="") as fh:
        fh.write("strain\tend\tdepth_x\tn_seeds\tn_detected\tp_detect\tmean_at_canon_mq20\n")
        for (s, e, d), (n, k, sm) in sorted(site_tab.items()):
            fh.write(f"{s}\t{e}\t{d}\t{n}\t{k}\t{k / n:.3f}\t{sm / n:.2f}\n")
    print(f"rate per x (median canonical MQ20 telomere reads per x): {rate:.4f}", file=sys.stderr)


def read_tsv_hits(path: Path):
    out = []
    with open(path) as fh:
        next(fh)
        for line in fh:
            e, q, pos, mq, dist = line.rstrip("\n").split("\t")
            out.append((e, q, int(pos), int(mq), int(dist)))
    return out


def interp(depth: float, curve: list[tuple[float, float]]):
    if depth < curve[0][0]:
        return None
    for (d0, p0), (d1, p1) in zip(curve, curve[1:]):
        if d0 <= depth <= d1:
            return p0 + (p1 - p0) * (depth - d0) / (d1 - d0)
    return curve[-1][1]


def cmd_assemble(a) -> None:
    audit = read_tsv(Path(a.audit))
    depths = {}
    for p in sorted(Path(a.in_dir).glob("*.end_depth.tsv")):
        for r in read_tsv(p):
            depths[(r["strain"], r["end"])] = r
    curve_rows = read_tsv(Path(a.power_curve))
    curve = [(float(r["depth_x"]), float(r["p_detect"])) for r in curve_rows]
    pois_rate = float(a.rate)
    all_rows, low_rows = [], []
    for r in audit:
        key = (r["strain"], r["end"])
        dd = depths.get(key)
        if dd is None:
            continue
        c_x = float(dd["centre_mq20_x"])
        row = {
            "strain": r["strain"], "end": r["end"], "canon_pos": r["canon_pos"],
            "audit_call": r["call"], "audit_at_canon_mq20": r["at_canon_mq20"],
            "audit_at_canon_all": r["at_canon_all"],
            "t7_call": dd["call"], "t7_at_canon_mq20": dd["at_canon_mq20"], "t7_at_canon_all": dd["at_canon_all"],
            "centre_mq20_x": dd["centre_mq20_x"], "ref_mq20_x": dd["ref_mq20_x"],
            "ratio_centre_to_ref": dd["ratio_centre_to_ref"],
        }
        all_rows.append(row)
        if r["call"] == "unresolved" and int(r["at_canon_all"]) == 0:
            emp = interp(c_x, curve)
            lam = pois_rate * c_x
            pois = 1 - sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(5))
            low = dict(row)
            low["expected_p_detect_empirical"] = "NA" if emp is None else f"{emp:.4f}"
            low["expected_p_detect_poisson"] = f"{pois:.4f}"
            low["lambda_canon_mq20_expected"] = f"{lam:.3f}"
            low["informative_nondetection"] = "yes" if pois >= a.informative_p else "no"
            low_rows.append(low)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "all_strain_ends_depth.tsv", all_rows)
    write_tsv(out / "low_depth_ends.tsv", low_rows)
    print(f"ends {len(all_rows)}; low-depth (unresolved, at_canon_all==0) {len(low_rows)}", file=sys.stderr)


def write_tsv(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("telo")
    p.add_argument("--out", required=True)
    p.add_argument("reads", nargs="+")
    p.set_defaults(fn=cmd_telo)

    p = sub.add_parser("isolate")
    p.add_argument("--strain", required=True)
    p.add_argument("--full-bam", required=True)
    p.add_argument("--telo-bam", required=True)
    p.add_argument("--blacklist", default="")
    p.add_argument("--out-dir", required=True)
    p.set_defaults(fn=cmd_isolate)

    p = sub.add_parser("power")
    p.add_argument("--in-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--n-seeds", type=int, default=N_SEEDS)
    p.set_defaults(fn=cmd_power)

    p = sub.add_parser("assemble")
    p.add_argument("--audit", required=True)
    p.add_argument("--in-dir", required=True)
    p.add_argument("--power-curve", required=True)
    p.add_argument("--rate", required=True, help="median canonical MQ20 telomere reads per x (from power)")
    p.add_argument("--informative-p", type=float, default=0.8)
    p.add_argument("--out-dir", required=True)
    p.set_defaults(fn=cmd_assemble)

    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
