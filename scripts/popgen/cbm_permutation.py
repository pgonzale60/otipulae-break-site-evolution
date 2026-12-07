#!/usr/bin/env python3
"""Fit the 33-bp CBM PWM on the canonical break windows, score all CEW1 break windows, and
repeat the identical fit on matched pseudo-site sets."""

import argparse
import csv
import ctypes
import hashlib
import json
import math
import re
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from cbm_family_heldout import codes_of, load_pwm, read_bg
from cbm_frame_1p2 import Lifter, rc, write
from cbm_min_substitutions import read_fasta

RESULTS = Path(__file__).resolve().parents[2] / "results/UNFROZEN/popgen/break_motif_origin"
RADIUS = 25
WIDTH = 2 * RADIUS + 1
CORE = slice(RADIUS - 16, RADIUS + 17)
TERMINAL_BP = 150_000
GC_TOLERANCE = 5
REPEAT_TOLERANCE = 5
N_PERMUTATIONS = 1000
SEED = 41198
EPSILON = 1e-9
MOTIF_WIDTH = 33
TELOMERE_WORDS = sorted({
    ((unit + unit)[offset:offset + len(unit)]) * 2
    for unit in ("TTAGGC", "GCCTAA") for offset in range(len(unit))
})
TELOMERE = re.compile("(?=" + "|".join(TELOMERE_WORDS) + ")")


@dataclass(frozen=True)
class Window:
    name: str
    contig: str
    start: int
    left_arm: bool
    family: str
    seq: str
    gc: int
    repeat: int

    @property
    def has_telomere_repeat(self):
        return TELOMERE.search(self.seq) is not None


def gc_count(seq):
    return seq.count("G") + seq.count("C")


def rolling_count(marked, width=WIDTH):
    cumulative = np.insert(np.cumsum(marked, dtype=np.int32), 0, 0)
    return cumulative[width:] - cumulative[:-width]


def load_repeat_masks(genome, bed, edits):
    masks = {contig: np.zeros(len(seq), dtype=bool) for contig, seq in genome.items()}
    lift = Lifter(edits) if edits else None
    rows = 0
    with bed.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track")):
                continue
            contig, start, end = line.split()[:3]
            if contig not in genome:
                continue
            start, end = int(start), int(end)
            if lift:
                start, end = lift(contig, start + 1) - 1, lift(contig, end + 1) - 1
            if not 0 <= start <= end <= len(masks[contig]):
                raise ValueError(f"Invalid repeat BED interval after lift: {line.strip()}")
            masks[contig][start:end] = True
            rows += 1
    if not rows:
        raise ValueError("No repeat BED intervals match the assembly contigs")
    return masks


def make_window(name, contig, start, left_arm, family, genome, repeat):
    seq = genome[contig][start:start + WIDTH]
    if left_arm:
        seq = rc(seq)
    return Window(name, contig, start, left_arm, family, seq, gc_count(seq), repeat)


def observed_windows(genome, masks, sites):
    """Return the oriented site windows and the names of the canonical (training) sites."""
    windows = []
    canonical = set()
    with sites.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            contig = row["contig"]
            start = int(row["pos_nxOscTipu1.2"]) - 1 - RADIUS
            if not 0 <= start <= len(genome[contig]) - WIDTH:
                raise ValueError(f"Site window outside the reference: {row['site_id']}")
            window = make_window(
                row["site_id"], contig, start, row["end"].endswith("-L"),
                row["family"], genome, int(masks[contig][start:start + WIDTH].sum()),
            )
            if set(window.seq) - set("ACGT"):
                raise ValueError(f"Ambiguous base in observed window: {window.name}")
            windows.append(window)
            if row["canonical"] == "True":
                canonical.add(window.name)
    if not windows or len({window.name for window in windows}) != len(windows):
        raise ValueError("Expected a nonempty site table with unique site IDs")
    if not canonical:
        raise ValueError("Expected canonical sites to fit the motif on")
    return windows, canonical


def candidate_pools(genome, masks, sites):
    """Draw native sequence from the corresponding arm, outside all known break windows."""
    by_contig = defaultdict(list)
    for site in sites:
        by_contig[site.contig].append(site.start)
    by_arm = {}
    pools = {}
    for site in sites:
        arm = (site.contig, site.left_arm)
        if arm not in by_arm:
            seq = genome[site.contig]
            lo = 0 if site.left_arm else max(0, len(seq) - TERMINAL_BP)
            hi = min(len(seq), TERMINAL_BP) if site.left_arm else len(seq)
            code = codes_of(seq[lo:hi])
            starts = np.arange(lo, hi - WIDTH + 1)
            eligible = rolling_count(code == 4) == 0
            for real_start in by_contig[site.contig]:
                eligible &= np.abs(starts - real_start) >= WIDTH
            repeats = rolling_count(masks[site.contig][lo:hi])
            gc = rolling_count((code == 1) | (code == 2))
            tandem_starts = np.zeros(len(code), dtype=bool)
            for match in TELOMERE.finditer(seq[lo:hi]):
                tandem_starts[match.start()] = True
            has_telomere = rolling_count(
                tandem_starts[:len(code) - len(TELOMERE_WORDS[0]) + 1],
                WIDTH - len(TELOMERE_WORDS[0]) + 1,
            ) > 0
            by_arm[arm] = starts, eligible, repeats, gc, has_telomere, lo
        starts, eligible, repeats, gc, has_telomere, lo = by_arm[arm]
        valid = eligible & (np.abs(repeats - site.repeat) <= REPEAT_TOLERANCE)
        valid &= np.abs(gc - site.gc) <= GC_TOLERANCE
        valid &= has_telomere == site.has_telomere_repeat
        pools[site.name] = starts[valid], repeats, lo
        if not valid.any():
            raise ValueError(f"No GC/repeat-matched terminal windows for {site.name}")
    return pools


def pseudo_sites(replicate, sites, pools, genome):
    """Draw matched, nonoverlapping windows; plant one shared core per repeated family."""
    rng = np.random.default_rng(np.random.SeedSequence([SEED, replicate]))
    groups = defaultdict(list)
    for site in sites:
        groups[site.family].append(site)
    for _ in range(100):
        windows = {}
        used = defaultdict(list)
        for family in sorted(groups.values(), key=lambda group: -len(group)):
            shared = None
            for member, site in enumerate(family):
                candidates, counts, lo = pools[site.name]
                for start in rng.choice(candidates, size=min(256, len(candidates)), replace=False):
                    start = int(start)
                    if any(abs(start - other) < WIDTH for other in used[site.contig]):
                        continue
                    window = make_window(
                        site.name, site.contig, start, site.left_arm, site.family,
                        genome, int(counts[start - lo]),
                    )
                    if member == 0:
                        shared = window.seq[CORE]
                    else:
                        seq = window.seq[:CORE.start] + shared + window.seq[CORE.stop:]
                        gc = gc_count(seq)
                        if abs(gc - site.gc) > GC_TOLERANCE:
                            continue
                        window = replace(window, seq=seq, gc=gc)
                    if window.has_telomere_repeat != site.has_telomere_repeat:
                        continue
                    windows[site.name] = window
                    used[site.contig].append(start)
                    break
                else:
                    break
        if len(windows) == len(sites):
            return [windows[site.name] for site in sites]
    raise RuntimeError(f"Could not draw a complete control set for replicate {replicate}")


def exclusions(windows, width, n_starts):
    """Mask every start whose scoring window overlaps a target, including planted edges."""
    intervals = []
    for window in sorted(windows, key=lambda win: win.start):
        lo = max(0, window.start - width + 1)
        hi = min(n_starts, window.start + WIDTH)
        if intervals and lo <= intervals[-1][1]:
            intervals[-1][1] = max(intervals[-1][1], hi)
        elif lo < hi:
            intervals.append([lo, hi])
    return np.array(intervals, dtype=np.int64)


def load_scanner(out):
    source = Path(__file__).with_name("cbm_permutation_scan.c")
    binary = out / "scan.so"
    subprocess.run(["cc", "-O3", "-shared", "-fPIC", str(source), "-o", str(binary)], check=True)
    scanner = ctypes.CDLL(str(binary)).cbm_max_score
    scanner.argtypes = [
        np.ctypeslib.ndpointer(np.uint8, flags="C_CONTIGUOUS"), ctypes.c_size_t,
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"), ctypes.c_size_t,
        np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS"), ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int64),
    ]
    scanner.restype = ctypes.c_double
    return scanner


def background_max(scanner, codes, windows, pwm):
    by_contig = defaultdict(list)
    for window in windows:
        by_contig[window.contig].append(window)
    best = (-math.inf, "", -1, "")
    for strand, matrix in [("+", pwm), ("-", pwm[::-1, ::-1])]:
        order = np.argsort(-np.ptp(matrix, axis=1), kind="stable").astype(np.int32)
        suffix_max = np.append(np.cumsum(matrix.max(axis=1)[order][::-1])[::-1], 0)
        padded = np.column_stack((matrix, np.full(len(pwm), -np.inf)))
        for contig, code in codes.items():
            n_starts = len(code) - len(pwm) + 1
            if n_starts <= 0:
                continue
            excluded = exclusions(by_contig[contig], len(pwm), n_starts)
            pos = ctypes.c_int64()
            value = scanner(code, len(code), padded, order, suffix_max, len(pwm),
                            excluded, len(excluded), ctypes.byref(pos))
            if value > best[0]:
                best = (value, contig, pos.value, strand)
    return best


def site_max(seq, pwm):
    windows = np.lib.stride_tricks.sliding_window_view(codes_of(seq), len(pwm))
    columns = np.arange(len(pwm))
    return max(float(matrix[columns, windows].sum(axis=1).max()) for matrix in (pwm, pwm[::-1, ::-1]))


def run_dataset(meme, bg_file, bg, scanner, codes, windows, fit_names, replicate, work_root):
    """Fit one fixed-width motif on the windows named in fit_names (oriented, no -revcomp, as
    for the paper's PWM), then score every window of the set against the genome outside it."""
    with TemporaryDirectory(prefix=f"meme-{replicate}-", dir=work_root) as work:
        work = Path(work)
        fa = work / "sites.fa"
        fa.write_text("".join(f">{window.name}\n{window.seq}\n" for window in windows if window.name in fit_names))
        discovered = subprocess.run(
            [meme, str(fa), "-dna", "-nmotifs", "1", "-mod", "zoops", "-w", str(MOTIF_WIDTH),
             "-bfile", str(bg_file), "-text", "-nostatus"],
            capture_output=True, text=True,
        )
        if discovered.returncode:
            raise RuntimeError(f"MEME failed for set {replicate}: {discovered.stderr}")
        motif = re.search(r"^MOTIF (\S+) .*E-value =\s+(\S+)", discovered.stdout, re.M)
        if not motif:
            raise ValueError(f"MEME did not report a PWM for set {replicate}")
        motif_text = work / "meme.txt"
        motif_text.write_text(discovered.stdout)
        pwm = load_pwm(motif_text, bg)
        if replicate == 0:
            (work_root / "observed_meme.txt").write_text(discovered.stdout)
    positive = [site_max(window.seq, pwm) for window in windows]
    best, contig, start, strand = background_max(scanner, codes, windows, pwm)
    if not math.isfinite(best):
        raise ValueError(f"No valid background windows scored for set {replicate}")
    weakest = min(positive)
    weights = np.exp2(pwm) * bg
    row = {
        "replicate": replicate, "consensus": motif[1], "meme_evalue": motif[2],
        "width": len(pwm), "information_bits": float((weights * pwm).sum()),
        "weakest_site": weakest,
        "weakest_fit_site": min(s for w, s in zip(windows, positive) if w.name in fit_names),
        "weakest_unfit_site": min((s for w, s in zip(windows, positive) if w.name not in fit_names), default=math.nan),
        "best_non_site": best, "margin_bits": weakest - best,
        "best_non_site_contig": contig, "best_non_site_start_0based": start,
        "best_non_site_strand": strand, "separates_all_windows": weakest > best + EPSILON,
    }
    placements = [
        dict(site=window.name, family=window.family, contig=window.contig,
             start_0based=window.start, arm="L" if window.left_arm else "R", fit=window.name in fit_names,
             gc_bases=window.gc, annotated_repeat_bases=window.repeat,
             tandem_telomere=window.has_telomere_repeat, best_score=score)
        for window, score in zip(windows, positive)
    ]
    return row, placements


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genome", type=Path, help="Uncompressed nxOscTipu1.2 primary FASTA")
    parser.add_argument("repeat_bed", type=Path, help="CEW1 repeat annotation in BED format")
    parser.add_argument("out", type=Path, help="New results directory")
    parser.add_argument("--repeat-edits", type=Path, help="1.1-to-1.2 edits if BED is on 1.1")
    parser.add_argument("--sites", type=Path, default=RESULTS / "site_ids/site_ids.tsv")
    parser.add_argument("--background", type=Path, default=RESULTS / "family_heldout/inputs/genome_bg_m0.txt")
    parser.add_argument("--meme", default="meme")
    parser.add_argument("--permutations", type=int, default=N_PERMUTATIONS)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.permutations < 1 or args.workers < 1:
        parser.error("permutations and workers must be positive")
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=False)

    genome = read_fasta(args.genome)
    codes = {name: codes_of(seq) for name, seq in genome.items()}
    masks = load_repeat_masks(genome, args.repeat_bed, args.repeat_edits)
    sites, canonical = observed_windows(genome, masks, args.sites)
    pools = candidate_pools(genome, masks, sites)
    bg_file = args.background.resolve()
    bg = read_bg(bg_file)
    scanner = load_scanner(args.out)

    def evaluate(i):
        windows = pseudo_sites(i, sites, pools, genome) if i else sites
        return run_dataset(args.meme, bg_file, bg, scanner, codes, windows, canonical, i, args.out)

    observed, real_sites = evaluate(0)
    write(args.out / "observed.tsv", [observed])
    write(args.out / "observed_sites.tsv", real_sites)
    print(f"Observed margin: {observed['margin_bits']:.3f} bits", flush=True)

    null_rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        with (args.out / "control_windows.tsv").open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=["replicate", *real_sites[0]], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row, placements in executor.map(evaluate, range(1, args.permutations + 1)):
                null_rows.append(row)
                writer.writerows({"replicate": row["replicate"], **placement} for placement in placements)
                if row["replicate"] % 25 == 0:
                    print(f"{row['replicate']}/{args.permutations} controls scored", flush=True)
    write(args.out / "null.tsv", null_rows)
    at_least = sum(row["margin_bits"] >= observed["margin_bits"] - EPSILON for row in null_rows)
    p = (1 + at_least) / (1 + len(null_rows))
    files = [args.genome, args.repeat_bed, args.repeat_edits, args.sites, bg_file]
    hashes = {}
    for path in filter(None, files):
        with path.open("rb") as fh:
            hashes[path.name] = hashlib.file_digest(fh, "sha256").hexdigest()
    run = {
        "observed": observed, "permutations": len(null_rows), "null_at_least_observed": at_least,
        "null_positive_margins": sum(row["separates_all_windows"] for row in null_rows),
        "max_null_margin_bits": max(row["margin_bits"] for row in null_rows),
        "empirical_p": p, "pass": observed["separates_all_windows"] and p < 0.001,
        "seed": SEED, "inputs_sha256": hashes,
        "meme_version": subprocess.check_output([args.meme, "-version"], text=True).strip(),
    }
    (args.out / "summary.json").write_text(json.dumps(run, indent=2) + "\n")
    print(json.dumps(run), flush=True)


if __name__ == "__main__":
    main()
