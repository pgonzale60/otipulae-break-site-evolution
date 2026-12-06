#!/usr/bin/env python3
"""Figure 2 (§2): In CEW1, breakage is confined to 25 CBMs, a sequence class set apart from the genome.

Panels:
  A [F:pool-endseq]:        END-seq opposite-strand peak pairs (d in [-1, 4]) vs chance expectation,
                            with all 25 break sites plotted by END-seq enrichment, labeled by
                            site_ids.tsv name, and colored by CBM family.
  B [F:pool-pwm]:           Genome-wide 33-bp PWM score separation (12 training retention boundaries
                            vs 13 held-out outer sites vs best non-site window at 12.98), with
                            33-bp motif logo inset.
  C [F:pool-mutants]:       Mutant boundary shifts at X-R (X-R.1 -> X-R.2, 106.9 kb), X-L
                            (X-L.1 -> X-L.2, 5.1 kb, placed by coverage of the duplicated segment), and II-L (retained
                            in soma), all drawn telomere-left, with per-library GRS/flank Q0
                            coverage from per_end_grs_flank_all.tsv.
  D [F:pool-substitutions]: Minimum substitutions k_min to reach weakest-site score (28.06) for
                            retained vs eliminated (GRS) windows, with the 24.21 detection-threshold
                            bar overlaid as a lighter series.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import style  # noqa: E402

# Data paths relative to repo root (read via style.open_repo_file)
ENDSEQ_SUMMARY_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/endseq_peaks/"
    "endseq_nxOscTipu1.2.summary.txt"
)
ENDSEQ_PEAKS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/endseq_peaks/"
    "endseq_nxOscTipu1.2.peaks.tsv"
)
ENDSEQ_LOCI_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/endseq_peaks/"
    "endseq_nxOscTipu1.2.loci.tsv"
)
PER_END_GRS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/cbs_instability/"
    "per_end_grs_flank_all.tsv"
)

SITE_SCORES_REL = "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/site_scores.tsv"
TOP_SCORES_REL = "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/top_scores.tsv"
KMIN_DIST_REL = "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/kmin_distribution.tsv"
KMIN_BAR_REL = "results/UNFROZEN/popgen/break_motif_origin/pwm_bar/tables/kmin_by_bar.tsv"
REF_W33_KMIN_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/pwm_bar/runs/reference_w33/kmin_distribution.tsv"
)
MODEL_COMP_REL = "results/UNFROZEN/popgen/break_motif_origin/family_heldout/model_comparison.tsv"
PERM_SUMMARY_REL = "results/UNFROZEN/popgen/break_motif_origin/cbm_permutation/summary.json"
SCORE_HIST_REL = "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/score_histogram.tsv"
HANDOVER_2C_REL = "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig2c_mutant_depth.tsv"
MEME_REL = "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme"

BASE_COLORS: dict[str, str] = {
    "A": "#109648",
    "C": "#2563EB",
    "G": "#F59E0B",
    "T": "#DC2626",
}


def load_endseq_data(
    summary_override: Path | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]], int]:
    """Load END-seq summary, 25 paired loci, and paired peak count from Farm22-staged inputs."""
    if summary_override is not None and summary_override.is_file():
        summary_text = summary_override.read_text(encoding="utf-8")
    else:
        summary_text = style.read_repo_text(ENDSEQ_SUMMARY_REL)

    stats: dict[str, Any] = {
        "candidates": 0,
        "peaks": 0,
        "paired_peaks": 0,
        "observed_pairs": 0,
        "null_mean": 0.0,
        "null_max": 0.0,
        "null_draws": 20,
    }
    for line in summary_text.splitlines():
        s = line.strip()
        if s.startswith("candidates "):
            stats["candidates"] = int(s.split()[1])
        elif s.startswith("peaks "):
            stats["peaks"] = int(s.split()[1])
        elif s.startswith("paired peaks "):
            stats["paired_peaks"] = int(s.split()[2])
        elif s.startswith("opposite-strand pairs"):
            m_obs = re.search(r"opposite-strand pairs \([^)]+\)\s+(\d+)", s)
            m_mean = re.search(r"null mean\s+([0-9.]+)", s)
            m_max = re.search(r"max\s+([0-9.]+)", s)
            m_draws = re.search(r"over\s+(\d+)\s+draws", s)
            if m_obs:
                stats["observed_pairs"] = int(m_obs.group(1))
            if m_mean:
                stats["null_mean"] = float(m_mean.group(1))
            if m_max:
                stats["null_max"] = float(m_max.group(1))
            if m_draws:
                stats["null_draws"] = int(m_draws.group(1))

    with style.open_repo_file(ENDSEQ_LOCI_REL) as fh:
        loci_rows = list(csv.DictReader(fh, delimiter="\t"))

    paired_peak_count = 0
    with style.open_repo_file(ENDSEQ_PEAKS_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["paired"].strip() == "True":
                paired_peak_count += 1

    return stats, loci_rows, paired_peak_count


def load_cbs_coverage(
    tracks_dir: Path | None = None,
) -> dict[tuple[str, str], dict[str, float]]:
    """Load per-library GRS/flank depth ratios from per_end_grs_flank_all.tsv."""
    if tracks_dir is not None and (tracks_dir / "per_end_grs_flank_all.tsv").is_file():
        fh_ctx = (tracks_dir / "per_end_grs_flank_all.tsv").open("r", encoding="utf-8", newline="")
    else:
        fh_ctx = style.open_repo_file(PER_END_GRS_REL)

    cov: dict[tuple[str, str], dict[str, float]] = {}
    with fh_ctx as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (row["sample"].strip(), row["end"].strip())
            cov[key] = {
                "q0": float(row["grs_flank_ratio_q0"]),
                "q20": float(row["grs_flank_ratio_q20"]),
                "clip_canon_q20": float(row["clip_canon_q20"]),
                "clip_distal_q0": float(row["clip_distal_q0"]),
            }
    return cov


def load_meme_pwm(rel_path: str = MEME_REL) -> tuple[list[dict[str, float]], dict[str, float]]:
    """Parse letter-probability matrix and background frequencies from MEME file."""
    text = style.read_repo_text(rel_path)
    lines = [ln.strip() for ln in text.splitlines()]
    bg = {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25}
    matrix: list[dict[str, float]] = []
    in_bg = False
    in_mat = False
    for ln in lines:
        if ln.startswith("Background letter frequencies"):
            in_bg = True
            in_mat = False
            continue
        if ln.startswith("letter-probability matrix"):
            in_mat = True
            in_bg = False
            continue
        if in_bg and ln:
            parts = ln.split()
            for idx in range(0, len(parts) - 1, 2):
                if parts[idx] in bg:
                    bg[parts[idx]] = float(parts[idx + 1])
            in_bg = False
        elif in_mat:
            if not ln or ln.startswith("URL") or ln.startswith("MOTIF"):
                break
            vals = [float(x) for x in ln.split()[:4]]
            if len(vals) == 4:
                matrix.append({"A": vals[0], "C": vals[1], "G": vals[2], "T": vals[3]})
    return matrix, bg


def _draw_sequence_logo(ax: plt.Axes, matrix: list[dict[str, float]]) -> None:
    """Render a crisp 33-bp information-content DNA sequence logo on ax."""
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    width = len(matrix)
    for pos_idx, probs in enumerate(matrix):
        entropy = 0.0
        for base in ("A", "C", "G", "T"):
            p = probs[base]
            if p > 0.0:
                entropy -= p * math.log2(p)
        ic = max(0.0, 2.0 - entropy)
        items = sorted(
            ((base, probs[base] * ic) for base in ("A", "C", "G", "T") if probs[base] * ic > 0.01),
            key=lambda kv: kv[1],
        )
        y_cursor = 0.0
        for base, height in items:
            tp = TextPath((0, 0), base, size=1.0, prop=fp)
            bbox = tp.get_extents()
            bw = max(bbox.width, 1e-6)
            bh = max(bbox.height, 1e-6)
            sx = 0.88 / bw
            sy = height / bh
            trans = (
                Affine2D()
                .translate(-bbox.xmin, -bbox.ymin)
                .scale(sx, sy)
                .translate(pos_idx + 0.5 - 0.44, y_cursor)
            )
            patch = PathPatch(
                tp.transformed(trans),
                facecolor=BASE_COLORS[base],
                edgecolor="none",
                linewidth=0.0,
            )
            ax.add_patch(patch)
            y_cursor += height

    ax.set_xlim(0, width)
    ax.set_ylim(0, 2.05)
    ax.set_xticks([0.5, 9.5, 19.5, 29.5, 32.5])
    ax.set_xticklabels(["1", "10", "20", "30", "33"], fontsize=6.0)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["0", "1", "2"], fontsize=6.0)
    ax.set_ylabel("Bits", fontsize=6.0, labelpad=1.5)
    ax.set_title("33-bp CBM logo (12 retention boundaries)", fontsize=6.0, pad=2.0)
    ax.tick_params(length=2.0, width=0.5, pad=1.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _load_panel_b_data() -> tuple[
    list[dict[str, Any]],
    dict[str, str],
    list[dict[str, Any]],
    dict[str, Any],
    dict[str, dict[int, int]],
]:
    with style.open_repo_file(SITE_SCORES_REL) as fh:
        site_scores = list(csv.DictReader(fh, delimiter="\t"))
    with style.open_repo_file(MODEL_COMP_REL) as fh:
        comp_rows = list(csv.DictReader(fh, delimiter="\t"))
    model_comp = comp_rows[0]
    with style.open_repo_file(TOP_SCORES_REL) as fh:
        top_scores = list(csv.DictReader(fh, delimiter="\t"))
    perm_summary = json.loads(style.read_repo_text(PERM_SUMMARY_REL))
    score_hist: dict[str, dict[int, int]] = {"retained": {}, "grs": {}}
    with style.open_repo_file(SCORE_HIST_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cls = row["class"].strip()
            if cls in score_hist:
                score_hist[cls][int(row["score_bin_lo"])] = int(row["window_starts"])
    return site_scores, model_comp, top_scores, perm_summary, score_hist


def load_handover_2c() -> dict[tuple[str, str, str], float]:
    """Load MAPQ >= 20 GRS/flank depth ratios from figure_inputs/handover/fig2c_mutant_depth.tsv."""
    ratios: dict[tuple[str, str, str], float] = {}
    with style.open_repo_file(HANDOVER_2C_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (row["lane"].strip(), row["genotype"].strip(), row["mapq"].strip())
            ratios[key] = float(row["ratio"])
    return ratios


def _load_panel_d_data() -> tuple[dict[str, dict[int, int]], dict[str, dict[int, int]]]:
    def _agg_kmin(rel_path: str, target_threshold: str) -> dict[str, dict[int, int]]:
        counts: dict[str, dict[int, int]] = {
            "retained": defaultdict(int),
            "grs": defaultdict(int),
            "site": defaultdict(int),
        }
        with style.open_repo_file(rel_path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["threshold"].strip() != target_threshold:
                    continue
                cls = row["class"].strip()
                k = int(row["k"])
                n = int(row["window_starts"])
                if cls in counts:
                    counts[cls][k] += n
        return counts

    kmin_28 = _agg_kmin(KMIN_DIST_REL, "weakest_site")
    kmin_24 = _agg_kmin(REF_W33_KMIN_REL, "bar_24.21")
    return kmin_28, kmin_24


def plot_panel_a(
    ax_bar: plt.Axes,
    endseq_stats: dict[str, Any],
    paired_peak_count: int,
) -> None:
    """Panel A: Observed 25 END-seq pairs vs strand-shift null (per-locus plot moved to supp)."""
    obs = endseq_stats["observed_pairs"]
    null_mean = endseq_stats["null_mean"]
    null_max = endseq_stats["null_max"]
    n_draws = endseq_stats["null_draws"]
    y_pos = [1, 0]
    ax_bar.barh(
        y_pos,
        [obs, null_mean],
        height=0.52,
        color=["#0F766E", "#94A3B8"],
        edgecolor="#334155",
        linewidth=0.5,
    )
    ax_bar.plot([null_mean, null_max], [0, 0], color="#334155", linewidth=1.2)
    ax_bar.plot(null_max, 0, marker="|", markersize=6, color="#334155", markeredgewidth=1.0)
    ax_bar.text(
        obs + 0.8,
        1,
        f"{obs} pairs ({paired_peak_count} / {endseq_stats['peaks']:,} peaks)",
        va="center",
        ha="left",
        fontsize=6.0,
        fontweight="bold",
        color="#0F172A",
    )
    ax_bar.text(
        null_max + 0.8,
        0,
        f"mean {null_mean:.2f}, max {int(null_max)} ({n_draws} draws)",
        va="center",
        ha="left",
        fontsize=6.0,
        color="#475569",
    )
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels(["Observed\n(d in [-1, 4] bp)", "Strand-shift\nnull"], fontsize=6.0)
    ax_bar.set_xlim(0, 58)
    ax_bar.set_ylim(-0.55, 1.55)
    ax_bar.set_xlabel("Opposite-strand END-seq peak pairs", fontsize=6.4, labelpad=2)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.set_title("END-seq pairs across nxOscTipu1.2", fontsize=7.4, pad=4)


def plot_panel_b(
    ax: plt.Axes,
    site_scores: list[dict[str, Any]],
    model_comp: dict[str, str],
    score_hist: dict[str, dict[int, int]],
    meme_matrix: list[dict[str, float]],
) -> None:
    """Panel B: Separate 33-bp logo axis, 25-site strip, and full -160..55 non-site histogram."""
    weakest_site = float(model_comp["site_min"])
    best_nonsite = float(model_comp["best_nonsite"])

    pos = ax.get_position()
    ax.set_axis_off()
    fig = ax.figure
    # Three stacked axes: logo (top, own 1..33 axis), 25-site strip (middle), histogram (bottom)
    logo_h = pos.height * 0.20
    strip_h = pos.height * 0.26
    hist_h = pos.height * 0.41
    gap1 = pos.height * 0.03
    gap2 = pos.height * 0.10
    ax_hist = fig.add_axes([pos.x0, pos.y0, pos.width, hist_h])
    ax_strip = fig.add_axes([pos.x0, pos.y0 + hist_h + gap1, pos.width, strip_h], sharex=ax_hist)
    ax_logo = fig.add_axes([pos.x0, pos.y0 + hist_h + gap1 + strip_h + gap2, pos.width, logo_h])

    # --- Top: 33-bp motif logo on its own base-position axis, clear of score lines ---
    _draw_sequence_logo(ax_logo, meme_matrix)
    ax_logo.set_title("33-bp CBM motif logo (12 fitted retention boundaries)", fontsize=6.2, pad=2.5)
    ax_logo.set_xlabel("Motif position (bp)", fontsize=6.0, labelpad=0.8)

    # --- Middle strip: 25 sites; stack identical scores vertically without changing x ---
    ax_strip.axvline(best_nonsite, color="#475569", linestyle=":", linewidth=0.85, zorder=2)
    ax_strip.axvline(24.21, color="#D97706", linestyle="-.", linewidth=0.95, zorder=2)
    ax_strip.axvline(weakest_site, color="#BE123C", linestyle="--", linewidth=0.95, zorder=2)

    sorted_sites = sorted(site_scores, key=lambda r: (float(r["score_here"]), r["site_id"]))
    placed: list[tuple[float, float]] = []
    dx_thresh = 2.4
    dy_thresh = 0.095
    candidate_ys = [0.50, 0.61, 0.39, 0.72, 0.28, 0.83, 0.17, 0.93, 0.07]
    for row in sorted_sites:
        sc = float(row["score_here"])
        chosen_y = candidate_ys[0]
        for cy in candidate_ys:
            if all(abs(sc - px) >= dx_thresh or abs(cy - py) >= dy_thresh for px, py in placed):
                chosen_y = cy
                break
        placed.append((sc, chosen_y))
        col = style.family_color(row["family"])
        is_train = row["canonical"].strip() == "True"
        marker = "o" if is_train else "D"
        ax_strip.scatter(
            sc,
            chosen_y,
            s=11 if is_train else 9.5,
            c=col,
            marker=marker,
            edgecolors="#0F172A" if is_train else "#334155",
            linewidths=0.45,
            zorder=5,
        )

    ax_strip.set_ylim(0.0, 1.0)
    ax_strip.set_yticks([])
    ax_strip.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    ax_strip.spines["left"].set_visible(False)
    ax_strip.spines["right"].set_visible(False)
    ax_strip.spines["top"].set_visible(False)
    ax_strip.spines["bottom"].set_color("#CBD5E1")
    ax_strip.set_title("25 CEW1 break sites (by family)", fontsize=6.4, loc="left", pad=2.5)

    # B's own key distinguishing the 12 fitted sites (circles) and 13 scored after fitting (diamonds)
    b_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#64748B", markeredgecolor="#0F172A", markersize=4.0, label="Fitted retention boundary (12)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#64748B", markeredgecolor="#334155", markersize=3.6, label="Outer site scored after fitting (13)"),
    ]
    ax_strip.legend(
        handles=b_handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.98),
        fontsize=6.0,
        handletextpad=0.3,
        labelspacing=0.22,
        borderpad=0.2,
    )

    # --- Bottom histogram: real retained/GRS non-site histogram (-160 to 55 bits) ---
    ret_bins = sorted(score_hist["retained"].items())
    grs_bins = sorted(score_hist["grs"].items())
    ax_hist.bar(
        [b for b, _ in ret_bins],
        [c for _, c in ret_bins],
        width=1.0,
        align="edge",
        color="#94A3B8",
        alpha=0.75,
        edgecolor="none",
        label="Retained non-site",
        zorder=2,
    )
    ax_hist.bar(
        [b for b, _ in grs_bins],
        [c for _, c in grs_bins],
        width=1.0,
        align="edge",
        color="#D55E00",
        alpha=0.55,
        edgecolor="none",
        label="Eliminated GRS non-site",
        zorder=3,
    )

    ax_hist.axvline(best_nonsite, color="#475569", linestyle=":", linewidth=0.9, zorder=4)
    ax_hist.axvline(24.21, color="#D97706", linestyle="-.", linewidth=1.0, zorder=4)
    ax_hist.axvline(weakest_site, color="#BE123C", linestyle="--", linewidth=1.0, zorder=4)

    # Gap stated once (12.98 to 28.06)
    ax_hist.annotate(
        "",
        xy=(weakest_site, 2.5e3),
        xytext=(best_nonsite, 2.5e3),
        arrowprops=dict(arrowstyle="<->", color="#0F172A", lw=0.75),
    )
    ax_hist.text(
        0.5 * (best_nonsite + weakest_site),
        5.5e3,
        "Gap:\n12.98 to 28.06",
        ha="center",
        va="bottom",
        fontsize=6.0,
        fontweight="bold",
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.12", facecolor="#FFFFFF", edgecolor="none", alpha=0.85),
        zorder=5,
    )

    ax_hist.annotate(
        "Detection\nthreshold\n(24.21)",
        xy=(24.21, 5.5e5),
        xytext=(6.0, 2.5e6),
        color="#B45309",
        fontsize=6.0,
        ha="right",
        va="center",
        arrowprops=dict(arrowstyle="->", color="#D97706", lw=0.6),
    )
    ax_hist.text(
        weakest_site + 2.0,
        4.5e5,
        f"Weakest\nCEW1 site\n({weakest_site:.2f})",
        color="#BE123C",
        fontsize=6.0,
        ha="left",
        va="center",
    )

    ax_hist.set_yscale("log")
    ax_hist.set_xlim(-162.0, 56.0)
    ax_hist.set_ylim(0.8, 1.5e8)
    ax_hist.set_yticks([10**k for k in range(0, 9, 2)])
    ax_hist.yaxis.set_minor_locator(plt.NullLocator())
    ax_hist.set_xlabel("33-bp PWM score (bits)", fontsize=6.6)
    style.log10_exponent_axis(ax_hist.yaxis)
    ax_hist.set_ylabel("33-bp windows (log10)", fontsize=6.6)
    ax_hist.legend(loc="upper left", fontsize=6.0, handletextpad=0.3, borderpad=0.2)


def plot_panel_c(ax: plt.Axes, handover_cov: dict[tuple[str, str, str], float]) -> None:
    """Panel C: X-R, X-L, and II-L wild-type vs mutant schematics (telomere-left) + MAPQ>=20 ratios."""
    wt_xr = handover_cov[("X-R", "wild type", "Q20")]
    df6_xr = handover_cov[("X-R", "pdeDf6", "Q20")]
    dp22_xr = handover_cov[("X-R", "pdeDp22", "Q20")]
    wt_iil = handover_cov[("II-L", "wild type", "Q20")]
    df61_iil = handover_cov[("II-L", "pdeDf61", "Q20")]
    # X-L: the eliminated interval is mostly MAPQ-0 repeat; use the unique stretch X:51,400-51,800
    wt_xl = handover_cov[("X-L unique", "wild type", "Q20")]
    df106_xl = handover_cov[("X-L unique", "pdeDf106", "Q20")]

    loci = [
        {
            "title": "X-R (pdeDf6 / pdeDp22)",
            "max_kb": 175.0,
            "wt_cut": 147.9,
            "mut_cut": 41.0,
            "mut_label": "pdeDf6 /\npdeDp22",
            "wt_q20": wt_xr,
            "mut_q20": 0.5 * (df6_xr + dp22_xr),
            "wt_q20_txt": f"{wt_xr:.2f}×",
            "mut_q20_txt": f"{df6_xr:.2f}×, {dp22_xr:.2f}×",
            "sites": [
                {"kb": 41.0, "label": "X-R.2 (outer)", "fam": "FAM03", "disrupted": False},
                {"kb": 147.9, "label": "X-R.1 (boundary)", "fam": "FAM14", "disrupted": True},
            ],
            "note": "106.9 kb shift to X-R.2; X-R.2–X-R.1 retained",
        },
        {
            "title": "X-L (pdeDf106)",
            "max_kb": 80.0,
            "wt_cut": 51.8,
            "mut_cut": 46.7,
            "mut_label": "pdeDf106",
            "wt_q20": wt_xl,
            "mut_q20": df106_xl,
            "wt_q20_txt": f"{wt_xl:.2f}×",
            "mut_q20_txt": f"{df106_xl:.2f}×",
            "sites": [
                {"kb": 25.1, "label": "X-L.3", "fam": "FAM03", "disrupted": False},
                {"kb": 46.7, "label": "X-L.2", "fam": "FAM03", "disrupted": False},
                {"kb": 51.8, "label": "X-L.1 (107-bp del)", "fam": "FAM02", "disrupted": True},
            ],
            "note": "5.1 kb shift to X-L.2",
        },
        {
            "title": "II-L (pdeDf61)",
            "max_kb": 80.0,
            "wt_cut": 25.2,
            "mut_cut": None,
            "mut_label": "pdeDf61",
            "wt_q20": wt_iil,
            "mut_q20": df61_iil,
            "wt_q20_txt": f"{wt_iil:.2f}×",
            "mut_q20_txt": f"{df61_iil:.2f}×",
            "sites": [
                {"kb": 25.2, "label": "II-L.1 (boundary)", "fam": "FAM05", "disrupted": True},
            ],
            "note": "No outer site; end retained in soma",
        },
    ]

    ax.set_xlim(-0.42, 1.48)
    ax.set_ylim(-0.95, 8.75)
    ax.axis("off")
    ax.set_title("Mutant boundary shifts (telomere-left)", fontsize=7.4, pad=4)

    # Column header for per-library GRS/flank MAPQ >= 20 depth bars
    ax.text(1.03, 6.72, "GRS/flank\n(MAPQ≥20)", fontsize=6.0, fontweight="bold", color="#334155", ha="left", va="bottom")

    y_bases = [5.35, 2.55, -0.15]
    bar_h = 0.38
    cov_x0 = 1.03
    cov_w = 0.16

    for locus, y0 in zip(loci, y_bases):
        max_kb = locus["max_kb"]
        wt_x = locus["wt_cut"] / max_kb

        ax.text(-0.40, y0 + 1.48, locus["title"], fontsize=6.4, fontweight="bold", color="#0F172A", ha="left", va="bottom")
        ax.text(-0.40, y0 + 0.72, "WT", fontsize=6.0, color="#334155", ha="left", va="center")
        ax.text(-0.40, y0 + 0.19, locus["mut_label"], fontsize=6.0, color="#334155", ha="left", va="center")

        # WT chromosome-end bar (x in [0, 0.96])
        wt_y = y0 + 0.52
        wt_scale = 0.96
        ax.add_patch(mpatches.Rectangle((0.0, wt_y), wt_x * wt_scale, bar_h, facecolor=style.ELIMINATED_SHADE, edgecolor="#64748B", linewidth=0.5))
        ax.add_patch(mpatches.Rectangle((wt_x * wt_scale, wt_y), (1.0 - wt_x) * wt_scale, bar_h, facecolor=style.RETAINED_FILL, edgecolor="#334155", linewidth=0.6))
        ax.plot([wt_x * wt_scale, wt_x * wt_scale], [wt_y - 0.04, wt_y + bar_h + 0.07], color="#0F766E", linewidth=1.4, zorder=4)
        ax.scatter(wt_x * wt_scale, wt_y + bar_h + 0.07, marker="v", s=18, color="#0F766E", zorder=5)

        if locus["wt_q20"] is not None:
            ax.add_patch(mpatches.Rectangle((cov_x0, wt_y + 0.04), cov_w, bar_h - 0.08, facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.4))
            ax.add_patch(mpatches.Rectangle((cov_x0, wt_y + 0.04), cov_w * min(1.0, locus["wt_q20"]), bar_h - 0.08, facecolor="#0F766E", edgecolor="none"))
            ax.text(cov_x0 + cov_w + 0.015, wt_y + bar_h * 0.5, locus["wt_q20_txt"], fontsize=6.0, color="#334155", va="center", ha="left")

        # Mutant chromosome-end bar
        mut_y = y0
        if locus["mut_cut"] is not None:
            mut_x = locus["mut_cut"] / max_kb
            ax.add_patch(mpatches.Rectangle((0.0, mut_y), mut_x * wt_scale, bar_h, facecolor=style.ELIMINATED_SHADE, edgecolor="#64748B", linewidth=0.5))
            ax.add_patch(mpatches.Rectangle((mut_x * wt_scale, mut_y), (1.0 - mut_x) * wt_scale, bar_h, facecolor=style.RETAINED_FILL, edgecolor="#334155", linewidth=0.6))
            ax.plot([mut_x * wt_scale, mut_x * wt_scale], [mut_y - 0.04, mut_y + bar_h + 0.07], color="#D55E00", linewidth=1.4, zorder=4)
            ax.scatter(mut_x * wt_scale, mut_y + bar_h + 0.07, marker="v", s=18, color="#D55E00", zorder=5)
            ax.annotate("", xy=(mut_x * wt_scale + 0.01, mut_y + bar_h + 0.06), xytext=(wt_x * wt_scale - 0.01, mut_y + bar_h + 0.06), arrowprops=dict(arrowstyle="->", color="#D55E00", lw=0.85))
        else:
            ax.add_patch(mpatches.Rectangle((0.0, mut_y), wt_scale, bar_h, facecolor=style.RETAINED_FILL, edgecolor="#334155", linewidth=0.6))

        if locus["mut_q20"] is not None:
            ax.add_patch(mpatches.Rectangle((cov_x0, mut_y + 0.04), cov_w, bar_h - 0.08, facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.4))
            ax.add_patch(mpatches.Rectangle((cov_x0, mut_y + 0.04), cov_w * min(1.0, locus["mut_q20"]), bar_h - 0.08, facecolor="#D55E00", edgecolor="none"))
            ax.text(cov_x0 + cov_w + 0.015, mut_y + bar_h * 0.5, locus["mut_q20_txt"], fontsize=6.0, color="#334155", va="center", ha="left")

        for s in locus["sites"]:
            sx = (s["kb"] / max_kb) * wt_scale
            col = style.family_color(s["fam"])
            ax.scatter(sx, wt_y + bar_h * 0.5, s=18, c=col, marker="o", edgecolors="#0F172A", linewidths=0.5, zorder=5)
            if s["disrupted"]:
                ax.scatter(sx, mut_y + bar_h * 0.5, s=24, c="#BE123C", marker="x", linewidths=1.0, zorder=6)
            else:
                ax.scatter(sx, mut_y + bar_h * 0.5, s=18, c=col, marker="o", edgecolors="#0F172A", linewidths=0.5, zorder=5)

            # Separate site labels cleanly above WT bar
            if s["label"] == "X-L.3":
                ax.text(sx, wt_y + bar_h + 0.14, s["label"], fontsize=6.0, ha="center", va="bottom", color="#1E293B")
            elif s["label"] == "X-L.2":
                ax.annotate(
                    s["label"],
                    xy=(sx, wt_y + bar_h + 0.02),
                    xytext=(sx - 0.02, wt_y + bar_h + 0.38),
                    fontsize=6.0,
                    ha="center",
                    va="bottom",
                    color="#1E293B",
                    arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.45),
                )
            elif "X-L.1" in s["label"]:
                ax.annotate(
                    s["label"],
                    xy=(sx, wt_y + bar_h + 0.02),
                    xytext=(sx + 0.04, wt_y + bar_h + 0.16),
                    fontsize=6.0,
                    ha="left",
                    va="bottom",
                    color="#1E293B",
                    arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.45),
                )
            elif "X-R.2" in s["label"]:
                ax.text(sx, wt_y + bar_h + 0.14, s["label"], fontsize=6.0, ha="center", va="bottom", color="#1E293B")
            elif "X-R.1" in s["label"]:
                ax.text(sx + 0.02, wt_y + bar_h + 0.16, s["label"], fontsize=6.0, ha="center", va="bottom", color="#1E293B")
            else:
                ax.text(sx, wt_y + bar_h + 0.15, s["label"], fontsize=6.0, ha="center", va="bottom", color="#1E293B")

        note_y = y0 - 0.12
        ax.text(0.0, note_y, f"0 (telomere)–{int(max_kb)} kb | {locus['note']}", fontsize=6.0, color="#475569", ha="left", va="top")

    legend_handles = [
        mpatches.Patch(facecolor=style.ELIMINATED_SHADE, edgecolor="#64748B", linewidth=0.5, label="Eliminated DNA"),
        mpatches.Patch(facecolor=style.RETAINED_FILL, edgecolor="#334155", linewidth=0.6, label="Retained DNA"),
        Line2D([0], [0], marker="v", color="none", markerfacecolor="#0F766E", markersize=4.5, label="WT somatic end"),
        Line2D([0], [0], marker="v", color="none", markerfacecolor="#D55E00", markersize=4.5, label="Mutant somatic end"),
        Line2D([0], [0], marker="x", color="#BE123C", markersize=4.5, linestyle="none", label="Disrupted boundary"),
    ]
    ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.48, 1.01), ncol=2, fontsize=6.0, columnspacing=0.6, handletextpad=0.3)


def plot_panel_d(
    ax: plt.Axes,
    kmin_28: dict[str, dict[int, int]],
    kmin_24: dict[str, dict[int, int]],
) -> None:
    """Panel D: Histogram of minimum substitutions k_min for retained vs GRS, 28.06 vs 24.21."""
    ks = list(range(0, 23))
    ret_28 = [kmin_28["retained"].get(k, 0) for k in ks]
    grs_28 = [kmin_28["grs"].get(k, 0) for k in ks]
    ret_24 = [kmin_24["retained"].get(k, 0) for k in ks]
    grs_24 = [kmin_24["grs"].get(k, 0) for k in ks]

    sites_k0 = 25
    width = 0.38
    xs_ret = [k - width / 2 for k in ks]
    xs_grs = [k + width / 2 for k in ks]

    ax.bar(xs_ret, ret_24, width=width, color="#93C5FD", alpha=0.65, edgecolor="#60A5FA", linewidth=0.4, label="Retained (≥ 24.21, detection threshold)", zorder=2)
    ax.bar(xs_grs, grs_24, width=width, color="#FDBA74", alpha=0.65, edgecolor="#FB923C", linewidth=0.4, label="Eliminated GRS (≥ 24.21)", zorder=2)

    ax.bar(xs_ret, ret_28, width=width * 0.72, color="#0072B2", edgecolor="#0F172A", linewidth=0.4, label="Retained (≥ 28.06, weakest site)", zorder=3)
    ax.bar(xs_grs, grs_28, width=width * 0.72, color="#D55E00", edgecolor="#0F172A", linewidth=0.4, label="Eliminated GRS (≥ 28.06)", zorder=3)

    ax.bar([0.0], [sites_k0], width=0.55, color="#0F766E", edgecolor="#0F172A", linewidth=0.6, label="25 CEW1 break sites (k = 0)", zorder=4)
    ax.text(0.0, sites_k0 * 1.4, "25\nsites", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#0F766E")

    ax.scatter([1.0], [1.0], s=18, marker="x", color="#0F172A", linewidths=0.9, zorder=5)
    ax.annotate(
        "k=1: 0 non-site (either threshold)\nk=2: 3 retained (28.06);\n15 retained + 3 GRS (24.21)",
        xy=(1.0, 1.2),
        xytext=(0.2, 1.0e8),
        fontsize=6.0,
        color="#0F172A",
        ha="left",
        va="top",
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.5),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=0.65),
    )

    ax.plot([13, 13], [0.7, 2.5e8], color="#475569", linestyle="--", linewidth=0.8, zorder=1)
    ax.text(13, 4.0e8, "Median k = 13", fontsize=6.0, color="#334155", ha="center", va="bottom")

    ax.set_yscale("log")
    ax.set_xlim(-0.8, 22.6)
    ax.set_ylim(0.7, 1.0e12)
    ax.set_xticks([0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22])
    ax.set_xlabel("Minimum substitutions (k) to reach break-site threshold", fontsize=6.6)
    style.log10_exponent_axis(ax.yaxis)
    ax.set_ylabel("33-bp window starts (log10)", fontsize=6.6)
    ax.set_title("Substitutions to reach CBM threshold", fontsize=7.4, pad=4)
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.99), fontsize=6.0, handletextpad=0.3, borderpad=0.2, labelspacing=0.18)


def build_figure(
    endseq_summary: Path | None = None,
    tracks_dir: Path | None = None,
) -> tuple[Path, Path, Path]:
    style.apply_gbe_style()
    endseq_stats, _loci_rows, paired_peak_count = load_endseq_data(endseq_summary)
    handover_cov = load_handover_2c()
    site_scores, model_comp, _top_scores, _perm_summary, score_hist = _load_panel_b_data()
    meme_matrix, _ = load_meme_pwm()
    kmin_28, kmin_24 = _load_panel_d_data()

    fig = plt.figure(figsize=(style.DOUBLE_COL_IN - 0.12, 8.2))
    outer = gridspec.GridSpec(
        1,
        2,
        figure=fig,
        width_ratios=[0.90, 1.15],
        wspace=0.27,
        left=0.11,
        right=0.96,
        top=0.95,
        bottom=0.065,
    )

    gs_left = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 0], height_ratios=[0.16, 0.84], hspace=0.28)
    ax_a = fig.add_subplot(gs_left[0])
    ax_c = fig.add_subplot(gs_left[1])

    gs_right = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 1], height_ratios=[1.22, 0.88], hspace=0.30)
    ax_b = fig.add_subplot(gs_right[0])
    ax_d = fig.add_subplot(gs_right[1])

    plot_panel_a(ax_a, endseq_stats, paired_peak_count)
    plot_panel_b(ax_b, site_scores, model_comp, score_hist, meme_matrix)
    plot_panel_c(ax_c, handover_cov)
    plot_panel_d(ax_d, kmin_28, kmin_24)

    style.add_panel_label(ax_a, "A", x=-0.20, y=1.12)
    style.add_panel_label(ax_b, "B", x=-0.13, y=1.03)
    style.add_panel_label(ax_c, "C", x=-0.16, y=1.02)
    style.add_panel_label(ax_d, "D", x=-0.13, y=1.04)

    pdf_path, png_path, _tif_path = style.save_figure(fig, "fig2_breakage_confined")
    plt.close(fig)

    legend_path = style.write_legend_md(
        "fig2_breakage_confined.legend.md",
        title="Breakage during programmed DNA elimination in Oscheius tipulae is confined to 25 CBMs.",
        legend=(
            "(A) Observed opposite-strand END-seq peak pairs within 5 bp (d in [-1, 4] bp) compared "
            "with the strand-shift null expectation across nxOscTipu1.2. "
            "(B) Top: 33-bp CBM motif logo on a base-position axis, trained on the 12 retention boundaries. "
            "Middle: the 25 break sites on a separate strip, stacked vertically where scores coincide, "
            "distinguishing the 12 fitted retention boundaries (circles) from the 13 outer sites scored "
            "after fitting (diamonds), with marker colours encoding CBM family (FAM01–FAM14). "
            "Bottom: genome-wide 33-bp PWM score histogram of retained (grey) and eliminated GRS (orange) "
            "non-site windows on a log10 count axis, showing the gap (12.98 to 28.06 bits), the detection threshold "
            "(24.21, the lowest confidently sequenced allele at a confirmed break; orange dash-dot line), and the weakest CEW1 site (28.06, crimson dashed line). "
            "(C) Chromosome-end schematics for X-R, X-L, and II-L drawn telomere-left, comparing wild type (WT) "
            "with boundary-disruption mutants. Shaded boxes show eliminated DNA, unshaded boxes show retained DNA, "
            "circles mark CBMs coloured by family, red crosses mark disrupted boundaries, and teal or orange triangles "
            "mark WT or mutant somatic ends. At X-L (pdeDf106) the end is drawn at X-L.2: healed reads map equally "
            "to its duplicate X-L.3, and coverage of the duplicated segment places the break at X-L.2. "
            "Bars at right show per-library MAPQ >= 20 depth relative to the unique flank: over the wild-type eliminated "
            "interval for X-R and II-L, and over the 400 bp of unique sequence between the X-L duplication and X-L.1 "
            "(X:51,400–51,800) for X-L, where the rest of the interval is repeat that short reads cannot place. "
            "(D) Distribution of minimum base substitutions (k) required for 33-bp windows in retained DNA (blue) or "
            "eliminated GRS DNA (orange) to reach the 28.06-bit weakest CEW1 site threshold (dark bars) or the "
            "24.21-bit detection threshold (lighter bars), with the 25 break sites at k = 0 (teal), zero non-site "
            "windows at k = 1, and the genome-wide median at k = 13 (dashed line). GRS, genome-restricted sequence (DNA eliminated from the somatic genome); "
            "retained, non-GRS sequence kept in the soma; CBM, chromosome break motif; PWM, position weight matrix; MAPQ, mapping quality."
        ),
        alt_text=(
            "Four-panel figure showing END-seq opposite-strand peak pairs versus null (Panel A), "
            "the 33-bp CBM logo, 25 break-site scores, and genome-wide non-site PWM histogram (Panel B), "
            "boundary-shift mutants at X-R, X-L, and II-L (Panel C), and substitution distances to the CBM threshold (Panel D). "
            "Shapes distinguish fitted retention boundaries from outer sites and colours encode CBM families FAM01 through FAM14."
        ),
    )
    return pdf_path, png_path, legend_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--endseq-summary",
        type=Path,
        default=None,
        help="Optional path to Farm22 endseq_nxOscTipu1.2.summary.txt",
    )
    parser.add_argument(
        "--tracks-dir",
        type=Path,
        default=None,
        help="Optional path to Farm22 cbs_instability/ track tables",
    )
    args = parser.parse_args()
    pdf_path, png_path, legend_path = build_figure(
        endseq_summary=args.endseq_summary,
        tracks_dir=args.tracks_dir,
    )
    print(f"Wrote {pdf_path}")
    print(f"Wrote {png_path}")
    print(f"Wrote {legend_path}")


if __name__ == "__main__":
    main()
