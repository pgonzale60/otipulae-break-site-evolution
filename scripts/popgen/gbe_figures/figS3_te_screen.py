"""Build Figure S3: polymorphic transposable elements carry no CBM, and IV-L.1 stays in use across TE states."""
from __future__ import annotations

import csv
import sys
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.popgen.gbe_figures import style  # noqa: E402
from scripts.popgen.gbe_figures.style import (  # noqa: E402
    DOUBLE_COL_IN,
    ELIMINATED_SHADE,
    FIGURES_DIR,
    RETAINED_FILL,
    add_panel_label,
    apply_gbe_style,
    family_color,
    open_repo_file,
    save_figure,
    write_legend_md,
)

TE_INSTANCES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6a_te_instances.tsv"
)
SITE_SCORES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/site_scores.tsv"
)
NEST_ANN_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/ivl_te_nest/nest_annotation.tsv"
)

TELO_COLOR = "#0F172A"


def _load_tsv(rel_path: str) -> list[dict[str, str]]:
    with open_repo_file(rel_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _plot_panel_a_hist(
    ax_strip: plt.Axes,
    ax_hist: plt.Axes,
    te_rows: list[dict[str, str]],
    site_scores: list[dict[str, Any]],
) -> None:
    """Panel A(i): 17,337 TE indel instances (1,068 at 173 near-end loci) vs 25 CEW1 sites."""
    all_scores = np.array([float(r["best_33mer_score"]) for r in te_rows], dtype=float)
    near_scores = np.array(
        [float(r["best_33mer_score"]) for r in te_rows if r["near_end"].strip() == "yes"],
        dtype=float,
    )
    n_near_loci = len({r["locus_id"].strip() for r in te_rows if r["near_end"].strip() == "yes"})
    te_max = float(np.max(all_scores))  # 5.92

    # --- Top strip: 25 CEW1 break sites on same x-axis, stacked vertically where scores coincide ---
    ax_strip.axvline(te_max, color="#475569", linestyle=":", linewidth=0.85, zorder=2)
    ax_strip.axvline(24.21, color="#D97706", linestyle="-.", linewidth=0.95, zorder=2)
    ax_strip.axvline(28.06, color="#BE123C", linestyle="--", linewidth=0.95, zorder=2)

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
        col = family_color(row["family"])
        is_bound = row["canonical"].strip() == "True"
        ax_strip.scatter(
            sc,
            chosen_y,
            s=10 if is_bound else 8.5,
            c=col,
            marker="o" if is_bound else "D",
            edgecolors="#0F172A" if is_bound else "#334155",
            linewidths=0.4,
            zorder=5,
        )

    ax_strip.set_ylim(0.0, 1.0)
    ax_strip.set_yticks([])
    ax_strip.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    for sp in ("left", "right", "top"):
        ax_strip.spines[sp].set_visible(False)
    ax_strip.spines["bottom"].set_color("#CBD5E1")
    ax_strip.set_title("Polymorphic TE indels carry no CBM", loc="left", fontsize=7.4, pad=4)

    strip_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#64748B", markeredgecolor="#0F172A", markersize=3.8, label="Retention boundary (12)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#64748B", markeredgecolor="#334155", markersize=3.4, label="Outer site (13)"),
    ]
    ax_strip.legend(handles=strip_handles, loc="upper left", fontsize=6.0, handletextpad=0.3, borderpad=0.2)

    # --- Bottom histogram: all 17,337 TE indel instances + 1,068 near-end instances ---
    bins = np.arange(-42.0, 8.0, 1.0)
    ax_hist.hist(
        all_scores,
        bins=bins,
        color="#94A3B8",
        alpha=0.80,
        edgecolor="#64748B",
        linewidth=0.25,
        label=f"All TE indel\ninstances ({len(all_scores):,})",
        zorder=2,
    )
    ax_hist.hist(
        near_scores,
        bins=bins,
        color="#D55E00",
        alpha=0.75,
        edgecolor="#9A3412",
        linewidth=0.25,
        label=f"Near-end instances\n({len(near_scores):,} at {n_near_loci} loci)",
        zorder=3,
    )

    ax_hist.axvline(te_max, color="#475569", linestyle=":", linewidth=0.95, zorder=4)
    ax_hist.axvline(24.21, color="#D97706", linestyle="-.", linewidth=1.0, zorder=4)
    ax_hist.axvline(28.06, color="#BE123C", linestyle="--", linewidth=1.0, zorder=4)

    ax_hist.text(te_max + 0.8, 1.8e3, f"TE max\n({te_max:.2f})", fontsize=6.0, color="#334155", ha="left", va="center", fontweight="bold")
    ax_hist.text(24.21 - 0.8, 3.0e2, "Detection\nthreshold\n(24.21)", fontsize=6.0, color="#B45309", ha="right", va="center")
    ax_hist.text(28.06 + 0.8, 3.0e2, "Weakest\nCEW1 site\n(28.06)", fontsize=6.0, color="#BE123C", ha="left", va="center")

    ax_hist.set_yscale("log")
    ax_hist.set_xlim(-42.0, 54.0)
    ax_hist.set_ylim(0.8, 6e4)
    ax_hist.set_xlabel("Best 33-bp PWM score per TE indel instance (bits)", fontsize=6.4)
    ax_hist.set_ylabel("Instances (log10)", fontsize=6.4)
    style.log10_exponent_axis(ax_hist.yaxis)
    ax_hist.spines["top"].set_visible(False)
    ax_hist.spines["right"].set_visible(False)
    ax_hist.legend(loc="upper left", fontsize=6.0, handletextpad=0.3, borderpad=0.2)


def _plot_panel_a_locus(ax: plt.Axes, nest_rows: list[dict[str, str]]) -> None:
    """Panel A(ii): IV-L.1 Helitron/RTE nest (present / absent in 8 / partial in DF5111)."""
    xmin, xmax = 35.0, 60.0
    span = xmax - xmin
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-0.35, 2.85)

    ivl1_kb = 39.788
    nest_s = 40.115
    nest_e = 56.882
    df5111_e = 48.978

    # Extract RTE coordinates inside the Helitron nest
    rte_intervals = [
        (int(r["start"]) / 1000.0, int(r["end"]) / 1000.0)
        for r in nest_rows
        if "RTE" in r["class"] and int(r["start"]) >= 40000
    ]

    lanes = [
        (2.10, "CEW1\n(nest present)", "present"),
        (1.15, "8 isolates\n(nest absent)", "absent"),
        (0.20, "DF5111\n(partial nest)", "partial"),
    ]
    h = 0.34
    for y, lbl, mode in lanes:
        # Eliminated DNA outward of IV-L.1 (shaded grey), retained DNA inward (white)
        ax.add_patch(mpatches.Rectangle((xmin, y - h / 2), ivl1_kb - xmin, h, facecolor=ELIMINATED_SHADE, edgecolor="#64748B", lw=0.6))
        ax.add_patch(mpatches.Rectangle((ivl1_kb, y - h / 2), xmax - ivl1_kb, h, facecolor=RETAINED_FILL, edgecolor="#334155", lw=0.7))

        if mode == "present":
            ax.add_patch(mpatches.Rectangle((nest_s, y - h / 2 + 0.04), nest_e - nest_s, h - 0.08, facecolor="#CBD5E1", edgecolor="#475569", lw=0.5))
            for rs, re_ in rte_intervals:
                ax.add_patch(mpatches.Rectangle((rs, y - h / 2 + 0.04), re_ - rs, h - 0.08, facecolor="#64748B", edgecolor="#1E293B", lw=0.4))
            ax.text(50.7, y, "Helitron + RTE nest (16.8 kb)", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#0F172A")
        elif mode == "absent":
            ax.text(0.5 * (nest_s + nest_e), y, "No nest (8/8 at IV-L.1)", ha="center", va="center", fontsize=6.0, color="#475569", style="italic")
        else:
            ax.add_patch(mpatches.Rectangle((nest_s, y - h / 2 + 0.04), df5111_e - nest_s, h - 0.08, facecolor="#CBD5E1", edgecolor="#475569", lw=0.5))
            for rs, re_ in rte_intervals:
                if rs < df5111_e:
                    ax.add_patch(mpatches.Rectangle((rs, y - h / 2 + 0.04), min(re_, df5111_e) - rs, h - 0.08, facecolor="#64748B", edgecolor="#1E293B", lw=0.4))
            ax.text(54.6, y, "Partial nest (8.9 kb)\n49.0–56.9 kb absent", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#0F172A", linespacing=1.15)

        # Same IV-L.1 CBM + somatic telomere glyph in all three lanes
        ax.scatter([ivl1_kb], [y], marker="^", s=24, color=family_color("FAM09"), edgecolor="#0F172A", lw=0.5, zorder=8)
        dx = span * 0.016
        ax.plot([ivl1_kb, ivl1_kb], [y - h * 0.65, y + h * 0.65], color=TELO_COLOR, lw=1.2, zorder=7)
        for dy in (-h * 0.45, 0.0, h * 0.45):
            ax.plot([ivl1_kb - dx, ivl1_kb], [y + dy, y + dy], color=TELO_COLOR, lw=0.9, zorder=7)
        ax.scatter([ivl1_kb], [y], s=10, color=TELO_COLOR, zorder=8)

    ax.text(ivl1_kb, 2.48, "IV-L.1 (somatic end in all 10)", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#0F172A")
    ax.set_yticks([0.20, 1.15, 2.10])
    ax.set_yticklabels(["DF5111\n(partial nest)", "8 isolates\n(nest absent)", "CEW1\n(nest present)"], fontsize=6.0, fontweight="bold")
    ax.set_xticks([35, 40, 45, 50, 55, 60])
    ax.set_xticklabels(["35", "40", "45", "50", "55", "60 kb"], fontsize=6.0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("IV-L.1 boundary unchanged across TE nest states", loc="left", fontsize=7.0, pad=3)


def build_figure() -> tuple[Path, Path, Path]:
    """Construct, render, and save Figure S3 and its legend."""
    apply_gbe_style()
    te_rows = _load_tsv(TE_INSTANCES_REL)
    site_scores = _load_tsv(SITE_SCORES_REL)
    nest_rows = _load_tsv(NEST_ANN_REL)

    fig = plt.figure(figsize=(DOUBLE_COL_IN * 0.62, 6.2))
    gs = gridspec.GridSpec(
        2, 1, figure=fig, height_ratios=[1.0, 0.72], hspace=0.30, left=0.17, right=0.97, top=0.95, bottom=0.07
    )
    gs_top = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0], height_ratios=[0.24, 0.72], hspace=0.08)
    ax_hist = fig.add_subplot(gs_top[1])
    ax_strip = fig.add_subplot(gs_top[0], sharex=ax_hist)
    ax_locus = fig.add_subplot(gs[1])

    _plot_panel_a_hist(ax_strip, ax_hist, te_rows, site_scores)
    _plot_panel_a_locus(ax_locus, nest_rows)
    add_panel_label(ax_strip, "A", x=-0.20, y=1.12)
    add_panel_label(ax_locus, "B", x=-0.20, y=1.08)

    pdf_path, png_path, _tif_path = save_figure(fig, FIGURES_DIR / "figS3_te_screen")
    plt.close(fig)

    legend_path = write_legend_md(
        FIGURES_DIR / "figS3_te_screen.legend.md",
        title="Polymorphic transposable elements carry no CBM, and IV-L.1 stays in use whatever TE sequence lies beside it.",
        legend=(
            "**A.** Best 33-bp PWM score of each of the 17,337 polymorphic TE-associated indel instances (grey), "
            "with the 1,068 instances at 173 loci near chromosome ends in orange; the 25 CEW1 break sites are on "
            "the strip above (circles, retention boundaries; diamonds, outer sites; colour, family). Vertical lines "
            "mark the TE maximum (5.92 bits), the detection threshold (24.21 bits) and the weakest CEW1 site "
            "(28.06 bits).\n\n"
            "**B.** The IV-L.1 region, telomere left (IV:35–60 kb), in CEW1 (16.8-kb Helitron/RTE nest present), "
            "in the eight readable isolates that lack the nest (one lane) and in DF5111 (part of the nest); the "
            "somatic end lies at IV-L.1 in all ten. RTE, a clade of non-long-terminal-repeat retrotransposons."
        ),
        alt_text=(
            "A score histogram shows polymorphic TE indels far below break-site scores, and IV-L diagrams show "
            "the same somatic end with and without the Helitron/RTE nest."
        ),
    )
    return pdf_path, png_path, legend_path


if __name__ == "__main__":
    p_pdf, p_png, p_leg = build_figure()
    print(f"Wrote {p_pdf}")
    print(f"Wrote {p_png}")
    print(f"Wrote {p_leg}")
