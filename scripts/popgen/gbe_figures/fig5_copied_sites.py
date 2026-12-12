"""Build Figure 5 (§5): Copied break sites ride on sequence shared among chromosome ends."""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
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

from scripts.popgen.gbe_figures.style import (  # noqa: E402
    CHROM_ENDS,
    DOUBLE_COL_IN,
    ELIMINATED_SHADE,
    END_ORIGIN_PALETTE,
    FAMILY_PALETTE,
    FIGURES_DIR,
    RETAINED_FILL,
    add_panel_label,
    apply_gbe_style,
    family_color,
    open_repo_file,
    save_figure,
    write_legend_md,
)

FAM10_COPIES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig5a_fam10_copies.tsv"
)
FAM03_UNITS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig5a_fam03_units.tsv"
)
TANDEM_UNITS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig5b_tandem_units.tsv"
)
# Panel letters: A and D share a left column, B and C a right column; A and B share the top row.
PANEL_LABEL_LEFT_X = 0.012
PANEL_LABEL_RIGHT_X = 0.46
PANEL_LABEL_TOP_Y = 0.965

CEZ274_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/"
    "CEZ-274_IV-L_evidence.tsv"
)

TELO_COLOR = "#0F172A"


def _load_tsv(rel_path: str) -> list[dict[str, str]]:
    with open_repo_file(rel_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _draw_telomere(ax: plt.Axes, x: float, y: float, span_x: float, h: float = 0.28) -> None:
    """Draw a somatic telomere comb glyph pointing left (telomere-left convention)."""
    dx = span_x * 0.016
    ax.plot([x, x], [y - h * 0.65, y + h * 0.65], color=TELO_COLOR, lw=1.2, zorder=7)
    for dy in (-h * 0.45, 0.0, h * 0.45):
        ax.plot([x - dx, x], [y + dy, y + dy], color=TELO_COLOR, lw=0.95, zorder=7)
    ax.scatter([x], [y], s=12, color=TELO_COLOR, zorder=8)


def _draw_cbm_tri(
    ax: plt.Axes,
    x: float,
    y: float,
    family: str,
    label: str | None = None,
    *,
    dy: float = 0.20,
    va: str = "bottom",
    fontsize: float = 6.0,
) -> None:
    """Draw a CBM triangle marker coloured by FAMILY_PALETTE."""
    ax.scatter(
        [x],
        [y],
        marker="^",
        s=24,
        color=family_color(family),
        edgecolor="#0F172A",
        linewidth=0.5,
        zorder=8,
    )
    if label:
        ax.text(
            x,
            y + dy,
            label,
            ha="center",
            va=va,
            fontsize=fontsize,
            fontweight="bold",
            color="#0F172A",
            zorder=9,
        )


def _plot_fam10_copies(ax: plt.Axes, fam10_rows: list[dict[str, str]]) -> None:
    """Panel A: Individual FAM10 copies by chromosome end (53 placed outward + 5 unplaced)."""
    by_end: dict[str, list[dict[str, str]]] = defaultdict(list)
    unplaced: list[dict[str, str]] = []
    for r in fam10_rows:
        if r["placed"].strip() == "yes":
            by_end[r["chromosome_end"].strip()].append(r)
        else:
            unplaced.append(r)

    rows_order = list(CHROM_ENDS)
    n_rows = len(rows_order)
    y_map = {name: float(n_rows - 1 - i) for i, name in enumerate(rows_order)}

    # Horizontal row guides
    for name in rows_order:
        y = y_map[name]
        ax.axhline(y, color="#E2E8F0", lw=0.65, zorder=1)

    # Plot each placed copy as an outward-pointing (left) triangle at distance_to_tip_bp (kb)
    for end in CHROM_ENDS:
        y = y_map[end]
        copies = sorted(by_end[end], key=lambda c: float(c["distance_to_tip_bp"]))
        # Small vertical jitter when two copies sit at nearly the same distance_to_tip
        placed_xs: list[tuple[float, float]] = []
        for c in copies:
            dist_kb = float(c["distance_to_tip_bp"]) / 1000.0
            in_blk = c["in_block_ge1kb"].strip() == "yes"
            jy = 0.0
            for px, py in placed_xs:
                if abs(dist_kb - px) < 1.8 and abs(jy - py) < 0.16:
                    jy = 0.18 if py <= 0 else -0.18
            placed_xs.append((dist_kb, jy))

            # If in a relocated >=1-kb block, draw subtle block tick behind the <=310-bp repeat
            if in_blk and c["block_placement"].strip() == "relocated":
                blk_kb = float(c["block_len"]) / 1000.0
                ax.plot(
                    [max(0.0, dist_kb - blk_kb * 0.3), dist_kb + blk_kb * 0.7],
                    [y + jy, y + jy],
                    color="#93C5FD",
                    lw=2.4,
                    solid_capstyle="butt",
                    zorder=2,
                )
            ax.scatter(
                [dist_kb],
                [y + jy],
                marker="<",
                s=22,
                color=FAMILY_PALETTE["FAM10"],
                edgecolor="#0F172A",
                linewidth=0.4,
                zorder=4,
            )

        # Count label at right
        ax.text(
            60.5,
            y,
            f"({len(copies)})",
            ha="left",
            va="center",
            fontsize=6.0,
            color="#334155",
        )

    # Plot 5 unplaced copies in a dedicated off-axis inset box in open space (II-L/II-R right, leaving (N) counts clear)
    ax_unp = ax.inset_axes([0.41, 0.68, 0.39, 0.14])
    ax_unp.set_xlim(0, 1)
    ax_unp.set_ylim(0, 1)
    ax_unp.set_xticks([])
    ax_unp.set_yticks([])
    for sp in ax_unp.spines.values():
        sp.set_color("#CBD5E1")
        sp.set_linewidth(0.7)
    ax_unp.set_facecolor("#F8FAFC")
    ax_unp.text(
        0.04,
        0.80,
        f"Unplaced contigs ({len(unplaced)})",
        ha="left",
        va="center",
        fontsize=6.0,
        fontweight="bold",
        color="#334155",
    )
    for idx, _c in enumerate(unplaced):
        ux = 0.12 + idx * 0.17
        ax_unp.scatter(
            [ux],
            [0.32],
            marker="s",
            s=18,
            color="#CBD5E1",
            edgecolor="#475569",
            linewidth=0.5,
            zorder=4,
        )

    ax.set_xlim(-2.0, 65.5)
    ax.set_ylim(-0.7, n_rows - 0.3)
    ax.set_yticks([y_map[r] for r in rows_order])
    ax.set_yticklabels(rows_order, fontsize=6.0, fontweight="bold")
    ax.set_xlabel("Distance from chromosome tip (kb)", fontsize=6.4, labelpad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_title(
        "FAM10 copies across 21 assemblies\n(53 placed outward / 58 total)",
        loc="left",
        fontsize=6.8,
        pad=4,
    )

    # Inset key in open space around V-R / X-L (x > 25 kb, no marks there)
    handles = [
        Line2D([0], [0], marker="<", color="none", markerfacecolor=FAMILY_PALETTE["FAM10"], markeredgecolor="#0F172A", markersize=5.0, label="≤310-bp FAM10 repeat (outward)"),
        Line2D([0], [0], color="#93C5FD", lw=2.8, label="Longer shared block (≥1 kb)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="#CBD5E1", markeredgecolor="#475569", markersize=4.5, label="Unplaced contig (no orientation)"),
    ]
    ax.legend(
        handles=handles,
        loc="center right",
        bbox_to_anchor=(0.90, 0.24),
        fontsize=6.0,
        handletextpad=0.35,
        borderpad=0.25,
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#E2E8F0",
    )


def _plot_fam03_and_orientation(
    ax_fam03: plt.Axes,
    ax_orient: plt.Axes,
    fam03_rows: list[dict[str, str]],
) -> None:
    """Panel B: 5.1-kb FAM03 unit at 5 other end tips (top) + separate orientation bars (bottom)."""
    # --- B top: 5.1-kb FAM03 unit + 5 tip occurrences within 7 kb ---
    ax_fam03.set_xlim(-4.2, 12.6)
    ax_fam03.set_ylim(-0.7, 6.2)
    ax_fam03.axis("off")

    # Top reference schematic: 5.1-kb FAM03 unit (not equated with aligned fragment lengths)
    y_ref = 5.4
    ax_fam03.text(-4.0, y_ref, "5.1-kb unit", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#0F172A")
    ax_fam03.add_patch(
        mpatches.Rectangle((0.0, y_ref - 0.32), 5.1, 0.64, facecolor="#FEF3C7", edgecolor="#D97706", linewidth=0.8)
    )
    ax_fam03.text(3.2, y_ref, "5.1-kb FAM03", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#92400E")
    _draw_cbm_tri(ax_fam03, 0.65, y_ref, "FAM03")

    # Divider + subtitle clarifying span vs unit length
    ax_fam03.plot([-4.0, 12.0], [4.98, 4.98], color="#CBD5E1", lw=0.6)
    ax_fam03.text(
        -0.5,
        4.62,
        "Span of matching hits (best match; near <7 kb)",
        ha="left",
        va="center",
        fontsize=6.0,
        color="#475569",
        style="italic",
    )

    # 5 tip occurrences from fig5a_fam03_units.tsv (near edge within 7 kb of tip)
    for idx, r in enumerate(fam03_rows):
        y = 3.85 - idx * 0.85
        iso = r["assembly"].strip()
        end = r["end"].strip()
        d_tip_kb = float(r["distance_to_tip_bp"]) / 1000.0
        len_kb = float(r["length_bp"]) / 1000.0
        best_cp = r["best_copy"].strip()
        end_col = END_ORIGIN_PALETTE.get(end, "#64748B")

        ax_fam03.text(-4.0, y, f"{iso} {end}", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#0F172A")
        # Tip-to-unit chromosome bar (0 to 12.0 kb)
        ax_fam03.add_patch(
            mpatches.Rectangle((0.0, y - 0.30), 12.0, 0.60, facecolor=ELIMINATED_SHADE, edgecolor="#94A3B8", linewidth=0.4)
        )
        # Span of qualifying matching hits (pooled across reference copies)
        bar_w = min(len_kb, 12.0 - d_tip_kb)
        ax_fam03.add_patch(
            mpatches.Rectangle((d_tip_kb, y - 0.30), bar_w, 0.60, facecolor="#FDE68A", edgecolor=end_col, linewidth=0.7)
        )
        lbl_txt = f"{len_kb:.1f} kb ({best_cp})"
        txt_w = 3.3  # approx. label width in kb units at 6 pt
        if bar_w >= txt_w + 0.8:
            tx, ha = d_tip_kb + bar_w * 0.5, "center"
        elif d_tip_kb + bar_w + 0.25 + txt_w <= 11.8:
            tx, ha = d_tip_kb + bar_w + 0.25, "left"
        else:
            tx, ha = d_tip_kb - 0.25, "right"
        ax_fam03.text(tx, y, lbl_txt, ha=ha, va="center", fontsize=6.0, color="#0F172A", fontweight="bold", zorder=6)

    # Scale ticks at bottom (0 to 12 kb)
    ax_fam03.plot([0.0, 12.0], [-0.12, -0.12], color="#475569", lw=0.7)
    for tk, tlbl in ((0, "0 (Tip)"), (4, "4"), (8, "8"), (12, "12 kb")):
        ax_fam03.plot([tk, tk], [-0.12, -0.22], color="#475569", lw=0.7)
        ax_fam03.text(tk, -0.28, tlbl, ha="center", va="top", fontsize=6.0, color="#334155")
    ax_fam03.set_title("FAM03: 5.1-kb unit vs. spans of matching hits", loc="left", fontsize=6.6, pad=3)

    # --- B bottom: Shared-block orientation vs FAM10 orientation (kept strictly separate) ---
    ax_orient.set_xlim(0, 108)
    ax_orient.set_ylim(-0.6, 1.7)
    # Bar 1: 1,652 / 1,736 (95.2%) shared end blocks
    pct_blk = 100.0 * 1652.0 / 1736.0
    ax_orient.barh([1.0], [pct_blk], height=0.45, color="#64748B", edgecolor="#334155", linewidth=0.5)
    ax_orient.barh([1.0], [100.0 - pct_blk], left=[pct_blk], height=0.45, color="#E2E8F0", edgecolor="#94A3B8", linewidth=0.4)
    ax_orient.text(2.0, 1.0, "1,652 / 1,736 (95.2%) conserved", va="center", ha="left", fontsize=6.0, color="#FFFFFF", fontweight="bold")

    # Bar 2: 53 / 53 (100%) placed FAM10 repeats
    ax_orient.barh([0.1], [100.0], height=0.45, color=FAMILY_PALETTE["FAM10"], edgecolor="#0F172A", linewidth=0.5)
    ax_orient.text(2.0, 0.1, "53 / 53 (100%) outward", va="center", ha="left", fontsize=6.0, color="#FFFFFF", fontweight="bold")

    ax_orient.set_yticks([0.1, 1.0])
    ax_orient.set_yticklabels(["Placed FAM10\nrepeats", "Shared end\nblocks"], fontsize=6.0, fontweight="bold")
    ax_orient.set_xlabel("% oriented toward telomere", fontsize=6.0, labelpad=1.5)
    ax_orient.spines["top"].set_visible(False)
    ax_orient.spines["right"].set_visible(False)
    ax_orient.set_title("Telomere orientation", loc="left", fontsize=7.0, pad=3)


def _plot_cez274_consequence(ax: plt.Axes, cez_rows: list[dict[str, str]]) -> None:
    """Panel C: CEZ-274 IV-L with new FAM10 copy 2.96 kb outward of IV-L.1; telomere still at IV-L.1."""
    # From CEZ-274_IV-L_evidence.tsv: IV-L.1 at 22,688; FAM10 copy at 19,724 (2.96 kb outward)
    pos_ivl1 = float(cez_rows[0]["contig4_pos"]) / 1000.0
    pos_fam10 = float(cez_rows[1]["contig4_pos"]) / 1000.0
    diff_kb = pos_ivl1 - pos_fam10

    xmin, xmax = 12.0, 30.0
    span = xmax - xmin
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-0.5, 1.55)

    y = 0.48
    h = 0.34
    # Eliminated DNA outward of IV-L.1 (shaded grey, matching Fig 4B)
    ax.add_patch(
        mpatches.Rectangle((xmin, y - h / 2), pos_ivl1 - xmin, h, facecolor=ELIMINATED_SHADE, edgecolor="#64748B", linewidth=0.6)
    )
    # Retained DNA inward of IV-L.1 (unshaded white, matching Fig 4B)
    ax.add_patch(
        mpatches.Rectangle((pos_ivl1, y - h / 2), xmax - pos_ivl1, h, facecolor=RETAINED_FILL, edgecolor="#334155", linewidth=0.7)
    )
    # Top origin stripe (IV-L)
    ax.add_patch(
        mpatches.Rectangle((xmin, y + h / 2 - 0.07), xmax - xmin, 0.07, facecolor=END_ORIGIN_PALETTE["IV-L"], edgecolor="none")
    )

    _draw_cbm_tri(ax, pos_fam10, y, "FAM10", "FAM10 copy\n(outward)", dy=0.30, fontsize=6.0)
    _draw_cbm_tri(ax, pos_ivl1, y, "FAM09", "IV-L.1", dy=0.30, fontsize=6.0)
    _draw_telomere(ax, pos_ivl1, y, span, h=0.34)

    # Mark 2.96 kb outward distance
    ax.annotate(
        "",
        xy=(pos_fam10, y - 0.28),
        xytext=(pos_ivl1, y - 0.28),
        arrowprops=dict(arrowstyle="<->", color="#0F172A", lw=0.8),
    )
    ax.text(
        0.5 * (pos_fam10 + pos_ivl1),
        y - 0.40,
        f"{diff_kb:.2f} kb outward",
        ha="center",
        va="top",
        fontsize=6.0,
        fontweight="bold",
        color="#0F172A",
    )

    ax.set_yticks([y])
    ax.set_yticklabels(["CEZ-274\nIV-L"], fontsize=6.0, fontweight="bold")
    ax.set_xticks([12, 16, 20, 24, 28])
    ax.set_xticklabels(["12", "16", "20", "24", "28 kb"], fontsize=6.0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("Copy outward of boundary leaves somatic end at IV-L.1", loc="left", fontsize=7.0, pad=3)


def _plot_panel_d(ax_vl: plt.Axes, ax_xl: plt.Axes, tandem_rows: list[dict[str, str]]) -> None:
    """Panel D: V-L (.4+.3 | .2+.1) and X-L (.3 | .2, with .1 outside) tandem duplications."""
    vl_rows = [r for r in tandem_rows if r["end"].strip() == "V-L"]
    xl_rows = [r for r in tandem_rows if r["end"].strip() == "X-L"]

    # --- V-L tandem duplication (21,162-26,002 | 26,053-30,904; 99.73%) ---
    xmin, xmax = 18.0, 34.0
    span = xmax - xmin
    ax_vl.set_xlim(xmin, xmax)
    ax_vl.set_ylim(0.0, 1.80)

    y = 0.55
    h = 0.36
    vl1_pos = [float(r["site_pos"]) / 1000.0 for r in vl_rows if r["site_id"].strip() == "V-L.1"][0]

    # Eliminated 18..V-L.1, retained V-L.1..34
    ax_vl.add_patch(mpatches.Rectangle((xmin, y - h / 2), vl1_pos - xmin, h, facecolor=ELIMINATED_SHADE, edgecolor="#64748B", lw=0.6))
    ax_vl.add_patch(mpatches.Rectangle((vl1_pos, y - h / 2), xmax - vl1_pos, h, facecolor=RETAINED_FILL, edgecolor="#334155", lw=0.7))

    # Draw unit 1 and unit 2 brackets/boxes
    u1_s, u1_e = 21.162, 26.002
    u2_s, u2_e = 26.053, 30.904
    for us, ue, ulbl in (
        (u1_s, u1_e, "Unit 1 (4.8 kb)"),
        (u2_s, u2_e, "Unit 2 (4.9 kb)"),
    ):
        ax_vl.add_patch(mpatches.Rectangle((us, y - h / 2 - 0.05), ue - us, h + 0.10, facecolor="none", edgecolor="#0284C7", lw=0.9, ls="--", zorder=4))
        ax_vl.text(0.5 * (us + ue), y - h / 2 - 0.14, ulbl, ha="center", va="top", fontsize=6.0, fontweight="bold", color="#0369A1")

    # Plot the 4 sites from coordinates (offset V-L.3 left and V-L.2 right so labels don't collide)
    site_xs: dict[str, float] = {}
    for r in vl_rows:
        sid = r["site_id"].strip()
        sx = float(r["site_pos"]) / 1000.0
        fam = r["family"].strip()
        site_xs[sid] = sx
        if sid == "V-L.3":
            _draw_cbm_tri(ax_vl, sx, y, fam)
            ax_vl.text(sx - 0.15, y + 0.34, sid, ha="right", va="bottom", fontsize=6.0, fontweight="bold", color="#0F172A")
        elif sid == "V-L.2":
            _draw_cbm_tri(ax_vl, sx, y, fam)
            ax_vl.text(sx + 0.15, y + 0.34, sid, ha="left", va="bottom", fontsize=6.0, fontweight="bold", color="#0F172A")
        else:
            _draw_cbm_tri(ax_vl, sx, y, fam, sid, dy=0.34, fontsize=6.0)

    _draw_telomere(ax_vl, vl1_pos, y, span, h=0.36)

    # Correspondence lines: .4 <-> .2 (FAM10) and .3 <-> .1 (FAM12)
    for s_a, s_b, fam, ay in (
        ("V-L.4", "V-L.2", "FAM10", 1.38),
        ("V-L.3", "V-L.1", "FAM12", 1.60),
    ):
        xa, xb = site_xs[s_a], site_xs[s_b]
        col = family_color(fam)
        ax_vl.plot([xa, xa, xb, xb], [y + 0.50, ay, ay, y + 0.50], color=col, lw=0.9, ls=":")
        ax_vl.text(0.5 * (xa + xb), ay + 0.03, fam, ha="center", va="bottom", fontsize=6.0, color=col, fontweight="bold")

    ax_vl.set_yticks([y])
    ax_vl.set_yticklabels(["V-L\n(99.73%)"], fontsize=6.0, fontweight="bold")
    ax_vl.set_xticks([20, 24, 28, 32])
    ax_vl.set_xticklabels(["20", "24", "28", "32 kb"], fontsize=6.0)
    ax_vl.spines["top"].set_visible(False)
    ax_vl.spines["right"].set_visible(False)
    ax_vl.spines["left"].set_visible(False)
    ax_vl.tick_params(axis="y", length=0)
    ax_vl.set_title("V-L tandem duplication (CEW1)", loc="left", fontsize=7.0, pad=4)

    # --- X-L tandem duplication (8,229-29,800 | 29,798-51,375; 99.88%; X-L.1 outside) ---
    xmin_x, xmax_x = 4.0, 58.0
    span_x = xmax_x - xmin_x
    ax_xl.set_xlim(xmin_x, xmax_x)
    ax_xl.set_ylim(0.0, 1.80)

    xl1_pos = [float(r["site_pos"]) / 1000.0 for r in xl_rows if r["site_id"].strip() == "X-L.1"][0]
    ax_xl.add_patch(mpatches.Rectangle((xmin_x, y - h / 2), xl1_pos - xmin_x, h, facecolor=ELIMINATED_SHADE, edgecolor="#64748B", lw=0.6))
    ax_xl.add_patch(mpatches.Rectangle((xl1_pos, y - h / 2), xmax_x - xl1_pos, h, facecolor=RETAINED_FILL, edgecolor="#334155", lw=0.7))

    for us, ue, ulbl in (
        (8.229, 29.800, "Unit 1 (21.6 kb)"),
        (29.798, 51.375, "Unit 2 (21.6 kb)"),
    ):
        ax_xl.add_patch(mpatches.Rectangle((us, y - h / 2 - 0.05), ue - us, h + 0.10, facecolor="none", edgecolor="#D97706", lw=0.9, ls="--", zorder=4))
        ax_xl.text(0.5 * (us + ue), y - h / 2 - 0.14, ulbl, ha="center", va="top", fontsize=6.0, fontweight="bold", color="#B45309")

    xl_xs: dict[str, float] = {}
    for r in xl_rows:
        sid = r["site_id"].strip()
        sx = float(r["site_pos"]) / 1000.0
        fam = r["family"].strip()
        xl_xs[sid] = sx
        _draw_cbm_tri(ax_xl, sx, y, fam, sid, dy=0.34, fontsize=6.0)

    _draw_telomere(ax_xl, xl1_pos, y, span_x, h=0.36)

    # Correspondence arc X-L.3 <-> X-L.2 + link to Fig. 2C
    x3, x2 = xl_xs["X-L.3"], xl_xs["X-L.2"]
    col_f3 = family_color("FAM03")
    ax_xl.plot([x3, x3, x2, x2], [y + 0.50, 1.38, 1.38, y + 0.50], color=col_f3, lw=0.9, ls=":")
    ax_xl.text(0.5 * (x3 + x2), 1.41, "FAM03 (Fig. 2C shift)", ha="center", va="bottom", fontsize=6.0, color=col_f3, fontweight="bold")

    ax_xl.set_yticks([y])
    ax_xl.set_yticklabels(["X-L\n(99.88%)"], fontsize=6.0, fontweight="bold")
    ax_xl.set_xticks([10, 20, 30, 40, 50])
    ax_xl.set_xticklabels(["10", "20", "30", "40", "50 kb"], fontsize=6.0)
    ax_xl.spines["top"].set_visible(False)
    ax_xl.spines["right"].set_visible(False)
    ax_xl.spines["left"].set_visible(False)
    ax_xl.tick_params(axis="y", length=0)
    ax_xl.set_title("X-L tandem duplication (CEW1)", loc="left", fontsize=7.0, pad=4)


def build_figure() -> tuple[Path, Path, Path]:
    """Construct, render, and save Figure 5 and its legend."""
    apply_gbe_style()
    fam10_rows = _load_tsv(FAM10_COPIES_REL)
    fam03_rows = _load_tsv(FAM03_UNITS_REL)
    tandem_rows = _load_tsv(TANDEM_UNITS_REL)
    cez_rows = _load_tsv(CEZ274_REL)

    fig = plt.figure(figsize=(DOUBLE_COL_IN, 7.7))
    outer = gridspec.GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[1.38, 0.88],
        hspace=0.30,
        left=0.095,
        right=0.97,
        top=0.95,
        bottom=0.06,
    )

    # Top row: left A (FAM10 copies) + right column B (FAM03 unit over orientation) and C (CEZ-274)
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.05, 1.15], wspace=0.28)
    ax_fam10 = fig.add_subplot(gs_a[0, 0])

    gs_a_right = gridspec.GridSpecFromSubplotSpec(
        3, 1, subplot_spec=gs_a[0, 1], height_ratios=[1.25, 0.55, 0.90], hspace=0.80
    )
    ax_fam03 = fig.add_subplot(gs_a_right[0])
    ax_orient = fig.add_subplot(gs_a_right[1])
    ax_cez = fig.add_subplot(gs_a_right[2])

    # Panel D: bottom row split into V-L and X-L tandem duplications
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.0, 1.12], wspace=0.22)
    ax_vl = fig.add_subplot(gs_b[0, 0])
    ax_xl = fig.add_subplot(gs_b[0, 1])

    _plot_fam10_copies(ax_fam10, fam10_rows)
    _plot_fam03_and_orientation(ax_fam03, ax_orient, fam03_rows)
    _plot_cez274_consequence(ax_cez, cez_rows)
    _plot_panel_d(ax_vl, ax_xl, tandem_rows)

    add_panel_label(ax_fam10, "A", fig_x=PANEL_LABEL_LEFT_X, fig_y=PANEL_LABEL_TOP_Y)
    add_panel_label(ax_fam03, "B", fig_x=PANEL_LABEL_RIGHT_X, fig_y=PANEL_LABEL_TOP_Y)
    add_panel_label(ax_cez, "C", fig_x=PANEL_LABEL_RIGHT_X, y=1.10)
    add_panel_label(ax_vl, "D", fig_x=PANEL_LABEL_LEFT_X, y=1.06)

    pdf_path, png_path, _tif_path = save_figure(fig, FIGURES_DIR / "fig5_copied_sites")
    plt.close(fig)

    legend_path = write_legend_md(
        FIGURES_DIR / "fig5_copied_sites.legend.md",
        title="Copied break sites ride on sequence shared among chromosome ends and keep their orientation to the telomere.",
        legend=(
            "(A–C) Copying between chromosome ends. (A) Individual positions of the 58 FAM10 "
            "copies across 21 assemblies grouped by chromosome end (53 placed copies across all "
            "12 ends, all pointing outward, and 5 unplaced copies shown off-axis in an inset box "
            "without tip distance or orientation assignment); blue bars indicate longer shared "
            "blocks (1 kb or longer) carrying the shorter repeat. (B) Top: the 5.1-kb FAM03 "
            "unit compared with spans of qualifying matching hits pooled across reference copies "
            "in five isolates whose near edge lies within 7 kb of another chromosome tip (labels "
            "give the span of matching hits and, in parentheses, the best-matching reference site "
            "rather than a proven donor). Bottom: telomere-orientation counts "
            "shown separately for shared end blocks (1,652 of 1,736 conserved) and placed FAM10 "
            "repeats (53 of 53 outward). (C) CEZ-274 IV-L drawn telomere-left with "
            "the same glyphs as Figure 4B, showing a FAM10 copy 2.96 kb outward of IV-L.1 while "
            "the somatic telomere remains at IV-L.1 (shaded grey, eliminated DNA; unshaded, "
            "retained DNA). "
            "Abbreviations: chromosome ends are named by chromosome number (I-V, X) and arm "
            "(L, left; R, right), e.g. IV-L; numbered labels such as V-L.1 or X-R.2 denote "
            "individual break sites or matching reference copies numbered from the tip within an "
            "end; FAM03, FAM09, FAM10 and FAM12 are break-site repeat families; CEZ-083, CEZ-138, "
            "CEZ-274, DF5062, DF5110, DF5111 and CEW1 are isolate or assembly identifiers; "
            "bp, base pairs; kb, kilobases; Tip, chromosome tip (telomere-proximal end). "
            "(D) Tandem duplications within chromosome ends in CEW1, drawn telomere-left. "
            "Left: V-L 4.8-kb/4.9-kb tandem units (99.73% identity), pairing V-L.4 with V-L.3 "
            "in Unit 1 and V-L.2 with V-L.1 in Unit 2, with dotted lines linking corresponding "
            "FAM10 and FAM12 sites. Right: X-L 21.6-kb tandem units (99.88% identity) holding "
            "X-L.3 and X-L.2 at matching offsets, with the retention boundary X-L.1 outside Unit 2 "
            "(linked to the pdeDf106 mutant shift in Figure 2C)."
        ),
        alt_text=(
            "Four-panel figure showing between-end copying of FAM10 repeats (Panel A), the 5.1-kb "
            "FAM03 unit and conserved telomere orientation (Panel B), CEZ-274 IV-L, where a FAM10 "
            "copy outward of IV-L.1 leaves the somatic end unchanged (Panel C), and within-end "
            "tandem duplications at V-L and X-L in CEW1 (Panel D)."
        ),
    )
    return pdf_path, png_path, legend_path


if __name__ == "__main__":
    p_pdf, p_png, p_leg = build_figure()
    print(f"Wrote {p_pdf}")
    print(f"Wrote {p_png}")
    print(f"Wrote {p_leg}")
