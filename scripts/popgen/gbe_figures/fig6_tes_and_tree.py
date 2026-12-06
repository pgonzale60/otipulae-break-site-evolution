"""Build Figure 6 (§6): Polymorphic transposable elements near chromosome ends do not carry break sites."""
from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.popgen.gbe_figures import style  # noqa: E402
from scripts.popgen.gbe_figures.style import (  # noqa: E402
    DOUBLE_COL_IN,
    ELIMINATED_SHADE,
    FIGURES_DIR,
    MAX_HEIGHT_IN,
    RETAINED_FILL,
    add_panel_label,
    apply_gbe_style,
    family_color,
    lineage_color,
    load_core_tree_and_order,
    open_repo_file,
    save_figure,
    write_legend_md,
)

TE_INSTANCES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6a_te_instances.tsv"
)
IVL_NEST_STATES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6a_ivl_nest_states.tsv"
)
TREE_MARKS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6b_tree_marks.tsv"
)
SITE_SCORES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/site_scores.tsv"
)
NEST_ANN_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/ivl_te_nest/nest_annotation.tsv"
)

TELO_COLOR = "#0F172A"
DE_COLORS: dict[str, str] = {
    "copy/relocation": "#0284C7",
    "rearranged-unmoved": "#E69F00",
    "site loss": "#BE123C",
    "unresolved": "#64748B",
}


@dataclass
class TreeNode:
    """Minimal Newick tree node for plotting rectangular phylograms."""

    name: str = ""
    length: float = 0.0
    children: list[TreeNode] = field(default_factory=list)
    x: float = 0.0
    y: float = 0.0


def parse_newick(newick: str) -> TreeNode:
    """Parse a Newick string with optional branch lengths and internal labels."""
    s = newick.strip().rstrip(";")
    stack: list[TreeNode] = []
    root = TreeNode()
    curr = root
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "(":
            child = TreeNode()
            curr.children.append(child)
            stack.append(curr)
            curr = child
            i += 1
        elif ch == ",":
            sibling = TreeNode()
            stack[-1].children.append(sibling)
            curr = sibling
            i += 1
        elif ch == ")":
            curr = stack.pop()
            i += 1
            start = i
            while i < n and s[i] not in ",():;":
                i += 1
            label = s[start:i].strip().strip("'\"")
            if label:
                curr.name = label
        elif ch == ":":
            i += 1
            start = i
            while i < n and s[i] not in ",():;":
                i += 1
            val = s[start:i].strip()
            if val:
                curr.length = float(val)
        else:
            start = i
            while i < n and s[i] not in ",():;":
                i += 1
            label = s[start:i].strip().strip("'\"")
            if label:
                curr.name = label
    if len(root.children) == 1 and not root.name and root.length == 0.0:
        return root.children[0]
    return root


def layout_tree(node: TreeNode, y_map: dict[str, float], depth: float = 0.0) -> float:
    """Assign (x, y) coordinates; leaves follow Figure 1 y_map."""
    node.x = depth + node.length
    if not node.children:
        node.y = y_map[node.name]
        return node.y
    ys = [layout_tree(ch, y_map, node.x) for ch in node.children]
    node.y = 0.5 * (min(ys) + max(ys))
    return node.y


def _iter_nodes(node: TreeNode):
    yield node
    for ch in node.children:
        yield from _iter_nodes(ch)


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


def _plot_panel_b_tree(
    ax: plt.Axes,
    tree_data: Any,
    tree_marks: list[dict[str, str]],
) -> None:
    """Panel B: Figure 1 tree with 4 site-presence reconstructions and 24 derived-end state changes."""
    tip_order: list[str] = tree_data.tip_order
    n_tips = len(tip_order)
    y_map = {tip: float(n_tips - 1 - idx) for idx, tip in enumerate(tip_order)}

    root = parse_newick(tree_data.newick)
    layout_tree(root, y_map)
    nodes_by_name = {nd.name: nd for nd in _iter_nodes(root) if nd.name}
    max_x = max(nd.x for nd in _iter_nodes(root)) or 0.2

    # Draw tree branches
    def draw_branches(node: TreeNode) -> None:
        if not node.children:
            return
        ys = [ch.y for ch in node.children]
        ax.plot([node.x, node.x], [min(ys), max(ys)], color="#475569", lw=0.65, solid_capstyle="butt", zorder=1)
        for ch in node.children:
            ax.plot([node.x, ch.x], [ch.y, ch.y], color="#475569", lw=0.65, solid_capstyle="butt", zorder=1)
            draw_branches(ch)

    draw_branches(root)

    # Tip labels + lineage dots
    label_x = max_x * 1.05
    for tip in tip_order:
        y = y_map[tip]
        lin = tree_data.lineages[tip]
        ax.scatter([max_x * 1.02], [y], s=10, color=lineage_color(lin), edgecolor="none", zorder=3)
        ax.text(
            label_x,
            y,
            tip,
            va="center",
            ha="left",
            fontsize=6.0,
            fontweight="bold" if tip == "CEW1" else "normal",
            color="#64748B" if tip == "JU75" else "#0F172A",
        )

    # Map unique derived-end marks onto exact branches (23 unique + 1 ambiguous bracket)
    # Internal stem nodes: Inner28, Inner33, Inner25, Inner37
    # Tip branches: DF5062(2), JU495(2), DF5103, JU1355(2), JU1796, JU1094(2),
    #               CEZ-107, DF5111, JU1881, PS320, BC4783, DF5123, CEZ-083, DF5110, CEZ-061
    derived_rows = [r for r in tree_marks if r["reconstruction"] == "derived_end"]
    branch_events: dict[str, list[dict[str, str]]] = defaultdict(list)

    for r in derived_rows:
        if r["placement"] == "ambiguous":
            continue  # DE-I-L-FAM10arr1I32199-1 {DF5111, DF5123} -> undirected bracket
        tips = [t.strip() for t in r["branch_tips"].split(";")]
        if len(tips) == 1:
            branch_events[tips[0]].append(r)
        elif set(tips) == {"CEZ-047", "CEZ-156", "CEZ-263"}:
            branch_events["Inner28"].append(r)
        elif set(tips) == {"CEZ-138", "CEZ-144"}:
            branch_events["Inner33"].append(r)
        elif set(tips) == {"DF5110", "JU1094", "JU177", "JU178", "JU2551"}:
            branch_events["Inner25"].append(r)
        elif set(tips) == {"CEZ-138", "CEZ-144", "CEZ-224"}:
            branch_events["Inner37"].append(r)

    # Plot the 23 unique derived-end marks on their branches (offset horizontally if 2 on same branch)
    for bname, evs in branch_events.items():
        nd = nodes_by_name[bname]
        bx_end = nd.x
        bx_start = nd.x - nd.length
        for k, ev in enumerate(evs):
            frac = 0.55 if len(evs) == 1 else (0.35 + 0.35 * k)
            mx = bx_start + frac * max(nd.length, max_x * 0.04)
            cls = ev["class"].strip()
            ax.scatter(
                [mx],
                [nd.y],
                s=20,
                marker="o",
                color=DE_COLORS[cls],
                edgecolor="#0F172A",
                linewidth=0.5,
                zorder=6,
            )

    # Ambiguous derived-end placement: {DF5111, DF5123} -> undirected bracket
    y_5111 = y_map["DF5111"]
    y_5123 = y_map["DF5123"]
    bx_amb = max_x * 1.40
    ax.plot([bx_amb - 0.005, bx_amb, bx_amb, bx_amb - 0.005], [y_5123, y_5123, y_5111, y_5111], color=DE_COLORS["copy/relocation"], lw=1.1, ls="-")
    ax.scatter([bx_amb], [0.5 * (y_5111 + y_5123)], s=22, marker="o", color="#FFFFFF", edgecolor=DE_COLORS["copy/relocation"], linewidth=1.1, zorder=6)
    ax.text(bx_amb + 0.006, y_5111 + 0.25, "I-L FAM10\n(1g+rev or 2g)", ha="left", va="center", fontsize=6.0, color="#0369A1")

    # Forced site-presence loss: SP-IV-L.1 on DF5123 (star right of tip, separate from 24)
    ax.scatter([max_x * 1.32], [y_5123], s=26, marker="*", color="#BE123C", edgecolor="#0F172A", linewidth=0.35, zorder=7)
    ax.text(bx_amb + 0.006, y_5123 - 0.35, "IV-L.1 forced loss\n(site presence)", ha="left", va="center", fontsize=6.0, color="#BE123C", fontweight="bold")

    # Shared I:32,199 flank haplotype: mark the 5 carriers individually and bracket the two groups separately
    carriers_g1 = ["CEZ-047", "CEZ-156", "CEZ-263"]
    carriers_g2 = ["CEZ-138", "CEZ-144"]
    for c_iso in carriers_g1 + carriers_g2:
        ax.scatter(
            [max_x * 1.35],
            [y_map[c_iso]],
            s=14,
            marker="D",
            facecolor="#0F766E",
            edgecolor="#0F172A",
            linewidth=0.35,
            zorder=7,
        )
    y_g1_lo, y_g1_hi = min(y_map[c] for c in carriers_g1), max(y_map[c] for c in carriers_g1)
    y_g2_lo, y_g2_hi = min(y_map[c] for c in carriers_g2), max(y_map[c] for c in carriers_g2)
    bx_g = max_x * 1.41
    ax.plot([max_x * 1.37, bx_g, bx_g, max_x * 1.37], [y_g1_lo, y_g1_lo, y_g1_hi, y_g1_hi], color="#0F766E", lw=1.0, zorder=5)
    ax.plot([max_x * 1.37, bx_g, bx_g, max_x * 1.37], [y_g2_lo, y_g2_lo, y_g2_hi, y_g2_hi], color="#0F766E", lw=1.0, zorder=5)
    y_i28 = 0.5 * (y_g1_lo + y_g1_hi)
    y_i33 = 0.5 * (y_g2_lo + y_g2_hi)
    hx = max_x * 1.46
    ax.plot([bx_g, hx, hx, bx_g], [y_i28, y_i28, y_i33, y_i33], color="#0F766E", lw=1.0, ls="--", zorder=4)
    ax.text(hx + 0.006, 0.5 * (y_i28 + y_i33), "Shared I:32,199\nflank haplotype\n(99.9% id.;\n5 marked tips)", ha="left", va="center", fontsize=6.0, color="#0F766E", fontweight="bold")

    # Scale bar
    ax.plot([0.0, 0.05], [-0.8, -0.8], color="#334155", lw=0.9)
    ax.text(0.025, -1.25, "0.05", ha="center", va="top", fontsize=6.0, color="#334155")

    ax.set_xlim(-max_x * 0.04, max_x * 1.95)
    ax.set_ylim(-11.8, n_tips - 0.2)
    ax.axis("off")
    ax.set_title("Minimum state changes on this tree", loc="left", fontsize=7.4, pad=4)

    # Compact legend placed cleanly below the tree (zero overlap with branches)
    leg_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=DE_COLORS["copy/relocation"], markeredgecolor="#0F172A", markersize=4.0, label="Copy / relocation (13)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=DE_COLORS["rearranged-unmoved"], markeredgecolor="#0F172A", markersize=4.0, label="Rearranged (1)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=DE_COLORS["site loss"], markeredgecolor="#0F172A", markersize=4.0, label="Derived-end loss (2)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=DE_COLORS["unresolved"], markeredgecolor="#0F172A", markersize=4.0, label="Unresolved end (8)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#FFFFFF", markeredgecolor=DE_COLORS["copy/relocation"], markeredgewidth=1.0, markersize=4.0, label="Ambiguous (1 of 24)"),
        Line2D([0], [0], marker="*", color="none", markerfacecolor="#BE123C", markeredgecolor="#0F172A", markersize=5.2, label="DF5123 IV-L.1 loss"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#0F766E", markeredgecolor="#0F172A", markersize=3.8, label="I:32,199 flank (5 tips)"),
        Line2D([0], [0], color="none", label="Unpolarised (3): IV-L.3, V-L.1, V-L.3"),
    ]
    ax.legend(
        handles=leg_handles,
        loc="lower left",
        bbox_to_anchor=(-0.03, 0.0),
        ncol=2,
        fontsize=6.0,
        columnspacing=0.6,
        handletextpad=0.3,
        labelspacing=0.22,
        borderpad=0.25,
        title="Derived-end (24 in total) and site-presence (4), counted separately",
        title_fontsize=6.2,
    )


def build_figure() -> tuple[Path, Path, Path]:
    """Construct, render, and save Figure 6 and its legend."""
    apply_gbe_style()
    te_rows = _load_tsv(TE_INSTANCES_REL)
    site_scores = _load_tsv(SITE_SCORES_REL)
    nest_rows = _load_tsv(NEST_ANN_REL)
    tree_marks = _load_tsv(TREE_MARKS_REL)
    tree_data = load_core_tree_and_order()

    fig = plt.figure(figsize=(DOUBLE_COL_IN - 0.16, min(8.95, MAX_HEIGHT_IN)))
    outer = gridspec.GridSpec(
        1,
        2,
        figure=fig,
        width_ratios=[0.95, 1.22],
        wspace=0.20,
        left=0.09,
        right=0.955,
        top=0.945,
        bottom=0.05,
    )

    # Panel A (left): top strip + TE histogram, bottom IV-L.1 nest example
    gs_a = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=outer[0, 0], height_ratios=[1.0, 0.72], hspace=0.26
    )
    gs_a_top = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=gs_a[0], height_ratios=[0.24, 0.72], hspace=0.08
    )
    ax_a_hist = fig.add_subplot(gs_a_top[1])
    ax_a_strip = fig.add_subplot(gs_a_top[0], sharex=ax_a_hist)
    ax_a_locus = fig.add_subplot(gs_a[1])

    # Panel B (right): tree with 24 derived-end changes + 4 site-presence reconstructions
    ax_b = fig.add_subplot(outer[0, 1])

    _plot_panel_a_hist(ax_a_strip, ax_a_hist, te_rows, site_scores)
    _plot_panel_a_locus(ax_a_locus, nest_rows)
    _plot_panel_b_tree(ax_b, tree_data, tree_marks)

    add_panel_label(ax_a_strip, "A", x=-0.16, y=1.12)
    add_panel_label(ax_b, "B", x=-0.04, y=1.015)

    pdf_path, png_path, _tif_path = save_figure(fig, FIGURES_DIR / "fig6_tes_and_tree")
    plt.close(fig)

    legend_path = write_legend_md(
        FIGURES_DIR / "fig6_tes_and_tree.legend.md",
        title="Polymorphic transposable elements near chromosome ends do not carry break sites, and site changes on the isolate tree are deletions and copies.",
        legend=(
            "(A) Top: 25 CEW1 break-site 33-bp PWM scores (circles, 12 retention boundaries; "
            "diamonds, 13 outer sites; coloured by family) above the histogram of best 33-bp "
            "PWM scores across 17,337 polymorphic TE-associated indel instances (grey), with "
            "the 1,068 instances at 173 near-end loci highlighted in orange. Vertical lines "
            "mark the TE maximum (5.92 bits), the detection threshold (24.21 bits), and the weakest CEW1 "
            "site (28.06 bits). Bottom: IV-L.1 locus drawn telomere-left (IV:35–60 kb) across "
            "CEW1 (16.8-kb Helitron/RTE nest present), the eight readable isolates lacking the "
            "nest (grouped lane), and DF5111 (partial nest), showing the IV-L.1 somatic end "
            "unchanged in all ten. "
            "(B) JU75-rooted core-SNP tree in Figure 1 tip order showing the 24 minimum "
            "derived-end state changes on this tree (13 copy/relocation, 1 rearranged allele, "
            "2 derived-end losses, and 8 unresolved ends; 23 unique branch placements and 1 "
            "ambiguous placement across DF5111 and DF5123 marked by an undirected bracket); "
            "the tree has no branch support, and these 24 changes fall into 11 distinct resolved "
            "arrangements plus 8 unresolved ends, so changes on it are not independent origins. "
            "Separately, the four site-presence reconstructions comprise one forced loss "
            "(DF5123 IV-L.1, star) and three unpolarised changes without assigned gain/loss "
            "direction (IV-L.3, V-L.1, V-L.3). Teal diamonds mark the five carriers "
            "(CEZ-047, CEZ-156, CEZ-263, CEZ-138, CEZ-144), bracketed as two separate groups "
            "linked by the dashed connector to show one shared I:32,199 flank haplotype across "
            "two placements on the core tree. CBM, chromosome break motif; PWM, position weight "
            "matrix; TE, transposable element; kb, kilobase; RTE, a clade of non-long-terminal-repeat retrotransposons; "
            "id., identity; g, gain; rev, reversal; 2g, two independent gains; unpolarised, no gain/loss "
            "direction assigned."
        ),
        alt_text=(
            "Two-panel figure showing that 17,337 polymorphic TE indel instances score at most "
            "5.92 bits, well below the 24.21-bit detection threshold, and that IV-L.1 stays fixed across "
            "Helitron/RTE nest states (Panel A), alongside the 43-isolate core-SNP tree mapping "
            "24 minimum derived-end state changes and the shared CEZ I:32,199 flank haplotype "
            "(Panel B)."
        ),
    )
    return pdf_path, png_path, legend_path


if __name__ == "__main__":
    p_pdf, p_png, p_leg = build_figure()
    print(f"Wrote {p_pdf}")
    print(f"Wrote {p_png}")
    print(f"Wrote {p_leg}")
