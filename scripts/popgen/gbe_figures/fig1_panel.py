"""Build Figure 1 (§1): Population panel of germline ends and somatic junctions."""
from __future__ import annotations

import csv
import sys
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib.colors as mcolors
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
    FIGURES_DIR,
    LINEAGE_PALETTE,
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


T6_ENDS_REL = "results/UNFROZEN/popgen/break_motif_origin/t6_ont_validation/t6_all21_ends.tsv"
SOMATIC_CALLS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/somatic_end_calls.tsv"
)
NON_CANON_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/"
    "non_canonical_somatic_ends.tsv"
)
TOTALS_BY_END_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/"
    "somatic_end_totals_by_end.tsv"
)

# Shared figure-fraction y for the A–C letters; the panels' axes start at different heights.
PANEL_LABEL_FIG_Y = 0.948

# Panel C somatic-end placement categories (never use "canonical" or "alternative")
CAT_BOUNDARY = "boundary"
CAT_REARRANGED = "rearranged"
CAT_OTHER = "other"
CAT_NOT_PLACED = "not_placed"

CAT_COLORS: dict[str, str] = {
    CAT_BOUNDARY: "#2A9D8F",
    CAT_REARRANGED: "#E69F00",
    CAT_OTHER: "#BE123C",
    CAT_NOT_PLACED: "#FFFFFF",
}

CAT_LABELS: dict[str, str] = {
    CAT_BOUNDARY: "Reference arrangement",
    CAT_REARRANGED: "Rearranged allele",
    CAT_OTHER: "At another position",
    CAT_NOT_PLACED: "Unplaced",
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
            parent = stack[-1]
            sibling = TreeNode()
            parent.children.append(sibling)
            curr = sibling
            i += 1
        elif ch == ")":
            curr = stack.pop()
            i += 1
            # Optional internal label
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
    """Assign (x, y) coordinates to each node; leaves follow y_map."""
    node.x = depth + node.length
    if not node.children:
        node.y = y_map[node.name]
        return node.y
    ys = [layout_tree(ch, y_map, node.x) for ch in node.children]
    node.y = 0.5 * (min(ys) + max(ys))
    return node.y


def draw_tree_branches(ax: plt.Axes, node: TreeNode) -> None:
    """Draw rectangular phylogram branches."""
    if not node.children:
        return
    ys = [ch.y for ch in node.children]
    ax.plot([node.x, node.x], [min(ys), max(ys)], color="#334155", lw=0.65, solid_capstyle="butt")
    for ch in node.children:
        ax.plot([node.x, ch.x], [ch.y, ch.y], color="#334155", lw=0.65, solid_capstyle="butt")
        draw_tree_branches(ax, ch)


def map_somatic_category(raw_class: str) -> str:
    """Map raw somatic_end_class values to the four Figure 1C categories."""
    if raw_class == "canonical":
        return CAT_BOUNDARY
    if raw_class == "canonical_site_rearranged_retained_side":
        return CAT_REARRANGED
    if raw_class in ("non_canonical_known_site", "non_canonical_DF5110_V-L_type_segment"):
        return CAT_OTHER
    if raw_class == "not_located":
        return CAT_NOT_PLACED
    raise ValueError(f"Unexpected somatic_end_class: {raw_class!r}")


def load_fig1_data() -> dict:
    """Load all Figure 1 datasets from the repository."""
    tree_data = load_core_tree_and_order()

    # 1B: 21 long-read assemblies x 12 ends
    t6_rows: dict[tuple[str, str], dict[str, str]] = {}
    ont_strains: set[str] = set()
    with open_repo_file(T6_ENDS_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            strain = row["strain"].strip()
            end = row["end"].strip()
            ont_strains.add(strain)
            t6_rows[(strain, end)] = row

    # 1C: 43 short-read panel isolates x 12 ends
    somatic_rows: dict[tuple[str, str], dict[str, str]] = {}
    ill_strains: set[str] = set()
    with open_repo_file(SOMATIC_CALLS_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            iso = row["isolate"].strip()
            end = row["end"].strip()
            ill_strains.add(iso)
            somatic_rows[(iso, end)] = row

    # Cross-check non_canonical_somatic_ends.tsv
    with open_repo_file(NON_CANON_REL) as fh:
        non_canon_rows = list(csv.DictReader(fh, delimiter="\t"))

    # Per-end and overall totals
    totals_by_end: dict[str, dict[str, int]] = {}
    with open_repo_file(TOTALS_BY_END_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            end = row["end"].strip()
            totals_by_end[end] = {
                CAT_BOUNDARY: int(row["canonical"]),
                CAT_REARRANGED: int(row["canonical_site_rearranged_retained_side"]),
                CAT_OTHER: int(row["non_canonical_known_site"])
                + int(row["non_canonical_DF5110_V-L_type_segment"]),
                CAT_NOT_PLACED: int(row["not_located"]),
                "total": int(row["total"]),
            }

    ont_order = [t for t in tree_data.tip_order if t in ont_strains]
    ill_order = [t for t in tree_data.tip_order if t in ill_strains]
    # Panel 1A SR column: all 43 panel isolates plus outgroup JU75 (Illumina genotypes)
    sr_strains = ill_strains | {"JU75"}

    return {
        "tree": tree_data,
        "t6_rows": t6_rows,
        "ont_order": ont_order,
        "ont_strains": ont_strains,
        "somatic_rows": somatic_rows,
        "ill_order": ill_order,
        "ill_strains": ill_strains,
        "sr_strains": sr_strains,
        "non_canon_rows": non_canon_rows,
        "totals_by_end": totals_by_end,
    }


def build_figure() -> tuple[Path, Path, Path]:
    """Construct, render, and save Figure 1 and its legend."""
    apply_gbe_style()
    data = load_fig1_data()
    tree_data = data["tree"]
    tip_order: list[str] = tree_data.tip_order
    ont_order: list[str] = data["ont_order"]
    ill_order: list[str] = data["ill_order"]
    totals_by_end = data["totals_by_end"]

    fig_w = DOUBLE_COL_IN
    fig_h = 7.45
    fig = plt.figure(figsize=(fig_w, fig_h))

    # Two-row, three-column layout so Panel A tips align horizontally with Panel C rows.
    # Row 0: A (tree + Lin/LR), B (top of middle col), C (43 ingroup rows + JU75 outgroup row)
    # Row 1: A scale bar, B/A/C legends (spanning both rows in middle col), C unplaced-ends strip
    outer_gs = gridspec.GridSpec(
        2,
        3,
        figure=fig,
        width_ratios=[1.12, 1.00, 1.08],
        height_ratios=[6.35, 1.10],
        wspace=0.45,
        hspace=0.08,
        left=0.02,
        right=0.975,
        top=0.93,
        bottom=0.055,
    )

    # ------------------------------------------------------------------
    # Panel A: 43-isolate core-SNP tree (+ JU75 outgroup)
    # ------------------------------------------------------------------
    ax_tree = fig.add_subplot(outer_gs[0, 0])
    n_tips = len(tip_order)
    y_map = {tip: float(n_tips - 1 - idx) for idx, tip in enumerate(tip_order)}

    root = parse_newick(tree_data.newick)
    layout_tree(root, y_map)
    draw_tree_branches(ax_tree, root)

    max_x = max(y_x for y_x in [root.x] + [
        node.x for node in _iter_nodes(root)
    ])
    if max_x <= 0:
        max_x = 0.2

    # Position metadata columns to the right of the tree tips (no uniform SR dots)
    label_x = max_x * 1.04
    lin_x = max_x * 1.49
    lr_x = max_x * 1.65

    for tip in tip_order:
        y = y_map[tip]
        lin = tree_data.lineages[tip]
        lcol = lineage_color(lin)
        # Tip label
        fontw = "bold" if tip == "CEW1" else "normal"
        ax_tree.text(
            label_x,
            y,
            tip,
            va="center",
            ha="left",
            fontsize=6.0,
            fontweight=fontw,
            color="#475569" if tip == "JU75" else "#0F172A",
        )
        # Lineage color swatch
        ax_tree.add_patch(
            mpatches.Rectangle(
                (lin_x - max_x * 0.035, y - 0.36),
                max_x * 0.07,
                0.72,
                facecolor=lcol,
                edgecolor="none",
            )
        )
        # Long-read assembly marker
        has_lr = tip in data["ont_strains"]
        ax_tree.plot(
            lr_x,
            y,
            marker="s",
            markersize=3.3,
            color="#1E293B" if has_lr else "#E2E8F0",
            markeredgecolor="#64748B" if not has_lr else "#1E293B",
            markeredgewidth=0.4,
        )

    # Column headers for metadata strips
    header_y = n_tips - 0.35
    ax_tree.text(lin_x, header_y, "Lin", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#334155")
    ax_tree.text(lr_x, header_y, "LR", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#334155")

    ax_tree.set_xlim(-max_x * 0.03, max_x * 1.76)
    ax_tree.set_ylim(-0.5, n_tips - 0.5)
    ax_tree.axis("off")
    ax_tree.text(
        0.08,
        1.024,
        "Core-SNP tree & panel data",
        transform=ax_tree.transAxes,
        fontsize=7.4,
        fontweight="bold",
        va="bottom",
        ha="left",
        color="#0F172A",
    )
    add_panel_label(ax_tree, "A", x=-0.01, fig_y=PANEL_LABEL_FIG_Y)

    # Scale bar + Panel A key in bottom-left below tree (beside A, not in B)
    ax_sb = fig.add_subplot(outer_gs[1, 0])
    ax_sb.set_xlim(0, 1)
    ax_sb.set_ylim(0, 1)
    ax_sb.axis("off")
    sb_frac = 0.05 / (max_x * 1.79)
    ax_sb.plot([0.01, 0.01 + sb_frac], [0.80, 0.80], color="#334155", lw=0.9)
    ax_sb.text(0.01 + sb_frac * 0.5, 0.67, "0.05", ha="center", va="top", fontsize=6.0, color="#334155")

    a_handles = [
        mpatches.Patch(facecolor=LINEAGE_PALETTE["NML"], label="NML"),
        mpatches.Patch(facecolor=LINEAGE_PALETTE["SML"], label="SML"),
        mpatches.Patch(facecolor=LINEAGE_PALETTE["LL"], label="LL"),
        mpatches.Patch(facecolor=LINEAGE_PALETTE["outgroup"], label="Outgroup (JU75)"),
        mpatches.Patch(facecolor=LINEAGE_PALETTE["unassigned"], label="Unassigned"),
        Line2D(
            [0], [0], marker="s", linestyle="none", markersize=3.6,
            markerfacecolor="#1E293B", markeredgecolor="#1E293B",
            label="LR: Long-read",
        ),
    ]
    leg_a = ax_sb.legend(
        handles=a_handles,
        loc="upper left",
        bbox_to_anchor=(0.27, 0.94),
        ncol=2,
        columnspacing=0.9,
        fontsize=6.0,
        handlelength=1.1,
        handletextpad=0.45,
        labelspacing=0.20,
        borderpad=0.0,
        title="Panel A lineages & data",
        title_fontsize=6.2,
    )
    leg_a._legend_box.align = "left"
    leg_a.get_title().set_fontweight("bold")
    ax_sb.add_artist(leg_a)

    # ------------------------------------------------------------------
    # Panel B (top-middle) + B/C Legends (mid-middle) + Panel D scheme (bottom-middle)
    # ------------------------------------------------------------------
    mid_gs = gridspec.GridSpecFromSubplotSpec(
        3,
        1,
        subplot_spec=outer_gs[:, 1],
        height_ratios=[1.12, 0.72, 0.56],
        hspace=0.20,
    )
    ax_ends = fig.add_subplot(mid_gs[0, 0])

    n_ont = len(ont_order)
    n_ends = len(CHROM_ENDS)
    grs_grid = np.full((n_ont, n_ends), np.nan, dtype=float)
    anchored_coords: list[tuple[int, int]] = []
    not_rec_coords: list[tuple[int, int]] = []

    for r_idx, strain in enumerate(ont_order):
        for c_idx, end in enumerate(CHROM_ENDS):
            row = data["t6_rows"][(strain, end)]
            bp = int(row["grs_bp"])
            if bp >= 250:
                grs_grid[r_idx, c_idx] = float(bp)
                if row["grs_status"] == "anchored_mq60":
                    anchored_coords.append((c_idx, r_idx))
            else:
                not_rec_coords.append((c_idx, r_idx))

    cmap_b = plt.get_cmap("YlGnBu").copy()
    norm_b = mcolors.LogNorm(vmin=250.0, vmax=150000.0)

    # Draw cells explicitly for crisp borders and distinct <250 bp hatching
    for r_idx in range(n_ont):
        for c_idx in range(n_ends):
            val = grs_grid[r_idx, c_idx]
            if np.isnan(val):
                rect = mpatches.Rectangle(
                    (c_idx - 0.5, r_idx - 0.5),
                    1.0,
                    1.0,
                    facecolor="#F1F5F9",
                    edgecolor="#CBD5E1",
                    linewidth=0.35,
                    hatch="////",
                )
            else:
                rect = mpatches.Rectangle(
                    (c_idx - 0.5, r_idx - 0.5),
                    1.0,
                    1.0,
                    facecolor=cmap_b(norm_b(val)),
                    edgecolor="#CBD5E1",
                    linewidth=0.35,
                )
            ax_ends.add_patch(rect)

    # Overlay anchor glyph (uniquely placed read, germ_span_mq60 >= 1)
    if anchored_coords:
        xs = [c for c, _ in anchored_coords]
        ys = [r for _, r in anchored_coords]
        ax_ends.scatter(
            xs,
            ys,
            s=6.5,
            c="#FFFFFF",
            edgecolors="#0F172A",
            linewidths=0.45,
            zorder=4,
        )

    ax_ends.set_xlim(-0.5, n_ends - 0.5)
    ax_ends.set_ylim(n_ont - 0.5, -0.5)
    ax_ends.set_xticks(range(n_ends))
    ax_ends.set_xticklabels(CHROM_ENDS, rotation=55, ha="right", fontsize=6.0)
    ax_ends.set_yticks(range(n_ont))
    ax_ends.set_yticklabels(ont_order, fontsize=6.0)
    ax_ends.tick_params(axis="both", length=2.0, pad=1.5)
    for spine in ax_ends.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.5)
        spine.set_edgecolor("#64748B")
    ax_ends.set_title("Germline ends (21 assemblies)", fontsize=7.4, loc="left", pad=10)
    add_panel_label(ax_ends, "B", x=-0.26, fig_y=PANEL_LABEL_FIG_Y)

    # Legends & Colorbar area (bottom-middle)
    ax_leg = fig.add_subplot(mid_gs[1, 0])
    ax_leg.axis("off")

    # Colorbar for Panel B
    cb_ax = ax_leg.inset_axes([0.02, 0.85, 0.90, 0.075])
    sm = plt.cm.ScalarMappable(cmap=cmap_b, norm=norm_b)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=cb_ax, orientation="horizontal")
    cbar.set_ticks([250, 1000, 10000, 100000])
    cbar.set_ticklabels(["250 bp", "1 kb", "10 kb", "100 kb"])
    cbar.ax.tick_params(labelsize=6.0, length=2.0, pad=1.5)
    cbar.outline.set_linewidth(0.5)
    ax_leg.text(
        0.02,
        0.955,
        "Eliminated DNA recovered beyond break site",
        fontsize=6.2,
        fontweight="bold",
        color="#0F172A",
        transform=ax_leg.transAxes,
    )

    # Panel B glyphs legend
    n_rec = int(np.sum(~np.isnan(grs_grid)))
    n_anc = len(anchored_coords)
    n_b_tot = n_ont * n_ends
    b_handles = [
        mpatches.Patch(
            facecolor="#F1F5F9",
            edgecolor="#64748B",
            linewidth=0.5,
            hatch="////",
            label="<250 bp recovered",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=3.8,
            markerfacecolor="#FFFFFF",
            markeredgecolor="#0F172A",
            markeredgewidth=0.6,
            label="Anchored by ≥1 MQ60 read",
        ),
    ]
    leg_b = ax_leg.legend(
        handles=b_handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.72),
        fontsize=6.0,
        handlelength=1.4,
        handletextpad=0.5,
        labelspacing=0.20,
        borderpad=0.0,
        title=f"Panel B ({n_rec}/{n_b_tot} recovered; {n_anc} MQ60)",
        title_fontsize=6.2,
    )
    leg_b._legend_box.align = "left"
    leg_b.get_title().set_fontweight("bold")
    ax_leg.add_artist(leg_b)

    # Panel C legend: group teal & gold under "At the CEW1 retention boundary (480)"
    all_tot = totals_by_end["ALL"]
    n_at_boundary = all_tot[CAT_BOUNDARY] + all_tot[CAT_REARRANGED]
    ax_leg.text(
        0.0,
        0.41,
        f"Panel C somatic end (n = {all_tot['total']})",
        fontsize=6.2,
        fontweight="bold",
        color="#0F172A",
        transform=ax_leg.transAxes,
    )
    ax_leg.text(
        0.01,
        0.34,
        f"At the CEW1 boundary ({n_at_boundary})",
        fontsize=6.0,
        fontweight="bold",
        color="#334155",
        transform=ax_leg.transAxes,
    )
    c_boundary_handles = [
        mpatches.Patch(
            facecolor=CAT_COLORS[CAT_BOUNDARY],
            edgecolor="#64748B",
            linewidth=0.4,
            label=f"Reference arrangement ({all_tot[CAT_BOUNDARY]})",
        ),
        mpatches.Patch(
            facecolor=CAT_COLORS[CAT_REARRANGED],
            edgecolor="#64748B",
            linewidth=0.4,
            label=f"{CAT_LABELS[CAT_REARRANGED]} ({all_tot[CAT_REARRANGED]})",
        ),
    ]
    leg_c1 = ax_leg.legend(
        handles=c_boundary_handles,
        loc="upper left",
        bbox_to_anchor=(0.04, 0.31),
        fontsize=6.0,
        handlelength=1.2,
        handletextpad=0.5,
        labelspacing=0.16,
        borderpad=0.0,
    )
    ax_leg.add_artist(leg_c1)

    c_other_handles = [
        mpatches.Patch(
            facecolor=CAT_COLORS[CAT_OTHER],
            edgecolor="#64748B",
            linewidth=0.4,
            label=f"{CAT_LABELS[CAT_OTHER]} ({all_tot[CAT_OTHER]})",
        ),
        mpatches.Patch(
            facecolor=CAT_COLORS[CAT_NOT_PLACED],
            edgecolor="#94A3B8",
            linewidth=0.5,
            label=f"{CAT_LABELS[CAT_NOT_PLACED]} ({all_tot[CAT_NOT_PLACED]})",
        ),
    ]
    leg_c2 = ax_leg.legend(
        handles=c_other_handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.14),
        fontsize=6.0,
        handlelength=1.2,
        handletextpad=0.5,
        labelspacing=0.16,
        borderpad=0.0,
    )
    ax_leg.add_artist(leg_c2)

    # ------------------------------------------------------------------
    # Panel D: Break-site nomenclature schematic (telomere left)
    # ------------------------------------------------------------------
    ax_scheme = fig.add_subplot(mid_gs[2, 0])
    ax_scheme.set_xlim(0, 10.0)
    ax_scheme.set_ylim(0, 4.2)
    ax_scheme.axis("off")
    ax_scheme.set_title("Break-site nomenclature", fontsize=7.4, loc="left", pad=4)
    scheme_pos = ax_scheme.get_position()
    add_panel_label(ax_scheme, "D", x=-0.26, fig_y=scheme_pos.y1 + 0.012)

    # Germline chromosome (top track, y=2.65..3.13)
    y_g = 2.65
    h_bar = 0.48
    x_tel = 1.20
    x_bndry = 6.35
    x_end = 9.75
    # Eliminated DNA (shaded) and Retained DNA (unshaded)
    ax_scheme.add_patch(
        mpatches.Rectangle(
            (x_tel, y_g), x_bndry - x_tel, h_bar,
            facecolor=ELIMINATED_SHADE, edgecolor="#475569", linewidth=0.55, zorder=2,
        )
    )
    ax_scheme.add_patch(
        mpatches.Rectangle(
            (x_bndry, y_g), x_end - x_bndry, h_bar,
            facecolor=RETAINED_FILL, edgecolor="#475569", linewidth=0.55, zorder=2,
        )
    )
    # Germline telomere on left
    telo_col = "#0D9488"
    ym_g = y_g + h_bar * 0.5
    ax_scheme.plot([x_tel, x_tel], [ym_g - 0.19, ym_g + 0.19], color="#475569", lw=1.1, zorder=4)
    for dy in (-0.14, 0.0, 0.14):
        ax_scheme.plot([x_tel - 0.35, x_tel], [ym_g + dy, ym_g + dy], color="#475569", lw=0.85, zorder=4)
    ax_scheme.text(0.05, ym_g, "Tel", fontsize=6.0, va="center", ha="left", color="#334155")

    # Outer sites (.3, .2) and retention boundary (.1) as CBM triangles coloured by family
    cbm_sites = [
        (2.65, "FAM01", ".3"),
        (4.45, "FAM10", ".2"),
        (x_bndry, "FAM03", ".1"),
    ]
    for cx, fam, lbl in cbm_sites:
        ax_scheme.scatter(
            [cx], [y_g + h_bar + 0.05], marker="^", s=26,
            color=family_color(fam), edgecolor="#0F172A", linewidth=0.5, zorder=6,
        )
        ax_scheme.text(
            cx, y_g + h_bar + 0.28, lbl, ha="center", va="bottom",
            fontsize=6.0, fontweight="bold", color="#0F172A",
        )
    ax_scheme.text(
        0.5 * (x_tel + x_bndry), y_g + h_bar * 0.5, "Eliminated",
        ha="center", va="center", fontsize=6.0, color="#334155", zorder=3,
    )
    ax_scheme.text(
        0.5 * (x_bndry + x_end), y_g + h_bar * 0.5, "Retained",
        ha="center", va="center", fontsize=6.0, color="#0F172A", zorder=3,
    )
    ax_scheme.text(0.05, y_g + h_bar + 0.28, "Germline", fontsize=6.0, va="bottom", ha="left", color="#475569")
    ax_scheme.text(3.55, y_g - 0.18, "Outer sites", fontsize=6.0, va="top", ha="center", color="#475569")
    ax_scheme.text(x_bndry, y_g - 0.18, "Boundary", fontsize=6.0, va="top", ha="center", fontweight="bold", color="#0F172A")

    # Somatic healed end (bottom track, y=0.65..1.13)
    y_s = 0.65
    ym_s = y_s + h_bar * 0.5
    ax_scheme.add_patch(
        mpatches.Rectangle(
            (x_bndry, y_s), x_end - x_bndry, h_bar,
            facecolor=RETAINED_FILL, edgecolor="#475569", linewidth=0.55, zorder=2,
        )
    )
    ax_scheme.plot([x_bndry, x_bndry], [ym_s - 0.19, ym_s + 0.19], color=telo_col, lw=1.3, zorder=6)
    for dy in (-0.14, 0.0, 0.14):
        ax_scheme.plot([x_bndry - 0.42, x_bndry], [ym_s + dy, ym_s + dy], color=telo_col, lw=1.0, zorder=6)
    ax_scheme.scatter([x_bndry], [ym_s], s=14, color=telo_col, zorder=7)
    ax_scheme.text(
        0.5 * (x_bndry + x_end), ym_s, "Retained",
        ha="center", va="center", fontsize=6.0, color="#0F172A", zorder=3,
    )
    ax_scheme.text(x_bndry - 0.68, ym_s, "Somatic\nend", fontsize=6.0, va="center", ha="right", color=telo_col, fontweight="bold")
    ax_scheme.text(0.05, 0.10, "CBM triangles coloured by family", fontsize=6.0, va="bottom", ha="left", color="#475569")

    # Dashed guide from boundary .1 to somatic end
    ax_scheme.plot([x_bndry, x_bndry], [y_s + h_bar + 0.05, y_g - 0.42], color="#94A3B8", lw=0.6, ls=":", zorder=1)

    # ------------------------------------------------------------------
    # Panel C: 43 short-read isolates x 12 ends + JU75 outgroup row
    # ------------------------------------------------------------------
    ax_som = fig.add_subplot(outer_gs[0, 2])
    c_bot_gs = gridspec.GridSpecFromSubplotSpec(
        2,
        1,
        subplot_spec=outer_gs[1, 2],
        height_ratios=[0.16, 0.84],
        hspace=0.0,
    )
    ax_unplaced = fig.add_subplot(c_bot_gs[0, 0])

    n_ill = len(ill_order)
    for tip in tip_order:
        y = y_map[tip]
        if tip == "JU75":
            continue
        for c_idx, end in enumerate(CHROM_ENDS):
            row = data["somatic_rows"][(tip, end)]
            cat = map_somatic_category(row["somatic_end_class"].strip())
            rect = mpatches.Rectangle(
                (c_idx - 0.5, y - 0.5),
                1.0,
                1.0,
                facecolor=CAT_COLORS[cat],
                edgecolor="#CBD5E1" if cat == CAT_NOT_PLACED else "#E2E8F0",
                linewidth=0.45 if cat == CAT_NOT_PLACED else 0.3,
            )
            ax_som.add_patch(rect)

    # Outer border around the 43 ingroup rows only (leaving JU75 row visibly open)
    ax_som.add_patch(
        mpatches.Rectangle(
            (-0.5, -0.5),
            n_ends,
            n_ill,
            facecolor="none",
            edgecolor="#64748B",
            linewidth=0.55,
            zorder=5,
        )
    )

    ax_som.set_xlim(-0.5, n_ends - 0.5)
    ax_som.set_ylim(-0.5, n_tips - 0.5)
    y_ticks = [y_map[t] for t in tip_order]
    y_labels = ["JU75 (outgroup)" if t == "JU75" else t for t in tip_order]
    ax_som.set_yticks(y_ticks)
    ax_som.set_yticklabels(y_labels, fontsize=6.0)
    for tick_lbl, t in zip(ax_som.get_yticklabels(), tip_order):
        if t == "JU75":
            tick_lbl.set_color("#64748B")
            tick_lbl.set_style("italic")
        elif t == "CEW1":
            tick_lbl.set_fontweight("bold")
    # Arm ticks and labels sit under the unplaced-ends strip, which is directly below the heatmap.
    ax_som.set_xticks(range(n_ends))
    ax_som.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_som.tick_params(axis="y", length=2.0, pad=1.5)
    for spine in ax_som.spines.values():
        spine.set_visible(False)
    ax_som.set_title(f"Somatic ends ({n_ill} panel isolates)", fontsize=7.4, loc="left", pad=10)
    add_panel_label(ax_som, "C", x=-0.28, fig_y=PANEL_LABEL_FIG_Y)

    # Bottom strip: Unplaced ends per arm
    unplaced_counts = [totals_by_end[end][CAT_NOT_PLACED] for end in CHROM_ENDS]
    max_unp = max(unplaced_counts) if unplaced_counts else 1
    for c_idx, cnt in enumerate(unplaced_counts):
        shade = 1.0 - 0.25 * (cnt / max_unp) if cnt > 0 else 1.0
        rect = mpatches.Rectangle(
            (c_idx - 0.5, -0.5),
            1.0,
            1.0,
            facecolor=(shade, shade, min(1.0, shade + 0.02)) if cnt > 0 else "#FFFFFF",
            edgecolor="#94A3B8",
            linewidth=0.45,
        )
        ax_unplaced.add_patch(rect)
        ax_unplaced.text(
            c_idx,
            0.0,
            str(cnt),
            ha="center",
            va="center",
            fontsize=6.0,
            fontweight="bold" if cnt > 0 else "normal",
            color="#0F172A" if cnt > 0 else "#94A3B8",
        )

    ax_unplaced.set_xlim(-0.5, n_ends - 0.5)
    ax_unplaced.set_ylim(-0.5, 0.5)
    ax_unplaced.set_yticks([0.0])
    ax_unplaced.set_yticklabels(["Unplaced ends"], fontsize=6.0, fontweight="bold")
    ax_unplaced.set_xticks(range(n_ends))
    ax_unplaced.set_xticklabels(CHROM_ENDS, rotation=55, ha="right", fontsize=6.0)
    ax_unplaced.tick_params(axis="x", bottom=True, labelbottom=True, length=2.0, pad=1.5)
    ax_unplaced.tick_params(axis="y", length=2.0, pad=1.5)
    for spine in ax_unplaced.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.5)
        spine.set_edgecolor("#64748B")

    pdf_path, png_path, _tif_path = save_figure(fig, FIGURES_DIR / "fig1_panel")
    plt.close(fig)

    legend_path = write_legend_md(
        FIGURES_DIR / "fig1_panel.legend.md",
        title="Germline chromosome ends rebuilt from long reads and somatic ends placed from short reads across 43 Oscheius tipulae isolates.",
        legend=(
            "(A) Core-SNP phylogeny of 43 O. tipulae isolates rooted with the outgroup JU75, with "
            "branch lengths in mismatches per ascertained core SNP (scale bar, 0.05). Coloured squares (Lin) "
            "indicate lineage assignment (NML, SML, LL, outgroup JU75, or unassigned). The adjacent "
            "column marks whether each isolate has a germline-rebuilt long-read assembly used in "
            "this study (LR, filled squares; empty for JU75). All 43 panel isolates and outgroup "
            "JU75 have short-read Illumina data. This tip order is preserved in Figures 3, 4, and 6. "
            "(B) Germline sequence recovered beyond the break across the 21 long-read assemblies "
            "(rows, in tree order) and 12 chromosome ends (columns). Cell colour shows the length "
            "of eliminated DNA recovered (log scale, from 250 bp to 100 kb); hatched "
            "grey cells indicate ends with less than 250 bp recovered. White circles mark ends "
            "anchored by at least one long read with mapping quality of at least 60 (MQ60) across the break. "
            "(C) Somatic end placement across all 43 panel isolates (rows, horizontally aligned "
            "with Panel A, with an empty outgroup row for JU75) and 12 chromosome ends (columns; "
            "516 isolate-ends total). Cells are coloured by placement category: at the CEW1 "
            "retention boundary (480: 475 on a reference arrangement, teal; 5 on a rearranged allele, gold), "
            "at another position (crimson), or unplaced (visibly empty white cells). Panel C reports "
            "placement by the panel-wide short-read assay; native assemblies and arrangement-specific "
            "probes resolve additional ends in Figure 4, and white cells are not evidence against "
            "relocation. The strip directly below shows the count of unplaced ends per chromosome arm. "
            "(D) Break-site nomenclature at a chromosome end (telomere left): germline DNA is divided "
            "into eliminated DNA (shaded) and retained DNA (unshaded), with CBM triangles coloured by "
            "family at outer sites (.3, .2) and the retention boundary (.1); the healed somatic end "
            "below carries telomere addition at .1."
        ),
        alt_text=(
            "Tree, two end-by-isolate matrices and a nomenclature schematic show more complete "
            "placement of somatic junctions than recovery of distal germline sequence."
        ),
    )

    return pdf_path, png_path, legend_path


def _iter_nodes(node: TreeNode):
    yield node
    for ch in node.children:
        yield from _iter_nodes(ch)


if __name__ == "__main__":
    pdf_p, png_p, leg_p = build_figure()
    print(f"Saved: {pdf_p}")
    print(f"Saved: {png_p}")
    print(f"Saved: {leg_p}")
