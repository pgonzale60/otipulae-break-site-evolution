"""Generate Figure 3 (GBE v2): Break-site sequences are conserved across isolates."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib.axes
import matplotlib.figure
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from scripts.popgen.gbe_figures.style import (
    CHROM_ENDS,
    DOUBLE_COL_IN,
    ELIMINATED_SHADE,
    END_ORIGIN_PALETTE,
    FAMILY_PALETTE,
    FIGURES_DIR,
    LINEAGE_PALETTE,
    RETAINED_FILL,
    STATE_LABELS,
    STATE_PALETTE,
    add_panel_label,
    apply_gbe_style,
    family_color,
    lineage_color,
    load_core_tree_and_order,
    load_site_ids,
    open_repo_file,
    save_figure,
    write_legend_md,
)

SITE_X_ISOLATE_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/site_x_isolate.tsv"
)
ISOLATE_ALLELES_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/isolate_alleles.tsv"
)
SOMATIC_END_CALLS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/"
    "site_usage_matrix/somatic_end/somatic_end_calls.tsv"
)
HANDOVER_3A_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig3a_cell_states.tsv"
)
DF5110_BLOCKS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/"
    "site_usage_matrix/somatic_end/ivl_round5/df5110_structure_blocks.tsv"
)
DF5110_33MER_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/"
    "site_usage_matrix/somatic_end/ivl_round5/df5110_33mer_allele.tsv"
)
DF5110_HEALED_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/"
    "site_usage_matrix/somatic_end/ivl_round5/df5110_ont_healed_junctions.tsv"
)

THRESHOLD_SCORE = 24.21
IVL_CLADE_ISOLATES = ("DF5110", "JU1094", "JU177", "JU178", "JU2551")

# Footnote marks per updated figure_specs.md (no read counts shown)
LOW_SCORE_CELLS = {
    ("X-R.1", "CEZ-119"),
}
SHARED_SITE_CELLS = {
    ("I-L.1", "CEZ-077"),
    ("I-L.1", "CEZ-166"),
    ("II-R.2", "DF5123"),
    ("II-R.2", "CEZ-047"),
    ("II-R.2", "CEZ-166"),
    ("II-R.2", "CEZ-274"),
    ("II-R.2", "DF5103"),
    ("II-R.2", "DF5110"),
}


@dataclass
class _TreeNode:
    name: str | None = None
    length: float = 0.0
    children: list[_TreeNode] | None = None
    x: float = 0.0
    y: float = 0.0


def _parse_newick(newick: str) -> _TreeNode:
    """Parse a Newick string into a lightweight tree structure."""
    tokens = re.findall(r"\(|\)|,|;|:|[^(),;:\s]+", newick.strip())
    idx = 0

    def parse_node() -> _TreeNode:
        nonlocal idx
        node = _TreeNode(children=[])
        if idx < len(tokens) and tokens[idx] == "(":
            idx += 1
            while True:
                node.children.append(parse_node())
                if idx < len(tokens) and tokens[idx] == ",":
                    idx += 1
                elif idx < len(tokens) and tokens[idx] == ")":
                    idx += 1
                    break
                else:
                    break
        if idx < len(tokens) and tokens[idx] not in ("(", ")", ",", ";", ":"):
            node.name = tokens[idx].strip("'\"")
            idx += 1
        if idx < len(tokens) and tokens[idx] == ":":
            idx += 1
            if idx < len(tokens) and tokens[idx] not in ("(", ")", ",", ";", ":"):
                try:
                    node.length = float(tokens[idx])
                except ValueError:
                    node.length = 0.0
                idx += 1
        return node

    return parse_node()


def _layout_tree(root: _TreeNode) -> list[_TreeNode]:
    """Assign (x, y) coordinates to tree nodes; return leaves in tip order."""
    leaves: list[_TreeNode] = []

    def walk_y(node: _TreeNode, depth: float) -> None:
        node.x = depth
        if not node.children:
            node.y = float(len(leaves))
            leaves.append(node)
            return
        for child in node.children:
            walk_y(child, depth + max(child.length, 0.0))
        node.y = 0.5 * (node.children[0].y + node.children[-1].y)

    walk_y(root, 0.0)
    return leaves


def _load_handover_3a() -> tuple[
    dict[tuple[str, str], str],
    dict[tuple[str, str], bool],
]:
    """Load cell states and boundary flags from figure_inputs/handover/fig3a_cell_states.tsv."""
    states: dict[tuple[str, str], str] = {}
    boundaries: dict[tuple[str, str], bool] = {}
    with open_repo_file(HANDOVER_3A_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (row["site_id"].strip(), row["isolate"].strip())
            states[key] = row["state"].strip()
            boundaries[key] = row["boundary_flag"].strip() == "True"
    return states, boundaries


def _load_df5110_healed_support() -> tuple[int, int]:
    """Return (reads_at_iv_39788, total_healed_reads) for IV-L on JASJZA010000004.1."""
    at_pos = 0
    total = 0
    with open_repo_file(DF5110_HEALED_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["contig"].strip() != "JASJZA010000004.1":
                continue
            if row["end_of_clip_side"].strip() != "L":
                continue
            n = int(row["clip_len"])
            total += n
            if int(row["pos"]) == 1583:
                at_pos += n
    return at_pos, total


def _order_sites_outer_to_inner(sites: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Order 25 sites by CHROM_ENDS, and outer-to-inner (descending ordinal) within each end."""
    end_rank = {end: idx for idx, end in enumerate(CHROM_ENDS)}
    return sorted(sites, key=lambda s: (end_rank[s["end"]], -int(s["ordinal"])))


def _draw_panel_a(
    ax: matplotlib.axes.Axes,
    ax_leg: matplotlib.axes.Axes,
    sites: list[dict[str, Any]],
    isolates: list[str],
    lineages: dict[str, str],
    cell_states: dict[tuple[str, str], str],
    cell_boundaries: dict[tuple[str, str], bool],
) -> None:
    """Draw Panel A: 25 sites x 21 isolates germline state heatmap + boundary overlay."""
    n_cols = len(isolates)

    # Row y positions: top row at y = n_rows - 1, with small gaps between ends
    y_positions: list[float] = []
    end_spans: list[tuple[str, float, float]] = []
    gap = 0.28
    y_cursor = 0.0
    # Compute from bottom to top, then invert or place top-down
    # Easier: compute top-down offsets
    row_offsets: list[float] = []
    cur_y = 0.0
    prev_end: str | None = None
    for s in sites:
        if prev_end is not None and s["end"] != prev_end:
            cur_y += gap
        row_offsets.append(cur_y)
        cur_y += 1.0
        prev_end = s["end"]
    total_h = cur_y
    y_positions = [total_h - 1.0 - off for off in row_offsets]

    # Track spans for each chromosome end
    for end in CHROM_ENDS:
        ys = [y_positions[i] for i, s in enumerate(sites) if s["end"] == end]
        end_spans.append((end, min(ys), max(ys)))

    # Column x positions: CEW1 at x=0, then a small gap, then 20 assemblies at x=1.35..20.35
    col_x = [0.0] + [1.35 + i for i in range(n_cols - 1)]

    # Draw lineage strip above columns
    strip_y = total_h + 0.35
    strip_h = 0.45
    for j, iso in enumerate(isolates):
        lin = lineages.get(iso, "unassigned")
        rect = mpatches.Rectangle(
            (col_x[j], strip_y),
            0.94,
            strip_h,
            facecolor=lineage_color(lin),
            edgecolor="#FFFFFF",
            linewidth=0.4,
        )
        ax.add_patch(rect)
        ax.text(
            col_x[j] + 0.47,
            strip_y + strip_h + 0.14,
            iso,
            rotation=55,
            ha="left",
            va="bottom",
            fontsize=6.2,
            fontweight="bold" if iso == "CEW1" or iso in IVL_CLADE_ISOLATES else "normal",
            color="#0F172A",
        )

    ax.text(
        col_x[-1] + 1.0,
        strip_y + strip_h * 0.5,
        "Lineage",
        ha="left",
        va="center",
        fontsize=6.0,
        color="#334155",
    )

    # Draw family color bar + family ID alongside rows (replaces 14-colour lookup key)
    fam_x = -0.68
    fam_w = 0.44
    for i, s in enumerate(sites):
        y = y_positions[i]
        fam_rect = mpatches.Rectangle(
            (fam_x, y),
            fam_w,
            0.92,
            facecolor=family_color(s["family"]),
            edgecolor="#FFFFFF",
            linewidth=0.3,
        )
        ax.add_patch(fam_rect)
        # Family ID next to colour swatch
        ax.text(
            fam_x - 0.14,
            y + 0.46,
            s["family"],
            ha="right",
            va="center",
            fontsize=6.0,
            color="#475569",
        )
        # Site ID label
        ax.text(
            fam_x - 2.35,
            y + 0.46,
            s["site_id"],
            ha="right",
            va="center",
            fontsize=6.1,
            fontweight="bold" if s["canonical"] else "normal",
            color="#0F172A",
        )

    ax.text(
        fam_x + fam_w * 0.5,
        strip_y + strip_h + 0.14,
        "Family",
        rotation=55,
        ha="left",
        va="bottom",
        fontsize=6.0,
        color="#334155",
    )

    # Draw chromosome-end group brackets on the far left
    for end, y_min, y_max in end_spans:
        y_mid = 0.5 * (y_min + y_max) + 0.46
        ax.plot(
            [-5.05, -5.05],
            [y_min + 0.08, y_max + 0.84],
            color="#64748B",
            linewidth=0.8,
            clip_on=False,
        )
        ax.text(
            -5.20,
            y_mid,
            end,
            ha="right",
            va="center",
            fontsize=6.1,
            fontweight="bold",
            color="#334155",
        )

    # Map handover state names to STATE_PALETTE keys
    state_to_pal = {
        "cew1": "cew1",
        "variant_ge_24.21": "variant_ge28",
        "variant_lt_24.21": "variant_lt28",
        "deleted": "deleted",
        "unresolved": "unresolved",
        "unscored": "unscored",
    }

    # Draw heatmap cells from fig3a_cell_states.tsv
    boundary_patches: list[mpatches.Rectangle] = []
    for i, s in enumerate(sites):
        site_id = s["site_id"]
        y = y_positions[i]
        for j, iso in enumerate(isolates):
            x = col_x[j]
            raw_state = cell_states[(site_id, iso)]
            if raw_state == "both":
                state = "both_deleted_intact"
                ax.add_patch(
                    mpatches.Polygon(
                        [(x, y), (x, y + 0.92), (x + 0.94, y + 0.92)],
                        closed=True,
                        facecolor=STATE_PALETTE["cew1"],
                        edgecolor="none",
                    )
                )
                ax.add_patch(
                    mpatches.Polygon(
                        [(x, y), (x + 0.94, y), (x + 0.94, y + 0.92)],
                        closed=True,
                        facecolor=STATE_PALETTE["deleted"],
                        edgecolor="none",
                    )
                )
                ax.add_patch(
                    mpatches.Rectangle(
                        (x, y),
                        0.94,
                        0.92,
                        facecolor="none",
                        edgecolor="#FFFFFF",
                        linewidth=0.25,
                    )
                )
            else:
                pal_key = state_to_pal[raw_state]
                state = pal_key
                is_unscored = pal_key == "unscored"
                cell = mpatches.Rectangle(
                    (x, y),
                    0.94,
                    0.92,
                    facecolor=STATE_PALETTE[pal_key],
                    edgecolor="#CBD5E1" if is_unscored else "#FFFFFF",
                    linewidth=0.35 if is_unscored else 0.25,
                )
                ax.add_patch(cell)

            # Footnote marks & link DF5110 x IV-L.1 to Panel B
            mark = ""
            if (site_id, iso) in LOW_SCORE_CELLS:
                mark = "†"
            elif (site_id, iso) in SHARED_SITE_CELLS:
                mark = "‡"
            elif (site_id, iso) == ("IV-L.1", "DF5110"):
                mark = "§"
            if mark:
                txt_color = "#0F172A" if state in ("variant_ge28", "variant_lt28") else "#FFFFFF"
                ax.text(
                    x + 0.47,
                    y + 0.45,
                    mark,
                    ha="center",
                    va="center",
                    fontsize=6.4,
                    fontweight="bold",
                    color=txt_color,
                )

            # Retention boundary thin crisp outline
            if cell_boundaries.get((site_id, iso), False):
                b_rect = mpatches.Rectangle(
                    (x + 0.03, y + 0.03),
                    0.88,
                    0.86,
                    facecolor="none",
                    edgecolor="#0F172A",
                    linewidth=0.85,
                    zorder=4,
                )
                boundary_patches.append(b_rect)

    for patch in boundary_patches:
        ax.add_patch(patch)

    ax.set_xlim(-6.4, col_x[-1] + 2.4)
    ax.set_ylim(-0.3, strip_y + strip_h + 2.6)
    ax.axis("off")

    # Right-side legends in ax_leg
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    ax_leg.axis("off")

    y_cur = 0.99
    ax_leg.text(
        0.0,
        y_cur,
        "Fill = germline call;\noutline = somatic retention boundary",
        fontsize=6.0,
        fontweight="bold",
        color="#334155",
        va="top",
        linespacing=1.2,
    )
    y_cur -= 0.100
    ax_leg.text(0.0, y_cur, "Germline state", fontsize=6.9, fontweight="bold", va="top")
    y_cur -= 0.038
    state_display_labels = {
        **STATE_LABELS,
        "cew1": "Reference across bases read",
        "variant_ge28": "Variant CBM (≥ 24.21)",
        "variant_lt28": "Variant below 24.21",
        "both_deleted_intact": "Both deleted and intact",
    }
    for key in (
        "cew1",
        "variant_ge28",
        "deleted",
        "both_deleted_intact",
        "unresolved",
        "unscored",
    ):
        if key == "both_deleted_intact":
            ax_leg.add_patch(
                mpatches.Polygon(
                    [(0.0, y_cur - 0.022), (0.0, y_cur + 0.003), (0.08, y_cur + 0.003)],
                    closed=True,
                    facecolor=STATE_PALETTE["cew1"],
                    edgecolor="none",
                )
            )
            ax_leg.add_patch(
                mpatches.Polygon(
                    [(0.0, y_cur - 0.022), (0.08, y_cur - 0.022), (0.08, y_cur + 0.003)],
                    closed=True,
                    facecolor=STATE_PALETTE["deleted"],
                    edgecolor="none",
                )
            )
            ax_leg.add_patch(
                mpatches.Rectangle(
                    (0.0, y_cur - 0.022),
                    0.08,
                    0.025,
                    facecolor="none",
                    edgecolor="#334155",
                    linewidth=0.5,
                )
            )
        else:
            is_unscored = key == "unscored"
            ax_leg.add_patch(
                mpatches.Rectangle(
                    (0.0, y_cur - 0.022),
                    0.08,
                    0.025,
                    facecolor=STATE_PALETTE[key],
                    edgecolor="#94A3B8" if is_unscored else "#334155",
                    linewidth=0.5,
                )
            )
        ax_leg.text(
            0.11,
            y_cur - 0.009,
            state_display_labels[key],
            fontsize=6.1,
            va="center",
            color="#0F172A",
        )
        y_cur -= 0.032

    # Retention boundary key
    ax_leg.add_patch(
        mpatches.Rectangle(
            (0.0, y_cur - 0.022),
            0.08,
            0.025,
            facecolor="none",
            edgecolor="#0F172A",
            linewidth=0.85,
        )
    )
    ax_leg.text(
        0.11,
        y_cur - 0.009,
        "Retention boundary",
        fontsize=6.1,
        va="center",
        color="#0F172A",
    )
    y_cur -= 0.038

    # Footnote keys
    ax_leg.text(
        0.0,
        y_cur,
        "† Unresolved, one read:\n"
        "  CEZ-119 X-R.1 (21.83,\n"
        "  1 R9.4.1 read)\n"
        "‡ Equals another site:\n"
        "  I-L.1 = V-R.1;\n"
        "  II-R.2 = IV-L.2\n"
        "§ Rearranged IV-L.1\n"
        "  (24.21; Panel B)",
        fontsize=6.0,
        va="top",
        color="#334155",
        linespacing=1.18,
    )
    y_cur -= 0.235

    # Lineage legend
    ax_leg.text(0.0, y_cur, "Lineage", fontsize=7.0, fontweight="bold", va="top")
    y_cur -= 0.034
    for lin_key, lin_label in (
        ("SML", "SML"),
        ("LL", "LL"),
        ("NML", "NML"),
        ("unassigned", "Unassigned"),
    ):
        ax_leg.add_patch(
            mpatches.Rectangle(
                (0.0, y_cur - 0.020),
                0.08,
                0.022,
                facecolor=LINEAGE_PALETTE[lin_key],
                edgecolor="none",
            )
        )
        ax_leg.text(0.11, y_cur - 0.009, lin_label, fontsize=6.0, va="center")
        y_cur -= 0.029


def _load_df5110_33mer() -> tuple[str, float, str, float]:
    """Load CEW1 and DF5110 IV-L.1 33-mers and scores from df5110_33mer_allele.tsv."""
    rows: list[dict[str, str]] = []
    with open_repo_file(DF5110_33MER_REL) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    cew1_seq = rows[0]["allele"].strip()
    cew1_score = float(rows[0]["pwm_score"])
    clade_seq = rows[1]["allele"].strip()
    clade_score = float(rows[1]["pwm_score"])
    return cew1_seq, cew1_score, clade_seq, clade_score


def _load_df5110_contig4_blocks() -> list[dict[str, Any]]:
    """Load DF5110 contig 4 (IV-L) structure blocks from df5110_structure_blocks.tsv."""
    blocks: list[dict[str, Any]] = []
    with open_repo_file(DF5110_BLOCKS_REL) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["contig"].strip() == "JASJZA010000004.1":
                blocks.append(row)
    return blocks


def _draw_panel_b(
    ax_seq: matplotlib.axes.Axes,
    ax_contig: matplotlib.axes.Axes,
    ax_tree: matplotlib.axes.Axes,
    newick: str,
    lineages: dict[str, str],
    tip_order: list[str],
) -> None:
    """Draw Panel B (33-mer alignment + DF5110 IV-L contig) and Panel C (rearranged clade subtree)."""
    healed_at_pos, healed_total = _load_df5110_healed_support()

    # --- B (i): 33-mer alignment ---
    cew1_seq, cew1_score, clade_seq, clade_score = _load_df5110_33mer()
    ax_seq.set_xlim(-10.2, 33.8)
    ax_seq.set_ylim(-1.25, 3.35)
    ax_seq.axis("off")

    ax_seq.text(
        -9.8,
        3.12,
        "IV-L.1 33-mer (positions 1–33; breakpoint after pos 30)",
        fontsize=6.6,
        fontweight="bold",
        color="#0F172A",
        va="center",
    )
    ax_seq.text(-1.1, 1.35, f"CEW1 ({cew1_score:.2f})", fontsize=6.2, ha="right", va="center", color="#0F172A")
    ax_seq.text(-1.1, 0.35, f"Clade ({clade_score:.2f})", fontsize=6.2, ha="right", va="center", color="#0F172A")

    for pos_idx in range(len(cew1_seq)):
        x = float(pos_idx)
        c1 = cew1_seq[pos_idx]
        c2 = clade_seq[pos_idx]
        # Highlight rearranged positions 31 and 33 (0-indexed 30 and 32)
        if pos_idx in (30, 32):
            for yy in (1.35, 0.35):
                ax_seq.add_patch(
                    mpatches.Rectangle(
                        (x - 0.44, yy - 0.38),
                        0.88,
                        0.76,
                        facecolor="#FEF3C7",
                        edgecolor="#D97706",
                        linewidth=0.7,
                    )
                )
        elif pos_idx == 31:
            ax_seq.add_patch(
                mpatches.Rectangle(
                    (x - 0.44, 0.35 - 0.38),
                    0.88,
                    0.76,
                    facecolor="#F1F5F9",
                    edgecolor="#CBD5E1",
                    linewidth=0.4,
                )
            )
        ax_seq.text(
            x,
            1.35,
            c1,
            ha="center",
            va="center",
            family="monospace",
            fontsize=6.3,
            color="#0F172A",
        )
        ax_seq.text(
            x,
            0.35,
            c2,
            ha="center",
            va="center",
            family="monospace",
            fontsize=6.3,
            fontweight="bold" if pos_idx in (30, 32) else "normal",
            color="#B45309" if pos_idx in (30, 32) else "#0F172A",
        )

    # Breakpoint line after position 30 (between index 29 and 30)
    ax_seq.plot([29.5, 29.5], [-0.25, 1.88], color="#BE123C", linewidth=1.05, linestyle="--")
    ax_seq.text(
        29.5,
        1.94,
        "Retained sequence changes, IV:39,803",
        ha="right",
        va="bottom",
        fontsize=6.0,
        color="#BE123C",
        linespacing=1.15,
    )
    # Number highlighted bases consistently with displayed 1-33 strand
    ax_seq.text(30.0, -0.22, "31", ha="center", va="top", fontsize=6.0, fontweight="bold", color="#B45309")
    ax_seq.text(32.0, -0.22, "33", ha="center", va="top", fontsize=6.0, fontweight="bold", color="#B45309")

    # Somatic healing position at IV:39,788 (0-indexed 14) + 15-bp separation to IV:39,803
    ax_seq.plot([14.0, 14.0], [-0.25, -0.04], color="#0F766E", linewidth=1.0)
    ax_seq.plot([14.0, 14.0], [-0.25, -0.40], color="#0F766E", linewidth=0.85)
    ax_seq.text(
        9.5,
        -0.42,
        f"Somatic healing, IV:39,788\n({healed_at_pos} of {healed_total} DF5110 long reads)",
        ha="center",
        va="top",
        fontsize=6.0,
        color="#0F766E",
        fontweight="bold",
        linespacing=1.15,
    )
    # 15-bp separation arrow between IV:39,788 (pos 14) and IV:39,803 (pos 29.5)
    ax_seq.annotate(
        "",
        xy=(29.5, -0.18),
        xytext=(14.0, -0.18),
        arrowprops={"arrowstyle": "<->", "color": "#334155", "lw": 0.75},
    )
    ax_seq.text(21.75, -0.25, "15 bp", ha="center", va="top", fontsize=6.0, fontweight="bold", color="#334155")

    # --- B (ii + iii): DF5110 IV-L contig schematic (telomere-left) ---
    _ = _load_df5110_contig4_blocks()
    ax_contig.set_xlim(-0.5, 10.6)
    ax_contig.set_ylim(-1.1, 2.85)
    ax_contig.axis("off")

    ax_contig.text(
        0.0,
        2.65,
        "DF5110 IV-L contig (telomere-left)",
        fontsize=6.6,
        fontweight="bold",
        color="#0F172A",
        va="center",
    )

    # Separate shading & origin keys cleanly below title, away from telomere glyph
    ax_contig.add_patch(
        mpatches.Rectangle(
            (3.6, 1.92),
            0.32,
            0.20,
            facecolor=ELIMINATED_SHADE,
            edgecolor="#64748B",
            linewidth=0.5,
            hatch="///",
        )
    )
    ax_contig.text(3.98, 2.02, "Eliminated", fontsize=6.0, va="center")
    ax_contig.add_patch(
        mpatches.Rectangle(
            (5.9, 1.92),
            0.32,
            0.20,
            facecolor=RETAINED_FILL,
            edgecolor="#64748B",
            linewidth=0.5,
        )
    )
    ax_contig.text(6.28, 2.02, "Retained", fontsize=6.0, va="center")
    ax_contig.add_patch(mpatches.Rectangle((8.0, 1.96), 0.25, 0.12, facecolor=END_ORIGIN_PALETTE["IV-L"], edgecolor="none"))
    ax_contig.text(8.31, 2.02, "IV-L", fontsize=6.0, va="center")
    ax_contig.add_patch(mpatches.Rectangle((9.2, 1.96), 0.25, 0.12, facecolor=END_ORIGIN_PALETTE["V-L"], edgecolor="none"))
    ax_contig.text(9.5, 2.02, "V-L", fontsize=6.0, va="center")

    # Schematic blocks with muted borders + top origin color stripe
    y0, bh = 0.42, 0.72
    ax_contig.add_patch(
        mpatches.Rectangle(
            (0.0, y0),
            1.75,
            bh,
            facecolor=ELIMINATED_SHADE,
            edgecolor="#64748B",
            linewidth=0.55,
            hatch="///",
        )
    )
    ax_contig.add_patch(
        mpatches.Rectangle(
            (1.75, y0),
            0.30,
            bh,
            facecolor=RETAINED_FILL,
            edgecolor="#64748B",
            linewidth=0.55,
        )
    )
    ax_contig.text(
        1.02,
        y0 - 0.14,
        "IV:38.5–39.8 kb",
        ha="center",
        va="top",
        fontsize=6.0,
        color="#0F172A",
    )

    retained_blocks = [
        (2.10, 1.95, END_ORIGIN_PALETTE["IV-L"], "IV:233 kb"),
        (4.10, 1.65, END_ORIGIN_PALETTE["IV-L"], "IV-L.1 frag.\n(86-bp del)"),
        (5.80, 1.80, END_ORIGIN_PALETTE["V-L"], "V:1.29 Mb"),
        (7.65, 2.55, END_ORIGIN_PALETTE["IV-L"], "IV:56.9 kb+ →"),
    ]
    for bx, bw, bcol, blabel in retained_blocks:
        ax_contig.add_patch(
            mpatches.Rectangle(
                (bx, y0),
                bw,
                bh,
                facecolor=RETAINED_FILL,
                edgecolor="#64748B",
                linewidth=0.55,
            )
        )
        ax_contig.add_patch(
            mpatches.Rectangle(
                (bx, y0 + bh - 0.14),
                bw,
                0.14,
                facecolor=bcol,
                edgecolor="none",
            )
        )
        ax_contig.text(
            bx + bw * 0.5,
            y0 - 0.14,
            blabel,
            ha="center",
            va="top",
            fontsize=6.0,
            color="#0F172A",
        )

    # Top stripe for block 1 too
    ax_contig.add_patch(
        mpatches.Rectangle(
            (0.0, y0 + bh - 0.14),
            2.05,
            0.14,
            facecolor=END_ORIGIN_PALETTE["IV-L"],
            edgecolor="none",
        )
    )

    # Telomere glyph at healed position (x=1.75, IV:39,788)
    ax_contig.plot([1.75, 1.75], [y0 - 0.06, y0 + bh + 0.35], color="#0F766E", linewidth=1.2)
    for dx in (0.0, -0.13, -0.26):
        ax_contig.plot(
            [1.75 + dx, 1.63 + dx, 1.75 + dx],
            [y0 + bh + 0.25, y0 + bh + 0.17, y0 + bh + 0.09],
            color="#0F766E",
            linewidth=1.05,
        )
    ax_contig.text(
        1.85,
        y0 + bh + 0.20,
        "Somatic healing (IV:39,788)",
        ha="left",
        va="center",
        fontsize=6.0,
        fontweight="bold",
        color="#0F766E",
    )

    # --- Panel C: Labelled subtree in Figure 1 tip order with shared-node bracket ---
    # Extract the NML subtree containing the 5-isolate clade + immediate sister (BC4783)
    # in Figure 1 top-to-bottom tip order: JU2551, JU178, JU1094, JU177, DF5110, BC4783
    root = _parse_newick(newick)

    def find_mrca(node: _TreeNode, targets: set[str]) -> _TreeNode | None:
        if not node.children:
            return node if (node.name in targets) else None
        hits = [find_mrca(c, targets) for c in node.children]
        found = [h for h in hits if h is not None]
        if len(found) > 1:
            return node
        if len(found) == 1:
            return found[0]
        return None

    def collect_leaves(node: _TreeNode) -> list[str]:
        if not node.children:
            return [node.name or ""]
        out: list[str] = []
        for c in node.children:
            out.extend(collect_leaves(c))
        return out

    clade_mrca = find_mrca(root, set(IVL_CLADE_ISOLATES))
    # Find parent of clade_mrca to show sister context (collapsed rest of NML)
    parent_mrca = find_mrca(root, set(IVL_CLADE_ISOLATES) | {"BC4783"})
    sub_root = parent_mrca if parent_mrca is not None else clade_mrca

    # Build a clean subtree where non-clade sister branch is represented by BC4783 (sister outgroup)
    # and all 5 clade tips follow Figure 1 tip_order top-to-bottom.
    fig1_y_rank = {t: len(tip_order) - 1 - idx for idx, t in enumerate(tip_order)}

    def layout_sub(node: _TreeNode, depth: float = 0.0) -> list[_TreeNode]:
        node.x = depth
        if not node.children:
            node.y = float(fig1_y_rank.get(node.name or "", 0))
            return [node]
        leaves_list: list[_TreeNode] = []
        for c in node.children:
            leaves_list.extend(layout_sub(c, depth + max(c.length, 0.0)))
        node.y = 0.5 * (min(c.y for c in node.children) + max(c.y for c in node.children))
        return leaves_list

    # Prune sub_root to the 5 clade isolates + BC4783 (collapsed sister)
    keep_tips = set(IVL_CLADE_ISOLATES) | {"BC4783"}

    def prune(node: _TreeNode) -> _TreeNode | None:
        if not node.children:
            return node if (node.name in keep_tips) else None
        kept = [p for c in node.children if (p := prune(c)) is not None]
        if not kept:
            return None
        if len(kept) == 1:
            only = kept[0]
            only.length += node.length
            return only
        return _TreeNode(name=node.name, length=node.length, children=kept)

    pruned_sub = prune(sub_root) if sub_root is not None else prune(root)
    assert pruned_sub is not None
    sub_leaves = layout_sub(pruned_sub, 0.0)
    # Re-index y tightly in Figure 1 top-to-bottom order
    ordered_sub_names = sorted([lf.name or "" for lf in sub_leaves], key=lambda n: -fig1_y_rank[n])
    tight_y = {name: float(len(ordered_sub_names) - 1 - idx) for idx, name in enumerate(ordered_sub_names)}

    def relayout_tight(node: _TreeNode) -> None:
        if not node.children:
            node.y = tight_y[node.name or ""]
            return
        for c in node.children:
            relayout_tight(c)
        node.y = 0.5 * (min(c.y for c in node.children) + max(c.y for c in node.children))

    relayout_tight(pruned_sub)
    max_sx = max(lf.x for lf in sub_leaves) or 0.05

    def draw_sub_branch(node: _TreeNode) -> None:
        if not node.children:
            return
        ys = [c.y for c in node.children]
        ax_tree.plot([node.x, node.x], [min(ys), max(ys)], color="#475569", linewidth=0.8)
        for c in node.children:
            ax_tree.plot([node.x, c.x], [c.y, c.y], color="#475569", linewidth=0.8)
            draw_sub_branch(c)

    draw_sub_branch(pruned_sub)

    # Bracket at the shared ancestral node of the 5-isolate clade
    pruned_clade_mrca = find_mrca(pruned_sub, set(IVL_CLADE_ISOLATES))
    clade_ys_tight = [tight_y[n] for n in IVL_CLADE_ISOLATES]
    if pruned_clade_mrca is not None:
        bx = pruned_clade_mrca.x - max_sx * 0.06
        ax_tree.plot(
            [bx + max_sx * 0.03, bx, bx, bx + max_sx * 0.03],
            [min(clade_ys_tight) - 0.25, min(clade_ys_tight) - 0.25, max(clade_ys_tight) + 0.25, max(clade_ys_tight) + 0.25],
            color="#D97706",
            linewidth=1.1,
        )
        ax_tree.text(
            bx,
            max(clade_ys_tight) + 0.4,
            "IV-L.1 clade",
            ha="center",
            va="bottom",
            fontsize=6.0,
            fontweight="bold",
            color="#B45309",
        )

    for lf in sub_leaves:
        name = lf.name or ""
        col = lineage_color(lineages.get(name, "unassigned"))
        if name == "DF5110":
            # Assembled allele: filled circle with bold dark edge
            ax_tree.scatter([lf.x], [lf.y], s=26, color=col, edgecolor="#0F172A", linewidth=0.9, zorder=4)
            lbl = "DF5110 (assembled allele)"
            fw = "bold"
            tc = "#0F172A"
        elif name in IVL_CLADE_ISOLATES:
            # Four relatives: short-read junction support (open circle)
            ax_tree.scatter([lf.x], [lf.y], s=22, color="#FFFFFF", edgecolor=col, linewidth=1.1, zorder=4)
            lbl = f"{name} (short-read junction)"
            fw = "normal"
            tc = "#0F172A"
        else:
            ax_tree.scatter([lf.x], [lf.y], s=14, color=col, edgecolor="none", zorder=3)
            lbl = f"{name} (sister NML)"
            fw = "normal"
            tc = "#64748B"
        ax_tree.text(lf.x + max_sx * 0.08, lf.y, lbl, fontsize=6.0, fontweight=fw, va="center", ha="left", color=tc)

    ax_tree.set_title("IV-L.1 rearranged clade", fontsize=7.0, fontweight="bold", loc="left", pad=4)
    ax_tree.set_xlim(-max_sx * 0.32, max_sx * 2.15)
    ax_tree.set_ylim(-0.7, len(ordered_sub_names) - 0.3)
    ax_tree.axis("off")


def build_figure3(out_stem: str | Path = FIGURES_DIR / "fig3_site_conservation") -> None:
    """Build Figure 3 and write PDF, PNG, and GBE legend markdown."""
    apply_gbe_style()
    sites = _order_sites_outer_to_inner(load_site_ids())
    tree_data = load_core_tree_and_order()
    cell_states, cell_boundaries = _load_handover_3a()

    asm_set = {iso for (_, iso) in cell_states.keys()} - {"CEW1"}
    ordered_isolates = ["CEW1"] + [t for t in tree_data.tip_order if t in asm_set]

    fig = plt.figure(figsize=(DOUBLE_COL_IN, 8.0))
    outer = GridSpec(2, 1, figure=fig, height_ratios=[1.82, 1.02], hspace=0.24)

    top_gs = outer[0].subgridspec(1, 2, width_ratios=[3.65, 1.12], wspace=0.05)
    ax_a = fig.add_subplot(top_gs[0, 0])
    ax_a_leg = fig.add_subplot(top_gs[0, 1])

    bot_gs = outer[1].subgridspec(1, 2, width_ratios=[1.62, 1.05], wspace=0.18)
    bot_left_gs = bot_gs[0, 0].subgridspec(2, 1, height_ratios=[1.05, 1.15], hspace=0.28)
    ax_b_seq = fig.add_subplot(bot_left_gs[0, 0])
    ax_b_contig = fig.add_subplot(bot_left_gs[1, 0])
    ax_c_tree = fig.add_subplot(bot_gs[0, 1])

    _draw_panel_a(
        ax_a,
        ax_a_leg,
        sites,
        ordered_isolates,
        tree_data.lineages,
        cell_states,
        cell_boundaries,
    )
    _draw_panel_b(
        ax_b_seq,
        ax_b_contig,
        ax_c_tree,
        tree_data.newick,
        tree_data.lineages,
        tree_data.tip_order,
    )

    add_panel_label(ax_a, "A", x=-0.10, y=1.01)
    add_panel_label(ax_b_seq, "B", x=-0.12, y=1.04)
    add_panel_label(ax_c_tree, "C", x=-0.12, y=1.04)

    save_figure(fig, out_stem)
    plt.close(fig)

    stem_path = Path(out_stem)
    legend_path = stem_path.with_suffix(".legend.md")
    write_legend_md(
        legend_path,
        title="Figure 3. Break-site sequences are conserved across isolates.",
        legend=(
            "(A) Germline state of the 25 CEW1 break sites across CEW1 and 20 long-read "
            "assemblies. Rows are grouped by chromosome end from outer to inner, labelled "
            "with CBM family ID and colour (FAM01–FAM14). Columns are ordered by the "
            "JU75-rooted core SNP tree, with a top colour strip indicating lineage (SML, "
            "LL, NML, or unassigned). Across the 500 nonreference isolate-site cells "
            "(excluding the CEW1 reference column), 234 are unscored (white). Cell fill "
            "shows germline state: reference across the bases read (not necessarily a "
            "verified identical 33-mer), variant CBM scoring at or above 24.21, deleted, "
            "diagonally split reference-across-bases-read and deleted "
            "(CEZ-047 at V-L.1), unresolved, or unscored (white); outlines mark the somatic "
            "retention boundary in each isolate. Footnote † marks the CEZ-119 X-R.1 allele, "
            "unresolved because its eliminated-side bases rest on one R9.4.1 read (score 21.83); "
            "footnote ‡ marks variant alleles identical over 33 bp to "
            "another CEW1 break site (I-L.1 = V-R.1; II-R.2 = IV-L.2); footnote § marks "
            "DF5110 IV-L.1 (rearranged allele scoring 24.21, shown in Panel B). "
            "(B) A rearranged CBM at IV-L.1 that still breaks. Top: alignment of the CEW1 "
            "IV-L.1 33-mer (score 31.09) with the IV-L.1 clade allele (score 24.21); the "
            "dashed red line marks the rearrangement junction after position 30 "
            "(IV:39,803), amber boxes highlight positions 31 and 33, and the teal mark shows "
            "the predominant somatic healing position at IV:39,788 (46 of 58 healed DF5110 "
            "long reads), 15 bp outward. Bottom: DF5110 IV-L contig drawn telomere-left, "
            "with top stripes indicating chromosome-end origin (IV-L or V-L), hatched shading "
            "for eliminated DNA, unshaded boxes for retained DNA, and the somatic healing "
            "mark at IV:39,788. "
            "(C) Labelled subtree of the core SNP phylogeny in Figure 1 tip order with a "
            "bracket at the shared node of the five-isolate IV-L.1 clade, distinguishing "
            "DF5110 (assembled allele, filled circle) from its four relatives with short-read "
            "junction support (open circles)."
        ),
        alt_text=(
            "Heatmap of 25 break sites across CEW1 and 20 assemblies coloured by germline "
            "state, CBM family, lineage, and somatic retention boundary (Panel A). Panel B "
            "shows the rearranged IV-L.1 33-mer alignment distinguishing the predominant "
            "somatic healing position at IV:39,788 from the IV:39,803 rearrangement junction "
            "and the telomere-left DF5110 IV-L contig, and Panel C shows the five-isolate "
            "clade on a subtree in Figure 1 tip order."
        ),
    )


if __name__ == "__main__":
    build_figure3()
