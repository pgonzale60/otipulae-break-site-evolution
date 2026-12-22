"""Build Figure S4: minimum derived-end changes on the isolate tree."""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.popgen.gbe_figures.style import (  # noqa: E402
    DOUBLE_COL_IN,
    FIGURES_DIR,
    apply_gbe_style,
    lineage_color,
    load_core_tree_and_order,
    open_repo_file,
    save_figure,
    write_legend_md,
)

TREE_MARKS_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6b_tree_marks.tsv"
)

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


def _plot_tree(
    ax: plt.Axes,
    tree_data: Any,
    tree_marks: list[dict[str, str]],
) -> None:
    """Figure 1 tree with 4 site-presence reconstructions and 24 derived-end state changes."""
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
    """Construct, render, and save Figure S4 and its legend."""
    apply_gbe_style()
    tree_marks = _load_tsv(TREE_MARKS_REL)
    tree_data = load_core_tree_and_order()

    fig = plt.figure(figsize=(DOUBLE_COL_IN * 0.62, 8.6))
    ax = fig.add_axes([0.03, 0.03, 0.95, 0.93])
    _plot_tree(ax, tree_data, tree_marks)

    pdf_path, png_path, _tif_path = save_figure(fig, FIGURES_DIR / "figS4_derived_tree")
    plt.close(fig)

    legend_path = write_legend_md(
        FIGURES_DIR / "figS4_derived_tree.legend.md",
        title="Derived chromosome ends on the isolate tree are deletions and copies.",
        legend=(
            "JU75-rooted core-SNP tree in Figure 1 tip order showing the 24 minimum "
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
            "two placements on the core tree. "
            "id., identity; g, gain; rev, reversal; 2g, two independent gains; unpolarised, no gain/loss "
            "direction assigned."
        ),
        alt_text=(
            "The 43-isolate core-SNP tree with the minimum derived-end state changes marked on its "
            "branches and the shared CEZ I:32,199 flank haplotype."
        ),
    )
    return pdf_path, png_path, legend_path


if __name__ == "__main__":
    p_pdf, p_png, p_leg = build_figure()
    print(f"Wrote {p_pdf}")
    print(f"Wrote {p_png}")
    print(f"Wrote {p_leg}")
