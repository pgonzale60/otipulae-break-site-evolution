"""Figure 4 (GBE v2): Retention boundaries move when their CBM is deleted or a copy arrives."""
from __future__ import annotations

import csv
import gzip
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

from scripts.popgen.gbe_figures.style import (
    DOUBLE_COL_IN,
    ELIMINATED_SHADE,
    END_ORIGIN_PALETTE,
    FAMILY_PALETTE,
    FIGURES_DIR,
    LINEAGE_PALETTE,
    MAX_HEIGHT_IN,
    RETAINED_FILL,
    add_panel_label,
    apply_gbe_style,
    family_color,
    lineage_color,
    load_core_tree_and_order,
    load_site_ids,
    open_repo_file,
    read_repo_text,
    save_figure,
    write_legend_md,
)

GFF3_REL = "results/UNFROZEN/popgen/gbe_grs_review/nxOscTipu1.polished.gff3.gz"
# IV-L intervals in nxOscTipu1.2, lifted from ivl_te_nest/nest_annotation.tsv.
# The flanking Unknown feature after the last Helitron fragment is not in the nest.
NEST_BP = (40_115, 56_882)
NEST_RTE_BP = (41_466, 44_539)
EVENTS_REL = "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/site_events.tsv"
HANDOVER_4BC_STRIP_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig4bc_strip_calls.tsv"
)

TELO_COLOR = "#0F172A"
# Shared figure-fraction x for the A–C letters; the panels' axes start at different left edges.
PANEL_LABEL_FIG_X = 0.012
DEL_COLOR = "#BE123C"
GENE_COLOR = "#334155"
REPEAT_COLOR = "#94A3B8"
KEEP_HIGHLIGHT = "#FEF08A"


def _load_tsv(rel_path: str) -> list[dict[str, str]]:
    with open_repo_file(rel_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _load_ivl_genes() -> dict[str, tuple[int, int, str]]:
    """Load IVG4 and IVG6 coordinates from nxOscTipu1.polished.gff3.gz."""
    from scripts.popgen.gbe_figures.style import ROOT

    genes: dict[str, tuple[int, int, str]] = {}
    with gzip.open(ROOT / GFF3_REL, "rt", encoding="utf-8") as gz:
        for raw_line in gz:
            if raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[0] != "IV" or parts[2] != "gene" or int(parts[4]) > 60000:
                continue
            attrs = parts[8]
            for target in ("IVG4", "IVG6"):
                if f"Name=GMR_IV.{target};" in attrs or attrs.endswith(f"Name=GMR_IV.{target}"):
                    genes[target] = (int(parts[3]), int(parts[4]), parts[6])
    return genes


def _draw_telomere(ax: plt.Axes, x: float, y: float, h: float = 0.28) -> None:
    """Draw a telomere-addition glyph (3-tooth comb pointing left) at (x, y)."""
    ax.plot([x, x], [y - h * 0.65, y + h * 0.65], color=TELO_COLOR, lw=1.3, zorder=6)
    for dy in (-h * 0.48, 0.0, h * 0.48):
        ax.plot([x - 0.55, x], [y + dy, y + dy], color=TELO_COLOR, lw=1.0, zorder=6)
    ax.scatter([x], [y], s=14, color=TELO_COLOR, zorder=7)


def _draw_unknown_telomere(ax: plt.Axes, x: float, y: float, h: float = 0.28) -> None:
    """Draw a distinct glyph for a telomere junction of unknown developmental origin."""
    ax.plot([x, x], [y - h * 0.65, y + h * 0.65], color="#475569", lw=1.2, ls="--", zorder=6)
    ax.scatter(
        [x],
        [y],
        s=22,
        marker="D",
        facecolor="#FFFFFF",
        edgecolor="#475569",
        linewidth=1.1,
        zorder=7,
    )


def _draw_telomere_coord(ax: plt.Axes, x: float, y: float, span_x: float, h: float = 0.28) -> None:
    """Draw telomere glyph scaled to data x-coordinates."""
    dx = span_x * 0.018
    ax.plot([x, x], [y - h * 0.65, y + h * 0.65], color=TELO_COLOR, lw=1.3, zorder=6)
    for dy in (-h * 0.48, 0.0, h * 0.48):
        ax.plot([x - dx, x], [y + dy, y + dy], color=TELO_COLOR, lw=1.0, zorder=6)
    ax.scatter([x], [y], s=14, color=TELO_COLOR, zorder=7)


def _draw_cbm_marker(
    ax: plt.Axes,
    x: float,
    y: float,
    family: str,
    label: str | None = None,
    *,
    label_dy: float = 0.24,
    va: str = "bottom",
    fontsize: float = 6.0,
    open_mark: bool = False,
) -> None:
    """Draw a CBM triangle marker colored by FAMILY_PALETTE (open if unconfirmed motif)."""
    col = family_color(family)
    ax.scatter(
        [x],
        [y],
        marker="^",
        s=28,
        color="#FFFFFF" if open_mark else col,
        edgecolor=col if open_mark else "#0F172A",
        linewidth=1.1 if open_mark else 0.5,
        zorder=8,
    )
    if label:
        ax.text(
            x,
            y + label_dy,
            label,
            ha="center",
            va=va,
            fontsize=fontsize,
            color="#0F172A",
            fontweight="bold",
            zorder=9,
        )


def _draw_panel_a(
    ax_ivl: plt.Axes,
    ax_key: plt.Axes,
    sites_by_id: dict[str, dict[str, Any]],
    genes: dict[str, tuple[int, int, str]],
    df5123_del: tuple[int, int],
) -> None:
    """Draw Panel A: IV-L (CEW1 vs DF5123) telomere-left + shared key next to first chromosome pair."""
    xmin, xmax = 24.0, 58.0  # kb
    span = xmax - xmin
    ax_ivl.set_xlim(xmin - 0.5, xmax + 0.5)
    ax_ivl.set_ylim(-0.20, 3.35)

    ivl3 = sites_by_id["IV-L.3"]["pos_nxOscTipu1.2"] / 1000.0
    ivl2 = sites_by_id["IV-L.2"]["pos_nxOscTipu1.2"] / 1000.0
    ivl1 = sites_by_id["IV-L.1"]["pos_nxOscTipu1.2"] / 1000.0
    del_s, del_e = df5123_del[0] / 1000.0, df5123_del[1] / 1000.0

    # Highlight the 2,151 bp newly retained in DF5123 (CEW1 IV:33,044-34,871 = 1,828 bp, +395 bp insertions,
    # -72 bp CEW1-only; minimap2 --cs of df5123_q.paf, #457), with the IVG6 fragment
    ax_ivl.add_patch(
        patches.Rectangle(
            (ivl2, 0.22),
            del_s - ivl2,
            1.60,
            facecolor=KEEP_HIGHLIGHT,
            edgecolor="#CA8A04",
            linewidth=0.6,
            linestyle="--",
            alpha=0.55,
            zorder=1,
        )
    )
    ax_ivl.text(
        ivl2 - 0.8,
        1.95,
        "2,151 bp newly retained\nin DF5123 (IVG6 frag.):\nCEW1 1,828 + 395 ins. − 72",
        ha="right",
        va="bottom",
        fontsize=6.0,
        color="#854D0E",
        fontweight="bold",
    )

    # 6.7-kb boundary shift bracket between IV-L.2 and IV-L.1
    ax_ivl.annotate(
        "",
        xy=(ivl2, 2.04),
        xytext=(ivl1, 2.04),
        arrowprops=dict(arrowstyle="<->", color="#0F172A", lw=0.85),
    )
    ax_ivl.text(
        0.5 * (ivl2 + ivl1) + 0.4,
        2.10,
        "6.7-kb boundary shift",
        ha="center",
        va="bottom",
        fontsize=6.0,
        fontweight="bold",
        color="#0F172A",
    )

    # Annotation track (y = 2.75): Genes IVG4, IVG6 and Helitron/RTE nest
    y_ann = 2.75
    for gname in ("IVG4", "IVG6"):
        gs, ge, strand = genes[gname]
        gs_k, ge_k = gs / 1000.0, ge / 1000.0
        if strand == "-":
            arr = patches.FancyArrowPatch(
                (ge_k, y_ann),
                (gs_k, y_ann),
                arrowstyle="->,head_width=2.5,head_length=3.0",
                linewidth=1.5,
                color=GENE_COLOR,
                zorder=5,
            )
        else:
            arr = patches.FancyArrowPatch(
                (gs_k, y_ann),
                (ge_k, y_ann),
                arrowstyle="->,head_width=2.5,head_length=3.0",
                linewidth=1.5,
                color=GENE_COLOR,
                zorder=5,
            )
        ax_ivl.add_patch(arr)
        lbl = f"{gname} (OG0001161)" if gname == "IVG6" else gname
        ax_ivl.text(
            (gs_k + ge_k) / 2.0,
            y_ann + 0.14,
            lbl,
            ha="center",
            va="bottom",
            fontsize=6.0,
            color=GENE_COLOR,
            style="italic",
        )

    ns, ne = (bp / 1000 for bp in NEST_BP)
    rs, re_ = (bp / 1000 for bp in NEST_RTE_BP)
    for start, end, face, edge, alpha, z in (
        (ns, ne, REPEAT_COLOR, "#475569", 0.75, 4),
        (rs, re_, "#64748B", "#1E293B", 1.0, 5),
    ):
        ax_ivl.add_patch(patches.Rectangle(
            (start, y_ann - 0.09), end - start, 0.18,
            facecolor=face, edgecolor=edge, linewidth=0.5, alpha=alpha, zorder=z,
        ))
    ax_ivl.text(
        (ns + ne) / 2, y_ann + 0.14,
        f"Helitron / RTE nest (IV:{ns:.1f}–{ne:.1f} kb)",
        ha="center", va="bottom", fontsize=6.0, color="#334155",
    )

    # Lane 1: CEW1 (y = 1.48)
    y_cew = 1.48
    h_lane = 0.34
    ax_ivl.add_patch(
        patches.Rectangle(
            (xmin, y_cew - h_lane / 2),
            ivl1 - xmin,
            h_lane,
            facecolor=ELIMINATED_SHADE,
            edgecolor="#64748B",
            linewidth=0.6,
            zorder=2,
        )
    )
    ax_ivl.add_patch(
        patches.Rectangle(
            (ivl1, y_cew - h_lane / 2),
            xmax - ivl1,
            h_lane,
            facecolor=RETAINED_FILL,
            edgecolor="#334155",
            linewidth=0.7,
            zorder=2,
        )
    )
    _draw_cbm_marker(ax_ivl, ivl3, y_cew, "FAM10", "IV-L.3", label_dy=0.22, va="bottom")
    _draw_cbm_marker(ax_ivl, ivl2, y_cew, "FAM06", "IV-L.2", label_dy=-0.31, va="top")
    _draw_cbm_marker(ax_ivl, ivl1, y_cew, "FAM09", "IV-L.1", label_dy=0.26, va="bottom")
    _draw_telomere_coord(ax_ivl, ivl1, y_cew, span, h=0.34)

    # Lane 2: DF5123 (y = 0.48)
    y_df = 0.48
    ax_ivl.add_patch(
        patches.Rectangle(
            (xmin, y_df - h_lane / 2),
            ivl2 - xmin,
            h_lane,
            facecolor=ELIMINATED_SHADE,
            edgecolor="#64748B",
            linewidth=0.6,
            zorder=2,
        )
    )
    ax_ivl.add_patch(
        patches.Rectangle(
            (ivl2, y_df - h_lane / 2),
            del_s - ivl2,
            h_lane,
            facecolor=RETAINED_FILL,
            edgecolor="#334155",
            linewidth=0.7,
            zorder=2,
        )
    )
    # Hatched 7,795-bp deletion (IV:34,872-42,666)
    ax_ivl.add_patch(
        patches.Rectangle(
            (del_s, y_df - h_lane / 2),
            del_e - del_s,
            h_lane,
            facecolor="#FFE4E6",
            edgecolor=DEL_COLOR,
            linewidth=0.8,
            linestyle="--",
            hatch="///",
            zorder=3,
        )
    )
    ax_ivl.add_patch(
        patches.Rectangle(
            (del_e, y_df - h_lane / 2),
            xmax - del_e,
            h_lane,
            facecolor=RETAINED_FILL,
            edgecolor="#334155",
            linewidth=0.7,
            zorder=2,
        )
    )
    ax_ivl.text(
        (del_s + del_e) / 2.0 + 1.2,
        y_df + 0.24,
        "Δ 7,795 bp (IV:34,872–42,666)",
        ha="center",
        va="bottom",
        fontsize=6.0,
        color=DEL_COLOR,
        fontweight="bold",
    )
    _draw_cbm_marker(ax_ivl, ivl3, y_df, "FAM10")
    _draw_cbm_marker(ax_ivl, ivl2, y_df, "FAM06", "IV-L.2", label_dy=-0.31, va="top")
    _draw_telomere_coord(ax_ivl, ivl2, y_df, span, h=0.34)

    ax_ivl.set_yticks([y_df, y_cew])
    ax_ivl.set_yticklabels(["DF5123\n(IV-L)", "CEW1\n(IV-L)"], fontsize=6.5, fontweight="bold")
    ax_ivl.set_xticks([25, 30, 35, 40, 45, 50, 55])
    ax_ivl.set_xticklabels(["25", "30", "35", "40", "45", "50", "55 kb"], fontsize=6.0)
    ax_ivl.spines["left"].set_visible(False)
    ax_ivl.tick_params(axis="y", length=0)
    ax_ivl.set_title(
        "Deletion shifts the boundary outward (X-R mutant in Fig. 2C)",
        loc="left",
        fontsize=7.6,
        pad=4,
    )
    add_panel_label(ax_ivl, "A", y=1.03, fig_x=PANEL_LABEL_FIG_X)

    # Key next to first chromosome pair: DNA fate, somatic telomere glyph, and origin-colour band
    ax_key.set_xlim(0, 1)
    ax_key.set_ylim(0, 1)
    ax_key.axis("off")
    yk = 0.96
    ax_key.text(0.0, yk, "Key (Panels A–C)", fontsize=6.3, fontweight="bold", va="top")
    yk -= 0.11
    for fc, ec, ht, lbl in (
        (ELIMINATED_SHADE, "#64748B", None, "Eliminated DNA"),
        (RETAINED_FILL, "#334155", None, "Retained DNA"),
        ("#FFE4E6", DEL_COLOR, "///", "Deleted sequence"),
    ):
        ax_key.add_patch(
            patches.Rectangle((0.0, yk - 0.055), 0.14, 0.065, facecolor=fc, edgecolor=ec, linewidth=0.6, hatch=ht)
        )
        ax_key.text(0.18, yk - 0.022, lbl, fontsize=6.0, va="center")
        yk -= 0.105

    # Somatic telomere glyph in key
    ax_key.plot([0.09, 0.09], [yk - 0.06, yk + 0.02], color=TELO_COLOR, lw=1.2)
    for dy in (-0.04, -0.02, 0.0):
        ax_key.plot([0.03, 0.09], [yk + dy, yk + dy], color=TELO_COLOR, lw=0.9)
    ax_key.scatter([0.09], [yk - 0.02], s=10, color=TELO_COLOR)
    ax_key.text(0.18, yk - 0.02, "Somatic telomere", fontsize=6.0, va="center")
    yk -= 0.10

    # Telomere junction of unknown developmental origin
    ax_key.plot([0.07, 0.07], [yk - 0.055, yk + 0.015], color="#475569", lw=1.1, ls="--")
    ax_key.scatter([0.07], [yk - 0.02], s=16, marker="D", facecolor="#FFFFFF", edgecolor="#475569", linewidth=1.0, zorder=5)
    ax_key.text(0.18, yk - 0.02, "Telomere junction\n(origin unknown)", fontsize=6.0, va="center", linespacing=1.05)
    yk -= 0.13

    ax_key.text(0.0, yk, "Origin band (top stripe)", fontsize=6.0, fontweight="bold", va="top")
    yk -= 0.09
    origins = [("I-L", "I-L"), ("III-L", "III-L"), ("IV-L", "IV-L"), ("V-L", "V-L"), ("X-L", "X-L")]
    for idx_o, (ok, olbl) in enumerate(origins):
        col_x = 0.50 if idx_o >= 3 else 0.0
        row_i = idx_o - 3 if idx_o >= 3 else idx_o
        oy = yk - row_i * 0.09
        ax_key.add_patch(patches.Rectangle((col_x, oy - 0.04), 0.12, 0.045, facecolor=END_ORIGIN_PALETTE[ok], edgecolor="#334155", linewidth=0.35))
        ax_key.text(col_x + 0.15, oy - 0.018, olbl, fontsize=6.0, va="center")


def _draw_block(
    ax: plt.Axes,
    x0: float,
    x1: float,
    y: float,
    origin: str | None,
    *,
    h: float = 0.34,
    label: str = "",
    eliminated: bool = False,
    hatch: str | None = None,
) -> None:
    """Draw a schematic chromosome block: DNA fate by shading/fill, origin as a top stripe."""
    fc = ELIMINATED_SHADE if eliminated else RETAINED_FILL
    ec = "#64748B" if eliminated else "#334155"
    ax.add_patch(
        patches.Rectangle(
            (x0, y - h / 2),
            x1 - x0,
            h,
            facecolor=fc,
            edgecolor=ec,
            linewidth=0.6,
            hatch=hatch,
            zorder=2,
        )
    )
    if origin is not None:
        ax.add_patch(
            patches.Rectangle(
                (x0, y + h / 2 - 0.075),
                x1 - x0,
                0.075,
                facecolor=END_ORIGIN_PALETTE[origin],
                edgecolor="none",
                zorder=3,
            )
        )
    if label:
        ax.text(
            (x0 + x1) / 2.0,
            y - 0.025 if origin is not None else y,
            label,
            ha="center",
            va="center",
            fontsize=6.0,
            color="#0F172A",
            fontweight="bold",
            zorder=5,
        )


def _merge_carrier_labels(
    carriers: list[str],
    tip_order: list[str],
    y_by_iso: dict[str, float],
) -> list[tuple[float, str]]:
    """Merge carriers on consecutive strip rows into one label (shared prefix shortened)."""
    pos = {iso: tip_order.index(iso) for iso in carriers}
    runs: list[list[str]] = []
    for iso in sorted(carriers, key=pos.__getitem__):
        if runs and pos[iso] == pos[runs[-1][-1]] + 1:
            runs[-1].append(iso)
        else:
            runs.append([iso])
    out: list[tuple[float, str]] = []
    for run in runs:
        head = run[0].split("-")[0] if "-" in run[0] else None
        parts = [run[0]]
        for iso in run[1:]:
            parts.append(iso[len(head):] if head and iso.startswith(head + "-") else iso)
        out.append((sum(y_by_iso[i] for i in run) / len(run), ", ".join(parts)))
    return out


def _draw_panel_b(
    ax_sch: plt.Axes,
    ax_strip: plt.Axes,
    tip_order: list[str],
    strip_rows: list[dict[str, str]],
) -> None:
    """Draw Panel B: I-L FAM10 relocation schematic (with CEZ-156 new end + intact source) + strip."""
    ax_sch.set_xlim(0, 10.5)
    ax_sch.set_ylim(0.15, 7.35)
    ax_sch.axis("off")

    jx_28205, jx_31293, jx_32199 = 5.6, 7.0, 8.3
    for jx, jlbl in (
        (jx_28205, "I:28,205"),
        (jx_31293, "I:31,293"),
        (jx_32199, "I:32,199"),
    ):
        ax_sch.plot([jx, jx], [1.65, 6.85], color="#64748B", lw=0.7, ls=":", zorder=1)
        ax_sch.text(jx, 6.92, jlbl, ha="center", va="bottom", fontsize=6.0, color="#334155")

    lanes = [
        (6.45, "CEW1\n(continuous)"),
        (5.55, "Non-carrier\n(e.g. CEZ-010)"),
        (4.55, "CEZ-156 I-L\n(new end)"),
        (3.65, "CEZ-156 V-L\n(intact FAM10)"),
        (2.35, "Other CEZ (n=4);\nDF5111 / DF5123"),
        (1.55, "DF5062 / DF5103"),
    ]
    for y, lbl in lanes:
        ax_sch.text(0.05, y, lbl, ha="left", va="center", fontsize=6.0, fontweight="bold")

    # 1. CEW1 continuous
    y = 6.45
    _draw_block(ax_sch, 2.2, 5.1, y, "I-L", eliminated=True)
    ax_sch.text(4.12, y - 0.025, "I-L GRS", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#0F172A", zorder=5)
    _draw_block(ax_sch, 5.1, 10.2, y, "I-L", label="I-L retained (I:27,188–32,199+)")
    _draw_cbm_marker(ax_sch, 2.6, y, "FAM03", "I-L.3", label_dy=0.19)
    _draw_cbm_marker(ax_sch, 3.4, y, "FAM02", "I-L.2", label_dy=0.19)
    _draw_cbm_marker(ax_sch, 5.1, y, "FAM01", "I-L.1", label_dy=0.26)
    _draw_telomere(ax_sch, 5.1, y, h=0.32)

    # 2. Non-carrier (I-L.1 beside I:32,199)
    y = 5.55
    _draw_block(ax_sch, 3.0, 5.4, y, "IV-L", eliminated=True, label="IV-L")
    _draw_block(ax_sch, 5.4, jx_32199, y, "I-L", label="I-L.1 (88 bp)")
    _draw_block(ax_sch, jx_32199, 10.2, y, "I-L", label="I:32,199+")
    _draw_cbm_marker(ax_sch, 5.4, y, "FAM01", "I-L.1", label_dy=0.26)
    _draw_telomere(ax_sch, 5.4, y, h=0.32)

    # 3. CEZ-156 I-L (new end in germline assembly JASJZI010000001.1)
    y = 4.55
    _draw_block(ax_sch, 2.4, 3.2, y, "V-L", eliminated=True)
    _draw_block(ax_sch, 3.2, 6.4, y, "V-L", label="FAM10 + 3.0 kb")
    _draw_block(ax_sch, 6.4, jx_32199, y, "I-L", label="58 bp")
    _draw_block(ax_sch, jx_32199, 10.2, y, "I-L", label="I:32,199+")
    _draw_cbm_marker(ax_sch, 3.2, y, "FAM10", "FAM10", label_dy=0.26)
    _draw_telomere(ax_sch, 3.2, y, h=0.32)

    # 4. CEZ-156 V-L (intact FAM10 copy in same assembly, family-level source)
    y = 3.65
    _draw_block(ax_sch, 2.4, 6.2, y, "V-L", eliminated=True)
    ax_sch.text(2.45, y - 0.24, "intact (38 ONT; family-level)", ha="left", va="top", fontsize=6.0, fontweight="bold", color="#0F172A", zorder=5)
    _draw_block(ax_sch, 6.2, 10.2, y, "V-L", label="V-L.1 retained (copy, not move)")
    _draw_cbm_marker(ax_sch, 3.25, y, "FAM10", "FAM10 (35.86)", label_dy=0.19)
    _draw_cbm_marker(ax_sch, 6.2, y, "FAM12", "V-L.1", label_dy=0.26)
    _draw_telomere(ax_sch, 6.2, y, h=0.32)

    # Bracket pairing CEZ-156 new end and intact source
    ax_sch.plot([2.25, 2.15, 2.15, 2.25], [3.65, 3.65, 4.55, 4.55], color="#0284C7", lw=1.0)

    # Divider before compact other arrangements
    ax_sch.plot([2.2, 10.2], [3.01, 3.01], color="#CBD5E1", lw=0.7, ls="-")

    # 5. Other CEZ carriers & DF5111/DF5123 (I:32,199)
    y = 2.35
    _draw_block(ax_sch, 2.6, 3.6, y, "I-L", eliminated=True)
    _draw_block(ax_sch, 3.6, jx_32199, y, "V-L", label="FAM10 mosaic / 2,353-bp insert")
    _draw_block(ax_sch, jx_32199, 10.2, y, "I-L", label="I:32,199+")
    _draw_cbm_marker(ax_sch, 3.6, y, "FAM10", "FAM10", label_dy=0.26)
    _draw_telomere(ax_sch, 3.6, y, h=0.30)

    # 6. DF5062 (I:31,293) & DF5103 (I:28,205)
    y = 1.55
    _draw_block(ax_sch, 2.8, 3.9, y, "I-L", eliminated=True)
    _draw_block(ax_sch, 3.9, jx_31293, y, "V-L", label="FAM10 mosaic")
    _draw_block(ax_sch, jx_31293, 10.2, y, "I-L", label="I:31,293+ / I:28,205+")
    _draw_cbm_marker(ax_sch, 3.9, y, "FAM10", "FAM10", label_dy=0.26)
    _draw_telomere(ax_sch, 3.9, y, h=0.30)

    ax_sch.set_title(
        "A FAM10 copy becomes the I-L boundary (sources remain in place)",
        loc="left",
        fontsize=7.6,
        pad=4,
    )
    add_panel_label(ax_sch, "B", y=1.03, fig_x=PANEL_LABEL_FIG_X)

    # --- Right: tree-ordered strip from fig4bc_strip_calls.tsv (43 panel + JU75 outgroup separated) ---
    strip_by_iso = {r["isolate"].strip(): r for r in strip_rows}
    cat_colors = {
        "CEW1_continuous_I:32199": END_ORIGIN_PALETTE["I-L"],
        "deletion_27253_32199_I-L.1_side": "#CBD5E1",
        "FAM10_mosaic_CEZ_type_I:32199": FAMILY_PALETTE["FAM10"],
        "FAM10_mosaic_DF5111_DF5123_type_I:32199": "#0284C7",
        "FAM10_mosaic_DF5062_type_I:31293": "#38BDF8",
        "FAM10_mosaic_DF5103_type_I:28205": "#0369A1",
        "none_of_the_probes": "#FFFFFF",
    }
    n = len(tip_order)
    ax_strip.set_xlim(0, 4.6)
    ax_strip.set_ylim(-14.5, n + 2.6)
    ax_strip.text(0.17, n + 1.15, "Lin", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#334155")
    ax_strip.text(1.15, n + 1.15, "I-L", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#334155")
    y_by_iso: dict[str, float] = {}
    for idx, iso in enumerate(tip_order):
        y_pos = (n + 0.3) if idx == 0 else (n - 0.5 - idx)
        y_by_iso[iso] = y_pos
        r = strip_by_iso.get(iso, {})
        lin_raw = r.get("lineage", "NA").strip()
        lin = "outgroup" if iso == "JU75" else ("unassigned" if lin_raw == "NA" else lin_raw)
        ax_strip.add_patch(
            patches.Rectangle(
                (0.0, y_pos - 0.40),
                0.35,
                0.80,
                facecolor=lineage_color(lin),
                edgecolor="none",
            )
        )
        call = r.get("il_arrangement_call", "none_of_the_probes").strip()
        fc = "#F1F5F9" if iso == "JU75" else cat_colors.get(call, "#FFFFFF")
        ax_strip.add_patch(
            patches.Rectangle(
                (0.42, y_pos - 0.40),
                1.45,
                0.80,
                facecolor=fc,
                edgecolor="#94A3B8" if fc in ("#FFFFFF", "#F1F5F9") else "none",
                linewidth=0.4,
            )
        )
        if iso == "JU75":
            ax_strip.text(1.94, y_pos, "JU75 (outgroup)", ha="left", va="center", fontsize=6.0, color="#64748B", style="italic")

    # Label every FAM10 carrier; runs on consecutive strip rows share one label
    carriers = [
        iso
        for iso in tip_order
        if "FAM10" in strip_by_iso.get(iso, {}).get("il_arrangement_call", "")
    ]
    for ymid, lbl_txt in _merge_carrier_labels(carriers, tip_order, y_by_iso):
        ax_strip.text(1.94, ymid, lbl_txt, ha="left", va="center", fontsize=6.0, color="#0F172A", fontweight="bold")

    ax_strip.set_xticks([])
    ax_strip.set_yticks([])
    for sp in ("left", "right", "top", "bottom"):
        ax_strip.spines[sp].set_visible(False)
    ax_strip.set_title("I-L calls (43 + JU75)", fontsize=6.2, pad=3)

    # Compact key for I-L strip states below the strip
    il_key = [
        (END_ORIGIN_PALETTE["I-L"], "CEW1 continuous"),
        ("#CBD5E1", "I-L.1 deletion"),
        (FAMILY_PALETTE["FAM10"], "FAM10 CEZ (I:32,199)"),
        ("#0284C7", "FAM10 DF5111/5123"),
        ("#38BDF8", "FAM10 DF5062 (I:31,293)"),
        ("#0369A1", "FAM10 DF5103 (I:28,205)"),
        ("#FFFFFF", "None of probes"),
    ]
    for ki, (kc, klbl) in enumerate(il_key):
        ky = -1.6 - ki * 1.80
        ax_strip.add_patch(patches.Rectangle((0.0, ky - 0.55), 0.35, 1.10, facecolor=kc, edgecolor="#94A3B8", linewidth=0.4))
        ax_strip.text(0.45, ky, klbl, ha="left", va="center", fontsize=6.0, color="#334155")


def _draw_panel_c(
    ax_sch: plt.Axes,
    ax_strip: plt.Axes,
    tip_order: list[str],
    strip_rows: list[dict[str, str]],
) -> None:
    """Draw Panel C: III-L relocations paired with intact sources, JU1094, DF5111 open mark, and strip."""
    ax_sch.set_xlim(0, 10.5)
    ax_sch.set_ylim(0.2, 8.1)
    ax_sch.axis("off")

    jx_16944, jx_18611, jx_19366 = 5.4, 7.1, 8.4
    for jx, jlbl in (
        (jx_16944, "III:16,943/16,944\n(shared)"),
        (jx_18611, "III:18,611"),
        (jx_19366, "III:19,366"),
    ):
        ax_sch.plot([jx, jx], [0.8, 7.55], color="#64748B", lw=0.7, ls=":", zorder=1)
        ax_sch.text(jx, 7.62, jlbl, ha="center", va="bottom", fontsize=6.0, color="#334155")

    lanes = [
        (7.10, "CEW1 III-L"),
        (6.05, "CEZ-107 III-L\n(type A, FAM10)"),
        (5.20, "CEZ-107 V-L.4\n(intact source)"),
        (4.15, "JU1094 III-L"),
        (3.10, "DF5062 III-L\n(type B, FAM03)"),
        (2.25, "DF5062 X-L.2/X-L.3\n(intact source)"),
        (1.05, "DF5111 III-L\n(type C)"),
    ]
    for y, lbl in lanes:
        ax_sch.text(0.05, y, lbl, ha="left", va="center", fontsize=6.0, fontweight="bold")

    # 1. CEW1 III-L
    y = 7.10
    _draw_block(ax_sch, 2.2, 5.2, y, "III-L", eliminated=True, label="III-L GRS")
    _draw_block(ax_sch, 5.2, 10.2, y, "III-L", label="III-L retained (III:16,304+)")
    _draw_cbm_marker(ax_sch, 5.2, y, "FAM07", "III-L.1", label_dy=0.26)
    _draw_telomere(ax_sch, 5.2, y, h=0.30)

    # 2. CEZ-107 III-L (type A, FAM10 at III:16,943+) paired with CEZ-107 V-L.4 intact
    y = 6.05
    _draw_block(ax_sch, 2.3, 3.0, y, "V-L", eliminated=True)
    _draw_block(ax_sch, 3.0, jx_16944, y, "V-L", label="FAM10 + 19.7 kb")
    _draw_block(ax_sch, jx_16944, 10.2, y, "III-L", label="III:16,943+")
    _draw_cbm_marker(ax_sch, 3.0, y, "FAM10", "FAM10", label_dy=0.26)
    _draw_telomere(ax_sch, 3.0, y, h=0.30)

    y = 5.20
    _draw_block(ax_sch, 2.3, 5.8, y, "V-L")
    ax_sch.text(3.05, y - 0.025, "intact (spanning; 35.86)", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#0F172A", zorder=5)
    _draw_cbm_marker(ax_sch, 2.65, y, "FAM10", "V-L.4", label_dy=0.19)
    ax_sch.plot([2.2, 2.1, 2.1, 2.2], [5.20, 5.20, 6.05, 6.05], color=FAMILY_PALETTE["FAM10"], lw=1.0)

    # 3. JU1094 (Telomere junction at III:16,944; unknown developmental origin)
    y = 4.15
    _draw_block(ax_sch, jx_16944, 10.2, y, "III-L", label="Telomere junction at III:16,944")
    _draw_unknown_telomere(ax_sch, jx_16944, y, h=0.30)

    # 4. DF5062 III-L (type B, FAM03 at III:18,611+) paired with DF5062 X-L.2/X-L.3 intact
    y = 3.10
    _draw_block(ax_sch, 2.3, 4.0, y, "X-L", eliminated=True)
    ax_sch.text(2.35, y - 0.025, "48.8 kb", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#0F172A", zorder=5)
    _draw_block(ax_sch, 4.0, jx_18611, y, "X-L", label="X-L-type (24.0 kb)")
    _draw_block(ax_sch, jx_18611, 10.2, y, "III-L", label="III:18,611+")
    _draw_cbm_marker(ax_sch, 4.0, y, "FAM03", "FAM03", label_dy=0.26)
    _draw_telomere(ax_sch, 4.0, y, h=0.30)

    y = 2.25
    _draw_block(ax_sch, 2.3, 6.2, y, "X-L")
    ax_sch.text(3.65, y - 0.025, "intact (spanning; 28.06)", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#0F172A", zorder=5)
    _draw_cbm_marker(ax_sch, 3.3, y, "FAM03", "X-L.2/X-L.3", label_dy=0.19)
    ax_sch.plot([2.2, 2.1, 2.1, 2.2], [2.25, 2.25, 3.10, 3.10], color=FAMILY_PALETTE["FAM03"], lw=1.0)

    # 5. DF5111 III-L (type C: open mark labelled "FAM03-type block"; no source lane)
    y = 1.05
    _draw_block(ax_sch, 2.8, 4.5, y, "X-L", eliminated=True)
    ax_sch.text(2.85, y - 0.025, "6.7 kb", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#0F172A", zorder=5)
    _draw_block(ax_sch, 4.5, jx_19366, y, "X-L", label="X-L/X-R (10.4 kb)")
    _draw_block(ax_sch, jx_19366, 10.2, y, "III-L", label="III:19,366+")
    _draw_cbm_marker(ax_sch, 4.5, y, "FAM03", "FAM03-type block", label_dy=0.26, open_mark=True)
    _draw_telomere(ax_sch, 4.5, y, h=0.30)

    ax_sch.set_title(
        "Relocated copies at III-L and JU1094 telomere junction",
        loc="left",
        fontsize=7.6,
        pad=4,
    )
    add_panel_label(ax_sch, "C", y=1.03, fig_x=PANEL_LABEL_FIG_X)

    # --- Right: III-L short-read probe strip from fig4bc_strip_calls.tsv (43 + JU75 outgroup) ---
    strip_by_iso = {r["isolate"].strip(): r for r in strip_rows}
    cols = ("A", "B", "C", "None")
    n = len(tip_order)
    ax_strip.set_xlim(0, 0.55 + len(cols) * 0.90 + 2.4)
    ax_strip.set_ylim(-9.5, n + 2.6)
    ax_strip.text(0.19, n + 1.15, "Lin", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#334155")
    for ci, clbl in enumerate(cols):
        ax_strip.text(0.50 + ci * 0.90 + 0.39, n + 1.15, clbl, ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#334155")
    for idx, iso in enumerate(tip_order):
        y_pos = (n + 0.3) if idx == 0 else (n - 0.5 - idx)
        r = strip_by_iso.get(iso, {})
        lin_raw = r.get("lineage", "NA").strip()
        lin = "outgroup" if iso == "JU75" else ("unassigned" if lin_raw == "NA" else lin_raw)
        ax_strip.add_patch(
            patches.Rectangle(
                (0.0, y_pos - 0.40),
                0.38,
                0.80,
                facecolor=lineage_color(lin),
                edgecolor="none",
            )
        )
        probe = r.get("iiil_probe_call", "none").strip()
        active_col: int | None = None
        col_fill = "#FFFFFF"
        if iso == "JU75":
            active_col = None
        elif probe == "A":
            active_col = 0
            col_fill = FAMILY_PALETTE["FAM10"]
        elif probe == "B":
            active_col = 1
            col_fill = FAMILY_PALETTE["FAM03"]
        elif probe == "C":
            active_col = 2
            col_fill = END_ORIGIN_PALETTE["X-L"]
        else:
            active_col = 3
            col_fill = "#0F172A" if iso == "JU1094" else "#CBD5E1"

        for ci in range(len(cols)):
            x_c = 0.50 + ci * 0.90
            is_hit = active_col == ci
            ax_strip.add_patch(
                patches.Rectangle(
                    (x_c, y_pos - 0.38),
                    0.78,
                    0.76,
                    facecolor="#F1F5F9" if iso == "JU75" else (col_fill if is_hit else "#FFFFFF"),
                    edgecolor="#CBD5E1",
                    linewidth=0.35,
                )
            )
        if iso == "JU75":
            ax_strip.text(0.50 + len(cols) * 0.90 + 0.05, y_pos, "JU75 (outgroup)", ha="left", va="center", fontsize=6.0, color="#64748B", style="italic")
        elif probe in ("A", "B", "C") or iso == "JU1094":
            y_lbl = y_pos + 0.45 if iso == "DF5062" else (y_pos - 0.45 if iso == "JU495" else y_pos)
            lbl = f"{iso} (III:16,944)" if iso == "JU1094" else iso
            ax_strip.text(0.50 + len(cols) * 0.90 + 0.05, y_lbl, lbl, ha="left", va="center", fontsize=6.0, color="#0F172A", fontweight="bold")

    ax_strip.set_xticks([])
    ax_strip.set_yticks([])
    for sp in ("left", "right", "top", "bottom"):
        ax_strip.spines[sp].set_visible(False)
    ax_strip.set_title("III-L probe calls (43 + JU75)", fontsize=6.2, pad=3)
    probe_isos = {
        p: ", ".join(i for i in tip_order if strip_by_iso.get(i, {}).get("iiil_probe_call", "").strip() == p)
        for p in ("A", "B", "C")
    }
    ax_strip.text(
        0.0,
        -1.2,
        f"A: FAM10 ({probe_isos['A']})\n"
        f"B: FAM03 ({probe_isos['B']}); C: {probe_isos['C']}\n"
        "None: no match to A/B/C probes\n"
        "(not absence of a CBM)",
        ha="left",
        va="top",
        fontsize=6.0,
        color="#334155",
        linespacing=1.2,
    )


def build_figure() -> plt.Figure:
    """Build Figure 4 and return the matplotlib Figure."""
    apply_gbe_style()
    sites = load_site_ids()
    sites_by_id = {s["site_id"]: s for s in sites}
    tree_data = load_core_tree_and_order()
    genes = _load_ivl_genes()
    events_rows = _load_tsv(EVENTS_REL)
    strip_rows = _load_tsv(HANDOVER_4BC_STRIP_REL)

    # Extract DF5123 IV-L.1 deletion from site_events.tsv
    df5123_del = (34872, 42666)
    for row in events_rows:
        if row["site"] == "IV-L.1" and row["isolate"] == "DF5123" and row["event"] == "deletion":
            coord_part = row["changes_1p2"].split(":")[2]
            s_str, e_str = coord_part.split("-")
            df5123_del = (int(s_str), int(e_str))
            break

    fig = plt.figure(figsize=(DOUBLE_COL_IN, min(8.95, MAX_HEIGHT_IN)))
    outer = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        height_ratios=[0.80, 1.40, 1.40],
        hspace=0.32,
        left=0.07,
        right=0.975,
        top=0.96,
        bottom=0.045,
    )

    # Panel A: IV-L alignment + shared key next to first chromosome pair
    gs_a = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=outer[0], width_ratios=[3.0, 1.15], wspace=0.10
    )
    ax_ivl = fig.add_subplot(gs_a[0])
    ax_key = fig.add_subplot(gs_a[1])
    _draw_panel_a(ax_ivl, ax_key, sites_by_id, genes, df5123_del)

    # Panel B: schematic + tree strip
    gs_b = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=outer[1], width_ratios=[3.0, 1.15], wspace=0.08
    )
    ax_b_sch = fig.add_subplot(gs_b[0])
    ax_b_strip = fig.add_subplot(gs_b[1])
    _draw_panel_b(ax_b_sch, ax_b_strip, tree_data.tip_order, strip_rows)

    # Panel C: schematic + short-read probe strip
    gs_c = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=outer[2], width_ratios=[3.0, 1.15], wspace=0.08
    )
    ax_c_sch = fig.add_subplot(gs_c[0])
    ax_c_strip = fig.add_subplot(gs_c[1])
    _draw_panel_c(ax_c_sch, ax_c_strip, tree_data.tip_order, strip_rows)

    return fig


def write_figure4_legend() -> Path:
    """Write Figure 4 legend markdown in plain text (no backticks) with <=2-sentence Alt text."""
    title = (
        "Retention boundaries move when their CBM is deleted or a copy arrives from another end."
    )
    legend = (
        "(A) Deletion of a retention boundary shifts the somatic end outward to the next "
        "existing CBM, shown telomere-left for IV-L (IV:24–58 kb; the X-R.1 mutant is shown "
        "in Figure 2C). Shaded grey regions indicate eliminated DNA, unshaded regions indicate "
        "retained DNA, hatched red indicates deleted sequence, triangles mark CBMs coloured by "
        "family, combs mark somatic telomere-addition ends, the dashed open diamond marks a "
        "telomere junction of unknown developmental origin, and top coloured stripes in Panels "
        "B and C indicate chromosome-end origin (key at right). In DF5123, a 7,795-bp deletion "
        "(IV:34,872–42,666) removes IV-L.1 and extends into a Helitron/RTE repeat nest "
        f"(IV:{NEST_BP[0]:,}–{NEST_BP[1]:,}, CEW1-patched), shifting the boundary 6.7 kb outward to IV-L.2; the yellow "
        "highlight marks the 2,151 bp of DF5123 sequence newly retained, containing a fragment of IVG6 "
        "(OG0001161): CEW1 IV:33,044–34,871 (1,828 bp) plus 395 bp of DF5123-only insertions, "
        "less 72 bp of CEW1-only sequence. "
        "(B) Left: schematic (block widths and coordinate guides do not represent physical "
        "distances; ONT, Oxford Nanopore long reads) of CEW1 I-L compared with non-carrier and FAM10-carrier "
        "arrangements (telomere-left), pairing CEZ-156's new I-L end with its intact V-L "
        "FAM10 copy (family-level source, not unique donor) and compactly summarizing the "
        "other carrier arrangements; vertical dotted lines mark the three junction coordinates "
        "(I:28,205, I:31,293, I:32,199). Right: tree-ordered isolate strip (43 panel isolates "
        "plus outgroup JU75) showing lineage colours and I-L arrangement calls. "
        "(C) Left: schematic (block widths and coordinate guides do not represent physical "
        "distances) of CEW1 III-L compared with relocated FAM10 (CEZ-107, type A, "
        "paired with intact V-L.4 from spanning reads) and FAM03 (DF5062, type B, paired with "
        "intact X-L.2/X-L.3 from spanning reads) arrangements, the telomere junction at "
        "III:16,944 in JU1094 (unknown developmental origin, aligned to the edge of the CEZ-107 block), and DF5111 "
        "(type C, open mark indicating a FAM03-type block with no source evidence). Right: "
        "tree-ordered strip of III-L short-read probe calls (A, B, C, or None, where None "
        "indicates no tested junction detected rather than absence of a CBM)."
    )
    alt_text = (
        "Three-panel schematic and isolate-strip figure showing retention boundaries moving "
        "outward after CBM deletion at IV-L (Panel A) or moving onto relocated FAM10 and FAM03 "
        "copies at I-L (Panel B) and III-L (Panel C), with intact source copies remaining in "
        "place in the paired FAM10 and FAM03 examples. Telomeres are oriented on the left "
        "throughout, with shading for DNA fate, top stripes for chromosome-end origin, and "
        "isolates ordered by the core-SNP tree."
    )
    return write_legend_md(
        FIGURES_DIR / "fig4_boundary_movement.legend.md",
        title=title,
        legend=legend,
        alt_text=alt_text,
    )


def main() -> None:
    fig = build_figure()
    save_figure(fig, "fig4_boundary_movement")
    plt.close(fig)
    write_figure4_legend()


if __name__ == "__main__":
    main()
