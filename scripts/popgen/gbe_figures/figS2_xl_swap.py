"""Figure S2: GRS from other chromosome ends lies distal of X-L.1 in six of seven isolates.

Built from site_relations/fam03/xl2_tip/{tips.tsv,hits_cew1.tsv,hits_self.tsv} (germline assemblies)
and site_relations/fam03/xl_joint/{reads.tsv,summary.tsv} (uncut reads and read classes at the
somatic X-L ends). The assembled sequence past the telomere in somatic assemblies is not drawn.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.popgen.gbe_figures.style import (  # noqa: E402
    DOUBLE_COL_IN,
    FAMILY_PALETTE,
    STATE_PALETTE,
    add_panel_label,
    apply_gbe_style,
    save_figure,
    write_legend_md,
)

BASE_DIR = ROOT / "results" / "UNFROZEN" / "popgen" / "break_motif_origin"
XL2_TIPS_PATH = BASE_DIR / "site_relations" / "fam03" / "xl2_tip" / "tips.tsv"
XL_JOINT_SUMMARY_PATH = (
    BASE_DIR / "site_relations" / "fam03" / "xl_joint" / "summary.tsv"
)
XL_JOINT_READS_PATH = BASE_DIR / "site_relations" / "fam03" / "xl_joint" / "reads.tsv"


def _draw_block(
    ax: plt.Axes,
    x0: float,
    width: float,
    y: float,
    height: float,
    color: str,
    *,
    hatch: str | None = None,
    edgecolor: str = "#334155",
    alpha: float = 0.92,
) -> None:
    rect = mpatches.Rectangle(
        (x0, y - height / 2),
        width,
        height,
        facecolor=color,
        edgecolor=edgecolor,
        linewidth=0.55,
        hatch=hatch,
        alpha=alpha,
        zorder=3,
    )
    ax.add_patch(rect)


def build_figure() -> tuple[plt.Figure, dict[str, object]]:
    """Build Figure S2 and return (fig, summary_stats)."""
    apply_gbe_style()

    df_tips = pd.read_csv(XL2_TIPS_PATH, sep="\t").set_index("isolate")
    df_joint = pd.read_csv(XL_JOINT_SUMMARY_PATH, sep="\t").set_index("isolate")
    df_reads = pd.read_csv(XL_JOINT_READS_PATH, sep="\t")

    fig, (ax_a, ax_b) = plt.subplots(
        1,
        2,
        figsize=(DOUBLE_COL_IN, 4.45),
        gridspec_kw={"width_ratios": [1.55, 1.0], "wspace": 0.34},
    )
    fig.subplots_adjust(left=0.11, right=0.98, top=0.91, bottom=0.22)

    # --- Panel A: Schematic/coordinate map of X-L tip across CEW1 + 7 isolates ---
    # Coordinate system: x = 0 at X-L.2 interior flank (X:52,260),
    # positive = distal toward chromosome X left tip (kb).
    # X-L.1 sits at ~0.41 kb distal of X:52,260 (X:51,833); collinearity break X:51,581 at ~0.68 kb.
    col_x = STATE_PALETTE["cew1"]        # Collinear X
    col_xunit = FAMILY_PALETTE["FAM03"]  # CEW1 X_unit (FAM03)
    col_vl = FAMILY_PALETTE["FAM10"]     # V-L GRS
    col_other = FAMILY_PALETTE["FAM02"]  # IV-L / I-R / V-R GRS
    col_telo = "#0F172A"                 # Telomere tract
    col_un = "#E2E8F0"                   # Unaligned / novel

    tracks = [
        ("CEW1 (ref)", 8.0, "ref"),
        ("CEZ-156", 6.6, "germ"),
        ("CEZ-263", 5.6, "germ"),
        ("DF5103", 4.6, "germ"),
        ("CEZ-274", 3.1, "som"),
        ("DF5062", 2.1, "som"),
        ("CEZ-083", 1.1, "som"),
        ("CEZ-119", 0.1, "som"),
    ]

    h = 0.56
    # Reference CEW1: 0-0.68 kb collinear X (incl. X-L.1), then 21.6-kb X_unit tandem (truncated at 18 kb)
    _draw_block(ax_a, 0.0, 0.68, 8.0, h, col_x)
    _draw_block(ax_a, 0.68, 17.32, 8.0, h, col_xunit, hatch="///", alpha=0.75)
    ax_a.text(
        9.3,
        8.0,
        "21.6-kb FAM03 tandem unit (X-L.3, X-L.2)",
        ha="center",
        va="center",
        fontsize=6.0,
        color="#FFFFFF",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.15", "facecolor": col_xunit, "edgecolor": "none"},
        zorder=4,
    )

    # Group headers
    ax_a.text(
        0.0,
        7.22,
        "Germline assemblies (collinearity with CEW1 ends at X:51,581)",
        fontsize=6.0,
        fontweight="bold",
        color="#334155",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6},
        zorder=5,
    )
    ax_a.text(
        0.0,
        3.72,
        "Somatic assemblies healed at X-L.1: the one uncut long read",
        fontsize=6.0,
        fontweight="bold",
        color="#334155",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6},
        zorder=5,
    )

    # CEZ-156: 0.68 kb X + 0.6 kb unaligned (<500 bp / <90% id. to FAM03 unit) + 3.3 kb V-L GRS + 4.9 kb unaligned
    _draw_block(ax_a, 0.0, 0.68, 6.6, h, col_x)
    _draw_block(ax_a, 0.68, 0.60, 6.6, h, col_un)
    _draw_block(ax_a, 1.28, 3.30, 6.6, h, col_vl)
    _draw_block(ax_a, 4.58, 6.14, 6.6, h, col_un)
    ax_a.text(
        2.93,
        6.6,
        "V-L GRS",
        ha="center",
        va="center",
        fontsize=6.0,
        color="white",
        fontweight="bold",
        zorder=4,
    )
    ax_a.text(
        10.95,
        6.6,
        "V:19.1–22.4 kb (V-L.4 intact)",
        ha="left",
        va="center",
        fontsize=6.0,
        color="#334155",
    )

    # CEZ-263: 0.68 kb X + 0.6 kb unaligned + 3.3 kb V-L GRS + 8.5 kb unaligned (end_bp=14.3 kb)
    _draw_block(ax_a, 0.0, 0.68, 5.6, h, col_x)
    _draw_block(ax_a, 0.68, 0.60, 5.6, h, col_un)
    _draw_block(ax_a, 1.28, 3.30, 5.6, h, col_vl)
    _draw_block(ax_a, 4.58, 9.75, 5.6, h, col_un)
    ax_a.text(
        2.93,
        5.6,
        "V-L GRS",
        ha="center",
        va="center",
        fontsize=6.0,
        color="white",
        fontweight="bold",
        zorder=4,
    )
    ax_a.text(
        14.55,
        5.6,
        "V:19.1–22.4 kb",
        ha="left",
        va="center",
        fontsize=6.0,
        color="#334155",
    )

    # DF5103: 0.68 kb X + 11.3 kb IV-L.3/V-R.2/I-R.1 GRS (end_bp=12.9 kb)
    _draw_block(ax_a, 0.0, 0.68, 4.6, h, col_x)
    _draw_block(ax_a, 0.68, 12.24, 4.6, h, col_other)
    ax_a.text(
        13.2,
        4.6,
        "IV-L.3 / V-R.2 / I-R.1 block (90–92%)",
        ha="left",
        va="center",
        fontsize=6.0,
        color="#334155",
        zorder=4,
    )

    # Somatic assemblies: the assembled sequence past the telomere is not used. Draw the single uncut
    # read per isolate (xl_joint/reads.tsv class 'uncut'): CEW1 X up to X:51,580, then the GRS block it
    # continues into. CEZ-119 has no uncut read.
    uncut = df_reads[df_reads["class"] == "uncut"].set_index("isolate")["alignments"]
    uncut_specs = [
        ("CEZ-274", 3.1, "V", col_vl, "V-L GRS (V:21.9–23.5 kb)"),
        ("DF5062", 2.1, "I", col_other, "I-R/X-R GRS (I:8.88 Mb)"),
        ("CEZ-083", 1.1, "V", col_vl, "V-L GRS (V:20.2–23.5 kb)"),
    ]
    for iso, y, chrom, color, label in uncut_specs:
        aln = next(a for a in uncut[iso].split(";") if a.startswith(f"{chrom}:"))
        start, end = (int(v) for v in aln.split(":")[1].split("+")[0].split("-")[0:2])
        width = (end - start) / 1000.0
        _draw_block(ax_a, 0.0, 0.68, y, h, col_x)
        _draw_block(ax_a, 0.68, width, y, h, color)
        ax_a.text(0.68 + width + 0.3, y, f"{label}; 1 uncut read", ha="left", va="center", fontsize=6.0, color="#334155")
    _draw_block(ax_a, 0.0, 0.41, 0.1, h, col_x)
    _draw_block(ax_a, 0.41, 0.5, 0.1, h, col_telo, edgecolor="#0F172A")
    ax_a.text(1.2, 0.1, "healed at X-L.1; no uncut read", ha="left", va="center", fontsize=6.0, color="#64748B")

    # Vertical dashed line at X-L.1 (0.41 kb)
    ax_a.plot([0.41, 0.41], [-0.55, 8.4], color="#0F172A", linestyle="--", linewidth=0.75, zorder=2)
    ax_a.text(0.6, 8.5, "X-L.1", ha="left", va="bottom", fontsize=6.0, fontweight="bold")

    ax_a.set_yticks([y for _, y, _ in tracks])
    ax_a.set_yticklabels([lbl for lbl, _, _ in tracks], fontsize=6.6)
    ax_a.set_xlim(-0.3, 24.5)
    ax_a.set_ylim(-0.55, 9.05)
    ax_a.set_xlabel("Distance distal of X-L.2 interior flank X:52,260 (kb)")
    ax_a.set_title("Distal of X-L.1: GRS from other ends in 6 of 7", pad=6)
    add_panel_label(ax_a, "A", x=-0.13, y=1.04)

    # Compact legend below/inside Panel A
    legend_handles = [
        mpatches.Patch(facecolor=col_x, edgecolor="#334155", linewidth=0.5, label="Collinear X"),
        mpatches.Patch(facecolor=col_xunit, edgecolor="#334155", linewidth=0.5, label="FAM03 tandem unit"),
        mpatches.Patch(facecolor=col_vl, edgecolor="#334155", linewidth=0.5, label="V-L GRS"),
        mpatches.Patch(facecolor=col_other, edgecolor="#334155", linewidth=0.5, label="GRS of IV-L, V-R, I-R/X-R"),
        mpatches.Patch(facecolor=col_un, edgecolor="#334155", linewidth=0.5, label="Unaligned"),
        mpatches.Patch(facecolor=col_telo, edgecolor="#0F172A", linewidth=0.5, label="Telomere"),
    ]
    ax_a.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.15),
        ncol=3,
        fontsize=6.0,
        handlelength=1.2,
        columnspacing=0.9,
    )

    # --- Panel B: ONT read classification at the 4 somatic X-L joints ---
    som_isos = ["CEZ-274", "DF5062", "CEZ-119", "CEZ-083"]
    # Linear tip-ending reads = healed + other_tip (from xl_joint/summary.tsv)
    linear_tip = np.array(
        [int(df_joint.loc[i, "healed"] + df_joint.loc[i, "other_tip"]) for i in som_isos]
    )
    # Crossing reads into tail (from REPORT.md §3 / xl_joint/reads.tsv): 3, 2, 0 (+1 V fold), 2
    crossing_tail = np.array([3, 2, 0, 2])
    fold_reads = np.array([int(df_joint.loc[i, "fold"]) for i in som_isos])
    uncut_reads = np.array([int(df_joint.loc[i, "uncut"]) for i in som_isos])

    y_b = np.arange(len(som_isos))[::-1]
    bar_h = 0.24
    ax_b.barh(
        y_b + bar_h,
        linear_tip,
        height=bar_h,
        color=STATE_PALETTE["cew1"],
        label="Ending at a chromosome tip",
    )
    ax_b.barh(
        y_b,
        fold_reads,
        height=bar_h,
        color="#94A3B8",
        label="Folded reads",
    )
    ax_b.barh(
        y_b - bar_h,
        crossing_tail,
        height=bar_h,
        color=STATE_PALETTE["deleted"],
        label="Crossing into the assembled tail",
    )

    for idx, (y, lin, fld, crs, unc) in enumerate(
        zip(y_b, linear_tip, fold_reads, crossing_tail, uncut_reads)
    ):
        ax_b.text(lin + 2.5, y + bar_h, f"{lin}", va="center", ha="left", fontsize=6.0, color="#0F766E")
        ax_b.text(fld + 2.5, y, f"{fld}", va="center", ha="left", fontsize=6.0, color="#475569")
        tail_note = f"{crs} (+1 folded V read)" if som_isos[idx] == "CEZ-119" else f"{crs}"
        ax_b.text(crs + 2.5, y - bar_h, tail_note, va="center", ha="left", fontsize=6.0, color=STATE_PALETTE["deleted"])

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels(som_isos, fontsize=6.8)
    ax_b.set_xlim(0, 175)
    ax_b.set_ylim(-0.6, 3.65)
    ax_b.set_xlabel("Long reads at the somatic X-L end")
    ax_b.set_title("Reads at the somatic X-L ends", pad=6)
    ax_b.legend(
        loc="upper center",
        bbox_to_anchor=(0.45, -0.15),
        ncol=1,
        fontsize=6.0,
        handlelength=1.2,
    )
    add_panel_label(ax_b, "B", x=-0.18, y=1.04)

    stats = {
        "n_tips": len(df_tips),
        "total_linear_tip": int(linear_tip.sum()),
        "total_uncut": int(uncut_reads.sum()),
        "total_reads_tsv": len(df_reads),
    }
    return fig, stats


def main() -> None:
    fig, stats = build_figure()
    pdf_path, png_path, _tif_path = save_figure(fig, "figS2_xl_swap")
    plt.close(fig)

    title = (
        "Six of seven isolates without the CEW1 FAM03 tandem at X-L carry GRS "
        "from other chromosome ends distal of X-L.1"
    )
    legend = (
        "**A.** The distal X-L end in the seven isolates whose X-L.2 interior flank lies on the X "
        "chromosome with no FAM03 unit beyond it, compared with CEW1, where X-L.1 (X:51,833) is "
        "followed at X:51,581 by a 21.6-kb tandem of the FAM03 unit carrying X-L.3 and X-L.2. "
        "The germline assemblies of CEZ-156, CEZ-263 and DF5103 leave CEW1 about 250 bp distal of "
        "X-L.1 and continue into V-L sequence (87–90% identity; V-L.4 intact in CEZ-156) or into a "
        "block that CEW1 has distal of IV-L.3, V-R.2 and I-R.1 (90–92%). In CEZ-274, DF5062 and "
        "CEZ-083 the assembled X-L is a somatic end healed at X-L.1; one uncut long read in each runs "
        "from X-L.1 into V-L or I-R/X-R sequence and is drawn instead of the assembled sequence past "
        "the telomere, which is not used. CEZ-119 has no uncut read. Which arrangement is ancestral "
        "cannot be told from these data.\n\n"
        "**B.** Long reads at the four somatic X-L ends: reads ending at a chromosome tip (142, 62, 66 and 28 "
        "in CEZ-274, DF5062, CEZ-119 and CEZ-083), folded reads, and reads crossing into the "
        "assembled sequence past the telomere (3, 2, 0 and 2, plus one folded V read in CEZ-119)."
    )
    alt_text = (
        "Bar diagrams of the distal X-L end in CEW1 and seven isolates, six of which carry sequence "
        "from other chromosome ends distal of X-L.1, with a bar chart of long-read classes at four "
        "somatic ends."
    )
    legend_path = write_legend_md(
        "figS2_xl_swap.legend.md",
        title=title,
        legend=legend,
        alt_text=alt_text,
    )
    print(f"Wrote {pdf_path}, {png_path}, {legend_path} | stats={stats}")


if __name__ == "__main__":
    main()
