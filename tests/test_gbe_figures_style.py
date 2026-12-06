"""Smoke tests for scripts/popgen/gbe_figures/style.py (v2)."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
import pytest
from PIL import Image

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "popgen"))

from gbe_figures import style  # noqa: E402


def test_gbe_dimensions_and_rcparams():
    assert abs(style.SINGLE_COL_IN - 88 / 25.4) < 1e-9
    assert abs(style.DOUBLE_COL_IN - 180 / 25.4) < 1e-9
    assert abs(style.MAX_HEIGHT_IN - 230 / 25.4) < 1e-9
    assert style.FIGURES_DIR.name == "gbe_figures_v2"

    style.apply_gbe_style()
    assert plt.rcParams["pdf.fonttype"] == 42
    assert plt.rcParams["ps.fonttype"] == 42
    assert plt.rcParams["axes.spines.top"] is False
    assert plt.rcParams["axes.spines.right"] is False
    assert abs(plt.rcParams["axes.linewidth"] - 0.6) < 1e-9


def test_fixed_palettes_and_encodings():
    expected_fams = {f"FAM{i:02d}" for i in range(1, 15)}
    assert set(style.FAMILY_PALETTE.keys()) == expected_fams
    assert len(set(style.FAMILY_PALETTE.values())) == 14
    assert style.family_color("FAM03") == style.FAMILY_PALETTE["FAM03"]
    with pytest.raises(KeyError):
        style.family_color("FAM99")

    assert {"NML", "SML", "LL", "outgroup", "unassigned"}.issubset(
        style.LINEAGE_PALETTE.keys()
    )
    assert style.lineage_color("none") == style.LINEAGE_PALETTE["outgroup"]
    assert style.ELIMINATED_SHADE != style.RETAINED_FILL

    expected_states = {
        "cew1",
        "variant_ge28",
        "variant_lt28",
        "deleted",
        "unresolved",
        "unscored",
    }
    assert set(style.STATE_PALETTE.keys()) == expected_states
    assert len(set(style.STATE_PALETTE.values())) == len(expected_states)
    assert style.STATE_PALETTE["unscored"].upper() == "#FFFFFF"

    assert set(style.END_ORIGIN_PALETTE.keys()) == set(style.CHROM_ENDS)
    assert len(set(style.END_ORIGIN_PALETTE.values())) == 12


def test_load_site_ids_and_core_tree():
    rows = style.load_site_ids()
    assert len(rows) == 25
    assert all(not r["site_id"].startswith("common_") for r in rows)
    assert {r["family"] for r in rows} == set(style.FAMILY_PALETTE.keys())

    tree = style.load_core_tree_and_order()
    assert len(tree.tip_order) == 44
    assert tree.tip_order[0] == "JU75"
    assert tree.lineages["JU75"] == "outgroup"
    assert tree.lineages["CEW1"] == "SML"
    assert tree.lineages["DF5110"] == "NML"
    assert tree.lineages["DF5062"] == "LL"


def test_save_figure_and_legend_md(tmp_path):
    style.apply_gbe_style()
    fig, ax = plt.subplots(figsize=(style.SINGLE_COL_IN, 2.0))
    ax.plot([0, 1], [0, 1])
    txt = style.add_panel_label(ax, "A")
    assert txt.get_text() == "A"
    assert txt.get_fontweight() == "bold"

    pdf_path, png_path, tif_path = style.save_figure(fig, tmp_path / "fig_v2_smoke")
    plt.close(fig)
    assert pdf_path.exists() and pdf_path.stat().st_size > 0
    assert png_path.exists() and png_path.stat().st_size > 0
    with Image.open(tif_path) as tif:
        assert tif.mode == "CMYK"
        assert round(tif.info["dpi"][0]) == 300

    out = style.write_legend_md(
        tmp_path / "fig1.legend.md",
        title="Germline ends recover sequence beyond the retention boundary.",
        legend="Detailed legend for O. tipulae isolates.",
        alt_text="Tree and grids for 43 O. tipulae isolates. Panel C shows somatic ends.",
    )
    assert "**Alt text:**" in out.read_text(encoding="utf-8")
    with pytest.raises(ValueError, match="at most 2 sentences"):
        style.write_legend_md(
            tmp_path / "bad.legend.md",
            title="Finding.",
            legend="Body.",
            alt_text="One. Two. Three.",
        )


def test_save_figure_rejects_below_6pt_and_allows_6pt(tmp_path):
    style.apply_gbe_style()

    fig_bad, ax_bad = plt.subplots(figsize=(style.SINGLE_COL_IN, 2.0))
    ax_bad.plot([0, 1], [0, 1])
    ax_bad.text(0.5, 0.5, "too small", fontsize=5.9)
    with pytest.raises(ValueError, match="below 6.0 pt"):
        style.save_figure(fig_bad, tmp_path / "too_small")
    plt.close(fig_bad)
    assert not (tmp_path / "too_small.pdf").exists()
    assert not (tmp_path / "too_small.png").exists()

    fig_ok, ax_ok = plt.subplots(figsize=(style.SINGLE_COL_IN, 2.0))
    ax_ok.plot([0, 1], [0, 1])
    ax_ok.text(0.5, 0.5, "exact six pt", fontsize=6.0)
    pdf_ok, png_ok, tif_ok = style.save_figure(fig_ok, tmp_path / "exact_6pt")
    plt.close(fig_ok)
    assert pdf_ok.exists() and png_ok.exists() and tif_ok.exists()


def test_save_figure_rejects_superscripts_printing_below_6pt(tmp_path):
    style.apply_gbe_style()
    fig, ax = plt.subplots(figsize=(style.SINGLE_COL_IN, 2.0))
    ax.set_yscale("log")
    ax.set_ylim(1, 1e4)  # default log tick labels are 10^n with a 0.7-scale exponent at 7 pt
    with pytest.raises(ValueError, match="below 6.0 pt"):
        style.save_figure(fig, tmp_path / "log_ticks")
    style.log10_exponent_axis(ax.yaxis)
    style.save_figure(fig, tmp_path / "log_ticks")
    plt.close(fig)
    in_view = [lbl.get_text() for tick, lbl in zip(ax.get_yticks(), ax.get_yticklabels()) if 1 <= tick <= 1e4]
    assert in_view == ["0", "1", "2", "3", "4"]
