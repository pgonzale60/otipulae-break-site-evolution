"""Shared GBE manuscript figure styling, palettes, data access, and tree helpers."""
from __future__ import annotations

import csv
import io
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.axes
import matplotlib.axis
import matplotlib.figure
import matplotlib.text
import matplotlib.ticker
import matplotlib.transforms
from PIL import Image, ImageCms

ROOT = Path(__file__).resolve().parents[3]
FIGURES_DIR = ROOT / "results" / "UNFROZEN" / "popgen" / "gbe_figures_v2"
SITE_IDS_REL = "results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv"
CORE_NWK_REL = (
    "results/UNFROZEN/popgen/break_motif_origin/site_history/analysis9/core.nwk"
)
LINEAGE_TSV_REL = "results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv"

# GBE (Genome Biology and Evolution) figure dimensions in inches
SINGLE_COL_IN: float = 88.0 / 25.4
DOUBLE_COL_IN: float = 180.0 / 25.4
MAX_HEIGHT_IN: float = 230.0 / 25.4
MIN_TEXT_PT: float = 6.0

# Raised/lowered glyphs print smaller than their nominal size: matplotlib mathtext scales
# super/subscripts by 0.7 (its SHRINK_FACTOR), and Unicode super/subscript digits are drawn at a
# similar fraction of the font size. Text containing either must clear MIN_TEXT_PT at that scale.
SCRIPT_SCALE: float = 0.7
_SCRIPT_TEXT_RE = re.compile(r"\$[^$]*[\^_][^$]*\$|[\u00B2\u00B3\u00B9\u2070-\u209F]")

# GBE wants colour art in CMYK for revision uploads; the TIFF is converted from sRGB with this profile.
CMYK_ICC_PROFILE = Path("/System/Library/ColorSync/Profiles/Generic CMYK Profile.icc")

# Colorblind-conscious palette for all 14 CEW1 CBM families (FAM01-FAM14)
FAMILY_PALETTE: dict[str, str] = {
    "FAM01": "#332288",
    "FAM02": "#E69F00",
    "FAM03": "#D55E00",
    "FAM04": "#44AA99",
    "FAM05": "#882255",
    "FAM06": "#009E73",
    "FAM07": "#6699CC",
    "FAM08": "#999933",
    "FAM09": "#AA4499",
    "FAM10": "#0072B2",
    "FAM11": "#88CCEE",
    "FAM12": "#CC79A7",
    "FAM13": "#117733",
    "FAM14": "#64748B",
}

# Fixed lineage colors matching isolate_lineage.tsv
LINEAGE_PALETTE: dict[str, str] = {
    "NML": "#0072B2",
    "SML": "#009E73",
    "LL": "#D55E00",
    "outgroup": "#475569",
    "unassigned": "#94A3B8",
}

# Eliminated vs retained DNA fills
ELIMINATED_SHADE: str = "#E2E8F0"
RETAINED_FILL: str = "#FFFFFF"

# Fig 3A germline site-state palette (unscored visibly empty, never dark/"absent")
STATE_PALETTE: dict[str, str] = {
    "cew1": "#0F766E",
    "variant_ge28": "#56B4E9",
    "variant_lt28": "#F59E0B",
    "deleted": "#BE123C",
    "unresolved": "#CBD5E1",
    "unscored": "#FFFFFF",
}

UNKNOWN_EDGE_COLOR: str = "#94A3B8"

STATE_LABELS: dict[str, str] = {
    "cew1": "CEW1 allele",
    "variant_ge28": "Variant (>= 28.06)",
    "variant_lt28": "Variant (< 28.06)",
    "deleted": "Deleted",
    "unresolved": "Unresolved",
    "unscored": "Unscored",
}

CHROM_ENDS: tuple[str, ...] = (
    "I-L",
    "I-R",
    "II-L",
    "II-R",
    "III-L",
    "III-R",
    "IV-L",
    "IV-R",
    "V-L",
    "V-R",
    "X-L",
    "X-R",
)

# Fixed chromosome-end origin colors reused across Fig 3B and Fig 4B-C
END_ORIGIN_PALETTE: dict[str, str] = {
    "I-L": "#1B9E77",
    "I-R": "#66C2A5",
    "II-L": "#D95F02",
    "II-R": "#FC8D62",
    "III-L": "#7570B3",
    "III-R": "#8DA0CB",
    "IV-L": "#E7298A",
    "IV-R": "#E78AC3",
    "V-L": "#66A61E",
    "V-R": "#A6D854",
    "X-L": "#E6AB02",
    "X-R": "#FFD92F",
}

_FORBIDDEN_SITE_ID_RE = re.compile(
    r"^(?:common_\d+|chr.+_ref|g[1-5])$", re.IGNORECASE
)
_ABBREV_RE = re.compile(
    r"\b(?:O|A|L|C|Fig|Figs|vs|sp|spp|cf|ca|approx|e\.g|i\.e)\.",
    re.IGNORECASE,
)


@dataclass(frozen=True)
class CoreTreeData:
    """JU75-rooted core SNP tree order and isolate lineage metadata."""

    newick: str
    tip_order: list[str]
    lineages: dict[str, str]
    test_roles: dict[str, str]


def apply_gbe_style() -> None:
    """Apply Genome Biology and Evolution (GBE) matplotlib rcParams."""
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.5,
            "axes.titlesize": 8.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 7.5,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 7.0,
            "ytick.labelsize": 7.0,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "legend.fontsize": 7.0,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 300,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def family_color(family: str) -> str:
    """Return the fixed color for a CEW1 CBM family (FAM01-FAM14)."""
    if family not in FAMILY_PALETTE:
        raise KeyError(f"Unknown CBM family {family!r}; expected FAM01-FAM14")
    return FAMILY_PALETTE[family]


def lineage_color(lineage: str) -> str:
    """Return the fixed color for an isolate lineage (NML, SML, LL, outgroup, unassigned)."""
    if lineage in LINEAGE_PALETTE:
        return LINEAGE_PALETTE[lineage]
    if lineage == "none":
        return LINEAGE_PALETTE["outgroup"]
    return LINEAGE_PALETTE["unassigned"]


def _resolve_output_stem(out_stem: str | Path) -> Path:
    stem_path = Path(out_stem)
    if stem_path.suffix.lower() in {".pdf", ".png"}:
        stem_path = stem_path.with_suffix("")
    if stem_path.is_absolute():
        return stem_path
    if stem_path.parent == Path("."):
        return FIGURES_DIR / stem_path
    return ROOT / stem_path


def _validate_figure_for_gbe(fig: mpl.figure.Figure, pad_inches: float) -> None:
    """Reject text printing below MIN_TEXT_PT and tight-bbox sizes beyond the GBE type area."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    small_texts: list[tuple[str, float]] = []
    for txt in fig.findobj(mpl.text.Text):
        if not txt.get_visible():
            continue
        content = txt.get_text().strip()
        if not content:
            continue
        ax = txt.axes
        if ax is not None and not ax.get_visible():
            continue
        size_pt = float(txt.get_fontsize())
        if _SCRIPT_TEXT_RE.search(content):
            size_pt *= SCRIPT_SCALE
        if size_pt < MIN_TEXT_PT - 1e-6:
            small_texts.append((content.replace("\n", " ")[:40], size_pt))

    if small_texts:
        sample = ", ".join(f"{label!r} ({pt:.2f} pt)" for label, pt in small_texts[:6])
        raise ValueError(
            f"Figure contains {len(small_texts)} visible text label(s) below {MIN_TEXT_PT:.1f} pt: {sample}"
        )

    tight_bbox = fig.get_tightbbox(renderer)
    saved_w = float(tight_bbox.width) + 2.0 * pad_inches
    saved_h = float(tight_bbox.height) + 2.0 * pad_inches
    if saved_w > DOUBLE_COL_IN + 1e-4 or saved_h > MAX_HEIGHT_IN + 1e-4:
        raise ValueError(
            f"Tight-bbox saved size {saved_w * 25.4:.1f} x {saved_h * 25.4:.1f} mm exceeds GBE max "
            f"{DOUBLE_COL_IN * 25.4:.1f} x {MAX_HEIGHT_IN * 25.4:.1f} mm"
        )


def _write_cmyk_tiff(png_path: Path, tif_path: Path, dpi: int) -> None:
    """Convert the sRGB PNG render to an LZW-compressed CMYK TIFF with the profile embedded."""
    cmyk_profile = ImageCms.getOpenProfile(str(CMYK_ICC_PROFILE))
    with Image.open(png_path) as rgba:
        rgb = Image.new("RGB", rgba.size, "white")
        rgb.paste(rgba, mask=rgba.getchannel("A"))
    cmyk = ImageCms.profileToProfile(
        rgb,
        ImageCms.createProfile("sRGB"),
        cmyk_profile,
        renderingIntent=ImageCms.Intent.RELATIVE_COLORIMETRIC,
        outputMode="CMYK",
    )
    cmyk.save(tif_path, compression="tiff_lzw", dpi=(dpi, dpi), icc_profile=cmyk_profile.tobytes())


def save_figure(
    fig: mpl.figure.Figure,
    out_stem: str | Path,
    dpi: int = 300,
) -> tuple[Path, Path, Path]:
    """Validate GBE typography/size; save PDF (fonttype 42), PNG (manuscript build) and CMYK TIFF (revision upload)."""
    pad_inches = 0.05
    _validate_figure_for_gbe(fig, pad_inches=pad_inches)
    stem = _resolve_output_stem(out_stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    pdf_path = stem.with_suffix(".pdf")
    png_path = stem.with_suffix(".png")
    tif_path = stem.with_suffix(".tif")
    fig.savefig(pdf_path, dpi=dpi, bbox_inches="tight", pad_inches=pad_inches)
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", pad_inches=pad_inches)
    _write_cmyk_tiff(png_path, tif_path, dpi)
    return pdf_path, png_path, tif_path


def log10_exponent_axis(axis: mpl.axis.Axis) -> None:
    """Label a log-scaled axis with plain base-10 exponents so no tick text is set as a superscript."""
    axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _pos: f"{round(math.log10(v))}"))
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def read_repo_text(rel_path: str | Path) -> str:
    """Read a file given relative to the repository root (or an absolute path)."""
    rel = Path(rel_path)
    return (rel if rel.is_absolute() else ROOT / rel).read_text(encoding="utf-8")


def open_repo_file(rel_path: str | Path) -> io.StringIO:
    """Return a text stream for a file given relative to the repository root."""
    return io.StringIO(read_repo_text(rel_path))


def load_site_ids(path: str | Path | None = None) -> list[dict[str, Any]]:
    """Load canonical 25 CEW1 break sites from site_ids.tsv."""
    stream = (
        open_repo_file(SITE_IDS_REL)
        if path is None
        else Path(path).open("r", encoding="utf-8", newline="")
    )
    rows: list[dict[str, Any]] = []
    with stream as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for raw in reader:
            site_id = raw["site_id"].strip()
            if not site_id or _FORBIDDEN_SITE_ID_RE.match(site_id):
                raise ValueError(f"Non-canonical site_id encountered: {site_id!r}")
            family = raw["family"].strip()
            rows.append(
                {
                    "site_id": site_id,
                    "end": raw["end"].strip(),
                    "ordinal": int(raw["ordinal"]),
                    "contig": raw["contig"].strip(),
                    "pos_nxOscTipu1.2": int(raw["pos_nxOscTipu1.2"]),
                    "canonical": raw["canonical"].strip() == "True",
                    "endseq_alternative": raw["endseq_alternative"].strip() == "True",
                    "s6_label": raw["s6_label"].strip(),
                    "family": family,
                    "copies_in_25": int(raw["copies_in_25"]),
                    "fimo_score_1.2": float(raw["fimo_score_1.2"]),
                    "fimo_rank_1.2": int(raw["fimo_rank_1.2"]),
                }
            )
    return rows


def _extract_newick_tips(newick: str) -> list[str]:
    """Extract leaf tip names from a Newick string in left-to-right order."""
    s = newick.strip().rstrip(";")
    tips: list[str] = []
    i = 0
    n = len(s)
    expect_label = True
    while i < n:
        ch = s[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "(":
            expect_label = True
            i += 1
        elif ch == ",":
            expect_label = True
            i += 1
        elif ch == ")":
            expect_label = False
            i += 1
            while i < n and s[i] not in ",);":
                i += 1
        elif ch == ":":
            expect_label = False
            i += 1
            while i < n and s[i] not in ",);":
                i += 1
        else:
            start = i
            while i < n and s[i] not in ",():;":
                i += 1
            label = s[start:i].strip().strip("'\"")
            if expect_label and label:
                tips.append(label)
            expect_label = False
    return tips


def load_core_tree_and_order(
    nwk_path: str | Path | None = None,
    lineage_path: str | Path | None = None,
) -> CoreTreeData:
    """Parse JU75-rooted core.nwk and return tip order plus isolate lineage map."""
    newick = (
        read_repo_text(CORE_NWK_REL)
        if nwk_path is None
        else Path(nwk_path).read_text(encoding="utf-8")
    ).strip()
    tip_order = _extract_newick_tips(newick)
    if not tip_order or tip_order[0] != "JU75":
        raise ValueError(
            f"Expected JU75-rooted core.nwk starting with 'JU75', got {tip_order[:3]!r}"
        )

    lineage_stream = (
        open_repo_file(LINEAGE_TSV_REL)
        if lineage_path is None
        else Path(lineage_path).open("r", encoding="utf-8", newline="")
    )
    lineages: dict[str, str] = {}
    test_roles: dict[str, str] = {}
    with lineage_stream as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            iso = row["isolate"].strip()
            raw_lin = row["lineage"].strip()
            role = row["test_role"].strip()
            if raw_lin in ("NML", "SML", "LL"):
                lineages[iso] = raw_lin
            elif raw_lin == "none" and role == "O":
                lineages[iso] = "outgroup"
            else:
                lineages[iso] = "unassigned"
            test_roles[iso] = role

    for tip in tip_order:
        lineages.setdefault(tip, "unassigned")

    return CoreTreeData(
        newick=newick,
        tip_order=tip_order,
        lineages=lineages,
        test_roles=test_roles,
    )


def add_panel_label(
    ax: mpl.axes.Axes,
    label: str,
    *,
    x: float = -0.14,
    y: float = 1.06,
    fontsize: float = 9.5,
    fontweight: str = "bold",
    ha: str = "left",
    va: str = "bottom",
    fig_x: float | None = None,
    fig_y: float | None = None,
    **kwargs: Any,
) -> mpl.text.Text:
    """Add a crisp bold panel letter outside the top-left corner of an axes.

    `fig_x` / `fig_y` place the letter at a figure-fraction x / y (the other coordinate stays
    axes-relative), so letters of axes with different edges line up in one column / row.
    """
    if fig_x is not None:
        x = fig_x
    if fig_y is not None:
        y = fig_y
    transform = mpl.transforms.blended_transform_factory(
        ax.figure.transFigure if fig_x is not None else ax.transAxes,
        ax.figure.transFigure if fig_y is not None else ax.transAxes,
    )
    return ax.text(
        x,
        y,
        label,
        transform=transform,
        fontsize=fontsize,
        fontweight=fontweight,
        ha=ha,
        va=va,
        clip_on=False,
        **kwargs,
    )


def _count_sentences(text: str) -> int:
    cleaned = text.strip()
    if not cleaned:
        return 0
    cleaned = _ABBREV_RE.sub("ABBR", cleaned)
    cleaned = re.sub(r"\d+\.\d+", "NUM", cleaned)
    cleaned = re.sub(r"[IVX]+-[LR]\.\d+", "SITE", cleaned)
    endings = re.findall(r"[.!?]+(?=\s|$)", cleaned)
    return max(1, len(endings))


def write_legend_md(
    out_path: str | Path,
    title: str,
    legend: str,
    alt_text: str,
) -> Path:
    """Write a GBE-compliant legend markdown file with <=2-sentence Alt text."""
    title_clean = title.strip()
    legend_clean = legend.strip()
    alt_clean = alt_text.strip()
    if not title_clean:
        raise ValueError("title must be non-empty (finding-first title required)")
    if not legend_clean:
        raise ValueError("legend must be non-empty")
    if not alt_clean:
        raise ValueError("alt_text must be non-empty")
    n_sentences = _count_sentences(alt_clean)
    if n_sentences > 2:
        raise ValueError(
            f"alt_text must be at most 2 sentences per GBE style (got {n_sentences})"
        )

    dest = Path(out_path)
    if not dest.is_absolute():
        dest = (FIGURES_DIR / dest) if dest.parent == Path(".") else (ROOT / dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    content = f"# {title_clean}\n\n{legend_clean}\n\n**Alt text:** {alt_clean}\n"
    dest.write_text(content, encoding="utf-8")
    return dest
