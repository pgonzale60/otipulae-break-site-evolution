"""Figure S1: break-site alleles in the isolates and in a published junction catalogue.

A: 33-bp position-weight matrix scores of the 25 CEW1 sites, the isolate site alleles that differ
   from CEW1 (by the evidence they were read from), and the best non-site locus per isolate.
B: the 399 telomere-junction candidate positions of Dockendorff et al. 2022 (Table S6), rescored
   on nxOscTipu1.2, by relation to the break sites.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.popgen.gbe_figures.style import (  # noqa: E402
    DOUBLE_COL_IN,
    STATE_PALETTE,
    add_panel_label,
    apply_gbe_style,
    save_figure,
    write_legend_md,
)

BASE = ROOT / "results" / "UNFROZEN" / "popgen" / "break_motif_origin"
SITE_SCORES = BASE / "min_substitutions" / "site_scores.tsv"
ISOLATE_ALLELES = BASE / "cbm_isolate_sites" / "isolate_alleles.tsv"
DF5110_ALLELE = BASE / "site_usage_matrix" / "somatic_end" / "ivl_round5" / "df5110_33mer_allele.tsv"
S6_SITES = BASE / "s6_reanalysis" / "s6_sites.tsv"

# Best locus that is not a copy of a site (>5 substitutions from every CEW1 site), per isolate:
# cbm_isolate_sites/REPORT.md §5 table.
BEST_NONSITE = {
    "DF5111": 12.97, "DF5123": 12.97, "DF5062": 12.67, "CEZ-010": 12.97, "CEZ-047": 12.97,
    "CEZ-061": 15.32, "CEZ-077": 17.80, "CEZ-083": 20.36, "CEZ-107": 20.36, "CEZ-119": 13.71,
    "CEZ-138": 12.97, "CEZ-144": 12.97, "CEZ-156": 12.97, "CEZ-166": 12.97, "CEZ-224": 12.97,
    "CEZ-253": 13.71, "CEZ-263": 12.97, "CEZ-274": 19.08, "DF5103": 12.97, "DF5110": 15.27,
}

DETECTION = 24.21
WEAKEST = 28.06
LINE_DETECTION = {"color": "#D97706", "linestyle": "-.", "linewidth": 0.95}
LINE_WEAKEST = {"color": "#BE123C", "linestyle": "--", "linewidth": 0.95}
NONSITE_COLOR = "#475569"
ASM_COLOR = "#1D4ED8"
NEAR_COLOR = "#F59E0B"


def load_isolate_alleles() -> pd.DataFrame:
    """Distinct non-CEW1 site alleles; DF5110's rearranged IV-L.1 allele added from its own table."""
    alleles = pd.read_csv(ISOLATE_ALLELES, sep="\t")
    alleles["evidence"] = np.where(alleles["sources"].str.contains("ilmn"), "ilmn", "asm")
    df5110 = pd.read_csv(DF5110_ALLELE, sep="\t")
    score = float(df5110.loc[df5110["sequence"].str.startswith("DF5110"), "pwm_score"].iloc[0])
    extra = pd.DataFrame([{"site": "IV-L.1", "code": "r", "score": score, "isolates": "DF5110", "evidence": "asm"}])
    return pd.concat([alleles[["site", "code", "score", "isolates", "evidence"]], extra], ignore_index=True)


def strip(ax, y, values, color, *, size=14, marker="o", rng=None):
    jitter = rng.uniform(-0.18, 0.18, len(values))
    ax.scatter(values, y + jitter, s=size, color=color, marker=marker, edgecolors="white", linewidths=0.4, zorder=3)


def threshold_lines(ax):
    ax.axvline(DETECTION, zorder=2, **LINE_DETECTION)
    ax.axvline(WEAKEST, zorder=2, **LINE_WEAKEST)


def build_figure() -> tuple[plt.Figure, dict[str, object]]:
    apply_gbe_style()
    rng = np.random.default_rng(7)
    sites = pd.read_csv(SITE_SCORES, sep="\t")["score_here"].to_numpy()
    alleles = load_isolate_alleles()
    ilmn = alleles[alleles["evidence"] == "ilmn"]
    asm = alleles[alleles["evidence"] == "asm"]
    nonsite = np.array(list(BEST_NONSITE.values()))
    s6 = pd.read_csv(S6_SITES, sep="\t")

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(DOUBLE_COL_IN, 4.9), gridspec_kw={"height_ratios": [1.25, 1], "hspace": 0.55})
    fig.subplots_adjust(left=0.31, right=0.98, top=0.94, bottom=0.11)

    rows_a = [
        (f"CEW1 break sites (n = {len(sites)})", sites, STATE_PALETTE["cew1"]),
        (f"Isolate alleles,\nIllumina spanning pairs (n = {len(ilmn)})", ilmn["score"].to_numpy(), STATE_PALETTE["variant_ge28"]),
        (f"Isolate alleles,\nassemblies or long reads (n = {len(asm)})", asm["score"].to_numpy(), ASM_COLOR),
        (f"Best non-site locus\nper isolate (n = {len(nonsite)})", nonsite, NONSITE_COLOR),
    ]
    for i, (_, vals, color) in enumerate(rows_a):
        strip(ax_a, len(rows_a) - 1 - i, vals, color, rng=rng)
    threshold_lines(ax_a)
    ax_a.set_yticks(range(len(rows_a)))
    ax_a.set_yticklabels([r[0] for r in rows_a][::-1])
    ax_a.set_ylim(-0.6, len(rows_a) - 0.4)
    ax_a.set_xlim(10, 53)
    ax_a.set_xlabel("Position-weight matrix score (bits)")
    y_asm = 1
    for (site, iso), (label, dx, dy) in {("IV-L.1", "DF5110"): ("DF5110 IV-L.1, rearranged", -4.0, 0.5),
                                          ("X-R.1", "CEZ-119"): ("CEZ-119 X-R.1, single read, unresolved", -4.0, -0.5)}.items():
        val = float(asm.loc[(asm["site"] == site) & (asm["isolates"] == iso), "score"].iloc[0])
        ax_a.annotate(f"{label} {val:.2f}", (val, y_asm), xytext=(DETECTION - 0.6, y_asm + dy), fontsize=6.3,
                      ha="right", va="center", arrowprops={"arrowstyle": "-", "lw": 0.5, "color": "#334155"})
    low_ilmn = float(ilmn["score"].min())
    ax_a.annotate(f"DF5062 FAM10 16G>A {low_ilmn:.2f}", (low_ilmn, 2), xytext=(DETECTION - 0.6, 2.5), fontsize=6.3,
                  ha="right", va="center", arrowprops={"arrowstyle": "-", "lw": 0.5, "color": "#334155"})
    ax_a.text(DETECTION, len(rows_a) - 0.45, "detection threshold 24.21", fontsize=6.3, ha="right", va="bottom", color=LINE_DETECTION["color"])
    ax_a.text(WEAKEST, len(rows_a) - 0.45, " weakest CEW1 site 28.06", fontsize=6.3, ha="left", va="bottom", color=LINE_WEAKEST["color"])
    add_panel_label(ax_a, "A", x=-0.42)

    groups = [("site", "At a break site", STATE_PALETTE["cew1"]), ("near_site", "Within 500 bp\nof a site", NEAR_COLOR), ("off", "Elsewhere", NONSITE_COLOR)]
    counts = {}
    for i, (rel, name, color) in enumerate(groups):
        vals = s6.loc[s6["site_relation"] == rel, "score_flank"].to_numpy()
        counts[rel] = len(vals)
        strip(ax_b, len(groups) - 1 - i, vals, color, size=9, rng=rng)
    threshold_lines(ax_b)
    ax_b.set_yticks(range(len(groups)))
    ax_b.set_yticklabels([f"{name} (n = {counts[rel]})" for rel, name, _ in groups][::-1])
    ax_b.set_ylim(-0.6, len(groups) - 0.4)
    ax_b.set_xlabel("Position-weight matrix score (bits), best 33-bp window at the catalogued position")
    add_panel_label(ax_b, "B", x=-0.42)

    off_max = float(s6.loc[s6["site_relation"] == "off", "score_flank"].max())
    stats = {"sites": (float(sites.min()), float(sites.max())), "ilmn_min": low_ilmn, "n_ilmn": len(ilmn), "n_asm": len(asm),
             "nonsite_max": float(nonsite.max()), "s6": counts, "s6_off_max": off_max}
    return fig, stats


def main() -> None:
    fig, stats = build_figure()
    assert stats["sites"] == (WEAKEST, 50.23) and stats["ilmn_min"] == 26.79 and stats["nonsite_max"] == 20.36, stats
    assert stats["s6"] == {"site": 25, "near_site": 24, "off": 350} and stats["s6_off_max"] == -1.5, stats
    pdf_path, png_path, _tif_path = save_figure(fig, "figS1_isolate_alleles")
    plt.close(fig)
    legend_path = write_legend_md(
        "figS1_isolate_alleles.legend.md",
        title="Break-site alleles in the isolates and in a published junction catalogue score apart from other loci",
        legend=(
            "**A.** Scores of the 33-bp position-weight matrix (bits) for the 25 CEW1 break sites (28.06–50.23), "
            "the site alleles of the 20 CEZ and DF isolates that differ from CEW1, and the best-scoring locus in each "
            "isolate that is not a copy of a site (at most 20.36, in CEZ-083 and CEZ-107). Alleles read from Illumina "
            f"spanning pairs (n = {stats['n_ilmn']}) score at least 26.79, the DF5062 FAM10 allele 16G>A, carried at "
            f"V-L.2 and V-L.4. Of the alleles read from assemblies or long reads (n = {stats['n_asm']}), two score lower: "
            "the rearranged DF5110 IV-L.1 allele (24.21) and the CEZ-119 X-R.1 allele (21.83), which rests on a single "
            "long read and is treated as unresolved. "
            "Dash-dot line, detection threshold (24.21); dashed line, weakest CEW1 site (28.06).\n\n"
            "**B.** The 399 candidate positions catalogued from telomere-junction reads in wild isolates "
            "(Dockendorff et al. 2022, their Table S6), rescored on nxOscTipu1.2: 25 coincide with break sites, "
            "24 lie within 500 bp of one, and none of the other 350 reaches the weakest CEW1 site (maximum −1.50). "
            "Lines as in A."
        ),
        alt_text=(
            "Two strip plots of position-weight matrix scores. Break sites and their isolate alleles score above "
            "21.83 bits and mostly above 26.79, whereas the best non-site locus in any isolate scores at most 20.36 bits "
            "and the 350 catalogued positions away from break sites at most −1.50 bits."
        ),
    )
    print(f"Wrote {pdf_path}, {png_path}, {legend_path} | stats={stats}")


if __name__ == "__main__":
    main()
