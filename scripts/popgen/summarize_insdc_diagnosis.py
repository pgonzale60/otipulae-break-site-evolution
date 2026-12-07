#!/usr/bin/env python3
"""Aggregate, verify, and visualize the 21-assembly O. tipulae INSDC end diagnosis."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from diagnose_insdc_ends import ALL_ENDS, CHROMS, SIDES, load_targets

CLASSES = [
    "GRS_COMPLETE_IN_ASM",
    "GRS_PARTIAL_IN_ASM",
    "SOMATIC_TELO_IN_ASM",
    "SOMATIC_BREAK_NO_TELO",
    "TRUNCATED_BEFORE_BREAK",
    "INTERNAL_TELO_ARTIFACT",
    "RDNA_OR_REPEAT_COMPLEX",
    "UNASSIGNED_OR_BROKEN",
]

CLASS_SHORT = {
    "GRS_COMPLETE_IN_ASM": "GRS_COMP",
    "GRS_PARTIAL_IN_ASM": "GRS_PART",
    "SOMATIC_TELO_IN_ASM": "SOM_TEL",
    "SOMATIC_BREAK_NO_TELO": "BRK_NOTEL",
    "TRUNCATED_BEFORE_BREAK": "TRUNC",
    "INTERNAL_TELO_ARTIFACT": "INT_TEL",
    "RDNA_OR_REPEAT_COMPLEX": "RDNA_REP",
    "UNASSIGNED_OR_BROKEN": "BROKEN",
}

CLASS_COLORS = {
    "GRS_COMPLETE_IN_ASM": "#10b981",     # emerald
    "GRS_PARTIAL_IN_ASM": "#34d399",      # light green
    "SOMATIC_TELO_IN_ASM": "#3b82f6",     # blue
    "SOMATIC_BREAK_NO_TELO": "#f59e0b",   # amber
    "TRUNCATED_BEFORE_BREAK": "#94a3b8",  # slate
    "INTERNAL_TELO_ARTIFACT": "#ef4444",  # red
    "RDNA_OR_REPEAT_COMPLEX": "#a855f7",  # purple
    "UNASSIGNED_OR_BROKEN": "#475569",    # dark slate
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with open(path, "wt", encoding="utf-8") as fh:
        fh.write("\t".join(fieldnames) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(k, "")) for k in fieldnames) + "\n")


def choose_prototype_isolates(isolate_rows: list[dict[str, Any]], max_n: int = 4) -> list[str]:
    """Select diverse INSDC prototypes covering distinct assembly regimes."""
    insdc = [r for r in isolate_rows if r["isolate_id"] != "CEW1"]
    if not insdc:
        return []

    chosen: list[str] = []
    # 1. Isolate with highest count of assembled GRS (complete + partial)
    best_grs = max(insdc, key=lambda r: (r["GRS_COMPLETE_IN_ASM"] + r["GRS_PARTIAL_IN_ASM"], r["genome_median_ont_depth"]))
    chosen.append(best_grs["isolate_id"])

    # 2. Isolate dominated by SOMATIC_TELO_IN_ASM with high ONT depth and DF5062 tie-breaker if similar
    somatic_telo_cands = sorted(
        insdc,
        key=lambda r: (r["SOMATIC_TELO_IN_ASM"], 1 if r["isolate_id"] == "DF5062" else 0, r["genome_median_ont_depth"]),
        reverse=True,
    )
    for c in somatic_telo_cands:
        if c["isolate_id"] not in chosen:
            chosen.append(c["isolate_id"])
            break

    # 3. Isolate with most SOMATIC_BREAK_NO_TELO / TRUNCATED_BEFORE_BREAK
    trunc_cands = sorted(
        insdc,
        key=lambda r: (r["SOMATIC_BREAK_NO_TELO"] + r["TRUNCATED_BEFORE_BREAK"], r["genome_median_ont_depth"]),
        reverse=True,
    )
    for c in trunc_cands:
        if c["isolate_id"] not in chosen:
            chosen.append(c["isolate_id"])
            break

    # 4. Isolate with INTERNAL_TELO_ARTIFACT or detached GRS contigs (or CEZ-224 as reference benchmark)
    art_cands = sorted(
        insdc,
        key=lambda r: (
            r["INTERNAL_TELO_ARTIFACT"],
            r["n_detached_grs_contigs"],
            1 if r["isolate_id"] == "CEZ-224" else 0,
            r["genome_median_ont_depth"],
        ),
        reverse=True,
    )
    for c in art_cands:
        if c["isolate_id"] not in chosen and len(chosen) < max_n:
            chosen.append(c["isolate_id"])
            break

    return ["CEW1"] + chosen[:max_n]


def plot_matrix_heatmap(
    cohort_rows: list[dict[str, str]],
    isolate_order: list[str],
    out_png: Path,
) -> None:
    by_iso_end = {(r["isolate_id"], r["end_label"]): r for r in cohort_rows}
    n_rows = len(isolate_order)
    n_cols = len(ALL_ENDS)

    cls_to_idx = {c: i for i, c in enumerate(CLASSES)}
    grid = np.zeros((n_rows, n_cols), dtype=int)
    for r_i, iso in enumerate(isolate_order):
        for c_i, end_lbl in enumerate(ALL_ENDS):
            row = by_iso_end[(iso, end_lbl)]
            grid[r_i, c_i] = cls_to_idx.get(row["diagnosis_class"], len(CLASSES) - 1)

    cmap = matplotlib.colors.ListedColormap([CLASS_COLORS[c] for c in CLASSES])
    fig, ax = plt.subplots(figsize=(16, max(8.5, 0.45 * n_rows + 2.5)), dpi=200, facecolor="white")
    ax.imshow(grid, cmap=cmap, vmin=0, vmax=len(CLASSES) - 1, aspect="auto")

    for r_i, iso in enumerate(isolate_order):
        for c_i, end_lbl in enumerate(ALL_ENDS):
            row = by_iso_end[(iso, end_lbl)]
            cls = row["diagnosis_class"]
            short = CLASS_SHORT.get(cls, cls)
            brk = int(row["break_d"])
            tlen = int(row["terminal_telo_len_bp"])
            g_nt = int(row["germ_nontelo_ont_clips_at_telo_or_tip"])
            g_dt = int(row["germ_nontelo_with_distal_telo"])
            lines = [short]
            sub = row.get("internal_telo_subtype", "-")
            if cls == "INTERNAL_TELO_ARTIFACT" and sub != "-":
                sub_short = {
                    "PALINDROMIC_FOLDBACK": "FB",
                    "LARGE_INTERNAL_TELO": "LG",
                    "BREAK_OR_PILEUP_INTERNAL_TELO": "BK",
                }.get(sub, sub[:4])
                lines[0] = f"{short}:{sub_short}"
            if brk > 0:
                lines.append(f"b={brk / 1000:.1f}k")
            elif tlen > 0:
                lines.append(f"T={tlen / 1000:.1f}k")
            if g_nt > 0:
                lines.append(f"g={g_nt}({g_dt})")
            txt_color = "#ffffff" if cls in ("UNASSIGNED_OR_BROKEN", "INTERNAL_TELO_ARTIFACT", "RDNA_OR_REPEAT_COMPLEX", "SOMATIC_TELO_IN_ASM") else "#0f172a"
            ax.text(
                c_i,
                r_i,
                "\n".join(lines),
                ha="center",
                va="center",
                fontsize=6.2,
                fontweight="bold" if cls in ("GRS_COMPLETE_IN_ASM", "INTERNAL_TELO_ARTIFACT") else "normal",
                color=txt_color,
            )

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(ALL_ENDS, fontsize=9, fontweight="bold")
    ax.xaxis.tick_top()

    y_labels = []
    for iso in isolate_order:
        sample_row = by_iso_end[(iso, ALL_ENDS[0])]
        ont_d = float(sample_row["genome_median_ont_depth"])
        ill_d = float(sample_row["genome_median_ill_depth"])
        ill_s = f"{ill_d:.0f}x" if ill_d > 0 else "no-Ill"
        tag = f"{iso} (CTRL)" if iso == "CEW1" else iso
        y_labels.append(f"{tag}  [{ont_d:.0f}x / {ill_s}]")
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(y_labels, fontsize=8.5, fontweight="bold")

    # Grid lines and separator below CEW1 control
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color="#ffffff", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False, top=False)
    if isolate_order and isolate_order[0] == "CEW1":
        ax.axhline(0.5, color="#0f172a", linewidth=2.5)

    handles = [mpatches.Patch(facecolor=CLASS_COLORS[c], edgecolor="#334155", label=f"{CLASS_SHORT[c]}: {c}") for c in CLASSES]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.01),
        ncol=4,
        fontsize=7.6,
        frameon=True,
        facecolor="#f8fafc",
    )
    fig.suptitle(
        "Oscheius tipulae Original INSDC Assemblies vs CEW1 Control: 12-End Diagnosis Matrix",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.955,
        "Cell annotations: Class | b=break distance from tip (kb) or T=assembled terminal telomere (kb) | g=germline NON_TELO ONT clips (with distal telomere)",
        ha="center",
        fontsize=8.2,
        color="#475569",
    )
    fig.tight_layout(rect=[0.01, 0.08, 0.99, 0.94])
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_isolate_end_profiles(
    isolate_id: str,
    profile_json_gz: Path,
    diag_rows: list[dict[str, str]],
    out_png: Path,
) -> None:
    with gzip.open(profile_json_gz, "rt", encoding="utf-8") as fh:
        payload = json.load(fh)
    by_end = {r["end_label"]: r for r in diag_rows}

    fig = plt.figure(figsize=(17, 20), dpi=180, facecolor="white")
    outer = gridspec.GridSpec(
        6, 2, figure=fig, hspace=0.45, wspace=0.14,
        top=0.91, bottom=0.05, left=0.06, right=0.97,
    )

    for r_idx, chrom in enumerate(CHROMS):
        for c_idx, side in enumerate(SIDES):
            end_lbl = f"{chrom}-{side}"
            prof = payload["ends"].get(end_lbl, {})
            row = by_end[end_lbl]
            cls = row["diagnosis_class"]

            inner = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[r_idx, c_idx], hspace=0.08)
            ax_ont = fig.add_subplot(inner[0])
            ax_ill = fig.add_subplot(inner[1], sharex=ax_ont)

            ont_bins = prof.get("ont_rel_bins", [])
            ill_bins = prof.get("ill_rel_bins", [])
            bin_bp = int(prof.get("bin_bp", 250))
            w_bp = int(prof.get("W", len(ont_bins) * bin_bp))
            brk_d = int(prof.get("break_d", -1))
            t_end_d = int(prof.get("terminal_telo_end_d", 0))
            zoom_kb = min(w_bp / 1000.0, max(60.0, (brk_d / 1000.0 + 20.0) if brk_d > 0 else 60.0, t_end_d / 1000.0 + 25.0))
            n_show = min(len(ont_bins), int(zoom_kb * 1000 // bin_bp) + 1)

            for f_idx, (ax, bins, peaks_t, peaks_nt, color, label) in enumerate([
                (ax_ont, ont_bins, prof.get("ont_telo_peaks", []), prof.get("ont_nontelo_peaks", []), "#1d4ed8", "ONT rel"),
                (ax_ill, ill_bins, prof.get("ill_telo_peaks", []), prof.get("ill_nontelo_peaks", []), "#dc2626", "Ill rel"),
            ]):
                if bins and n_show > 0:
                    xs = np.arange(n_show) * (bin_bp / 1000.0)
                    ys = np.array(bins[:n_show], dtype=float)
                    ax.plot(xs, ys, color=color, lw=1.1, zorder=4)
                    ax.fill_between(xs, ys, 0, color=color, alpha=0.16, zorder=3)
                    ymax = max(1.6, min(float(np.percentile(ys, 98)) * 1.35 if len(ys) else 1.6, float(np.max(ys)) * 1.15))
                else:
                    ymax = 1.6
                    ax.text(zoom_kb * 0.5, 0.8, "No data", ha="center", va="center", fontsize=8, color="#64748b")

                ax.axhline(1.0, color="#94a3b8", ls="--", lw=0.7, zorder=1)
                ax.axhline(0.25, color="#cbd5e1", ls=":", lw=0.7, zorder=1)

                # Shade assembled telomere tracts
                for t in prof.get("tracts_d", []):
                    t0, t1 = t["d_start"] / 1000.0, t["d_end"] / 1000.0
                    if t0 <= zoom_kb:
                        c_shade = "#f59e0b" if t["d_start"] <= 500 else "#ef4444"
                        ax.axvspan(t0, min(t1, zoom_kb), color=c_shade, alpha=0.45, zorder=2)

                # Break line
                if brk_d > 0 and brk_d / 1000.0 <= zoom_kb:
                    ax.axvline(brk_d / 1000.0, color="#059669", ls="-.", lw=1.5, zorder=5)

                # Telomeric clip peaks
                for pk in peaks_t[:3]:
                    pk_kb = pk["peak_d"] / 1000.0
                    if pk_kb <= zoom_kb and pk["n_reads"] >= 2:
                        ax.axvline(pk_kb, color="#1e3a8a" if f_idx == 0 else "#991b1b", ls=":", lw=1.2, zorder=5)

                # Non-telomeric germline clip peaks (ONT or Illumina)
                for pk in peaks_nt[:2]:
                    pk_kb = pk["peak_d"] / 1000.0
                    if pk_kb <= zoom_kb and pk["n_reads"] >= 2:
                        ax.scatter([pk_kb], [ymax * 0.88], marker="^", s=34, color="#7c3aed", zorder=6)

                ax.set_ylim(0, ymax)
                ax.set_ylabel(label, fontsize=7.5, fontweight="bold", color=color)
                ax.tick_params(axis="both", labelsize=7.2)
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)

                if f_idx == 0:
                    plt.setp(ax.get_xticklabels(), visible=False)
                    g_nt = int(row["germ_nontelo_ont_clips_at_telo_or_tip"])
                    g_dt = int(row["germ_nontelo_with_distal_telo"])
                    title_txt = (
                        f"{end_lbl} | {cls} | T={t_end_d}bp | brk={brk_d if brk_d > 0 else '-'} | "
                        f"g_nt={g_nt}(tel:{g_dt})"
                    )
                    ax.set_title(title_txt, fontsize=8.3, fontweight="bold", loc="left", pad=3, color="#0f172a")

            if side == "L":
                ax_ont.set_xlim(0, zoom_kb)
                if r_idx == len(CHROMS) - 1:
                    ax_ill.set_xlabel("Distance inward from L contig tip (kb)", fontsize=9, fontweight="bold")
            else:
                ax_ont.set_xlim(zoom_kb, 0)
                if r_idx == len(CHROMS) - 1:
                    ax_ill.set_xlabel("Distance inward from R contig tip (kb) [tip at right]", fontsize=9, fontweight="bold")

    ont_med = payload.get("genome_median_ont_depth", 0.0)
    ill_med = payload.get("genome_median_ill_depth", 0.0)
    fig.suptitle(
        f"{isolate_id} ({payload.get('assembly_id')}): Tip-Distance Coverage, Assembled Telomeres & Clip Signatures",
        fontsize=13,
        fontweight="bold",
        y=0.975,
    )
    fig.text(
        0.5,
        0.952,
        f"Somatic baseline median depth: ONT = {ont_med:.1f}x | Illumina = {ill_med:.1f}x (relative to core = 1.0)",
        ha="center",
        fontsize=9.5,
        color="#475569",
    )
    handles = [
        mpatches.Patch(facecolor="#f59e0b", alpha=0.55, label="Terminal assembled telomere"),
        mpatches.Patch(facecolor="#ef4444", alpha=0.55, label="Internal assembled telomere"),
        plt.Line2D([0], [0], color="#059669", ls="-.", lw=1.6, label="Detected somatic break / drop"),
        plt.Line2D([0], [0], color="#1e3a8a", ls=":", lw=1.4, label="TELO_CLIP peak (soma)"),
        plt.Line2D([0], [0], color="#7c3aed", marker="^", ls="None", markersize=6, label="NON_TELO_CLIP peak (germline)"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.942), ncol=5, fontsize=8.0, frameon=True)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)


def summarize_diagnosis(
    raw_dir: Path,
    out_dir: Path,
    registry_path: Path,
    strict: bool = True,
    plot_isolates: Optional[list[str]] = None,
) -> dict[str, Any]:
    targets = load_targets(registry_path)
    out_dir.mkdir(parents=True, exist_ok=True)

    missing_prov: list[str] = []
    cohort_rows: list[dict[str, str]] = []
    telo_rows: list[dict[str, str]] = []
    contig_rows: list[dict[str, str]] = []
    detached_rows: list[dict[str, str]] = []

    for t in targets:
        sidecar = raw_dir / f"{t.assembly_id}.end_diagnosis.provenance.tsv"
        if not sidecar.is_file() or sidecar.stat().st_size == 0:
            missing_prov.append(t.assembly_id)
            if strict:
                continue
        end_tsv = raw_dir / f"{t.assembly_id}.end_diagnosis.tsv"
        telo_tsv = raw_dir / f"{t.assembly_id}.telomere_tracts.tsv"
        ctg_tsv = raw_dir / f"{t.assembly_id}.contigs_audit.tsv"
        if not end_tsv.is_file():
            if strict:
                raise FileNotFoundError(f"Missing end_diagnosis.tsv for {t.assembly_id}: {end_tsv}")
            continue
        cohort_rows.extend(read_tsv(end_tsv))
        if telo_tsv.is_file():
            for tr in read_tsv(telo_tsv):
                if tr["position_class"] != "DEEP_INTERNAL":
                    telo_rows.append(tr)
        if ctg_tsv.is_file():
            for cr in read_tsv(ctg_tsv):
                contig_rows.append(cr)
                if cr["candidate_detached_grs"] == "True":
                    detached_rows.append(cr)

    if strict and missing_prov:
        raise FileNotFoundError(f"Missing provenance sidecars for: {', '.join(missing_prov)}")

    if not cohort_rows:
        raise RuntimeError("No end_diagnosis.tsv rows found")

    # Write cohort_end_diagnosis.tsv
    write_tsv(out_dir / "cohort_end_diagnosis.tsv", cohort_rows, list(cohort_rows[0].keys()))

    # Build isolate_summary.tsv and class_by_end_matrix.tsv
    by_iso: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in cohort_rows:
        by_iso[r["isolate_id"]].append(r)

    det_by_iso: dict[str, list[dict[str, str]]] = defaultdict(list)
    for cr in detached_rows:
        det_by_iso[cr["isolate_id"]].append(cr)

    isolate_order = [t.isolate_id for t in targets if t.isolate_id in by_iso]
    isolate_rows: list[dict[str, Any]] = []
    matrix_rows: list[dict[str, Any]] = []

    for iso in isolate_order:
        erows = by_iso[iso]
        counts = Counter(r["diagnosis_class"] for r in erows)
        det = det_by_iso.get(iso, [])
        row: dict[str, Any] = {
            "isolate_id": iso,
            "assembly_id": erows[0]["assembly_id"],
            "genome_median_ont_depth": float(erows[0]["genome_median_ont_depth"]),
            "genome_median_ill_depth": float(erows[0]["genome_median_ill_depth"]),
        }
        for c in CLASSES:
            row[c] = counts.get(c, 0)
        row["n_with_terminal_telo"] = sum(1 for r in erows if r["has_terminal_telo"] == "True")
        row["n_with_internal_telo"] = sum(1 for r in erows if r["has_any_internal_telo"] == "True")
        row["n_foldback_artifacts"] = sum(1 for r in erows if r.get("internal_telo_subtype") == "PALINDROMIC_FOLDBACK")
        row["n_large_internal_telo"] = sum(1 for r in erows if r.get("internal_telo_subtype") == "LARGE_INTERNAL_TELO")
        row["n_with_germ_nontelo_edge_clips"] = sum(
            1 for r in erows if int(r["germ_nontelo_ont_clips_at_telo_or_tip"]) > 0
        )
        row["n_with_distal_germ_telo_reads"] = sum(
            1 for r in erows if int(r["germ_nontelo_with_distal_telo"]) > 0
        )
        row["n_detached_grs_contigs"] = len(det)
        row["detached_grs_total_bp"] = sum(int(d["length"]) for d in det)
        isolate_rows.append(row)

        m_row: dict[str, Any] = {"isolate_id": iso, "assembly_id": erows[0]["assembly_id"]}
        by_e = {r["end_label"]: r["diagnosis_class"] for r in erows}
        for e in ALL_ENDS:
            m_row[e] = by_e.get(e, "-")
        matrix_rows.append(m_row)

    write_tsv(out_dir / "isolate_summary.tsv", isolate_rows, list(isolate_rows[0].keys()))
    write_tsv(out_dir / "class_by_end_matrix.tsv", matrix_rows, ["isolate_id", "assembly_id"] + ALL_ENDS)

    if telo_rows:
        write_tsv(out_dir / "telomere_tracts_summary.tsv", telo_rows, list(telo_rows[0].keys()))
    else:
        write_tsv(
            out_dir / "telomere_tracts_summary.tsv",
            [],
            ["isolate_id", "assembly_id", "contig", "contig_len", "start", "end", "strand", "tract_len", "matched_bp", "density", "position_class", "dist_left", "dist_right"],
        )

    det_cols = (
        list(contig_rows[0].keys())
        if contig_rows
        else [
            "isolate_id", "assembly_id", "contig", "length", "ont_median_depth", "ont_rel_depth",
            "ill_median_depth", "ill_rel_depth", "n_telomere_tracts", "terminal_left_telo_bp",
            "terminal_right_telo_bp", "internal_telo_count", "best_cew1_chr", "best_cew1_aligned_bp",
            "assigned_ends", "is_assigned_main_core", "candidate_detached_grs",
        ]
    )
    write_tsv(out_dir / "detached_grs_candidates.tsv", detached_rows, det_cols)

    plot_matrix_heatmap(cohort_rows, isolate_order, out_dir / "insdc_end_diagnosis_matrix.png")

    protos = plot_isolates if plot_isolates else choose_prototype_isolates(isolate_rows)
    iso_to_asm = {r["isolate_id"]: r["assembly_id"] for r in isolate_rows}
    plotted: list[str] = []
    for iso in protos:
        if iso not in iso_to_asm:
            continue
        p_json = raw_dir / f"{iso_to_asm[iso]}.end_profiles.json.gz"
        if p_json.is_file():
            out_png = out_dir / f"prototype_end_profiles_{iso}.png"
            plot_isolate_end_profiles(iso, p_json, by_iso[iso], out_png)
            plotted.append(str(out_png))

    return {
        "n_isolates": len(isolate_rows),
        "n_ends": len(cohort_rows),
        "prototypes": protos,
        "plotted": plotted,
        "missing_provenance": missing_prov,
    }


def main(argv: Optional[list[str]] = None) -> None:
    p = argparse.ArgumentParser(description="Summarize O. tipulae INSDC end diagnosis outputs")
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--registry", default="registry/taxa/Oscheius_tipulae.json")
    p.add_argument("--allow-partial", action="store_true")
    p.add_argument("--plot-isolates", nargs="*", default=None)
    args = p.parse_args(argv)

    summary = summarize_diagnosis(
        raw_dir=Path(args.raw_dir),
        out_dir=Path(args.out_dir),
        registry_path=Path(args.registry),
        strict=not args.allow_partial,
        plot_isolates=args.plot_isolates,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
