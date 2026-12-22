"""Run every O. tipulae GBE manuscript v2 figure script with SHA-256 incremental caching."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUTPUT_DIR = ROOT / "results/UNFROZEN/popgen/gbe_figures_v2"
DEFAULT_CACHE_PATH = ROOT / ".figure_cache.json"
STYLE_REL = "scripts/popgen/gbe_figures/style.py"
OUTPUT_SUFFIXES: tuple[str, ...] = (".png", ".pdf", ".tif", ".legend.md")

SCRIPTS: tuple[str, ...] = (
    "fig1_panel.py",
    "fig2_breakage_confined.py",
    "fig3_site_conservation.py",
    "fig4_boundary_movement.py",
    "fig5_copied_sites.py",
    "figS1_isolate_alleles.py",
    "figS2_xl_swap.py",
    "figS3_te_screen.py",
    "figS4_derived_tree.py",
)

FIGURE_INPUTS: dict[str, tuple[str, ...]] = {
    "fig1_panel.py": (
        "results/UNFROZEN/popgen/break_motif_origin/site_history/analysis9/core.nwk",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/non_canonical_somatic_ends.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/somatic_end_calls.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/somatic_end_totals_by_end.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/t6_ont_validation/t6_all21_ends.tsv",
        "results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv",
    ),
    "fig2_breakage_confined.py": (
        "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme",
        "results/UNFROZEN/popgen/break_motif_origin/cbm_permutation/summary.json",
        "results/UNFROZEN/popgen/break_motif_origin/family_heldout/model_comparison.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/endseq_peaks/endseq_nxOscTipu1.2.loci.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/endseq_peaks/endseq_nxOscTipu1.2.peaks.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/endseq_peaks/endseq_nxOscTipu1.2.summary.txt",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig2c_mutant_depth.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/kmin_distribution.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/score_histogram.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/site_scores.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/top_scores.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/pwm_bar/runs/reference_w33/kmin_distribution.tsv",
    ),
    "fig3_site_conservation.py": (
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig3a_cell_states.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_history/analysis9/core.nwk",
        "results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/ivl_round5/df5110_33mer_allele.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/ivl_round5/df5110_ont_healed_junctions.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/ivl_round5/df5110_structure_blocks.tsv",
        "results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv",
    ),
    "fig4_boundary_movement.py": (
        "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/site_events.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig4bc_strip_calls.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_history/analysis9/core.nwk",
        "results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv",
        "results/UNFROZEN/popgen/gbe_grs_review/nxOscTipu1.polished.gff3.gz",
        "results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv",
    ),
    "fig5_copied_sites.py": (
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig5a_fam03_units.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig5a_fam10_copies.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig5b_tandem_units.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/CEZ-274_IV-L_evidence.tsv",
    ),
    "figS1_isolate_alleles.py": (
        "results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/isolate_alleles.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/site_scores.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/s6_reanalysis/s6_sites.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_usage_matrix/somatic_end/ivl_round5/df5110_33mer_allele.tsv",
    ),
    "figS2_xl_swap.py": (
        "results/UNFROZEN/popgen/break_motif_origin/site_relations/fam03/xl2_tip/tips.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_relations/fam03/xl_joint/reads.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_relations/fam03/xl_joint/summary.tsv",
    ),
    "figS3_te_screen.py": (
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6a_te_instances.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/ivl_te_nest/nest_annotation.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/min_substitutions/site_scores.tsv",
    ),
    "figS4_derived_tree.py": (
        "results/UNFROZEN/popgen/break_motif_origin/figure_inputs/handover/fig6b_tree_marks.tsv",
        "results/UNFROZEN/popgen/break_motif_origin/site_history/analysis9/core.nwk",
        "results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv",
    ),
}


def expected_outputs(name: str, out_dir: Path | None = None) -> tuple[Path, ...]:
    """Return the four expected output paths (.png, .pdf, .tif, .legend.md) for a figure script."""
    target_dir = OUTPUT_DIR if out_dir is None else out_dir
    stem = Path(name).stem
    return tuple(target_dir / f"{stem}{suffix}" for suffix in OUTPUT_SUFFIXES)


def compute_fingerprint(
    name: str,
    root: Path | None = None,
    figure_inputs: dict[str, tuple[str, ...]] | None = None,
) -> str:
    """Compute a deterministic SHA-256 fingerprint over the script, style.py, and all traced inputs."""
    repo_root = ROOT if root is None else root
    inputs_map = FIGURE_INPUTS if figure_inputs is None else figure_inputs
    if name not in inputs_map:
        raise KeyError(f"Unknown figure script: {name}")

    rel_paths = [f"scripts/popgen/gbe_figures/{name}", STYLE_REL, *sorted(set(inputs_map[name]))]
    digest = hashlib.sha256()
    for rel in rel_paths:
        path = repo_root / rel
        if not path.is_file():
            raise FileNotFoundError(f"Missing traced input for {name}: {path}")
        digest.update(rel.encode("utf-8"))
        digest.update(b"\0")
        digest.update(str(path.stat().st_size).encode("ascii"))
        digest.update(b"\0")
        with path.open("rb") as handle:
            while chunk := handle.read(1024 * 1024):
                digest.update(chunk)
        digest.update(b"\0")
    return digest.hexdigest()


def load_cache(cache_path: Path) -> dict[str, str]:
    """Load the JSON fingerprint cache, returning an empty mapping if absent or invalid."""
    if not cache_path.is_file():
        return {}
    try:
        data = json.loads(cache_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    if not isinstance(data, dict):
        return {}
    return {str(k): str(v) for k, v in data.items() if isinstance(k, str) and isinstance(v, str)}


def save_cache(cache_path: Path, cache: dict[str, str]) -> None:
    """Persist the JSON fingerprint cache atomically."""
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = cache_path.with_name(f".{cache_path.name}.tmp.{os.getpid()}")
    tmp_path.write_text(json.dumps(cache, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp_path, cache_path)


def _outputs_present(name: str, out_dir: Path) -> bool:
    return all(path.is_file() for path in expected_outputs(name, out_dir=out_dir))


def _resolve_selected_scripts(only: list[str] | None) -> list[str]:
    if not only:
        return list(SCRIPTS)
    selected: list[str] = []
    seen: set[str] = set()
    for item in only:
        candidate = item if item in SCRIPTS else f"{item}.py"
        if candidate not in SCRIPTS:
            raise ValueError(f"Unknown figure script {item!r}; expected one of {', '.join(SCRIPTS)}")
        if candidate not in seen:
            selected.append(candidate)
            seen.add(candidate)
    return selected


def build_figures(
    *,
    force: bool = False,
    only: list[str] | None = None,
    cache_path: Path | None = None,
    root: Path | None = None,
    scripts_dir: Path | None = None,
    out_dir: Path | None = None,
    figure_inputs: dict[str, tuple[str, ...]] | None = None,
) -> tuple[int, int]:
    """Build selected figures incrementally; return (rebuilt_count, cached_count)."""
    resolved_cache = DEFAULT_CACHE_PATH if cache_path is None else cache_path
    resolved_root = ROOT if root is None else root
    resolved_scripts = HERE if scripts_dir is None else scripts_dir
    resolved_out = OUTPUT_DIR if out_dir is None else out_dir

    selected = _resolve_selected_scripts(only)
    cache = load_cache(resolved_cache)

    env = os.environ.copy()
    existing_pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{resolved_root}{os.pathsep}{existing_pp}" if existing_pp else str(resolved_root)

    ran = 0
    skipped = 0
    for name in selected:
        fingerprint = compute_fingerprint(name, root=resolved_root, figure_inputs=figure_inputs)
        if not force and cache.get(name) == fingerprint and _outputs_present(name, resolved_out):
            print(f"[build_all] Cached (up to date): {name}", flush=True)
            skipped += 1
            continue

        script_path = resolved_scripts / name
        print(f"[build_all] Running {name}...", flush=True)
        subprocess.run([sys.executable, str(script_path)], cwd=resolved_root, env=env, check=True)

        missing = [p for p in expected_outputs(name, out_dir=resolved_out) if not p.is_file()]
        if missing:
            missing_str = ", ".join(str(p) for p in missing)
            raise FileNotFoundError(f"{name} finished without producing expected output(s): {missing_str}")

        cache[name] = fingerprint
        save_cache(resolved_cache, cache)
        ran += 1

    print(f"[build_all] Done: {ran} rebuilt, {skipped} cached.", flush=True)
    return ran, skipped


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line options for incremental figure building."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="Rebuild figures even when cached outputs match.")
    parser.add_argument("--only", nargs="+", metavar="SCRIPT", help="Subset of figure scripts to check/build.")
    parser.add_argument("--cache", type=Path, default=None, help="Path to the JSON fingerprint cache.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Execute figure scripts incrementally and verify expected outputs."""
    args = parse_args(argv)
    try:
        build_figures(force=args.force, only=args.only, cache_path=args.cache)
    except ValueError as exc:
        print(f"[build_all] Error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
