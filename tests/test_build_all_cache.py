"""Unit tests for SHA-256 incremental caching in scripts/popgen/gbe_figures/build_all.py."""
from __future__ import annotations

from pathlib import Path

import pytest

from scripts.popgen.gbe_figures import build_all


def _setup_fake_repo(tmp_path: Path) -> tuple[Path, Path, Path, dict[str, tuple[str, ...]]]:
    scripts_dir = tmp_path / "scripts/popgen/gbe_figures"
    scripts_dir.mkdir(parents=True)
    out_dir = tmp_path / "results/UNFROZEN/popgen/gbe_figures_v2"
    input_rel = "results/UNFROZEN/popgen/mock_input.tsv"
    input_file = tmp_path / input_rel
    input_file.parent.mkdir(parents=True, exist_ok=True)
    input_file.write_text("col\nval1\n", encoding="utf-8")

    (scripts_dir / "style.py").write_text("# style v1\n", encoding="utf-8")

    # Minimal dummy generator script that creates the 4 expected output files.
    script_body = (
        "from pathlib import Path\n"
        f"out_dir = Path({str(out_dir)!r})\n"
        "out_dir.mkdir(parents=True, exist_ok=True)\n"
        "for ext in ('.png', '.pdf', '.tif', '.legend.md'):\n"
        "    (out_dir / f'fig1_panel{ext}').write_text('ok', encoding='utf-8')\n"
    )
    (scripts_dir / "fig1_panel.py").write_text(script_body, encoding="utf-8")

    figure_inputs = {"fig1_panel.py": (input_rel,)}
    cache_path = tmp_path / ".figure_cache.json"
    return scripts_dir, out_dir, cache_path, figure_inputs


def test_compute_fingerprint_changes_on_script_style_or_input(tmp_path: Path) -> None:
    scripts_dir, _out_dir, _cache_path, figure_inputs = _setup_fake_repo(tmp_path)

    fp0 = build_all.compute_fingerprint("fig1_panel.py", root=tmp_path, figure_inputs=figure_inputs)

    (tmp_path / figure_inputs["fig1_panel.py"][0]).write_text("col\nval2\n", encoding="utf-8")
    fp_input = build_all.compute_fingerprint("fig1_panel.py", root=tmp_path, figure_inputs=figure_inputs)
    assert fp_input != fp0

    (scripts_dir / "style.py").write_text("# style v2\n", encoding="utf-8")
    fp_style = build_all.compute_fingerprint("fig1_panel.py", root=tmp_path, figure_inputs=figure_inputs)
    assert fp_style != fp_input

    (scripts_dir / "fig1_panel.py").write_text("# changed\n", encoding="utf-8")
    fp_script = build_all.compute_fingerprint("fig1_panel.py", root=tmp_path, figure_inputs=figure_inputs)
    assert fp_script != fp_style


def test_compute_fingerprint_missing_input_raises(tmp_path: Path) -> None:
    _scripts_dir, _out_dir, _cache_path, _figure_inputs = _setup_fake_repo(tmp_path)
    with pytest.raises(FileNotFoundError):
        build_all.compute_fingerprint(
            "fig1_panel.py",
            root=tmp_path,
            figure_inputs={"fig1_panel.py": ("does/not/exist.tsv",)},
        )


def test_incremental_cache_hit_and_invalidation(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    scripts_dir, out_dir, cache_path, figure_inputs = _setup_fake_repo(tmp_path)

    def run_build(*, force: bool = False) -> tuple[int, int]:
        return build_all.build_figures(
            force=force,
            only=["fig1_panel.py"],
            cache_path=cache_path,
            root=tmp_path,
            scripts_dir=scripts_dir,
            out_dir=out_dir,
            figure_inputs=figure_inputs,
        )

    # First run: cold cache -> rebuilds
    assert run_build() == (1, 0)
    assert cache_path.is_file()
    assert all(p.is_file() for p in build_all.expected_outputs("fig1_panel.py", out_dir=out_dir))

    # Second run: warm cache -> skipped
    capsys.readouterr()
    assert run_build() == (0, 1)
    assert "[build_all] Cached (up to date): fig1_panel.py" in capsys.readouterr().out

    # Missing one output file -> rebuilds
    (out_dir / "fig1_panel.tif").unlink()
    assert run_build() == (1, 0)
    assert (out_dir / "fig1_panel.tif").is_file()

    # Input file modified -> rebuilds
    (tmp_path / figure_inputs["fig1_panel.py"][0]).write_text("col\nupdated\n", encoding="utf-8")
    assert run_build() == (1, 0)
    assert run_build() == (0, 1)

    # Generator script modified -> rebuilds
    script_path = scripts_dir / "fig1_panel.py"
    script_path.write_text(script_path.read_text(encoding="utf-8") + "# tweak\n", encoding="utf-8")
    assert run_build() == (1, 0)
    assert run_build() == (0, 1)

    # --force -> rebuilds even when cached
    assert run_build(force=True) == (1, 0)


def test_real_repo_figure_inputs_exist_and_fingerprint() -> None:
    assert set(build_all.FIGURE_INPUTS) == set(build_all.SCRIPTS)
    for name in build_all.SCRIPTS:
        fp = build_all.compute_fingerprint(name)
        assert len(fp) == 64


def test_cli_main_with_only_and_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    scripts_dir, out_dir, cache_path, figure_inputs = _setup_fake_repo(tmp_path)
    monkeypatch.setattr(build_all, "ROOT", tmp_path)
    monkeypatch.setattr(build_all, "HERE", scripts_dir)
    monkeypatch.setattr(build_all, "OUTPUT_DIR", out_dir)
    monkeypatch.setattr(build_all, "FIGURE_INPUTS", figure_inputs)

    rc = build_all.main(["--only", "fig1_panel.py", "--cache", str(cache_path)])
    assert rc == 0
    assert build_all.load_cache(cache_path).keys() == {"fig1_panel.py"}

