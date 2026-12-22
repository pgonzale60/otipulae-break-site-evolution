# Programmed DNA Elimination Break Sites Spread Between Chromosome Ends by Copying in *Oscheius tipulae*

**Author:** Pablo Manuel González de la Rosa (ORCID: [0000-0002-2009-1531](https://orcid.org/0000-0002-2009-1531))  
**Data archive:** [https://doi.org/10.5281/zenodo.24892269](https://doi.org/10.5281/zenodo.24892269) (all versions; resolves to the latest)  
**Provenance:** Extracted from `pgonzale60/PDE_origin` (private): figure scripts and inputs at `e38c148`; the analysis scripts and derived files cited in the manuscript at `3479be3`. Per-isolate germline-end reconstruction tables (`results/UNFROZEN/popgen/prototype_cbms/`) and the DF5123 IV-L alignment (`results/UNFROZEN/popgen/clade_ivl_check/`) were copied from the Farm22 run directories.

## Repository structure

- `configs/motifs/`: Chromosome breakage motif (CBM) position-weight matrix (`nxOscTipu1.2.cbm_hit_r25.meme`).
- `docs/bio/`: Biological audit notes referenced by the manuscript.
- `manuscript/otipulae_cbm_repertoire/`: Manuscript and supplement Markdown sources (`draft.md`, `supplementary.md`, `data-availability.md`), Typst Lua filter (`typst_filter.lua`), and PDF build script (`build_pdf.py`).
- `registry/taxa/`: Taxon registry entries for *O. tipulae* and the JU75 outgroup.
- `results/UNFROZEN/`: Derived result tables cited in the manuscript, each analysis folder with its `MANIFEST.yaml` or `REPORT.md`, plus the phylogenetic tree and the figure inputs used to generate all main and supplementary figures.
- `scripts/popgen/`, `scripts/gene_family_context/`, `scripts/cbm_motif_heldout/`: Analysis scripts that produced the cited results (most run on Farm22 against raw reads and assemblies not stored here; see each result folder's `MANIFEST.yaml` for the command).
- `scripts/popgen/gbe_figures/`: Shared figure styling (`style.py`), figure generation scripts (`fig1_panel.py`–`fig5_copied_sites.py`, `figS1_isolate_alleles.py`–`figS4_derived_tree.py`), and incremental figure builder (`build_all.py`).
- `tests/`: Automated tests for figure styling and incremental figure caching.

## Prerequisites

- `python >= 3.11`
- Python packages: `matplotlib`, `numpy`, `scipy`, `pandas`, `pillow`, `pymupdf` (plus `pytest` for running tests)
- `pandoc >= 3.1`
- `typst`

## Usage

### Build figures incrementally

Figures are written to `results/UNFROZEN/popgen/gbe_figures_v2/` and tracked via SHA-256 fingerprints in `.figure_cache.json`:

```bash
python scripts/popgen/gbe_figures/build_all.py
```

Useful flags:

- `--force`: rebuild all figures even when cached outputs match.
- `--only fig1_panel.py fig2_breakage_confined.py`: rebuild only a subset of figure scripts.
- `--cache path/to/cache.json`: override the cache file location.

### Compile manuscript and supplementary PDFs

By default, `build_pdf.py` runs `build_all.py` first so any modified figure scripts or traced inputs are regenerated automatically:

```bash
python manuscript/otipulae_cbm_repertoire/build_pdf.py
```

This writes `build/manuscript.pdf` and `build/supplementary.pdf` under the repository root, overwriting earlier builds. Useful flags:

- `--out path/to/manuscript.pdf`: write the manuscript elsewhere; the supplement goes beside it as `supplementary.pdf`.
- `--skip-figures`: skip running `build_all.py` and use existing files in `results/UNFROZEN/popgen/gbe_figures_v2/`.
- `--force-figures`: pass `--force` to `build_all.py` before rendering PDFs.
- `--figures path/to/figs`: read PNGs and `.legend.md` files from an explicit directory (skips `build_all.py`).
- `--preprint`: write a single `build/preprint.pdf` instead: main text, then the supplement, with continuous page and line numbers and links to repository files pointing to the Zenodo archive.

### Build the Zenodo snapshot

From a clean checkout (commit first), collect every tracked file plus the rendered figure PNGs and legends, with `SHA256SUMS` and `MANIFEST.tsv`:

```bash
python manuscript/otipulae_cbm_repertoire/build_data_snapshot.py --out build/zenodo
```

### Run tests

```bash
pytest
```
