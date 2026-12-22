"""Assemble the Zenodo snapshot of the O. tipulae CBM manuscript repository.

Collects every file tracked at HEAD under its repository path: the derived results cited in the
manuscript, the analysis, figure and figure-input scripts, the motif model and the manuscript sources.
Adds the rendered figures (PNG and legend; git-ignored) after rebuilding them from HEAD with build_all.py.
Writes <out>/<name>/ with SHA256SUMS and MANIFEST.tsv (path, source commit) and <out>/<name>.tar.gz.

Run from the repository root on a clean checkout:
  python3 manuscript/otipulae_cbm_repertoire/build_data_snapshot.py --out <dir>
"""

import argparse
import hashlib
import subprocess
import sys
import tarfile
from pathlib import Path

FIGURES = Path("results/UNFROZEN/popgen/gbe_figures_v2")
BUILD_ALL = Path("scripts/popgen/gbe_figures/build_all.py")


def git(*args, binary=False):
    return subprocess.check_output(["git", *args], text=not binary)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--name", default="otipulae_cbm_repertoire_data")
    args = parser.parse_args()
    if git("status", "--porcelain", "--untracked-files=no").strip():
        sys.exit("working tree has uncommitted changes; commit first so HEAD is the snapshot source")
    head = git("rev-parse", "HEAD").strip()
    paths = [p for p in git("ls-tree", "-r", "--name-only", head).splitlines() if p]
    subprocess.run([sys.executable, str(BUILD_ALL)], check=True)
    figures = sorted(p for p in FIGURES.iterdir() if p.name.endswith((".png", ".legend.md")))

    root = args.out / args.name
    root.mkdir(parents=True, exist_ok=False)
    sums, manifest = [], ["path\tsource_commit"]
    blobs = [(p, lambda p=p: git("show", f"{head}:{p}", binary=True), head) for p in paths]
    blobs += [(str(p), p.read_bytes, f"{head} (rendered by {BUILD_ALL})") for p in figures]
    for path, load, source in blobs:
        blob = load()
        dest = root / path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blob)
        sums.append(f"{hashlib.sha256(blob).hexdigest()}  {path}")
        manifest.append(f"{path}\t{source}")
    (root / "SHA256SUMS").write_text("\n".join(sums) + "\n")
    (root / "MANIFEST.tsv").write_text("\n".join(manifest) + "\n")
    with tarfile.open(args.out / f"{args.name}.tar.gz", "w:gz") as tar:
        tar.add(root, arcname=args.name)
    print(f"{len(blobs)} files ({len(figures)} rendered figure files) -> {args.out / args.name}.tar.gz (HEAD {head})")


if __name__ == "__main__":
    main()
