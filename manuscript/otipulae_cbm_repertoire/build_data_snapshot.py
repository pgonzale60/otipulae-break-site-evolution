"""Assemble the Zenodo snapshot of the O. tipulae CBM manuscript repository.

Collects every file tracked at HEAD under its repository path: the derived results cited in the
manuscript, the analysis, figure and figure-input scripts, the motif model and the manuscript sources.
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

    root = args.out / args.name
    root.mkdir(parents=True, exist_ok=False)
    sums, manifest = [], ["path\tsource_commit"]
    for path in paths:
        blob = git("show", f"{head}:{path}", binary=True)
        dest = root / path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blob)
        sums.append(f"{hashlib.sha256(blob).hexdigest()}  {path}")
        manifest.append(f"{path}\t{head}")
    (root / "SHA256SUMS").write_text("\n".join(sums) + "\n")
    (root / "MANIFEST.tsv").write_text("\n".join(manifest) + "\n")
    with tarfile.open(args.out / f"{args.name}.tar.gz", "w:gz") as tar:
        tar.add(root, arcname=args.name)
    print(f"{len(paths)} files -> {args.out / args.name}.tar.gz (HEAD {head})")


if __name__ == "__main__":
    main()
