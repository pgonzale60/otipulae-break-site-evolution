"""Assemble the Zenodo snapshot of derived data for the O. tipulae CBM manuscript.

Collects, under their repository paths:
  - every file or directory linked from data-availability.md (GitHub links at their pinned commit,
    relative links at HEAD);
  - every repository file the figure scripts read (traced under an audit hook in a throwaway worktree of HEAD);
  - the figure and figure-input scripts and the manuscript sources.
Writes <out>/<name>/ with SHA256SUMS and MANIFEST.tsv (path, source commit) and <out>/<name>.tar.gz.

Run from the repository root on a clean checkout:
  python3 manuscript/otipulae_cbm_repertoire/build_data_snapshot.py --out <dir>
"""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

MS = Path("manuscript/otipulae_cbm_repertoire")
FIG_DIR = Path("scripts/popgen/gbe_figures")
FIG_SCRIPTS = (
    "fig1_panel.py", "fig2_breakage_confined.py", "fig3_site_conservation.py", "fig4_boundary_movement.py",
    "fig5_copied_sites.py", "fig6_tes_and_tree.py", "figS1_isolate_alleles.py", "figS2_xl_swap.py",
)
CODE_DIRS = (FIG_DIR, Path("scripts/popgen/figure_handover"), MS)
GITHUB = re.compile(r"https://github\.com/pgonzale60/PDE_origin/(?:blob|tree)/([0-9a-f]{40})/([^)#\s]+)")
RELATIVE = re.compile(r"\]\((\.\./\.\./[^)#\s]+)\)")
TRACER = """
import runpy, sys, json, os
root = os.path.realpath(os.getcwd())
seen = set()
def hook(event, args):
    if event == "open" and isinstance(args[0], (str, bytes, os.PathLike)):
        mode = args[1] if len(args) > 1 and isinstance(args[1], str) else "r"
        if "w" in mode or "a" in mode or "x" in mode:
            return
        path = os.path.realpath(os.fsdecode(args[0]))
        if path.startswith(root + os.sep) and os.path.isfile(path):
            seen.add(os.path.relpath(path, root))
sys.addaudithook(hook)
sys.argv = [sys.argv[1]]
try:
    runpy.run_path(sys.argv[0], run_name="__main__")
finally:
    sys.stderr.write("TRACE " + json.dumps(sorted(seen)) + "\\n")
"""


def git(*args, binary=False):
    return subprocess.check_output(["git", *args], text=not binary)


def tracked_at(commit, path):
    """Files under `path` at `commit` (a file or a directory)."""
    return [line for line in git("ls-tree", "-r", "--name-only", commit, "--", path).splitlines() if line]


def traced_figure_inputs(head):
    """Tracked files read by every figure script, run in a detached worktree of `head` so outputs are discarded."""
    read = set()
    with tempfile.TemporaryDirectory() as tmp:
        tree = Path(tmp) / "tree"
        git("worktree", "add", "--detach", str(tree), head)
        try:
            for name in FIG_SCRIPTS:
                proc = subprocess.run([sys.executable, "-c", TRACER, str(FIG_DIR / name)], cwd=tree,
                                      capture_output=True, text=True, env={**os.environ, "PYTHONPATH": "."})
                lines = [line for line in proc.stderr.splitlines() if line.startswith("TRACE ")]
                if proc.returncode or not lines:
                    sys.exit(f"{name} failed:\n{proc.stderr[-2000:]}")
                read.update(json.loads(lines[-1][6:]))
        finally:
            git("worktree", "remove", "--force", str(tree))
    tracked = set(git("ls-tree", "-r", "--name-only", head).splitlines())
    return sorted(p for p in read if p in tracked and p.startswith(("results/", "configs/", "data/")))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--name", default="otipulae_cbm_repertoire_data")
    args = parser.parse_args()
    if git("status", "--porcelain", "--untracked-files=no").strip():
        sys.exit("working tree has uncommitted changes; commit first so HEAD is the snapshot source")
    head = git("rev-parse", "HEAD").strip()

    wanted = {}  # path -> commit
    index = (MS / "data-availability.md").read_text()
    for commit, path in GITHUB.findall(index):
        files = tracked_at(commit, path)
        if not files:
            sys.exit(f"{path} not found at {commit}")
        wanted.update({f: commit for f in files})
    for rel in RELATIVE.findall(index):
        path = str((MS / rel).resolve().relative_to(Path.cwd().resolve()))
        wanted.update({f: head for f in tracked_at(head, path)})
    for code_dir in CODE_DIRS:
        wanted.update({f: head for f in tracked_at(head, str(code_dir))})
    for path in traced_figure_inputs(head):
        wanted.setdefault(path, head)

    root = args.out / args.name
    root.mkdir(parents=True, exist_ok=False)
    sums, manifest = [], ["path\tsource_commit"]
    for path, commit in sorted(wanted.items()):
        blob = git("show", f"{commit}:{path}", binary=True)
        dest = root / path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blob)
        sums.append(f"{hashlib.sha256(blob).hexdigest()}  {path}")
        manifest.append(f"{path}\t{commit}")
    (root / "SHA256SUMS").write_text("\n".join(sums) + "\n")
    (root / "MANIFEST.tsv").write_text("\n".join(manifest) + "\n")
    with tarfile.open(args.out / f"{args.name}.tar.gz", "w:gz") as tar:
        tar.add(root, arcname=args.name)
    print(f"{len(wanted)} files from {len(set(wanted.values()))} commits -> {args.out / args.name}.tar.gz (HEAD {head})")


if __name__ == "__main__":
    main()
