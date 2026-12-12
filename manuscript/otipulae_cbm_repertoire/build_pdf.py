# /// script
# requires-python = ">=3.11"
# dependencies = ["pymupdf"]
# ///
"""Render the GBE manuscript (default `build/manuscript.pdf`) and a sibling `supplementary.pdf`
with pandoc and Typst, overwriting existing files.

Requires `pandoc` (>= 3.1) and `typst` on PATH. Every paragraph of the source is checked
against the text of the rendered PDF; a missing paragraph fails the build.
"""

import argparse
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pymupdf

MS = Path("manuscript/otipulae_cbm_repertoire")
SUPP_FIGS = ("figS1_isolate_alleles", "figS2_xl_swap")
FILTER = Path(__file__).with_name("typst_filter.lua")
READER = "markdown-implicit_figures-tex_math_dollars-raw_tex"
HEADER = """
#show figure.where(kind: table): set block(breakable: true)
#show table: set text(size: 8pt)
#show table: set par(justify: false)
#set table(stroke: 0.5pt + gray, inset: 3pt)
#set table.cell(breakable: false)
#set text(hyphenate: false)
#show link: set text(fill: rgb("#252525"))
"""


def git(repo, *args):
    return subprocess.check_output(["git", "-C", repo, *args], text=True).strip()


def strip_comments(source):
    return re.sub(r"<!--.*?-->", "", source, flags=re.S)


def letters(text):
    return re.sub(r"[^A-Za-z]", "", text.replace("ﬀ", "ff").replace("ﬁ", "fi").replace("ﬂ", "fl"))


def drop_tables(node):
    if isinstance(node, list):
        return [drop_tables(n) for n in node if not (isinstance(n, dict) and n.get("t") == "Table")]
    if isinstance(node, dict):
        return {k: drop_tables(v) for k, v in node.items()}
    return node


def check(source, pdf):
    """Fail if the opening of any source paragraph is absent from the PDF text (tables excluded: cells extract out of order)."""
    ast = subprocess.run(["pandoc", "-f", READER, "-t", "json"], input=source, capture_output=True, text=True, check=True).stdout
    plain = subprocess.run(["pandoc", "-f", "json", "-t", "plain", "--wrap=none"], input=json.dumps(drop_tables(json.loads(ast))),
                           capture_output=True, text=True, check=True).stdout
    rendered = letters(" ".join(page.get_text() for page in pymupdf.open(pdf)))
    missing = [p[:80] for p in plain.split("\n\n") if len(letters(p)) > 30 and letters(p)[:50] not in rendered]
    if missing:
        sys.exit(f"{pdf}: {len(missing)} paragraph(s) missing from the PDF:\n  " + "\n  ".join(missing))


def render(source, out, figdir, msdir, supplement, manuscript=False):
    """manuscript=True applies GBE's submission format: double spacing and continuous line numbers."""
    with tempfile.TemporaryDirectory() as tmp:
        header = Path(tmp) / "header.typ"
        header.write_text(HEADER + ('#set par.line(numbering: "1")\n' if manuscript else ""))
        subprocess.run([
            "pandoc", "-f", READER, "-o", str(out), "--pdf-engine=typst", "--pdf-engine-opt=--root=/",
            "--lua-filter", str(FILTER), "--include-in-header", str(header),
            "-M", f"figdir={figdir}", "-M", f"msdir={msdir}", "-M", f"supplement={supplement}",
            "-V", "papersize=a4", "-V", "margin.x=2.5cm", "-V", "margin.y=2.5cm", "-V", "fontsize=11pt",
            "-V", f"linestretch={2 if manuscript else 1.5}", "-V", "page-numbering=1", "-V", "lang=en",
        ], input=source, text=True, check=True)
    check(source, out)
    print(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(git(Path(__file__).parent, "rev-parse", "--show-toplevel")))
    parser.add_argument("--ref", default="WORKTREE", help="WORKTREE or a git ref containing the manuscript sources")
    parser.add_argument("--out", type=Path, help="manuscript PDF (default <repo>/build/manuscript.pdf); the supplement is written beside it as supplementary.pdf")
    parser.add_argument("--figures", type=Path, help="figure PNG and legend directory (main and supplementary)")
    parser.add_argument("--skip-figures", action="store_true", help="skip incremental figure generation before rendering PDFs")
    parser.add_argument("--force-figures", action="store_true", help="pass --force to build_all.py when generating figures")
    args = parser.parse_args()
    repo = args.repo.resolve()
    if not args.skip_figures and args.figures is None:
        build_all = repo / "scripts/popgen/gbe_figures/build_all.py"
        cmd = [sys.executable, str(build_all)]
        if args.force_figures:
            cmd.append("--force")
        subprocess.run(cmd, cwd=repo, check=True)
    # Figures come from the checkout being built; the main checkout's copies go stale.
    figures = (args.figures or repo / "results/UNFROZEN/popgen/gbe_figures_v2").resolve()
    out = (args.out or repo / "build/manuscript.pdf").expanduser().resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    supplement = out.with_name("supplementary.pdf")
    msdir = (repo / MS).resolve()

    def read(name):
        if args.ref == "WORKTREE":
            return (repo / MS / name).read_text()
        return git(repo, "show", f"{args.ref}:{MS / name}")

    render(strip_comments(read("draft.md")), out, figures, msdir, supplement.name, manuscript=True)
    parts = [read("data-availability.md"), read("supplementary.md"), "# Supplementary figures"]
    for n, stem in enumerate(SUPP_FIGS, 1):
        title, _, body = (figures / f"{stem}.legend.md").read_text().partition("\n")
        parts.append(f"![]({stem}.png)\n\n::: legend\n### Fig. S{n}. {title.removeprefix('# ')}\n{body}\n:::")
    render(strip_comments("\n\n".join(parts)), supplement, figures, msdir, supplement.name)


if __name__ == "__main__":
    main()
