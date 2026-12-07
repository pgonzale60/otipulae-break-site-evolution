#!/usr/bin/env python3
"""Stage each CEW1 break site on the cohort tree from the testable (site, leaf) pairs only (#98).

Usage: cbm_site_stage.py MASK_TSV LIFT_NODES_TSV HAL_TREE_NWK OUT_DIR
MASK_TSV is grs_mask/mask.tsv (cbm_grs_mask.py), LIFT_NODES_TSV hal_lift/lift_summary_nodes.tsv (cbm_hal_lift.py with
HAL_TARGETS = the internal nodes), HAL_TREE_NWK the HAL's own tree (Anc00 root, Inner<N> node names).

Evidence per site:
  homologous   leaves where the distal side is assembled and the +-250 bp window aligns on both sides (testable_homologous)
  absent       leaves where the distal side is assembled and supported but does not align
               (testable_nonhomologous, testable_unaligned_proj)
  ancestral    HAL internal nodes whose reconstruction aligns on both sides of the site and that have a homologous
               leaf other than CEW1 below them; the deepest one and its leaves
A site is called only from these; leaves that are not_testable are never counted as absence.
Stages:
  deep_shared        a supported node at Inner3 or Anc00 (Inner3 = DF5110/CEW1/DF5111 clade and the rest of the species)
  clade_shared       homologous in leaves beyond CEW1, deepest supported node below Inner3; reports it
  cew1_only          homologous in no leaf other than CEW1 and absent in at least MIN_ABSENT testable leaves
  cew1_sister_only   homologous only in leaves of the CEW1 sister clade (Inner1) and absent in at least MIN_ABSENT leaves outside
  not_staged         otherwise (too few testable leaves)
"""
import csv
import json
import re
import sys
from collections import defaultdict

mask_tsv, nodes_tsv, tree_nwk, out = sys.argv[1:5]
MIN_ABSENT = 3


def parse(nwk):
    """newick -> {node: set of leaves}, parent map (internal nodes carry labels such as Inner3)"""
    pos = 0
    leaves_of, parent = {}, {}

    def node():
        nonlocal pos
        if nwk[pos] == "(":
            pos += 1
            kids = [node()]
            while nwk[pos] == ",":
                pos += 1
                kids.append(node())
            pos += 1  # ')'
            m = re.match(r"([^:,();]*)(:[0-9.eE+-]+)?", nwk[pos:])
            name = m.group(1)
            pos += m.end()
            leaves_of[name] = set().union(*[leaves_of[k] for k in kids])
            for k in kids:
                parent[k] = name
            return name
        m = re.match(r"([^:,();]+)(:[0-9.eE+-]+)?", nwk[pos:])
        pos += m.end()
        leaves_of[m.group(1)] = {m.group(1)}
        return m.group(1)

    root = node()
    return leaves_of, parent, root


leaves_of, parent, root = parse(open(tree_nwk).read().strip())
depth = {}
for n in leaves_of:
    d, x = 0, n
    while x in parent:
        x, d = parent[x], d + 1
    depth[n] = d
all_leaves = sorted(n for n in leaves_of if len(leaves_of[n]) == 1 and n != root)

mask = defaultdict(dict)
for r in csv.DictReader(open(mask_tsv), delimiter="\t"):
    mask[r["site"]][r["leaf"]] = r["mask"]
node_state = defaultdict(dict)
for r in csv.DictReader(open(nodes_tsv), delimiter="\t"):
    if r["kind"] == "site":
        node_state[r["feature"]][r["leaf"]] = r["state"].replace("_small_contig", "")

rows = []
for site, m in mask.items():
    hom = sorted(k for k, v in m.items() if v == "testable_homologous")
    ab_l = sorted(k for k, v in m.items() if v == "testable_nonhomologous")
    ab_p = sorted(k for k, v in m.items() if v == "testable_unaligned_proj")
    ab = ab_l + ab_p
    hom_other = set(hom) - {"CEW1"}
    # a both-sided node counts only with a homologous leaf below it: Cactus reconstructs CEW1-only sequence into
    # the ancestors above CEW1 too, so a both-sided Inner1 alone says nothing about other genomes
    anc = sorted((k for k, v in node_state[site].items() if v == "both_sided" or v == "both_sides"
                  if hom_other & leaves_of[k]), key=lambda k: depth[k])
    deepest = anc[0] if anc else ""
    tested = len(hom) + len(ab)
    if hom_other and deepest in ("Anc00", "Inner3"):
        stage, note = "deep_shared", f"both-sided at {deepest} ({len(leaves_of[deepest])} leaves), homologous in {len(hom_other)} testable leaves"
    elif hom_other:
        clade = leaves_of[deepest] if deepest else hom_other
        outside = [x for x in ab if x not in clade]
        if hom_other <= (leaves_of["Inner1"] | {"CEW1"}) and len(outside) >= MIN_ABSENT:
            stage, note = "cew1_sister_only", f"homologous only in {','.join(sorted(hom_other))}; absent in {len(outside)} testable leaves outside"
        else:
            stage, note = "clade_shared", f"deepest supported node {deepest or '-'} ({len(clade)} leaves); {len(outside)} testable leaves outside lack it"
    elif len(ab) >= MIN_ABSENT:
        stage, note = "cew1_only", f"homologous in no other leaf; absent in {len(ab)} testable leaves ({len(ab_l)} lifted, {len(ab_p)} projected)"
    else:
        stage, note = "not_staged", f"{tested} testable leaves"
    rows.append({"site": site, "stage": stage, "n_testable": tested, "n_homologous": len(hom), "n_absent_lifted": len(ab_l),
                 "n_absent_projected": len(ab_p), "deepest_supported_node": deepest, "homologous_leaves": ",".join(hom),
                 "absent_leaves": ",".join(ab), "note": note})
cols = ["site", "stage", "n_testable", "n_homologous", "n_absent_lifted", "n_absent_projected", "deepest_supported_node", "note", "homologous_leaves", "absent_leaves"]
with open(f"{out}/site_stage.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    fh.writelines("\t".join(str(r[c]) for c in cols) + "\n" for r in rows)
json.dump({s: sum(1 for r in rows if r["stage"] == s) for s in sorted({r["stage"] for r in rows})}, open(f"{out}/stage_counts.json", "w"), indent=1)
print({s: sum(1 for r in rows if r["stage"] == s) for s in sorted({r["stage"] for r in rows})})
