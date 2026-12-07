#!/usr/bin/env python3
"""Build an isolate guide tree and map copy-specific CBM evidence onto it."""

import argparse
import csv
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


OUTGROUP = "JU75"
STATES = (0, 1)
STRICT_PRESENCE = {"intact_reads", "intact_ont"}
EXPANDED_PRESENCE = STRICT_PRESENCE | {"intact_window", "intact_asm"}


def rows(path):
    with path.open(newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_table(path, fields, records):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(records)


def extra_genotypes(path):
    """Call only well-supported homozygous bases from single-sample AD/DP."""
    bases = defaultdict(set)
    with path.open(newline="") as handle:
        for chrom, pos, ref, alt, depths, total in csv.reader(handle, delimiter="\t"):
            if len(ref) != 1 or total == "." or depths == ".":
                continue
            depth = int(total)
            for base, count in zip([ref, *alt.split(",")], map(int, depths.split(",")), strict=True):
                if base in {"A", "C", "G", "T"} and depth >= 5 and 10 * count >= 9 * depth:
                    bases[chrom, pos, ref].add(base)
    return {key: next(iter(alleles)) for key, alleles in bases.items() if len(alleles) == 1}


def core_snps(path, extra=None, extra_name=None, with_outgroup=True):
    """Use the same complete SNP columns in all pairwise distances."""
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        _, _, _, _, *names = next(reader)
        names = [Path(name).name.removesuffix(".bam").removesuffix(".sorted") for name in names]
        if len(set(names)) != len(names) or OUTGROUP not in names:
            raise ValueError(f"Duplicate sample names or missing {OUTGROUP} in {path}")
        outgroup_index = names.index(OUTGROUP)
        columns = defaultdict(list)
        for chrom, pos, ref, alt, *alleles in reader:
            if len(alleles) != len(names) or set(alleles) - {"0", "1", "."}:
                raise ValueError(f"Unexpected SNP row in {path}")
            if not with_outgroup:
                alleles.pop(outgroup_index)
            if extra is not None:
                base = extra.get((chrom, pos, ref))
                alleles.append({ref: "0", alt: "1"}.get(base, "."))
            if "." not in alleles:
                columns[chrom].append(alleles)
        if not with_outgroup:
            names.remove(OUTGROUP)
        if extra is not None:
            if extra_name in names:
                raise ValueError(f"Extra isolate {extra_name} already present in {path}")
            names.append(extra_name)
    return names, columns


def guide_tree(names, columns):
    if not columns:
        raise ValueError("No SNPs callable in every sample used for the tree")
    genotypes = list(zip(*columns, strict=True))
    distances = [
        [sum(a != b for a, b in zip(left, right)) / len(columns) for right in genotypes[:i]] + [0.0]
        for i, left in enumerate(genotypes)
    ]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, distances))
    if OUTGROUP in names:
        tree.root_with_outgroup(OUTGROUP)
    else:
        tree.root_at_midpoint()
    tree.ladderize()
    return tree


def locus_state(row, present_calls):
    """Presence of a callable motif and deletion of its position are distinct from usage."""
    call = row["seq_call"]
    if call == "intact_ref":
        return 1
    if call == "deleted":
        return 0  # ONT reads span the CEW1 interval in the deletion caller
    if row["copy_resolvable"] == "True" and call in present_calls:
        return 1
    return None


def optimal_changes(tree, observations):
    """Find all parent-child state pairs compatible with the global minimum score."""
    inside = {}
    contributions = {}
    for node in tree.find_clades(order="postorder"):
        observed = observations.get(node.name) if node.is_terminal() else None
        inside[node] = tuple(
            sum(contributions[child][state] for child in node.clades)
            if observed is None or observed == state else float("inf")
            for state in STATES
        )
        contributions[node] = tuple(
            min(inside[node][state] + (state != parent) for state in STATES)
            for parent in STATES
        )

    score = min(inside[tree.root])
    root_states = tuple(state for state in STATES if inside[tree.root][state] == score)
    outside = {tree.root: (0, 0)}
    changes = {}
    for node in tree.find_clades(order="preorder"):
        for child in node.clades:
            flank_cost = tuple(
                outside[node][state] + sum(contributions[sib][state] for sib in node.clades if sib is not child)
                for state in STATES
            )
            outside[child] = tuple(
                min(flank_cost[parent] + (parent != state) for parent in STATES) for state in STATES
            )
            # Skip the non-ingroup branch; with no JU75 site calls it cannot constrain polarity.
            if child.name == OUTGROUP:
                continue
            pairs = {(a, b) for a in STATES for b in STATES if flank_cost[a] + (a != b) + inside[child][b] == score}
            directions = {"gain" if a < b else "loss" for a, b in pairs if a != b}
            if directions:
                changes[child] = ("/".join(sorted(directions)), all(a != b for a, b in pairs))
    return score, root_states, changes


def tip_set(node):
    return tuple(sorted(tip.name for tip in node.get_terminals()))


def project(trees, history, out):
    summaries, edges = [], []
    for tree_label, tree in trees.items():
        tips = set(tip_set(tree.root))
        for mode, calls in (("read", STRICT_PRESENCE), ("expanded", EXPANDED_PRESENCE)):
            for site, entries in history.items():
                observed = {tip: locus_state(row, calls) for tip, row in entries.items() if tip in tips}
                counts = Counter(observed.values())
                presence = counts[1]
                deletions = counts[0]
                # A single observed state or a completely missing site cannot locate a change.
                if presence and deletions:
                    score, roots, changes = optimal_changes(tree, observed)
                else:
                    score, roots, changes = "", (), {}
                summaries.append((tree_label, mode, site, presence, deletions, len(tips - {OUTGROUP}) - presence - deletions,
                                  score, "/".join(map(str, roots)), sum(required for _, required in changes.values())))
                for child, (direction, required) in changes.items():
                    edges.append((tree_label, mode, site, ";".join(tip_set(child)), direction, required))
    write_table(out / "motif_tree_summary.tsv", "tree evidence site present deleted unresolved minimum_changes root_states forced_edges", summaries)
    write_table(out / "motif_tree_edges.tsv", "tree evidence site descendants direction forced", edges)


def audit_te(catalog, genomes, tree, history, out):
    """Audit positive-only SV ascertainment on the sequenced, shared isolate subset."""
    shared = set(genomes) & set(tip_set(tree.root))
    if "CEW1" not in shared:
        raise ValueError("TE control audit requires its CEW1 reference in the isolate tree")
    counts = defaultdict(Counter)
    for row in rows(catalog):
        carriers = set(row["isolates"].split(";"))
        if carriers - set(genomes):
            raise ValueError(f"TE carriers outside the assembly panel at {row['locus_id']}")
        tally = counts[row["compartment"]]
        tally["catalog_loci"] += 1
        tally["shared_carriers"] += len(carriers & shared)
        tally["supported_reference"] += 1
        tally["unverified_noncarriers"] += len(shared - carriers - {"CEW1"})
    audit = [("TE_detected_only", region, len(shared), *[tally[key] for key in
              ("catalog_loci", "shared_carriers", "supported_reference", "unverified_noncarriers")])
             for region, tally in sorted(counts.items())]
    cbm = Counter(locus_state(row, STRICT_PRESENCE) for entries in history.values()
                  for isolate, row in entries.items() if isolate in shared)
    audit.append(("CEW1_CBM", "chromosome_ends", len(shared), len(history), cbm[1], cbm[0], cbm[None]))
    write_table(out / "detectability_audit.tsv", "dataset compartment shared_isolates loci positive_state opposite_state unresolved", audit)
    write_table(out / "shared_isolates.tsv", "isolate", [(tip,) for tip in sorted(shared)])


def write_provenance(out, inputs, tree_labels):
    records = [("input", path, hashlib.sha256(path.read_bytes()).hexdigest()) for path in inputs]
    names = ["core_snp_counts.tsv", "panel_tree_coverage.tsv", "motif_tree_summary.tsv", "motif_tree_edges.tsv",
             "detectability_audit.tsv", "shared_isolates.tsv", *(f"{label}.nwk" for label in tree_labels)]
    records.extend(("output", name, hashlib.sha256((out / name).read_bytes()).hexdigest()) for name in names)
    write_table(out / "provenance.tsv", "role path sha256", records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("snps", "history", "te-catalog", "te-genomes", "out"):
        parser.add_argument(f"--{arg}", required=True, type=Path)
    parser.add_argument("--ingroup-snps", type=Path, help="optional larger ingroup set for midpoint-rooted sensitivity")
    parser.add_argument("--extra-isolate", help="name of a sample absent from the joint VCF")
    parser.add_argument("--extra-pileup", type=Path, help="columns CHROM POS REF ALT AD DP for the extra isolate")
    args = parser.parse_args()
    if bool(args.extra_isolate) != bool(args.extra_pileup):
        parser.error("--extra-isolate and --extra-pileup must be supplied together")
    extra = extra_genotypes(args.extra_pileup) if args.extra_pileup else None
    names, columns = core_snps(args.snps, extra, args.extra_isolate)
    history = defaultdict(dict)
    for row in rows(args.history):
        site, isolate = row["site_id"], row["isolate"]
        if isolate in history[site]:
            raise ValueError(f"Duplicate call for {site} in {isolate}")
        history[site][isolate] = row
    panel = set().union(*(set(entries) for entries in history.values())) - {OUTGROUP}
    if set(names) - panel - {OUTGROUP}:
        raise ValueError(f"Unexpected SNP samples: {sorted(set(names) - panel - {OUTGROUP})}")

    args.out.mkdir(parents=True, exist_ok=True)
    autosomes = sorted(columns)
    variants = {"core": autosomes}
    variants.update({f"without_{chrom}": [c for c in autosomes if c != chrom] for chrom in autosomes})
    trees = {}
    for label, chroms in variants.items():
        trees[label] = guide_tree(names, [snp for chrom in chroms for snp in columns[chrom]])
    counts = [("outgroup", chrom, len(columns[chrom])) for chrom in autosomes]
    if args.ingroup_snps:
        ingroup, ingroup_columns = core_snps(args.ingroup_snps, extra, args.extra_isolate, with_outgroup=False)
        if set(ingroup) != set(names) - {OUTGROUP}:
            raise ValueError("Inconsistent ingroup and outgroup SNP panels")
        trees["ingroup_midpoint"] = guide_tree(ingroup, [snp for snps in ingroup_columns.values() for snp in snps])
        counts.extend(("ingroup", chrom, len(snps)) for chrom, snps in sorted(ingroup_columns.items()))
    for label, tree in trees.items():
        Phylo.write(tree, args.out / f"{label}.nwk", "newick", format_branch_length="%1.9f")
    write_table(args.out / "core_snp_counts.tsv", "panel chrom snps", counts)
    write_table(args.out / "panel_tree_coverage.tsv", "isolate in_tree", [(tip, tip in names) for tip in sorted(panel)])
    project(trees, history, args.out)
    audit_te(args.te_catalog, [row["isolate"] for row in rows(args.te_genomes)], trees["core"], history, args.out)
    inputs = [Path(__file__), Path(__file__).with_name("cbm_history_core_snps.awk"), args.snps, args.history, args.te_catalog, args.te_genomes]
    inputs.extend(path for path in (args.ingroup_snps, args.extra_pileup) if path)
    write_provenance(args.out, inputs, trees)


if __name__ == "__main__":
    main()
