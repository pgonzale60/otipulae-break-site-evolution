#!/usr/bin/env python3
"""Summarize locus detectability and matched terminal-branch deletion evidence."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from Bio import Phylo
from cbm_history_tree import optimal_changes, rows, tip_set, write_table
from cbm_matched_loss_calls import MODES

CALLABLE = {"intact", "deleted"}
BINARY = {"intact": 1, "deleted": 0}
TERMINAL_CONTROL = {"classified_te", "unknown_te"}
BOUNDARY_DISTANCE_BP = 5000


def has_intact_support(isolates, locus_calls):
    calls = {locus_calls.get(isolate) for isolate in isolates} - {None, "unresolved"}
    return calls == {"intact"}


def terminal_neighbors(tree, isolates):
    # Use the first two sides encountered toward the root with any sampled tips.
    groups = {}
    for isolate in isolates:
        path = [tree.root, *tree.get_path(isolate)]
        groups[isolate] = []
        for parent, child in reversed(list(zip(path, path[1:]))):
            neighbors = (set(tip_set(parent)) - set(tip_set(child))) & isolates
            if neighbors:
                groups[isolate].append(neighbors)
            if len(groups[isolate]) == 2:
                break
    return groups


def summarize_calls(catalog, calls, tree, out):
    broad = defaultdict(Counter)
    strata = defaultdict(Counter)
    cases = []
    neighbors = terminal_neighbors(tree, set(calls[next(iter(calls))]))
    for (mode, locus), evidence in calls.items():
        feature = catalog[locus]
        kind, end, compartment = (feature[k] for k in ("feature_type", "end", "compartment"))
        regions = [compartment]
        if int(feature["distance_to_cut"]) <= BOUNDARY_DISTANCE_BP:
            regions.append("near_boundary")
        for isolate, state in evidence.items():
            broad[mode, kind, compartment][state] += 1
            local = neighbors[isolate]
            if state in CALLABLE and len(local) == 2 and all(has_intact_support(group, evidence) for group in local):
                for region in regions:
                    strata[mode, isolate, end, region, kind][state] += 1
                if state == "deleted":
                    cases.append((mode, isolate, end, compartment, locus, kind))
    states = ["intact", "deleted", "mixed", "discordant", "unresolved"]
    write_table(out / "callability.tsv", "mode feature_type compartment " + " ".join(states),
                [(*key, *(count[s] for s in states)) for key, count in sorted(broad.items())])
    write_table(out / "locally_polarized_deletions.tsv", "mode isolate end compartment locus feature_type", sorted(cases))
    paired = []
    comparison = defaultdict(lambda: [0, 0, 0, 0, 0])
    for mode, isolate, end, compartment, kind in sorted(strata):
        if kind not in TERMINAL_CONTROL:
            continue
        motif = strata.get((mode, isolate, end, compartment, "motif"))
        if not motif:
            continue
        te = strata[mode, isolate, end, compartment, kind]
        motif_total, te_total = sum(motif.values()), sum(te.values())
        metrics = (motif["deleted"], motif_total, te["deleted"], te_total)
        paired.append((mode, isolate, end, compartment, kind, *metrics))
        for i, value in enumerate((1, *metrics)):
            comparison[mode, compartment, kind][i] += value
    write_table(out / "matched_terminal_strata.tsv",
                "mode isolate end region control motif_deleted motif_callable te_deleted te_callable", paired)
    write_table(out / "matched_terminal_summary.tsv",
                "mode region control shared_strata motif_deleted motif_callable te_deleted te_callable",
                [(*key, *counts) for key, counts in sorted(comparison.items())])


def project_segment_history(catalog, calls, tree, out):
    summary, edges = [], []
    for locus, feature in catalog.items():
        if feature["feature_type"] != "motif":
            continue
        evidence = calls["primary", locus]
        observations = {isolate: BINARY[state] for isolate, state in evidence.items() if state in CALLABLE}
        counts = Counter(observations.values())
        if counts[0] and counts[1]:
            score, roots, changes = optimal_changes(tree, observations)
        else:
            score, roots, changes = "", (), {}
        summary.append((locus, counts[1], counts[0], len(evidence) - len(observations), score,
                        "/".join(map(str, roots)), sum(forced for _, forced in changes.values())))
        edges.extend((locus, ";".join(tip_set(node)), direction, forced) for node, (direction, forced) in changes.items())
    write_table(out / "motif_segment_summary.tsv", "locus intact deleted unresolved minimum_changes root_states forced_edges", summary)
    write_table(out / "motif_segment_edges.tsv", "locus descendants direction forced", edges)


def shared_deletions(detail, catalog):
    """Find a CIGAR deletion interval reported at both a motif and a TE locus."""
    features = defaultdict(list)
    for isolate, locus, mode, state, _, _, _, deletions in detail:
        if state != "deleted":
            continue
        for gap in deletions.split(";"):
            interval, support = gap.rsplit(":", 1)
            key = (mode, isolate, catalog[locus]["chrom"], interval)
            features[key].append((locus, catalog[locus]["feature_type"], support))
    for key, members in sorted(features.items()):
        kinds = {kind for _, kind, _ in members}
        if "motif" in kinds and kinds & TERMINAL_CONTROL:
            for locus, kind, support in members:
                yield (*key, locus, kind, support)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("catalog", "call-dir", "bam-manifest", "tree", "out"):
        p.add_argument(f"--{arg}", type=Path, required=True)
    p.add_argument("--flanks", type=Path, help="reference-flank uniqueness table")
    args = p.parse_args()
    catalog = {row["locus"]: row for row in rows(args.catalog)}
    isolates = {row["isolate"] for row in rows(args.bam_manifest)}
    tree = Phylo.read(args.tree, "newick")
    if isolates - set(tip_set(tree.root)):
        raise ValueError("A sampled isolate is missing from the tree")
    calls = defaultdict(dict)
    detail = []
    for isolate in sorted(isolates):
        for row in rows(args.call_dir / f"{isolate}.tsv"):
            mode, locus, state = (row[k] for k in ("mode", "locus", "state"))
            if row["isolate"] != isolate or locus not in catalog or isolate in calls[mode, locus]:
                raise ValueError(f"Unexpected or duplicate genotype for {isolate} at {mode} {locus}")
            calls[mode, locus][isolate] = state
            detail.append(tuple(row.values()))
    expected = {(mode, locus) for mode, *_ in MODES for locus in catalog}
    if set(calls) != expected or any(set(cells) != isolates for cells in calls.values()):
        raise ValueError("Incomplete call matrix")
    args.out.mkdir(parents=True, exist_ok=True)
    write_table(args.out / "genotypes.tsv", "isolate locus mode state intact_reads deletion_reads other_spans deletion_intervals", detail)
    sensitivity = {}
    if args.flanks:
        unique = {row["locus"] for row in rows(args.flanks) if row["both_unique"] == "True"}
        sensitivity = {(f"{mode}_unique", locus): cells for (mode, locus), cells in calls.items() if locus in unique}
    summarize_calls(catalog, calls | sensitivity, tree, args.out)
    project_segment_history(catalog, calls, tree, args.out)
    write_table(args.out / "co_deleted_features.tsv", "mode isolate chrom deletion_interval locus feature_type supporting_reads",
                shared_deletions(detail, catalog))


if __name__ == "__main__":
    main()
