#!/usr/bin/env python3
"""Break-call matrix for all Illumina-WGS O. tipulae isolates (#337).

Subcommands
  depth      (Farm22, per isolate) local depth at each CEW1 canonical site and chromosome mean depth.
  summarise  (local) combine per-isolate calls and depth into the 42 x 12 matrix, the consistency
             check against the 21-isolate audit (audit252_full_cew1_masked.tsv), and summary counts.

Call classes follow p2d_full_cew1_break_caller.py; "non-canonical" is written as "non_canonical".
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

WINDOW_BP = 100
CALL_ORDER = ["canonical", "canonical_plus_alt", "canonical_low_mapq", "non_canonical", "unresolved"]
ENDS = ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]
MATRIX_FIELDS = [
    "strain", "end", "call", "canon_pos", "at_canon_mq20", "at_canon_all", "top_nc_pos", "top_nc_cnt",
    "wrong_side_mq20", "masked_hits_mq20", "local_depth_mean", "chrom_mean_depth", "local_to_chrom_depth",
    "has_assembly",
]


def read_tsv(path: Path) -> list[dict]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def norm_call(call: str) -> str:
    return call.replace("non-canonical", "non_canonical")


def cmd_depth(args: argparse.Namespace) -> None:
    calls = read_tsv(args.calls)
    chrom_mean: dict[str, float] = {}
    with args.coverage.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            chrom_mean[fields[0]] = float(fields[6])  # samtools coverage meandepth

    sites = defaultdict(list)  # chrom -> [(end, canon_pos)]
    for row in calls:
        sites[row["end"].split("-")[0]].append((row["end"], int(row["canon_pos"])))
    sums = {row["end"]: [0, 0] for row in calls}
    with args.depth.open() as fh:
        for line in fh:
            chrom, pos, depth = line.split("\t")[:3]
            for end, centre in sites.get(chrom, ()):
                if abs(int(pos) - centre) <= WINDOW_BP:
                    sums[end][0] += int(depth)
                    sums[end][1] += 1

    rows = []
    for row in calls:
        end = row["end"]
        chrom = end.split("-")[0]
        total, n = sums[end]
        local = total / n if n else 0.0
        cm = chrom_mean.get(chrom, 0.0)
        rows.append({
            "strain": row["strain"], "end": end, "chrom": chrom, "canon_pos": row["canon_pos"],
            "n_positions": n, "local_depth_mean": f"{local:.3f}",
            "chrom_mean_depth": f"{cm:.3f}",
            "local_to_chrom_depth": f"{(local / cm if cm else 0.0):.3f}",
        })
    write_tsv(args.out, ["strain", "end", "chrom", "canon_pos", "n_positions", "local_depth_mean",
                         "chrom_mean_depth", "local_to_chrom_depth"], rows)


def load_audit(path: Path) -> dict[tuple[str, str], dict]:
    return {(r["strain"], r["end"]): r for r in read_tsv(path)}


def registry_illumina_isolates(registry: Path) -> dict[str, bool]:
    """isolate_id -> has_assembly, for isolates with Illumina WGS datasets."""
    data = json.loads(registry.read_text())
    out = {}
    for iso in data["isolates"]:
        ill = [s for s in iso["sequencing_datasets"]
               if s["platform"].startswith("ILLUMINA") and s["assay"] == "WGS"]
        if ill:
            out[iso["isolate_id"]] = bool(iso["assemblies"])
    return out


def cmd_summarise(args: argparse.Namespace) -> None:
    strains = [s.strip() for s in args.strains.read_text().splitlines() if s.strip()]
    registry = registry_illumina_isolates(args.registry)
    if set(strains) != set(registry):
        raise SystemExit(f"strain list != registry Illumina WGS set: {set(strains) ^ set(registry)}")

    matrix = []
    for st in strains:
        calls = {r["end"]: r for r in read_tsv(args.per_strain / f"{st}.calls.tsv")}
        depth = {r["end"]: r for r in read_tsv(args.per_strain / f"{st}.depth.tsv")}
        for end in ENDS:
            c, d = calls[end], depth[end]
            matrix.append({
                "strain": st, "end": end, "call": norm_call(c["call"]), "canon_pos": c["canon_pos"],
                "at_canon_mq20": c["at_canon_mq20"], "at_canon_all": c["at_canon_all"],
                "top_nc_pos": c["top_nc_pos"], "top_nc_cnt": c["top_nc_cnt"],
                "wrong_side_mq20": c["wrong_side_mq20"], "masked_hits_mq20": c["masked_hits_mq20"],
                "local_depth_mean": d["local_depth_mean"], "chrom_mean_depth": d["chrom_mean_depth"],
                "local_to_chrom_depth": d["local_to_chrom_depth"],
                "has_assembly": str(registry[st]).lower(),
            })
    write_tsv(args.out_dir / "matrix_42x12.tsv", MATRIX_FIELDS, matrix)

    audit = load_audit(args.audit)
    mat = {(r["strain"], r["end"]): r for r in matrix}
    cons_fields = ["strain", "end", "illumina_call", "audit_call", "call_agrees",
                   "at_canon_mq20_illumina", "at_canon_mq20_audit", "top_nc_pos_illumina",
                   "top_nc_pos_audit", "top_nc_cnt_illumina", "top_nc_cnt_audit", "all_fields_agree"]
    cons = []
    for (st, end), a in sorted(audit.items(), key=lambda kv: (kv[0][0], ENDS.index(kv[0][1]))):
        if (st, end) not in mat:
            continue
        m = mat[(st, end)]
        call_ok = m["call"] == norm_call(a["call"])
        all_ok = call_ok and all(m[k] == a[k] for k in ("at_canon_mq20", "at_canon_all", "top_nc_pos", "top_nc_cnt"))
        cons.append({
            "strain": st, "end": end, "illumina_call": m["call"], "audit_call": norm_call(a["call"]),
            "call_agrees": str(call_ok).lower(),
            "at_canon_mq20_illumina": m["at_canon_mq20"], "at_canon_mq20_audit": a["at_canon_mq20"],
            "top_nc_pos_illumina": m["top_nc_pos"], "top_nc_pos_audit": a["top_nc_pos"],
            "top_nc_cnt_illumina": m["top_nc_cnt"], "top_nc_cnt_audit": a["top_nc_cnt"],
            "all_fields_agree": str(all_ok).lower(),
        })
    write_tsv(args.out_dir / "consistency_vs_audit252.tsv", cons_fields, cons)

    summary = []
    counts = Counter(r["call"] for r in matrix)
    for cls in CALL_ORDER:
        summary.append({"section": "call_counts_all_504", "key": cls, "value": counts.get(cls, 0)})
    for flag in ("true", "false"):
        sub = Counter(r["call"] for r in matrix if r["has_assembly"] == flag)
        for cls in CALL_ORDER:
            summary.append({"section": f"call_counts_has_assembly_{flag}", "key": cls,
                            "value": sub.get(cls, 0)})
    summary.append({"section": "consistency", "key": "pairs_compared", "value": len(cons)})
    summary.append({"section": "consistency", "key": "call_agree",
                    "value": sum(r["call_agrees"] == "true" for r in cons)})
    summary.append({"section": "consistency", "key": "all_fields_agree",
                    "value": sum(r["all_fields_agree"] == "true" for r in cons)})
    for r in matrix:
        if r["call"] == "non_canonical":
            summary.append({"section": "non_canonical", "key": f"{r['strain']}:{r['end']}",
                            "value": f"pos={r['top_nc_pos']} reads={r['top_nc_cnt']} "
                                     f"canon_reads={r['at_canon_mq20']}"})
    write_tsv(args.out_dir / "summary.tsv", ["section", "key", "value"], summary)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("depth")
    d.add_argument("--calls", type=Path, required=True)
    d.add_argument("--coverage", type=Path, required=True)
    d.add_argument("--depth", type=Path, required=True)
    d.add_argument("--out", type=Path, required=True)
    d.set_defaults(func=cmd_depth)

    s = sub.add_parser("summarise")
    s.add_argument("--strains", type=Path, required=True)
    s.add_argument("--registry", type=Path, required=True)
    s.add_argument("--per-strain", type=Path, required=True)
    s.add_argument("--audit", type=Path, required=True)
    s.add_argument("--out-dir", type=Path, required=True)
    s.set_defaults(func=cmd_summarise)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
