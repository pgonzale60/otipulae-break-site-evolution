#!/usr/bin/env python3
"""T9 and T4/L2 analyses for the GRS block boundaries and SFE motif positions.

T9: distance from each shared-block boundary (boundaries.tsv, non-internal rows)
    to the nearest genome-wide SFE FIMO hit with score >= T_SFE, compared with a
    per-boundary uniform-position nulls (genome-wide on the contig, and +/-50 kb).
T4/L2: groups among the 12 Table S6 END-seq alternative SFEs (sequence identity),
    overlap of those sites with the three CEW1 end-unit A copies, and the
    name-level overlap of the Table S6 strain columns with the 21-isolate panel.

Stdlib only. Inputs are in <out>/inputs/, outputs are written to <out>/.
"""
import argparse
import csv
import hashlib
import random
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "results/UNFROZEN/popgen/break_motif_origin/t9_t4_sfe_blocks"
INP = OUT / "inputs"
T_SFE = 23.1743          # lowest END-seq alternative score (M1 endseq_alternatives_recovery)
LOCAL_WINDOW = 50000    # bp, local null radius around each boundary
WINDOW = 200             # bp half-window for "near SFE"
N_NULL = 1000
SEED = 20260101
GROUP_IDENTITY = 0.85    # single-linkage threshold for alt-SFE groups
CANONICAL = {            # canonical CEW1 break sites (bp)
    "I-L": ("I", 27184), "II-L": ("II", 25179), "III-L": ("III", 16298),
    "IV-L": ("IV", 39782), "V-L": ("V", 30663), "X-L": ("X", 51845),
    "I-R": ("I", 8860880), "II-R": ("II", 8999760), "III-R": ("III", 9596329),
    "IV-R": ("IV", 11179847), "V-R": ("V", 10783456), "X-R": ("X", 11175685),
}


S6_MD5 = "eee2d78a9a48ed3b9d3c2fa2ea068d40"  # Dockendorff 2022 mmc7.xlsx, as pinned in PR #326
S6_SHEET = "Table S6. 399 SFEs"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def col_index(ref):
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group():
        n = n * 26 + ord(ch) - 64
    return n - 1


def read_s6(path):
    """Table S6 (mmc7.xlsx) as a list of dicts keyed by the header row. Local file only."""
    got = hashlib.md5(open(path, "rb").read()).hexdigest()
    if got != S6_MD5:
        raise SystemExit(f"md5 mismatch for {path}: {got}")
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(NS + "si"):
            shared.append("".join(t.text or "" for t in si.iter(NS + "t")))
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    rmap = {r.get("Id"): r.get("Target") for r in rels}
    target = next(s for s in wb.iter(NS + "sheet") if s.get("name") == S6_SHEET)
    t = rmap[target.get(RID)].lstrip("/")
    t = t if t.startswith("xl/") else "xl/" + t
    rows = []
    for r in ET.fromstring(z.read(t)).iter(NS + "row"):
        row = {}
        for c in r.iter(NS + "c"):
            v = c.find(NS + "v")
            if c.get("t") == "s" and v is not None:
                val = shared[int(v.text)]
            elif c.get("t") == "inlineStr":
                val = "".join(x.text or "" for x in c.iter(NS + "t"))
            else:
                val = v.text if v is not None else ""
            row[col_index(c.get("r"))] = val
        if row:
            rows.append([row.get(i, "") for i in range(max(row) + 1)])
    header = rows[0]
    return [dict(zip(header, r + [""] * (len(header) - len(r)))) for r in rows[1:]]


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


# ---------- inputs ----------
def load_hits():
    hits = {}
    with open(INP / "sfe_hits_ge23.raw.tsv") as fh:
        for line in fh:
            s, c, a, b, strand, score, p, seq = line.rstrip("\n").split("\t")
            if float(score) >= T_SFE:
                hits.setdefault((s, c), []).append((int(a), int(b), float(score), strand, seq))
    return hits


def load_contig_lengths():
    lens = {}
    with open(INP / "contig_lengths.tsv") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 3:
                lens[(parts[0], parts[1])] = int(parts[2])
    return lens


def dist_to_hits(pos, intervals):
    best = None
    for a, b, *_ in intervals:
        d = 0 if a <= pos <= b else min(abs(pos - a), abs(pos - b))
        if best is None or d < best[0]:
            best = (d, a, b)
    return best


# ---------- T9 ----------
def null_count(rs, hits, lens, rng, local):
    """Count boundaries within WINDOW of an SFE hit when each is moved at random."""
    n = 0
    for x in rs:
        key = (x["strain"], x["contig"])
        L = lens[key]
        if local is None:
            p = rng.randint(1, L)
        else:
            p = rng.randint(max(1, x["contig_pos"] - local), min(L, x["contig_pos"] + local))
        d = dist_to_hits(p, hits.get(key, []))
        if d is not None and d[0] <= WINDOW:
            n += 1
    return n


def t9(hits, lens):
    rows = [r for r in read_tsv(INP / "boundaries.tsv") if r["type"] != "internal" and r["contig_pos"]]
    out = []
    for r in rows:
        key = (r["strain"], r["contig"])
        pos = int(r["contig_pos"])
        best = dist_to_hits(pos, hits.get(key, []))
        out.append({
            "strain": r["strain"], "end": r["end"], "contig": r["contig"], "contig_pos": pos,
            "type": r["type"], "clean": r["clean"], "block_id": r["block_id"],
            "dist_to_break": r["dist_to_break"],
            "nearest_sfe_dist_bp": "" if best is None else best[0],
            "nearest_sfe_start": "" if best is None else best[1],
            "nearest_sfe_stop": "" if best is None else best[2],
            "within_window": "" if best is None else int(best[0] <= WINDOW),
        })

    def groups(rs):
        return {
            "all_nonint": rs,
            "clean_1": [x for x in rs if x["clean"] == "1"],
            "SHARED|OTHER_ENDS": [x for x in rs if x["type"] == "SHARED|OTHER_ENDS"],
            "SHARED|PRIVATE": [x for x in rs if x["type"] == "SHARED|PRIVATE"],
            "OTHER_ENDS|PRIVATE": [x for x in rs if x["type"] == "OTHER_ENDS|PRIVATE"],
        }

    rng = random.Random(SEED)
    summary = []
    for name, rs in groups(out).items():
        if not rs:
            continue
        obs = sum(1 for x in rs if x["within_window"] == 1)
        # nulls: each boundary moved to a uniform random position (genome-wide on its
        # contig, or within +/-LOCAL_WINDOW of its own position)
        null_g = [null_count(rs, hits, lens, rng, None) for _ in range(N_NULL)]
        null_l = [null_count(rs, hits, lens, rng, LOCAL_WINDOW) for _ in range(N_NULL)]
        exp = statistics.mean(null_g)
        exp_l = statistics.mean(null_l)
        p_enr = sum(1 for v in null_g if v >= obs) / N_NULL
        p_dep = sum(1 for v in null_g if v <= obs) / N_NULL
        p_enr_l = sum(1 for v in null_l if v >= obs) / N_NULL
        p_dep_l = sum(1 for v in null_l if v <= obs) / N_NULL
        dists = [x["nearest_sfe_dist_bp"] for x in rs if x["nearest_sfe_dist_bp"] != ""]
        summary.append({
            "group": name, "n": len(rs), "n_within_200bp": obs,
            "null_genomewide_mean": round(exp, 3), "p_enrich_genomewide": round(p_enr, 4),
            "p_deplete_genomewide": round(p_dep, 4),
            "null_local50kb_mean": round(exp_l, 3), "p_enrich_local50kb": round(p_enr_l, 4),
            "p_deplete_local50kb": round(p_dep_l, 4),
            "median_nearest_sfe_bp": statistics.median(dists) if dists else "",
        })
    return out, summary


def t9_canonical(hits):
    rows = []
    for end, (chrom, pos) in CANONICAL.items():
        best = dist_to_hits(pos, hits.get(("CEW1", chrom), []))
        rows.append({"end": end, "chrom": chrom, "break_bp": pos,
                     "nearest_sfe_dist_bp": best[0], "nearest_sfe_start": best[1], "nearest_sfe_stop": best[2]})
    return rows


# ---------- T4 / L2 ----------
def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))[::-1]


def nw_identity(a, b, match=1, mismatch=-1, gap=-2):
    """Global alignment identity: matches / alignment length (linear gap)."""
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        S[i][0] = i * gap
    for j in range(1, m + 1):
        S[0][j] = j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if a[i - 1] == b[j - 1] else mismatch
            S[i][j] = max(S[i - 1][j - 1] + s, S[i - 1][j] + gap, S[i][j - 1] + gap)
    i, j, matches, length = n, m, 0, 0
    while i > 0 or j > 0:
        if i > 0 and j > 0 and S[i][j] == S[i - 1][j - 1] + (match if a[i - 1] == b[j - 1] else mismatch):
            matches += a[i - 1] == b[j - 1]
            i, j = i - 1, j - 1
        elif i > 0 and S[i][j] == S[i - 1][j] + gap:
            i -= 1
        else:
            j -= 1
        length += 1
    return matches / length


def best_ungapped(query, subject):
    """Best ungapped identity of query against any window of subject, both strands."""
    best = (0.0, -1, "")
    q = query.upper()
    for strand, s in (("+", subject.upper()), ("-", revcomp(subject.upper()))):
        L = len(q)
        for k in range(0, len(s) - L + 1):
            w = s[k:k + L]
            ident = sum(1 for x, y in zip(q, w) if x == y) / L
            if ident > best[0]:
                best = (ident, k, strand)
    return best


def cluster(names, ident):
    parent = {n: n for n in names}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if ident[(a, b)] >= GROUP_IDENTITY:
                parent[find(a)] = find(b)
    roots = {}
    labels = {}
    for n in names:
        r = find(n)
        roots.setdefault(r, len(roots) + 1)
        labels[n] = f"G{roots[r]}"
    return labels


def t4(hits, s6):
    alt = [r for r in s6 if r["END-seq detected alternative site"].strip()]
    seqs = {r["SFE Name"]: r["sequence (stranded)"].strip().upper() for r in alt}
    names = [r["SFE Name"] for r in alt]
    ident = {}
    for i, a in enumerate(names):
        for b in names[i:]:
            v = nw_identity(seqs[a], seqs[b])
            ident[(a, b)] = ident[(b, a)] = v
    labels = cluster(names, ident)

    copies = read_tsv(INP / "cew1_endunitA_copies_flank100.tsv")

    alt_rows = []
    for r in alt:
        name = r["SFE Name"]
        chrom = r["chr"].replace("chr", "")
        pos = int(r["start"])
        in_copy = [c["copy"] for c in copies if c["contig"] == chrom and int(c["start"]) <= pos <= int(c["end"])]
        best_other = max((ident[(name, o)] for o in names if o != name), default=0.0)
        sc = [s for a, b, s, _, _ in hits.get(("CEW1", chrom), []) if a <= pos <= b]
        alt_rows.append({
            "s6_name": name, "chrom": chrom, "pos": pos, "strand": r["strand"],
            "endseq_alt_id": r["END-seq detected alternative site"], "sequence": seqs[name],
            "group": labels[name], "max_identity_other_site": round(best_other, 3),
            "fimo_score_ge_T_at_site": max(sc) if sc else "",
            "in_endunitA_copy": ";".join(in_copy),
        })

    id_rows = []
    for a in names:
        row = {"s6_name": a}
        for b in names:
            row[b] = round(ident[(a, b)], 3)
        id_rows.append(row)

    # end unit A copies vs each alt-SFE group sequence (ungapped, best window)
    copy_rows = []
    for c in copies:
        flank = c["seq_flank100"].upper()
        core_len = int(c["end"]) - int(c["start"]) + 1
        cs_hits = [h for h in hits.get(("CEW1", c["contig"]), [])
                   if h[0] <= int(c["end"]) and h[1] >= int(c["start"])]
        best_fimo = max((h[2] for h in cs_hits), default=None)
        for r in alt_rows:
            ident_w, k, strand = best_ungapped(seqs[r["s6_name"]], flank)
            copy_rows.append({
                "copy": c["copy"], "contig": c["contig"], "copy_start": c["start"], "copy_end": c["end"],
                "copy_len": core_len, "s6_name": r["s6_name"], "group": r["group"],
                "best_ungapped_identity_flank100": round(ident_w, 3), "strand": strand,
                "copy_max_fimo_ge_T": best_fimo if best_fimo is not None else "",
                "site_inside_copy": int(bool(r["in_endunitA_copy"]) and c["copy"] in r["in_endunitA_copy"]),
            })
    return alt_rows, id_rows, copy_rows, labels


def strain_overlap(s6):
    cols = list(s6[0].keys())
    felix = [c for c in cols[12:] if c not in ("CEW1", "CEW1_germ")]
    panel = sorted({c for c in (k[0] for k in read_tsv_strain_lengths())})
    shared = [s for s in panel if s in felix]
    rows = [{"s6_column": c, "in_panel_name_level": int(c in panel)} for c in felix]
    return rows, felix, panel, shared


def read_tsv_strain_lengths():
    with open(INP / "contig_lengths.tsv") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 3:
                yield (parts[0], parts[1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s6", required=True, help="Dockendorff 2022 Table S6 (mmc7.xlsx), local copy")
    args = ap.parse_args()
    s6 = read_s6(args.s6)
    hits = load_hits()
    lens = load_contig_lengths()

    b_rows, t9_sum = t9(hits, lens)
    write_tsv(OUT / "t9_boundary_sfe_distance.tsv", b_rows,
              ["strain", "end", "contig", "contig_pos", "type", "clean", "block_id", "dist_to_break",
               "nearest_sfe_dist_bp", "nearest_sfe_start", "nearest_sfe_stop", "within_window"])
    write_tsv(OUT / "t9_summary.tsv", t9_sum,
              ["group", "n", "n_within_200bp", "null_mean", "obs_over_null", "p_enrich", "p_deplete",
               "median_nearest_sfe_bp"])
    write_tsv(OUT / "t9_canonical_break_sfe.tsv", t9_canonical(hits),
              ["end", "chrom", "break_bp", "nearest_sfe_dist_bp", "nearest_sfe_start", "nearest_sfe_stop"])

    alt_rows, id_rows, copy_rows, labels = t4(hits, s6)
    write_tsv(OUT / "t4_altsite_groups.tsv", alt_rows,
              ["s6_name", "endseq_alt_id", "chrom", "pos", "strand", "sequence", "group",
               "max_identity_other_site", "fimo_score_ge_T_at_site", "in_endunitA_copy"])
    write_tsv(OUT / "t4_altsite_identity_matrix.tsv", id_rows,
              ["s6_name"] + [r["s6_name"] for r in alt_rows])
    write_tsv(OUT / "t4_endunitA_vs_altsites.tsv", copy_rows,
              ["copy", "contig", "copy_start", "copy_end", "copy_len", "s6_name", "group",
               "best_ungapped_identity_flank100", "strand", "copy_max_fimo_ge_T", "site_inside_copy"])
    ov_rows, felix, panel, shared = strain_overlap(s6)
    write_tsv(OUT / "t4_strain_overlap.tsv", ov_rows, ["s6_column", "in_panel_name_level"])

    print("T9 summary:")
    for r in t9_sum:
        print(r)
    print("T4 alt-site groups:", {r["s6_name"]: r["group"] for r in alt_rows})
    print("T4 sites inside endunitA copies:", [(r["s6_name"], r["in_endunitA_copy"]) for r in alt_rows])
    print("Felix S6 strain columns:", len(felix), "panel strains:", len(panel), "shared name-level:", shared)


if __name__ == "__main__":
    main()
