#!/usr/bin/env python3
"""Round 5 (#98): DF5110 IV-L / V-L structure from its own assembly (local tables from Farm22 copies).
usage: site_usage_round5.py RAW   (RAW has r1p2/own/DF5110.asm_vs_1p2.paf, df/healed.tsv, df/seqs.fa, clip_matches.tsv, reads/*.tsv)
Writes into somatic_end/ivl_round5/: df5110_structure_blocks.tsv, df5110_ont_healed_junctions.tsv, df5110_clip_matches.tsv,
df5110_iv_l3_block_search.tsv, df5110_33mer_allele.tsv, reads_on_df5110_arrangement.tsv (if reads/*.tsv exist)."""
import csv
import shutil
import sys
from pathlib import Path

sys.path.insert(0, "scripts/popgen")
BM = Path("results/UNFROZEN/popgen/break_motif_origin")
OUT = BM / "site_usage_matrix/somatic_end/ivl_round5"
raw = Path(sys.argv[1])


def tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(name, rows, fields=None):
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields or list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


short = lambda c: c.split("|")[-1]
blocks = []
for l in open(raw / "r1p2/own/DF5110.asm_vs_1p2.paf"):
    f = l.rstrip("\n").split("\t")
    blocks.append({"contig": short(f[0]), "contig_len": int(f[1]), "qs": int(f[2]), "qe": int(f[3]), "strand": f[4], "chrom_1p2": f[5], "ts": int(f[7]),
                   "te": int(f[8]), "aln_bp": int(f[10]), "mapq": int(f[11])})
rows = [dict(b, contig_span=f"{b['qs']}-{b['qe']}", ref_span=f"{b['chrom_1p2']}:{b['ts']}-{b['te']}") for b in blocks
        if b["contig"] in ("JASJZA010000004.1", "JASJZA010000005.1") and b["qs"] < 20000 and b["aln_bp"] >= 90]
rows.sort(key=lambda r: (r["contig"], r["qs"]))
wr("df5110_structure_blocks.tsv", [{k: r[k] for k in ("contig", "contig_span", "strand", "ref_span", "aln_bp", "mapq")} for r in rows])
# IV-L.3-type block search: any block (>= 90 bp) overlapping the IV-L.3 inner flank region IV:26,000-28,500 or the V-L.4/V-L.2 flanks
chk = []
for name, chrom, lo, hi in (("IV-L.3 inner flank (IV:26,000-28,500)", "IV", 26000, 28500), ("V-L.4 inner (V:21,000-23,600)", "V", 21000, 23600),
                            ("V-L.2 inner (V:26,000-28,500)", "V", 26000, 28500), ("IV outward DNA (IV:16,800-25,500)", "IV", 16800, 25500),
                            ("I-L.2 region (I:20,000-27,000)", "I", 20000, 27000)):
    hit = [b for b in blocks if b["chrom_1p2"] == chrom and b["ts"] < hi and b["te"] > lo and b["aln_bp"] >= 90]
    chk.append({"query_region_on_1p2": name, "n_blocks_ge90bp": len(hit),
                "blocks": "; ".join(f"{b['contig'][-9:-2]}:{b['qs']}-{b['qe']} ({b['chrom_1p2']}:{b['ts']}-{b['te']}, {b['strand']}, {b['aln_bp']} bp)" for b in hit) or "none"})
wr("df5110_iv_l3_block_search.tsv", chk)
shutil.copy(raw / "df/healed.tsv", OUT / "df5110_ont_healed_junctions.tsv")
shutil.copy(raw / "clip_matches.tsv", OUT / "df5110_clip_matches.tsv")
# 33-mer allele at DF5110's IV-L.1
from cbm_frame_1p2 import Scorer
sc = Scorer("configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme")
seq, n = {}, None
for l in open(raw / "df/seqs.fa"):
    l = l.strip()
    if l.startswith(">"):
        n = l[1:]
        seq[n] = ""
    else:
        seq[n] += l
c4 = seq["c4_0_3600"]
cew = "TTTAGGTATAGGCTTAGCCCAACCCTTATATAT"
i = c4.find("TTTAGGTATAGGCTTAGCCCAACCCTTATA")
al = c4[i:i + 33]
wr("df5110_33mer_allele.tsv", [
    {"sequence": "CEW1 IV-L.1 33-mer (IV:39,774-39,806, forward)", "allele": cew, "pwm_score": f"{sc.best(cew)[0]:.2f}", "note": "weakest site 28.06"},
    {"sequence": f"DF5110 contig 4 {i + 1}-{i + 33}", "allele": al, "pwm_score": f"{sc.best(al)[0]:.2f}",
     "note": "first 30 bp identical to CEW1; last 3 bp are the rearrangement breakpoint (IV:39,803 | foreign); healed ONT junction at contig 4 position 1,583"}])
rd = sorted((raw / "reads").glob("*.tsv")) if (raw / "reads").exists() else []
if rd:
    byiso = {}
    for f in rd:
        for r in tsv(f):
            byiso.setdefault(r["isolate"], {})[r["metric"]] = r["n"]
    keys = ["healed_c4_1570_1600", "healed_c4_1570_1600_mq20", "spanning_c4_breakpoint_1598_pm15", "spanning_c4_breakpoint_mq20", "nontelo_clip_left_c4_1590_1606",
            "nontelo_clip_right_c4_1590_1606", "healed_c5_start", "healed_c1_start"]
    from scipy.stats import nbinom
    calls = {(r["isolate"], r["end"]): r for r in tsv(BM / "site_usage_matrix/somatic_end/somatic_end_calls.tsv")}
    # pull + assembly-mapping efficiency from I-L.1 (contig 1 start) in the isolates whose I-L is canonical: healed reads here / healed reads at I-L.1 in the 1.2 remap
    ref_iso = ["DF5110", "JU177", "JU178", "JU2551"]
    eff = sum(int(byiso[i]["healed_c1_start"]) for i in ref_iso) / sum(int(calls[(i, "I-L")]["canonical_count"]) for i in ref_iso)
    K = 37.9  # pooled NB dispersion of the calibration (site_usage_somatic_end.py)
    out = []
    for i, m in sorted(byiso.items()):
        exp = float(calls[(i, "IV-L")]["canonical_expected"]) * eff
        n = int(m["healed_c4_1570_1600"])
        pl = nbinom.cdf(n, K, K / (K + exp)) - 0.5 * nbinom.pmf(n, K, K / (K + exp))
        out.append({"isolate": i, **{k: m.get(k, "NA") for k in keys}, "iv_l_expected_x_pull_efficiency": f"{exp:.1f}", "p_lower_healed_c4_1584": f"{pl:.2g}",
                    "other_healed_junctions_first6kb": "; ".join(f"{k[len('healed_junction_'):]}={v}" for k, v in m.items() if k.startswith("healed_junction_"))})
    wr("reads_on_df5110_arrangement.tsv", out)
    (OUT / "pull_efficiency.txt").write_text(f"healed reads at DF5110 contig 1 start / healed reads at I-L.1 in the 1.2 remap, DF5110+JU177+JU178+JU2551: {eff:.3f}\n")
