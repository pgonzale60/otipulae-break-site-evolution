#!/usr/bin/env python3
"""Remap healed (telomere-clipped) reads to nxOscTipu1.2 and to each isolate's own assembly (#98, Fig 3).

Farm22 subcommands (host python3 + pysam; minimap2/samtools/blastn through singularity):
  remap1p2   telomere-read BAM (vs 1.1) -> samtools fasta -> minimap2 -ax sr --secondary=yes -N 10 vs nxOscTipu1.2 (secondary kept; reads left unmapped by the
             preset are re-mapped with -k19 -w10, 'map_pass' 2) ->
             healed junctions (same definition/windows as p2d_full_cew1_break_caller.py) for every equal-best
             alignment (equal AS). One row per read: primary junction, all equal-best alternative loci/sites.
  ownasm     retained-side flanks of those reads (telomere clip removed) -> minimap2 -ax sr -N 10 vs the isolate's own
             assembly; where they land (contig, position, 1.2-equivalent chromosome end) and which site anchor
             (inner 1 kb flank of each of the 25 sites, blastn to the assembly) they sit on.
  compare1p1 per-read fate of each 1.1 healed junction in the 1.2 remap (site change / unmapped / not healed).
  anchors    write the 25 inner-flank (1 kb) site fasta (1.2 coordinates) and +-300 bp windows.
Local summaries: site_usage_remap_summary.py.
Site positions are native nxOscTipu1.2 (no lift). 'Equal-best' = alignments whose AS equals the read's best AS.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

SITE_WINDOW = 50
L_WIN, R_WIN = 100_000, 200_000
MIN_CLIP = 12
IMG = ("/lustre/scratch122/tol/teams/blaxter/users/pg17/singularity_cache/"
       "community.wave.seqera.io-library-hifiasm_abpoa_minimap2_samtools_python-7a9feac98901a9ac.img")
SING = f"singularity exec --cleanenv -B /lustre {IMG}"
BLAST = ("singularity exec --cleanenv -B /lustre /nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity/"
         "blast-2.17.0--d4fb881691596759.img")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def sh(cmd):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, fields, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_sites(path):
    out = []
    for r in read_tsv(path):
        out.append({"site_id": r["site_id"], "end": r["end"], "contig": r["contig"], "pos": int(r["pos_nxOscTipu1.2"]),
                    "canonical": r["canonical"] == "True"})
    return out


def read_fai(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path) if l.strip()}


def clip_info(aln, seq):
    """Return (left_telo_len, right_telo_len) of distal telomere clips (0 if none) for an alignment on seq."""
    from p2d_full_cew1_break_caller import has_junction_telomere
    ct = aln.cigartuples
    lt = rt = 0
    if ct[0][0] == 4 and ct[0][1] >= MIN_CLIP and has_junction_telomere(seq[: ct[0][1]], "L", min_clip_bp=MIN_CLIP):
        lt = ct[0][1]
    if ct[-1][0] == 4 and ct[-1][1] >= MIN_CLIP and has_junction_telomere(seq[-ct[-1][1]:], "R", min_clip_bp=MIN_CLIP):
        rt = ct[-1][1]
    return lt, rt


def groups(bam):
    cur, buf = None, []
    for a in bam.fetch(until_eof=True):
        if a.is_unmapped:
            continue
        if a.query_name != cur:
            if buf:
                yield cur, buf
            cur, buf = a.query_name, []
        buf.append(a)
    if buf:
        yield cur, buf


def score(a):
    return a.get_tag("AS") if a.has_tag("AS") else (a.get_tag("ms") if a.has_tag("ms") else 0)


# ------------------------------------------------------------------ remap1p2
def cmd_remap1p2(args):
    import pysam
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    iso = args.isolate
    reads, bam_out, bam2 = out / f"{iso}.telo_reads.fa", out / f"{iso}.1p2.bam", out / f"{iso}.1p2.pass2.bam"
    sh(f"{SING} samtools fasta -F 0x900 {args.bam} > {reads} 2> /dev/null")
    sh(f"{SING} minimap2 -ax sr --secondary=yes -N 10 -t {args.threads} {args.mmi} {reads} 2> {out}/{iso}.minimap2.log "
       f"| {SING} samtools view -b -o {bam_out} -")
    # pass 2: reads unmapped by the sr preset (seed filtering in low-complexity flanks) get a more sensitive k/w
    sh(f"{SING} samtools fasta -f 4 {bam_out} > {out}/{iso}.unmapped_pass1.fa 2> /dev/null")
    sh(f"{SING} minimap2 -ax sr -k 19 -w 10 --secondary=yes -N 10 -t {args.threads} {args.mmi_ref} {out}/{iso}.unmapped_pass1.fa "
       f"2> {out}/{iso}.minimap2.pass2.log | {SING} samtools view -b -F 4 -o {bam2} -")
    sites = load_sites(args.sites)
    by_end = defaultdict(list)
    for s in sites:
        by_end[s["end"]].append(s)
    clen = read_fai(args.fai)
    n_reads = sum(1 for l in open(reads) if l.startswith(">"))

    def end_of(chrom, side, pos):
        if side == "L" and pos < L_WIN:
            return f"{chrom}-L"
        if side == "R" and pos >= clen[chrom] - R_WIN:
            return f"{chrom}-R"
        return None

    def site_of(end, pos):
        near = [s for s in by_end[end] if abs(s["pos"] - pos) <= SITE_WINDOW]
        return min(near, key=lambda s: abs(s["pos"] - pos))["site_id"] if near else f"{end}.other"

    rows, flanks, n_mapped = [], [], 0
    for pas, bpath in ((1, bam_out), (2, bam2)):
        for name, alns in groups(pysam.AlignmentFile(str(bpath), "rb")):
            prim = next((a for a in alns if not a.is_secondary and not a.is_supplementary), None)
            if prim is None:
                continue
            n_mapped += 1
            s0 = prim.query_sequence
            cand = [a for a in alns if not a.is_supplementary]
            best = max(score(a) for a in cand)
            eq = [a for a in cand if score(a) == best]
            hits = []  # (aln, end, pos, side, seq)
            for a in eq:
                seq = s0 if a.is_reverse == prim.is_reverse else rc(s0)
                lt, rt = clip_info(a, seq)
                chrom = a.reference_name
                hit = None
                if lt:
                    e = end_of(chrom, "L", a.reference_start)
                    if e:
                        hit = (a, e, a.reference_start, "L", seq, lt)
                if rt and hit is None:
                    e = end_of(chrom, "R", a.reference_end)
                    if e:
                        hit = (a, e, a.reference_end, "R", seq, rt)
                if hit:
                    hits.append(hit)
            if not hits:
                continue
            rep = next((h for h in hits if h[0] is prim), hits[0])
            a, end, pos, side, seq, clip = rep
            cands = sorted({site_of(h[1], h[2]) for h in hits})
            alt = []
            for e_ in eq:
                h = next((h for h in hits if h[0] is e_), None)
                if h:
                    alt.append(f"{h[1]}:{h[2]}:{'-' if e_.is_reverse else '+'}:{site_of(h[1], h[2])}")
                else:
                    alt.append(f"{e_.reference_name}:{e_.reference_start}:{'-' if e_.is_reverse else '+'}:nonend")
            flank = seq[clip:] if side == "L" else seq[:-clip]
            # telomere side in the frame of the flank string as written
            fside = "left" if side == "L" else "right"
            rows.append({"isolate": iso, "read": name, "end": end, "chrom": a.reference_name, "pos": pos,
                         "orientation": side, "mapq": a.mapping_quality, "primary_is_hit": int(rep[0] is prim),
                         "site": site_of(end, pos), "n_equal_best": len(eq), "n_equal_best_healed": len(hits),
                         "unique": int(len(eq) == 1), "candidate_sites": ",".join(cands),
                         "alt_hits": ";".join(alt), "flank_len": len(flank), "AS": best, "map_pass": pas})
            flanks.append((f"{name}|{fside}", flank))
    fields = ["isolate", "read", "end", "chrom", "pos", "orientation", "mapq", "primary_is_hit", "site", "n_equal_best",
              "n_equal_best_healed", "unique", "candidate_sites", "alt_hits", "flank_len", "AS", "map_pass"]
    write_tsv(out / f"{iso}.junctions_1p2.tsv", fields, rows)
    with open(out / f"{iso}.flanks.fa", "w") as fh:
        for n, s in flanks:
            if s:
                fh.write(f">{n}\n{s}\n")
    with open(out / f"{iso}.remap_stats.tsv", "w") as fh:
        fh.write(f"isolate\ttelo_reads\tmapped_1p2\thealed_reads_1p2\thealed_from_pass2\n{iso}\t{n_reads}\t{n_mapped}\t{len(rows)}\t{sum(r['map_pass'] == 2 for r in rows)}\n")


# ------------------------------------------------------------------ anchors
def cmd_anchors(args):
    ref = {}
    name = None
    for l in open(args.ref):
        l = l.rstrip()
        if l.startswith(">"):
            name = l[1:].split()[0]
            ref[name] = []
        else:
            ref[name].append(l)
    ref = {k: "".join(v) for k, v in ref.items()}
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    flank = int(args.flank)
    with open(out / "site_inner_flanks.fa", "w") as fa, open(out / "site_windows_pm300.fa", "w") as wf:
        for s in load_sites(args.sites):
            seq, p = ref[s["contig"]], s["pos"]  # p is 1-based
            if s["end"].endswith("L"):
                inner = seq[p - 1: p - 1 + flank]
            else:
                inner = seq[p - flank: p]
            fa.write(f">{s['site_id']}\n{inner}\n")
            wf.write(f">{s['site_id']}_pm300 {s['contig']}:{p - 300}-{p + 300}\n{seq[p - 301: p + 300]}\n")


# ------------------------------------------------------------------ ownasm
def paf_records(path):
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        yield {"q": f[0], "ql": int(f[1]), "qs": int(f[2]), "qe": int(f[3]), "strand": f[4], "t": f[5], "tl": int(f[6]),
               "ts": int(f[7]), "te": int(f[8]), "nm": int(f[9]), "bl": int(f[10]), "mq": int(f[11])}


def cmd_ownasm(args):
    import pysam
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    iso = args.isolate
    pre = out / iso
    clen_ref = read_fai(args.fai)
    # 1. contig -> 1.2 collinearity
    sh(f"{SING} minimap2 -x asm20 -t {args.threads} --secondary=no {args.ref} {args.asm} > {pre}.asm_vs_1p2.paf 2> /dev/null")
    blocks = defaultdict(list)
    for r in paf_records(f"{pre}.asm_vs_1p2.paf"):
        if r["bl"] >= 5000:
            blocks[r["q"]].append(r)
    # 2. site anchors in the assembly: blastn of each site's inner flank (1 kb); anchor = extrapolated junction-side coordinate
    sh(f"{BLAST} makeblastdb -in {args.asm} -dbtype nucl -out {pre}.blastdb > /dev/null")
    sh(f"{BLAST} blastn -task megablast -evalue 1e-5 -dust no -soft_masking false -num_threads {args.threads} "
       f"-query {args.inner} -db {pre}.blastdb -outfmt '6 qseqid qlen sseqid pident length qstart qend sstart send' "
       f"> {pre}.anchors.blast.tsv")
    sites = {s["site_id"]: s for s in load_sites(args.sites)}
    anchors = defaultdict(list)  # contig -> [(site, pos)]
    arows = []
    clen = {}
    for l in open(args.asm_fai):
        f = l.split("\t")
        clen[f[0]] = int(f[1])
    seen = set()
    for l in open(f"{pre}.anchors.blast.tsv"):
        q, ql, t, pid, ln, qs, qe, ss, se = l.rstrip("\n").split("\t")
        ql, ln, qs, qe, ss, se, pid = int(ql), int(ln), int(qs), int(qe), int(ss), int(se), float(pid)
        if ln < 100 or pid < 90:
            continue
        s = sites[q]
        plus = se >= ss
        if s["end"].endswith("L"):  # junction at query start (qs - 1 bases before the HSP)
            apos = (min(ss, se) - 1 - (qs - 1)) if plus else (max(ss, se) + (qs - 1))
        else:  # junction at query end
            apos = (max(ss, se) + (ql - qe)) if plus else (min(ss, se) - 1 - (ql - qe))
        key = (q, t, apos // 40)
        if key in seen:
            continue
        seen.add(key)
        anchors[t].append((q, apos))
        arows.append({"isolate": iso, "site_id": q, "contig": t, "strand": "+" if plus else "-", "anchor_pos": apos,
                      "contig_len": clen[t], "dist_to_contig_start": apos, "dist_to_contig_end": clen[t] - apos,
                      "aligned_bp": ln, "identity": f"{pid / 100:.3f}", "mapq": "NA"})
    write_tsv(f"{pre}.site_anchors.tsv", ["isolate", "site_id", "contig", "strand", "anchor_pos", "contig_len",
                                           "dist_to_contig_start", "dist_to_contig_end", "aligned_bp", "identity", "mapq"], arows)

    def ref_equiv(contig, x):
        best = None
        for b in blocks.get(contig, ()):
            d = 0 if b["qs"] <= x <= b["qe"] else min(abs(x - b["qs"]), abs(x - b["qe"]))
            if best is None or d < best[0]:
                best = (d, b)
        if best is None or best[0] > 20000:
            return None
        d, b = best
        xx = min(max(x, b["qs"]), b["qe"])
        frac = (xx - b["qs"]) / max(1, b["qe"] - b["qs"])
        t = b["ts"] + frac * (b["te"] - b["ts"]) if b["strand"] == "+" else b["te"] - frac * (b["te"] - b["ts"])
        return b["t"], int(t), d

    # 3. flank landing
    sh(f"{SING} minimap2 -ax sr --secondary=yes -N 10 -t {args.threads} {args.asm} {args.flanks} 2> {pre}.flanks.minimap2.log "
       f"| {SING} samtools view -b -F 4 -o {pre}.flanks.bam -")
    side_of = {}
    for l in open(args.flanks):
        if l.startswith(">"):
            n = l[1:].strip()
            side_of[n.split("|")[0]] = n.split("|")[1]
    flank_len = {}
    cur = None
    for l in open(args.flanks):
        if l.startswith(">"):
            cur = l[1:].strip().split("|")[0]
        else:
            flank_len[cur] = len(l.strip())
    rows, mapped = [], set()
    with pysam.AlignmentFile(f"{pre}.flanks.bam", "rb") as bam:
        for name, alns in groups(bam):
            name = name.split("|")[0]
            cand = [a for a in alns if not a.is_supplementary]
            if not cand:
                continue
            mapped.add(name)
            best = max(score(a) for a in cand)
            eq = [a for a in cand if score(a) == best]
            tside = side_of[name]
            for a in eq:
                left_tel = (tside == "left") != a.is_reverse  # telomere at target-left of the alignment?
                jpos = a.reference_start if left_tel else a.reference_end
                c = a.reference_name
                lab = [s for s, p in anchors.get(c, ()) if abs(p - jpos) <= SITE_WINDOW]
                re_ = ref_equiv(c, jpos)
                end_impl = "NA"
                if re_:
                    chrom, t, d = re_
                    if t < 300_000:
                        end_impl = f"{chrom}-L"
                    elif t > clen_ref[chrom] - 300_000:
                        end_impl = f"{chrom}-R"
                    else:
                        end_impl = f"{chrom}-internal"
                rows.append({"isolate": iso, "read": name, "n_equal_best_own": len(eq), "contig": c, "junction_pos": jpos,
                             "strand": "-" if a.is_reverse else "+", "mapq": a.mapping_quality, "flank_len": flank_len[name],
                             "contig_len": clen[c], "dist_to_contig_start": jpos, "dist_to_contig_end": clen[c] - jpos,
                             "anchor_sites": ",".join(sorted(set(lab))) if lab else "none",
                             "ref_equiv": f"{re_[0]}:{re_[1]}" if re_ else "NA",
                             "ref_equiv_gap_bp": re_[2] if re_ else "NA", "implied_end": end_impl})
    unmapped = [n for n in flank_len if n not in mapped]
    for n in unmapped:
        rows.append({"isolate": iso, "read": n, "n_equal_best_own": 0, "contig": "unmapped", "junction_pos": "NA",
                     "strand": "NA", "mapq": "NA", "flank_len": flank_len[n], "contig_len": "NA",
                     "dist_to_contig_start": "NA", "dist_to_contig_end": "NA", "anchor_sites": "NA", "ref_equiv": "NA",
                     "ref_equiv_gap_bp": "NA", "implied_end": "NA"})
    write_tsv(f"{pre}.flank_landing.tsv", ["isolate", "read", "n_equal_best_own", "contig", "junction_pos", "strand", "mapq",
                                            "flank_len", "contig_len", "dist_to_contig_start", "dist_to_contig_end",
                                            "anchor_sites", "ref_equiv", "ref_equiv_gap_bp", "implied_end"], rows)
    # contig summary: chromosome and span of each contig vs 1.2
    crow = []
    for c, bl in blocks.items():
        tot = Counter()
        for b in bl:
            tot[b["t"]] += b["bl"]
        chrom = tot.most_common(1)[0][0]
        bb = [b for b in bl if b["t"] == chrom]
        crow.append({"isolate": iso, "contig": c, "contig_len": clen[c], "main_chrom": chrom,
                     "aligned_bp_main": tot[chrom], "strand_main": max(bb, key=lambda b: b["bl"])["strand"],
                     "ref_span_start": min(b["ts"] for b in bb), "ref_span_end": max(b["te"] for b in bb)})
    write_tsv(f"{pre}.contig_map.tsv", ["isolate", "contig", "contig_len", "main_chrom", "aligned_bp_main", "strand_main",
                                          "ref_span_start", "ref_span_end"], crow)


# ------------------------------------------------------------------ compare1p1
def cmd_compare1p1(args):
    """Per-read fate of every 1.1 healed junction in the 1.2 remap (needs remap1p2 output for the isolate)."""
    import pysam
    iso = args.isolate
    s11 = {r["site_id"]: (r["end"], int(r["pos_1p1"])) for r in read_tsv(args.sites_1p1)}
    by_end = defaultdict(list)
    for sid, (end, pos) in s11.items():
        by_end[end].append((sid, pos))
    j12 = {}
    for r in read_tsv(Path(args.r1p2) / f"{iso}.junctions_1p2.tsv"):
        j12[r["read"]] = r
    prim12 = {}
    for bn in (f"{iso}.1p2.bam", f"{iso}.1p2.pass2.bam"):
        with pysam.AlignmentFile(str(Path(args.r1p2) / bn), "rb") as b:
            for a in b.fetch(until_eof=True):
                if not a.is_unmapped and not a.is_secondary and not a.is_supplementary:
                    prim12[a.query_name] = (a.reference_name, a.reference_start, a.mapping_quality, score(a))
    rows, seen = [], set()
    with pysam.AlignmentFile(args.bam, "rb") as bam:
        for end in ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]:
            chrom, side = end.split("-")
            clen = bam.get_reference_length(chrom)
            lo, hi = (0, min(clen, L_WIN)) if side == "L" else (max(0, clen - R_WIN), clen)
            for a in bam.fetch(chrom, lo, hi):
                if a.is_unmapped or a.is_secondary or a.is_supplementary or not a.cigartuples:
                    continue
                lt, rt = clip_info(a, a.query_sequence or "")
                pos = a.reference_start if (side == "L" and lt) else a.reference_end if (side == "R" and rt) else None
                if pos is None or (a.query_name, end) in seen:
                    continue
                seen.add((a.query_name, end))
                near = [(abs(p - pos), sid) for sid, p in by_end[end] if abs(p - pos) <= SITE_WINDOW]
                site = min(near)[1] if near else f"{end}.other"
                if a.query_name in j12:
                    j = j12[a.query_name]
                    status = "healed_1p2"
                    new = j["site"]
                    detail = f"{j['end']}:{j['pos']}:mapq{j['mapq']}:equal_best{j['n_equal_best']}"
                elif a.query_name in prim12:
                    status, new = "mapped_1p2_not_healed_at_an_end", "NA"
                    c, p, mq, sc = prim12[a.query_name]
                    detail = f"{c}:{p}:mapq{mq}:AS{sc}"
                else:
                    status, new, detail = "unmapped_1p2", "NA", "NA"
                rows.append({"isolate": iso, "read": a.query_name, "end_1p1": end, "pos_1p1": pos, "mapq_1p1": a.mapping_quality,
                             "AS_1p1": score(a), "NM_1p1": a.get_tag("NM") if a.has_tag("NM") else "NA", "site_1p1": site,
                             "status_1p2": status, "site_1p2": new, "detail_1p2": detail})
    gained = [r for r in j12.values() if r["read"] not in {x["read"] for x in rows}]
    write_tsv(Path(args.out_dir) / f"{iso}.transitions_1p1_to_1p2.tsv",
              ["isolate", "read", "end_1p1", "pos_1p1", "mapq_1p1", "AS_1p1", "NM_1p1", "site_1p1", "status_1p2", "site_1p2", "detail_1p2"], rows)
    write_tsv(Path(args.out_dir) / f"{iso}.gained_in_1p2.tsv", ["isolate", "read", "site", "end", "pos", "mapq", "n_equal_best"],
              [{"isolate": iso, "read": r["read"], "site": r["site"], "end": r["end"], "pos": r["pos"], "mapq": r["mapq"],
                "n_equal_best": r["n_equal_best"]} for r in gained])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("remap1p2")
    r.add_argument("--isolate", required=True)
    r.add_argument("--bam", required=True)
    r.add_argument("--mmi", required=True)
    r.add_argument("--mmi-ref", required=True, help="reference fasta for the pass-2 (k19 w10) mapping")
    r.add_argument("--fai", required=True)
    r.add_argument("--sites", required=True)
    r.add_argument("--out-dir", required=True)
    r.add_argument("--threads", type=int, default=8)
    r.set_defaults(fn=cmd_remap1p2)
    a = sub.add_parser("anchors")
    a.add_argument("--ref", required=True)
    a.add_argument("--sites", required=True)
    a.add_argument("--out-dir", required=True)
    a.add_argument("--flank", type=int, default=1000)
    a.set_defaults(fn=cmd_anchors)
    o = sub.add_parser("ownasm")
    o.add_argument("--isolate", required=True)
    o.add_argument("--asm", required=True)
    o.add_argument("--asm-fai", required=True)
    o.add_argument("--ref", required=True)
    o.add_argument("--fai", required=True)
    o.add_argument("--sites", required=True)
    o.add_argument("--inner", required=True)
    o.add_argument("--flanks", required=True)
    o.add_argument("--out-dir", required=True)
    o.add_argument("--threads", type=int, default=8)
    o.set_defaults(fn=cmd_ownasm)
    c = sub.add_parser("compare1p1")
    c.add_argument("--isolate", required=True)
    c.add_argument("--bam", required=True, help="telomere BAM vs nxOscTipu1.1")
    c.add_argument("--r1p2", required=True, help="dir with remap1p2 outputs")
    c.add_argument("--sites-1p1", required=True, help="site_summary.tsv (site_id, end, pos_1p1)")
    c.add_argument("--out-dir", required=True)
    c.set_defaults(fn=cmd_compare1p1)
    args = ap.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    args.fn(args)


if __name__ == "__main__":
    main()
