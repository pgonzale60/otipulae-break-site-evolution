#!/usr/bin/env python3
"""Issue #353 step 5 (repaired seed-out copy search):

1. Seeds: the 25 CEW1 sites (12 canonical, 12 END-seq alternatives, V:25753).
2. Homology search: each seed's 33-mer +-50bp window (133bp) searched against all
   21 genomes with `blastn -task blastn -dust no -soft_masking false` (exhaustive,
   no minimizer frequency filtering or -N 20 cap).
   - Core-spanning member: pident >= 85%, aligned_len >= 60bp, AND alignment
     covers the 33-mer core (qstart <= core_lo + 4 and qend >= core_hi - 4,
     excluding somatic-truncated contig ends where only a retained flank aligns).
   - Flank-only hits (pident >= 85%, aligned_len >= 60bp, NOT covering core) are
     counted per isolate as a diagnostic (`out_flank_only`) and not treated as
     motif members.
   - Each core-spanning hit's local window (aligned core +-15bp) is rescored with
     real FIMO (`--thresh 1`, no hits dropped; matched_sequence read from col 9).
   - Cross-seed deduplication per genome: overlapping genomic loci are merged by
     coordinate interval, assigning the origin seed first (exact self-match) and
     otherwise the highest (bitscore, pident, aligned_len) seed — never first-come
     FASTA order.
3. De novo: per genome, FIMO hits above that genome's own largest score gap
   (gap.tsv, precomputed) become candidate seeds unless they sit in a telomere
   tract >= 50bp (telo_short flag kept, not excluded). Any candidate not already
   covered by step 2 (no member within +-20bp) becomes a NEW seed; step 2 repeats
   for it. Iterate to a fixed point.
4. Family clustering: seeds are also grouped into sequence families by single-
   linkage clustering on seed-vs-seed core-spanning BLAST (>=85% identity,
   >=60bp) so paralogous seeds (e.g. the 6-copy chrI-L-a2/III-R-a1/V-R-a1/X-*
   repeat family) are explicitly linked while keeping each seed's own identity.
"""
import argparse
import csv
import os
import subprocess
from collections import defaultdict

BLAST_IMG = "/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity/blast-2.16.0--h66d330f_5.img"
FIMO_BIN = "/software/team301/users/pg17/meme/bin/fimo"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
TELO_HEX_SET = None
FLANK_PAD = 50
CORE_MARGIN = 4  # allow up to 4bp trim at each end of the 33-mer core


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    out, name, seq = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line[0] == ">":
                if name is not None:
                    out[name] = "".join(seq).upper()
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        out[name] = "".join(seq).upper()
    return out


def telomere_tract(genome_seq, chrom_len, start, stop):
    global TELO_HEX_SET
    if TELO_HEX_SET is None:
        hexes_fwd = ["TTAGGC"[i:] + "TTAGGC"[:i] for i in range(6)]
        hexes_rev = ["GCCTAA"[i:] + "GCCTAA"[:i] for i in range(6)]
        TELO_HEX_SET = set(hexes_fwd) | set(hexes_rev)
    pad = 200
    lo = max(0, start - 1 - pad)
    hi = min(chrom_len, stop + pad)
    region = genome_seq[lo:hi]

    def mism(a, b):
        return sum(1 for x, y in zip(a, b) if x != y)

    is_telo = [False] * len(region)
    for i in range(len(region) - 5):
        w = region[i:i + 6]
        if any(mism(w, h) <= 1 for h in TELO_HEX_SET):
            for k in range(6):
                is_telo[i + k] = True
    best = cur = best_lo = best_hi = cur_lo = 0
    for i, v in enumerate(is_telo):
        if v:
            if cur == 0:
                cur_lo = i
            cur += 1
            if cur > best:
                best, best_lo, best_hi = cur, cur_lo, i
        else:
            cur = 0
    hit_lo, hit_hi = (start - 1 - lo), (stop - 1 - lo)
    overlaps = not (best_hi < hit_lo or best_lo > hit_hi)
    return best if overlaps else 0


def run(cmd):
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {cmd}\n{res.stderr[:500]}")
    return res


def blastn_search(query_fa, subject_fa):
    """Exhaustive BLASTN search of short seed windows against a genome FASTA.
    Returns list of (qseqid, sseqid, pident, alen, qstart, qend, sstart, send, bitscore)."""
    cmd = (
        f"singularity exec -B /lustre -B /tmp {BLAST_IMG} blastn -task blastn "
        f"-query {query_fa} -subject {subject_fa} -dust no -soft_masking false "
        f"-perc_identity 80 -evalue 1e-5 -max_hsps 500 "
        f"-outfmt '6 qseqid sseqid pident length qstart qend sstart send bitscore'"
    )
    res = run(cmd)
    hits = []
    for line in res.stdout.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        hits.append((
            f[0], f[1], float(f[2]), int(f[3]),
            int(f[4]), int(f[5]), int(f[6]), int(f[7]), float(f[8])
        ))
    return hits


def fimo_score(motif, bg, seqs_fasta_path):
    """Run real FIMO --thresh 1 on a small fasta; returns dict of
    seqname -> (start, stop, strand, score, pvalue, matched_seq) for the best hit."""
    cmd = f"{FIMO_BIN} --text --thresh 1 --bfile {bg} {motif} {seqs_fasta_path} 2>/dev/null"
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    best = {}
    for line in res.stdout.splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("motif_id"):
            continue
        f = line.split("\t")
        if len(f) < 10:
            continue
        seqname = f[2]
        start, stop = int(f[3]), int(f[4])
        strand = f[5]
        score, pvalue = float(f[6]), float(f[7])
        matched = f[9]
        if seqname not in best or score > best[seqname][3]:
            best[seqname] = (start, stop, strand, score, pvalue, matched)
    return best


def parse_fimo_raw_hits(path):
    hits = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip() or line.startswith("motif_id"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            hits.append((f[2], int(f[3]), int(f[4]), f[5], float(f[6]), float(f[7])))
    return hits


def merge_overlapping(hits):
    by_chrom = defaultdict(list)
    for h in hits:
        by_chrom[h[0]].append(h)
    merged = []
    for chrom, hs in by_chrom.items():
        hs.sort(key=lambda h: h[1])
        cur = [hs[0]]
        cur_end = hs[0][2]
        for h in hs[1:]:
            if h[1] <= cur_end:
                cur.append(h)
                cur_end = max(cur_end, h[2])
            else:
                merged.append(max(cur, key=lambda x: x[4]))
                cur = [h]
                cur_end = h[2]
        merged.append(max(cur, key=lambda x: x[4]))
    return merged


def cluster_seeds_into_families(seeds, seed_seqs, seed_core_bounds):
    """Single-linkage cluster seeds on seed-vs-seed core-spanning BLAST (>=85% over >=60bp)."""
    qpath = "/tmp/seedout_seed_self.fa"
    with open(qpath, "w") as fh:
        for sid, seq in seed_seqs.items():
            fh.write(f">{sid}\n{seq}\n")
    hits = blastn_search(qpath, qpath)
    try:
        os.remove(qpath)
    except OSError:
        pass

    sids = list(seeds.keys())
    parent = {s: s for s in sids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for qid, sid, pident, alen, qs, qe, ss, se, bitscore in hits:
        if qid == sid or pident < 85.0 or alen < 60:
            continue
        clo, chi = seed_core_bounds[qid]
        if qs <= clo + CORE_MARGIN and qe >= chi - CORE_MARGIN:
            union(qid, sid)

    groups = defaultdict(list)
    for s in sids:
        groups[find(s)].append(s)

    # Canonical family ID: prefer earliest-listed CEW1 seed (round 0), else first seed
    seed_to_fam = {}
    for root, members in groups.items():
        cew1_m = [m for m in members if seeds[m]["origin"] == "CEW1"]
        rep = cew1_m[0] if cew1_m else sorted(members)[0]
        fam_id = f"FAM_{rep}" if len(members) > 1 else rep
        for m in members:
            seed_to_fam[m] = fam_id
    return seed_to_fam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--seeds", required=True)
    ap.add_argument("--fimo-dir", required=True)
    ap.add_argument("--gap-dir", required=True)
    ap.add_argument("--motif", required=True)
    ap.add_argument("--bg", required=True)
    ap.add_argument("--out-seeds", required=True)
    ap.add_argument("--out-members", required=True)
    ap.add_argument("--out-unassigned", required=True)
    ap.add_argument("--out-flank-only", required=False, default="")
    args = ap.parse_args()

    isolates = []
    with open(args.genomes) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            isolates.append((row["isolate"], row["genome_fa"]))
    genome_paths = dict(isolates)

    seeds = {}
    with open(args.seeds) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            seeds[row["cew1_label"]] = dict(
                origin="CEW1", chrom=row["chrom"],
                start=int(row["start"]), stop=int(row["stop"]),
                strand=row["strand"], round=0
            )

    genome_cache = {}

    def get_genome(iso):
        if iso not in genome_cache:
            genome_cache[iso] = read_fasta(genome_paths[iso])
        return genome_cache[iso]

    gap_bounds = {}
    for iso, _ in isolates:
        gp = f"{args.gap_dir}/{iso}.gap.tsv"
        if os.path.exists(gp):
            with open(gp) as fh:
                next(fh)
                line = fh.readline().strip().split("\t")
                if len(line) >= 4 and line[3]:
                    gap_bounds[iso] = float(line[3])

    merged_hits_cache = {}

    def get_merged_hits(iso):
        if iso not in merged_hits_cache:
            fp = f"{args.fimo_dir}/{iso}.fimo.raw.tsv"
            merged_hits_cache[iso] = merge_overlapping(parse_fimo_raw_hits(fp)) if os.path.exists(fp) else []
        return merged_hits_cache[iso]

    seed_seqs = {}
    seed_core_bounds = {}  # sid -> (1-based core_lo, 1-based core_hi) inside query

    def ensure_seed_seq(sid):
        if sid not in seed_seqs:
            s = seeds[sid]
            g = get_genome(s["origin"])
            seq = g.get(s["chrom"], "")
            lo = max(0, s["start"] - 1 - FLANK_PAD)
            hi = min(len(seq), s["stop"] + FLANK_PAD)
            seed_seqs[sid] = seq[lo:hi]
            core_lo = (s["start"] - 1 - lo) + 1
            core_hi = (s["stop"] - 1 - lo) + 1
            seed_core_bounds[sid] = (core_lo, core_hi)
        return seed_seqs[sid], seed_core_bounds[sid]

    # Accumulate all raw candidate members across rounds, then resolve best seed per genomic locus
    raw_members = defaultdict(list)  # isolate -> list of member dicts
    flank_only_rows = []
    processed = set()
    round_no = 0
    rounds_log = []

    while True:
        round_no += 1
        to_process = [sid for sid in seeds if sid not in processed]
        if not to_process:
            rounds_log.append((round_no - 1, 0))
            break
        print(f"ROUND {round_no}: {len(to_process)} seeds to search", flush=True)

        qpath = f"/tmp/seedout_r{round_no}_query.fa"
        with open(qpath, "w") as qf:
            for sid in to_process:
                seq, _ = ensure_seed_seq(sid)
                qf.write(f">{sid}\n{seq}\n")

        for iso, gfa in isolates:
            hits = blastn_search(qpath, gfa)
            if not hits:
                continue
            genome = get_genome(iso)
            cand_windows = []
            for qname, chrom, pident, alen, qs, qe, ss, se, bitscore in hits:
                if pident < 85.0 or alen < 60:
                    continue
                clo, chi = seed_core_bounds[qname]
                covers_core = (qs <= clo + CORE_MARGIN and qe >= chi - CORE_MARGIN)
                s_lo, s_hi = (ss, se) if ss <= se else (se, ss)
                if not covers_core:
                    flank_only_rows.append(dict(
                        isolate=iso, chrom=chrom, sstart=s_lo, send=s_hi,
                        matched_seed=qname, pident=round(pident, 2), aligned_len=alen,
                        qstart=qs, qend=qe, seed_round=round_no
                    ))
                    continue
                # Project the 33-mer core position onto the subject hit
                if ss <= se:
                    est_lo = ss + max(0, clo - qs)
                    est_hi = ss + max(0, chi - qs)
                else:
                    est_hi = ss - max(0, clo - qs)
                    est_lo = ss - max(0, chi - qs)
                seq = genome.get(chrom, "")
                if not seq:
                    continue
                # Tight window around the projected 33-mer core (+-15bp) so FIMO scores the homologous core
                w_lo = max(0, est_lo - 1 - 15)
                w_hi = min(len(seq), est_hi + 15)
                win = seq[w_lo:w_hi]
                if len(win) < 33:
                    continue
                cand_windows.append((qname, chrom, w_lo, win, pident / 100.0, alen, bitscore))

            if not cand_windows:
                continue
            fpath = f"/tmp/seedout_{iso}_r{round_no}.fa"
            name_map = {}
            with open(fpath, "w") as ff:
                for i, item in enumerate(cand_windows):
                    key = f"w{i}"
                    name_map[key] = item
                    ff.write(f">{key}\n{item[3]}\n")
            scored = fimo_score(args.motif, args.bg, fpath)
            try:
                os.remove(fpath)
            except OSError:
                pass

            for key, (qname, chrom, w_lo, win, ident, alen, bitscore) in name_map.items():
                if key not in scored:
                    continue
                s_rel, e_rel, strand2, score, pvalue, matched = scored[key]
                g_start = w_lo + s_rel
                g_stop = w_lo + e_rel
                s_info = seeds[qname]
                is_self = (
                    iso == s_info["origin"]
                    and chrom == s_info["chrom"]
                    and abs(g_start - s_info["start"]) <= 5
                )
                raw_members[iso].append(dict(
                    isolate=iso, chrom=chrom, start=g_start, stop=g_stop,
                    strand=strand2, score=score, pvalue=pvalue,
                    matched_sequence=matched, matched_seed=qname,
                    seed_identity=round(ident, 4), aligned_len=alen,
                    bitscore=bitscore, is_self=is_self, seed_round=round_no
                ))
        try:
            os.remove(qpath)
        except OSError:
            pass
        processed |= set(to_process)

        # Deduplicate current members per isolate by overlapping coordinates (best seed wins)
        dedup_current = {}
        for iso, ms in raw_members.items():
            by_chr = defaultdict(list)
            for m in ms:
                by_chr[m["chrom"]].append(m)
            kept = []
            for chrom, cms in by_chr.items():
                cms.sort(key=lambda x: x["start"])
                clusters = [[cms[0]]]
                cur_end = cms[0]["stop"]
                for m in cms[1:]:
                    if m["start"] <= cur_end:
                        clusters[-1].append(m)
                        cur_end = max(cur_end, m["stop"])
                    else:
                        clusters.append([m])
                        cur_end = m["stop"]
                for cl in clusters:
                    best = max(
                        cl,
                        key=lambda x: (
                            1 if x["is_self"] else 0,
                            x["bitscore"],
                            x["seed_identity"],
                            x["aligned_len"],
                            x["score"],
                        ),
                    )
                    kept.append(best)
            dedup_current[iso] = kept

        # De novo seed discovery among above-gap FIMO hits not already covered
        new_seeds_this_round = 0
        for iso, gfa in isolates:
            if iso not in gap_bounds:
                continue
            genome = get_genome(iso)
            existing = dedup_current.get(iso, [])
            for chrom, start, stop, strand, score, pvalue in get_merged_hits(iso):
                if score < gap_bounds[iso]:
                    continue
                covered = any(
                    m["chrom"] == chrom and not (m["stop"] < start - 20 or m["start"] > stop + 20)
                    for m in existing
                )
                if covered:
                    continue
                clen = len(genome.get(chrom, ""))
                telo_len = telomere_tract(genome.get(chrom, ""), clen, start, stop)
                if telo_len >= 50:
                    continue
                new_sid = f"{iso}:{chrom}:{start}-{stop}"
                if new_sid in seeds:
                    continue
                seeds[new_sid] = dict(
                    origin=iso, chrom=chrom, start=start, stop=stop,
                    strand=strand, round=round_no
                )
                new_seeds_this_round += 1
        rounds_log.append((round_no, new_seeds_this_round))
        print(f"ROUND {round_no}: {new_seeds_this_round} new seeds found", flush=True)
        if new_seeds_this_round == 0:
            break

    # Final deduplication across all rounds + telomere tract annotation + family assignment
    for sid in seeds:
        ensure_seed_seq(sid)
    seed_to_fam = cluster_seeds_into_families(seeds, seed_seqs, seed_core_bounds)

    final_members = defaultdict(list)
    for iso, ms in raw_members.items():
        genome = get_genome(iso)
        by_chr = defaultdict(list)
        for m in ms:
            by_chr[m["chrom"]].append(m)
        for chrom, cms in by_chr.items():
            cms.sort(key=lambda x: x["start"])
            clusters = [[cms[0]]]
            cur_end = cms[0]["stop"]
            for m in cms[1:]:
                if m["start"] <= cur_end:
                    clusters[-1].append(m)
                    cur_end = max(cur_end, m["stop"])
                else:
                    clusters.append([m])
                    cur_end = m["stop"]
            seq = genome.get(chrom, "")
            for cl in clusters:
                best = max(
                    cl,
                    key=lambda x: (
                        1 if x["is_self"] else 0,
                        x["bitscore"],
                        x["seed_identity"],
                        x["aligned_len"],
                        x["score"],
                    ),
                )
                # Ensure matched_sequence is exact genomic 33-mer in motif strand
                core = seq[best["start"] - 1:best["stop"]]
                if best["strand"] == "-":
                    core = revcomp(core)
                best["matched_sequence"] = core
                telo_len = telomere_tract(seq, len(seq), best["start"], best["stop"])
                best["telo_tract_bp"] = telo_len
                best["telo_flag"] = (
                    "excluded_telo" if telo_len >= 50 else ("telo_short" if telo_len > 0 else "")
                )
                best["family_id"] = seed_to_fam[best["matched_seed"]]
                final_members[iso].append(best)

    # Write outputs
    with open(args.out_seeds, "w") as fh:
        fh.write("seed_id\tfamily_id\torigin\tchrom\tstart\tstop\tstrand\tround_added\n")
        for sid, s in seeds.items():
            fh.write(
                f"{sid}\t{seed_to_fam[sid]}\t{s['origin']}\t{s['chrom']}\t"
                f"{s['start']}\t{s['stop']}\t{s['strand']}\t{s['round']}\n"
            )

    with open(args.out_members, "w") as fh:
        fh.write(
            "isolate\tchrom\tstart\tstop\tstrand\tscore\tpvalue\tmatched_sequence\t"
            "matched_seed\tfamily_id\tseed_identity\taligned_len\tseed_round\t"
            "telo_tract_bp\ttelo_flag\n"
        )
        for iso, _ in isolates:
            for m in sorted(final_members.get(iso, []), key=lambda x: (x["chrom"], x["start"])):
                fh.write(
                    f"{iso}\t{m['chrom']}\t{m['start']}\t{m['stop']}\t{m['strand']}\t"
                    f"{m['score']}\t{m['pvalue']}\t{m['matched_sequence']}\t"
                    f"{m['matched_seed']}\t{m['family_id']}\t{m['seed_identity']}\t"
                    f"{m['aligned_len']}\t{m['seed_round']}\t{m['telo_tract_bp']}\t{m['telo_flag']}\n"
                )

    with open(args.out_unassigned, "w") as fh:
        fh.write(
            "isolate\tn_total_fimo_loci\tn_members\tn_unassigned\t"
            "unassigned_min\tunassigned_max\tunassigned_mean\thist_above_gap\n"
        )
        for iso, _ in isolates:
            all_hits = get_merged_hits(iso)
            ms = final_members.get(iso, [])
            unassigned_scores = []
            for chrom, start, stop, strand, score, pvalue in all_hits:
                covered = any(
                    m["chrom"] == chrom and not (m["stop"] < start - 20 or m["start"] > stop + 20)
                    for m in ms
                )
                if not covered:
                    unassigned_scores.append(score)
            gb = gap_bounds.get(iso)
            above = sum(1 for s in unassigned_scores if gb is not None and s >= gb)
            if unassigned_scores:
                fh.write(
                    f"{iso}\t{len(all_hits)}\t{len(ms)}\t{len(unassigned_scores)}\t"
                    f"{min(unassigned_scores):.4f}\t{max(unassigned_scores):.4f}\t"
                    f"{sum(unassigned_scores)/len(unassigned_scores):.4f}\t{above}\n"
                )
            else:
                fh.write(f"{iso}\t{len(all_hits)}\t{len(ms)}\t0\t\t\t\t0\n")

    if args.out_flank_only:
        with open(args.out_flank_only, "w", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=[
                    "isolate", "chrom", "sstart", "send", "matched_seed",
                    "pident", "aligned_len", "qstart", "qend", "seed_round"
                ],
                delimiter="\t",
            )
            w.writeheader()
            for r in flank_only_rows:
                w.writerow(r)

    # Sanity check: CEW1 must recover all 25/25 initial seeds!
    cew1_seeds_found = {m["matched_seed"] for m in final_members.get("CEW1", [])}
    cew1_init = {sid for sid, s in seeds.items() if s["origin"] == "CEW1" and s["round"] == 0}
    missing_cew1 = sorted(cew1_init - cew1_seeds_found)
    print(f"CEW1 SELF-CHECK: {len(cew1_init - set(missing_cew1))}/{len(cew1_init)} initial seeds found", flush=True)
    if missing_cew1:
        print(f"WARNING MISSING CEW1 SEEDS: {missing_cew1}", flush=True)
    print("ROUNDS: " + "; ".join(f"round{r}:{n}_new" for r, n in rounds_log), flush=True)
    print(f"TOTAL SEEDS: {len(seeds)} | TOTAL MEMBERS: {sum(len(v) for v in final_members.values())}", flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
