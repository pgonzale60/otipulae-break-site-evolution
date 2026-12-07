#!/usr/bin/env python3
"""#444 I-L / FAM10 relocation tests (empty site, TSD/microhomology, divergence, polarity).

Subcommands (all stdlib; blastn on PATH for `probes` and `analyze`):
  probes   OUTDIR            build inputs/probes.fa + probes.tsv (CEW1 I windows, deletion junctions, carrier junctions)
  classify PROBES_TSV        stdin: SAM of reads vs probes.fa (minimap2 -ax sr --MD) ; stdout: per-probe junction-spanning read counts
  analyze  OUTDIR            run tests 1-3 on the staged assemblies/clip contigs and join polarity (tests 4) -> TSVs in OUTDIR
OUTDIR = results/UNFROZEN/popgen/break_motif_origin/relocation_tests/il_fam10
All I coordinates are nxOscTipu1.2 (1-based), contigs are oriented with chromosome I ascending (outward = left).
"""
import csv
import gzip
import os
import re
import subprocess
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
BMO = os.path.join(HERE, "..", "..", "results", "UNFROZEN", "popgen", "break_motif_origin")
RELAXED = os.path.join(BMO, "cbm_isolate_sites", "inputs", "relaxed")
CARRIERS = ["CEZ-047", "CEZ-138", "CEZ-156", "CEZ-263", "DF5062", "DF5103", "DF5111", "DF5123"]
CLIP_STRAND = {"CEZ-047": "+", "CEZ-138": "-", "CEZ-156": "-", "CEZ-263": "-", "DF5062": "-", "DF5103": "-", "DF5111": "-", "DF5123": "-"}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
PROBE_HALF = 150


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, parts = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_ref(outdir):
    refs = dict(read_fasta(os.path.join(outdir, "inputs", "ref_regions.fa")))
    return refs["I:1-110000"], refs["V:10000-40000"], refs["IV:15000-40000"]


def clip_contig(iso):
    """Clip contig of the relaxed layer, oriented with chromosome I ascending (outward = left)."""
    _, s = next(read_fasta(os.path.join(RELAXED, iso, "I-L.1.clip_contigs.fa")))
    return revcomp(s) if CLIP_STRAND[iso] == "-" else s


def il_end_contig(outdir, iso):
    _, s = next(read_fasta(os.path.join(outdir, "inputs", "extract", f"{iso}.il_end.fa.gz")))
    return s


def blast_hsps(outdir, seq, name="q", extra=()):
    """blastn of seq against the staged nxOscTipu1.2 windows; returns sorted HSP dicts (q 1-based, I/V/IV coordinates on nxOscTipu1.2)."""
    ref = os.path.join(outdir, "inputs", "ref_regions.fa")
    p = subprocess.run(
        ["blastn", "-query", "-", "-subject", ref, "-evalue", "1e-10", "-max_hsps", "400", "-culling_limit", "1",
         "-outfmt", "6 qstart qend sstart send pident length mismatch gapopen sseqid", *extra],
        input=f">{name}\n{seq}\n", capture_output=True, text=True, check=True)
    offs = {"I:1-110000": ("I", 0), "V:10000-40000": ("V", 9999), "IV:15000-40000": ("IV", 14999)}
    out = []
    for line in p.stdout.splitlines():
        a = line.split("\t")
        chrom, off = offs[a[8]]
        ss, se = int(a[2]) + off, int(a[3]) + off
        out.append({"qs": int(a[0]), "qe": int(a[1]), "chrom": chrom, "ss": ss, "se": se, "strand": "+" if ss <= se else "-",
                    "pident": float(a[4]), "len": int(a[5])})
    return sorted(out, key=lambda h: h["qs"])


def hsp_at(hsps, chrom, lo, hi, min_len=40):
    c = [h for h in hsps if h["chrom"] == chrom and min(h["ss"], h["se"]) >= lo and min(h["ss"], h["se"]) <= hi and h["len"] >= min_len]
    return min(c, key=lambda h: h["qs"]) if c else None


# ----------------------------------------------------------------------------- probes
def probe_table(outdir):
    """name, kind, sequence, junction offset (0-based index of first base after the junction)."""
    I, _, _ = load_ref(outdir)
    probes = []

    def refI(a, b):
        return I[a - 1:b]

    for j in (32199, 31293, 28205):
        probes.append((f"A_{j}", "cew1_continuous", refI(j - PROBE_HALF, j + PROBE_HALF - 1), PROBE_HALF))
    probes.append(("ILL1_intact", "cew1_ill1_context", refI(27100, 27300), 100))

    def from_contig(name, kind, seq, q):  # q = 1-based start of the block that follows the junction
        s = max(0, q - 1 - PROBE_HALF)
        probes.append((name, kind, seq[s:q - 1 + PROBE_HALF], q - 1 - s))

    hs = blast_hsps(outdir, il_end_contig(outdir, "CEZ-010"), "CEZ-010")
    from_contig("DEL_27253_32199", "deletion_junction_B", il_end_contig(outdir, "CEZ-010"), hsp_at(hs, "I", 32100, 32300)["qs"])
    s110 = il_end_contig(outdir, "DF5110")
    hs = blast_hsps(outdir, s110, "DF5110")
    from_contig("DEL_27994_28205", "deletion_junction_DF5110", s110, hsp_at(hs, "I", 28150, 28250)["qs"])
    c = clip_contig("DF5062")
    hs = blast_hsps(outdir, c, "DF5062")
    from_contig("DEL_28790_32105", "deletion_junction_DF5062", c, hsp_at(hs, "I", 32000, 32200)["qs"])
    for iso, lo, hi in (("CEZ-047", 27150, 27250), ("CEZ-138", 27150, 27250), ("CEZ-156", 27150, 27250), ("CEZ-263", 27150, 27250),
                        ("DF5062", 27250, 27400), ("DF5103", 27900, 27950), ("DF5111", 26900, 27000), ("DF5123", 26900, 27000)):
        c = clip_contig(iso)
        hs = blast_hsps(outdir, c, iso)
        from_contig(f"C_{iso}_outer", "carrier_outer_junction", c, hsp_at(hs, "I", lo, hi, 40)["qs"])
        if iso in ("DF5111", "DF5123"):
            from_contig(f"C_{iso}_32199", "carrier_junction_32199", c, hsp_at(hs, "I", 32100, 32300)["qs"])
    return probes


def cmd_probes(outdir):
    rows = probe_table(outdir)
    with open(os.path.join(outdir, "inputs", "probes.fa"), "w") as fh:
        for name, kind, seq, j in rows:
            fh.write(f">{name}\n{seq}\n")
    write_tsv(os.path.join(outdir, "inputs", "probes.tsv"), ["probe", "kind", "length", "junction_index0"],
              [(n, k, len(s), j) for n, k, s, j in rows])


# ----------------------------------------------------------------------------- Illumina classification (Farm22 step 4)
MD_RE = re.compile(r"(\d+)|\^([A-Z]+)|([A-Z])")
CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")


PROBE_GROUPS = {
    "G_C_CEZ_outer": ["C_CEZ-047_outer", "C_CEZ-138_outer", "C_CEZ-156_outer", "C_CEZ-263_outer"],
    "G_C_DF_26967_outer": ["C_DF5111_outer", "C_DF5123_outer"],
    "G_C_DF_32199": ["C_DF5111_32199", "C_DF5123_32199"],
    "G_DEL_any": ["DEL_27253_32199", "DEL_27994_28205", "DEL_28790_32105"],
}


def cmd_classify(probes_tsv):
    """SAM on stdin (minimap2 -ax sr --MD -N 10 --secondary=yes, probes.fa reference). Count reads spanning each probe junction.

    A read counts for a probe if its alignment covers junction +-FLANK on the probe with at most MAXMM mismatches/indels in
    that +-FLANK window, with any clipping only where the read leaves the probe, and AS within 10 of the read's best AS.
    """
    FLANK, MAXMM = 20, 2
    j0 = {r["probe"]: int(r["junction_index0"]) for r in read_tsv(probes_tsv)}
    plen = {r["probe"]: int(r["length"]) for r in read_tsv(probes_tsv)}
    reads = defaultdict(list)
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag, ref, pos, cigar = int(f[1]), f[2], int(f[3]) - 1, f[5]
        if flag & 4 or ref == "*":
            continue
        tags = {t[:2]: t[5:] for t in f[11:]}
        ops = [(int(n), o) for n, o in CIG_RE.findall(cigar)]
        qlead = ops[0][0] if ops[0][1] in "SH" else 0
        qtrail = ops[-1][0] if ops[-1][1] in "SH" else 0
        rlen = sum(n for n, o in ops if o in "MIS=X")
        # walk CIGAR+MD to list reference positions with an edit
        md = [m for m in MD_RE.findall(tags.get("MD", ""))]
        mdtoks = []
        for num, dele, sub in md:
            if num:
                mdtoks.append(("m", int(num)))
            elif dele:
                mdtoks.append(("d", len(dele)))
            else:
                mdtoks.append(("x", 1))
        edits = set()
        rpos = pos
        # collect mismatch ref positions from MD
        p = pos
        for kind, n in mdtoks:
            if kind == "m":
                p += n
            elif kind == "x":
                edits.add(p)
                p += 1
            else:
                for k in range(n):
                    edits.add(p + k)
                p += n
        rpos = pos
        for n, o in ops:
            if o == "I":
                edits.add(rpos)  # insertion between rpos-1 and rpos
            elif o in "MDN=X":
                rpos += n if o != "I" else 0
        aend = rpos
        reads[(f[0], flag & 192)].append((ref, pos, aend, qlead, qtrail, rlen, int(tags.get("AS", 0)), edits))
    spanning = defaultdict(set)
    for name, alns in reads.items():
        best = max(a[6] for a in alns)
        for ref, pos, aend, ql, qt, rlen, asc, edits in alns:
            if asc < best - 10:
                continue
            j = j0[ref]
            if pos > j - FLANK or aend < j + FLANK:
                continue
            if ql > 10 and pos > 0:
                continue
            if qt > 10 and aend < plen[ref]:
                continue
            if sum(1 for e in edits if j - FLANK <= e < j + FLANK) > MAXMM:
                continue
            spanning[ref].add(name)
    print("probe\tn_spanning")
    for p in j0:
        print(f"{p}\t{len(spanning[p])}")
    for g, members in PROBE_GROUPS.items():
        print(f"{g}\t{len(set().union(*(spanning[m] for m in members)))}")


# ----------------------------------------------------------------------------- analysis: tests 1-3
ISOLATES20 = ["CEZ-010", "CEZ-047", "CEZ-061", "CEZ-077", "CEZ-083", "CEZ-107", "CEZ-119", "CEZ-138", "CEZ-144", "CEZ-156", "CEZ-166",
              "CEZ-224", "CEZ-253", "CEZ-263", "CEZ-274", "DF5062", "DF5103", "DF5110", "DF5111", "DF5123"]
MOTIF_CEW1 = "TTTTTTTAGGTTTGGGCTCGGCCGCAGCCAAAA"  # I-L.1 allele in site orientation (CEW1, 49.58); on I it is the reverse complement
KEPT_HALF = MOTIF_CEW1[:17]  # positions 1-17, the half kept next to the telomere at a canonical site
FAM10_V_L4 = (21236, 33)  # V:21236-21268 (V-L.4), plus strand = FAM10 copy at a left end (reverse of canonical)
# per carrier: I coordinate of the outermost chr I block that follows the inserted mosaic (right flank), from the contig HSPs
RIGHT_FLANK_I = {"CEZ-047": 27196, "CEZ-138": 27196, "CEZ-156": 27196, "CEZ-263": 27196, "DF5062": 27317, "DF5103": 27927,
                 "DF5111": 32199, "DF5123": 32199}
JUNCTION_READ = {"CEZ-047": 32199, "CEZ-138": 32199, "CEZ-156": 32199, "CEZ-263": 32199, "DF5111": 32199, "DF5123": 32199,
                 "DF5062": 31293, "DF5103": 28205}


def lineages():
    return {r["isolate"]: r["lineage"] for r in read_tsv(os.path.join(BMO, "site_history", "site_history.tsv"))}


def ham(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def scan_kmer(seq, kmer, max_mm, limit=40000):
    """All placements of kmer (either strand) with <= max_mm mismatches in seq[:limit]; (start0, strand, mm), non-overlapping, sorted by start.

    Pigeonhole: split kmer into max_mm+1 chunks; any placement has one chunk exact, so candidates come from str.find.
    """
    L = len(kmer)
    n = max_mm + 1
    size = L // n
    seq = seq[:limit]
    hits = set()
    for strand, m in (("+", kmer), ("-", revcomp(kmer))):
        for c in range(n):
            off = c * size
            chunk = m[off:off + size]
            i = seq.find(chunk)
            while i != -1:
                st = i - off
                if 0 <= st <= len(seq) - L:
                    mm = ham(seq[st:st + L], m)
                    if mm <= max_mm:
                        hits.add((st, strand, mm))
                i = seq.find(chunk, i + 1)
    keep = []
    for h in sorted(hits, key=lambda h: (h[2], h[0])):
        if all(abs(h[0] - k[0]) > L for k in keep):
            keep.append(h)
    return sorted(keep)


def oriented(outdir, iso, source):
    """Oriented (chr I ascending) contig: ('asm', il_end head) or ('clip', clip contig)."""
    if source == "asm":
        hdr, seq = next(read_fasta(os.path.join(outdir, "inputs", "extract", f"{iso}.il_end.fa.gz")))
        m = re.search(r"fwd_(\d+)-(\d+)", hdr)
        meta = dict(x.split("=", 1) for x in hdr.split("|") if "=" in x)
        parts = hdr.lstrip(">").split("|")
        name = parts[2] if parts[1] == "ENA" else parts[1]
        return seq[:60000], {"contig": name, "orient": meta["strand"], "lo": int(m.group(1)), "hi": int(m.group(2)), "contig_len": int(meta["contig_len"])}
    return clip_contig(iso), {"contig": "clip_contig_1", "orient": CLIP_STRAND[iso], "lo": 0, "hi": 0, "contig_len": 0}


def covers(hs, lo, hi, min_id=90.0):
    return any(h["chrom"] == "I" and h["pident"] >= min_id and min(h["ss"], h["se"]) <= lo and max(h["ss"], h["se"]) >= hi for h in hs)


def block_string(hs, qmax, minlen=60):
    return ";".join(f"{h['chrom']}:{min(h['ss'], h['se'])}-{max(h['ss'], h['se'])}({h['pident']:.0f}%)@q{h['qs']}-{h['qe']}"
                    for h in hs if h["qe"] <= qmax and h["len"] >= minlen)


def arrangement_rows(outdir, refs):
    """Test 1 (assemblies): per assembled isolate, what sits outward of the chr I homology that starts at I:32199."""
    I, V, _ = refs
    lin = lineages()
    kept_cew1 = I.find(revcomp(KEPT_HALF)) + 1
    fam10 = V[FAM10_V_L4[0] - 10000:FAM10_V_L4[0] - 10000 + FAM10_V_L4[1]]
    rows = []
    for iso in ISOLATES20:
        seq, meta = oriented(outdir, iso, "asm")
        hs = blast_hsps(outdir, seq, iso)
        j = next((h for h in hs if h["chrom"] == "I" and abs(min(h["ss"], h["se"]) - 32199) <= 5 and h["len"] >= 250), None)
        cont = covers(hs, 32100, 32300)
        jq = j["qs"] if j else None
        kept = scan_kmer(seq, KEPT_HALF, 1)
        full = scan_kmer(seq, MOTIF_CEW1, 8)
        f10 = scan_kmer(seq, fam10, 4)
        def rel(h):  # distance outward (bp, positive = outward) from the I:32199 block start
            return (jq - 1 - h[0]) if jq else ""
        carrier = iso in CARRIERS
        ill1 = [h for h in kept if jq and 0 <= jq - 1 - h[0] <= 10000]
        f10out = [h for h in f10 if jq and 0 <= jq - 1 - h[0] <= 40000]
        if carrier:
            cls = "C_FAM10_end_no_ILL1"
        elif cont:
            cls = "A_CEW1_continuous"
        elif f10out and not ill1:
            cls = "C_FAM10_end_no_ILL1"
        elif j and ill1:
            cls = "B_ILL1_beside_I32199"
        else:
            cls = "unresolved"
        reason = ""
        if cls == "unresolved":
            reason = "contig starts at or within ~100 bp of I:32199" if jq is not None and jq <= 200 else "no I-L.1 kept half within 10 kb outward on this contig"
        rows.append({
            "isolate": iso, "lineage": lin.get(iso, "NA"), "has_I-L.1_in_report_sec4": "no" if carrier else "yes",
            "contig": meta["contig"], "orient": meta["orient"], "contig_len": meta["contig_len"],
            "q_I32199_block_start": jq if jq else "", "I32199_state": "continuous_through" if cont else ("junction_at_I32199" if j else "absent_in_window"),
            "I27196_covered_continuous": "yes" if covers(hs, 27150, 27250) else "no",
            "I-L.1_kept_half_hits_outward_of_I32199": ";".join(f"{rel(h)}bp:{h[1]}:{h[2]}mm" for h in ill1),
            "I-L.1_full33_hits": ";".join(f"q{h[0]}:{h[1]}:{h[2]}mm" for h in full),
            "FAM10_33mer_hits_outward_40kb": ";".join(f"{rel(h)}bp:{h[1]}:{h[2]}mm" for h in f10out),
            "arrangement_class": cls, "unresolved_reason": reason,
            "outward_blocks": block_string(hs, (jq or 0) + 10)[:700], "_hs": hs, "_seq": seq, "_meta": meta, "_jq": jq,
        })
    return rows, kept_cew1


def micro_extension(contig_left, ref_left, maxk=40):
    """Exact bases shared going outward from a boundary: contig_left (outward bases of the carrier, nearest first) vs ref_left (reference bases to the left of the flank, nearest first)."""
    k = 0
    while k < min(maxk, len(contig_left), len(ref_left)) and contig_left[k] == ref_left[k]:
        k += 1
    return k


def tsd_rows(outdir, refs, arr):
    """Test 2: junction structure and direct repeats at the boundaries of the inserted mosaic."""
    I, _, _ = refs
    by_iso = {r["isolate"]: r for r in arr}
    rows = []
    for iso in CARRIERS:
        src = "asm" if by_iso[iso]["q_I32199_block_start"] and iso not in ("CEZ-047", "DF5111") else "clip"
        seq, meta = oriented(outdir, iso, src)
        hs = blast_hsps(outdir, seq, iso)
        rflank = RIGHT_FLANK_I[iso]
        R = next((h for h in hs if h["chrom"] == "I" and abs(min(h["ss"], h["se"]) - rflank) <= 3 and h["len"] >= 40), None)
        if R is None and src == "asm":
            seq, meta = oriented(outdir, iso, "clip")
            src = "clip"
            hs = blast_hsps(outdir, seq, iso)
            R = next((h for h in hs if h["chrom"] == "I" and abs(min(h["ss"], h["se"]) - rflank) <= 3 and h["len"] >= 40), None)
        sR = min(R["ss"], R["se"])
        qR = R["qs"]  # 1-based first base of the right flank in the contig
        # left flank: nearest preceding I block (by q) with I coordinate 26000..sR-1, identity >= 80%
        Ls = [h for h in hs if h["chrom"] == "I" and h["qe"] < qR and 26000 <= max(h["ss"], h["se"]) < sR and h["pident"] >= 80 and h["len"] >= 40]
        L = max(Ls, key=lambda h: h["qe"]) if Ls else None
        # inward step: what happens at the right flank's own start (exact extension of the flank outward into the insert)
        outward_contig = seq[:qR - 1][::-1]
        outward_ref = I[:sR - 1][::-1]
        mh_right = micro_extension(outward_contig, outward_ref)
        # linker/novel bases between the last non-I (insert) block end and the right flank
        ins_end = seq[max(0, qR - 1 - 20):qR - 1]
        fl_start = I[sR - 1:sR - 1 + 20]
        # direct repeat across the junction: last k bases of the insert == first k bases of the flank
        dr_junction = max([k for k in range(2, 21) if seq[qR - 1 - k:qR - 1] == I[sR - 1:sR - 1 + k]] or [0])
        row = {
            "carrier": iso, "junction_read_coord_I": JUNCTION_READ[iso], "contig_source": src, "right_flank_I_start": sR,
            "right_flank_q": qR, "right_flank_pident": f"{R['pident']:.1f}",
            "insert_end_20bp": ins_end, "flank_start_20bp_cew1": fl_start,
            "right_junction_microhomology_bp": mh_right, "right_junction_direct_repeat_bp": dr_junction,
        }
        if L is not None:
            sL = max(L["ss"], L["se"])
            qL = L["qe"]
            ins = seq[qL:qR - 1]
            ins_left20 = ins[:20]
            ins_right20 = ins[-20:]
            # microhomology at the left boundary: insert start continuing the deleted reference (CEW1 I[sL+1...])
            mh_left = 0
            while mh_left < 40 and mh_left < len(ins) and ins[mh_left] == I[sL + mh_left]:
                mh_left += 1
            # direct repeat of k bases at both ends of the insert, that also lies in the CEW1 target site
            tsd = 0
            tsd_seq = ""
            for k in range(2, 21):
                if len(ins) >= 2 * k and ins[:k] == ins[-k:] and (ins[:k] in I[sL - 30:sL + 30] or ins[:k] in I[sR - 30:sR + 30]):
                    tsd, tsd_seq = k, ins[:k]
            row.update({
                "left_flank_I_end": sL, "left_flank_q_end": qL, "left_flank_pident": f"{L['pident']:.1f}", "left_flank_len": L["len"],
                "insert_length_bp": len(ins), "cew1_interval_replaced": f"I:{sL + 1}-{sR - 1}", "cew1_interval_len": sR - sL - 1,
                "insert_start_20bp": ins_left20, "insert_end_20bp_left_view": ins_right20,
                "left_junction_microhomology_bp": mh_left, "tsd_len_bp": tsd, "tsd_seq": tsd_seq,
                "boundaries": "two_chrI_flanks",
            })
        else:
            row.update({"left_flank_I_end": "", "left_flank_q_end": "", "left_flank_pident": "", "left_flank_len": "", "insert_length_bp": "",
                        "cew1_interval_replaced": "", "cew1_interval_len": "", "insert_start_20bp": "", "insert_end_20bp_left_view": "",
                        "left_junction_microhomology_bp": "", "tsd_len_bp": "", "tsd_seq": "",
                        "boundaries": "one_chrI_flank_distal_end_is_telomere_or_unresolved"})
        row["_seq"], row["_hs"] = seq, hs
        rows.append(row)
    return rows


FLANK_LO, FLANK_HI = 28900, 44318  # chr I interval inward of the junctions, collinear in every assembly (includes the shared 333-bp gap I:32509-32841)


def weighted_ident(hs):
    tot = sum(h["len"] for h in hs)
    return (sum(h["pident"] * h["len"] for h in hs) / tot, tot) if tot else (None, 0)


def blast_pair(qseq, sseq, tmpdir):
    qf, sf = os.path.join(tmpdir, "q.fa"), os.path.join(tmpdir, "s.fa")
    open(qf, "w").write(f">q\n{qseq}\n")
    open(sf, "w").write(f">s\n{sseq}\n")
    p = subprocess.run(["blastn", "-query", qf, "-subject", sf, "-evalue", "1e-20", "-max_hsps", "200", "-culling_limit", "1",
                        "-outfmt", "6 qstart qend pident length"], capture_output=True, text=True, check=True)
    hs = [{"pident": float(l.split("\t")[2]), "len": int(l.split("\t")[3])} for l in p.stdout.splitlines()]
    return weighted_ident([h for h in hs if h["len"] >= 100])


def flank_segment(seq, hs):
    sel = [h for h in hs if h["chrom"] == "I" and FLANK_LO <= min(h["ss"], h["se"]) and min(h["ss"], h["se"]) <= FLANK_HI and h["len"] >= 200]
    if not sel:
        return None, []
    return seq[min(h["qs"] for h in sel) - 1:max(h["qe"] for h in sel)], sel


def divergence_rows(outdir, refs, arr, tsd, tmpdir):
    I, _, _ = refs
    by = {r["isolate"]: r for r in arr}
    seqs, hsmap = {}, {}
    for iso in ISOLATES20:
        if iso in CARRIERS and iso in ("CEZ-047", "DF5111"):
            seq = clip_contig(iso)
            hs = blast_hsps(outdir, seq, iso)
        else:
            seq, hs = by[iso]["_seq"], by[iso]["_hs"]
        seqs[iso], hsmap[iso] = seq, hs
    rows = []
    flank = {}
    for iso in ISOLATES20:
        seg, sel = flank_segment(seqs[iso], hsmap[iso])
        ident, n = weighted_ident(sel)
        flank[iso] = seg
        rows.append({"comparison": "flank_vs_CEW1", "a": iso, "b": "CEW1", "a_group": "carrier" if iso in CARRIERS else "non_carrier",
                     "region": f"I:{FLANK_LO}-{FLANK_HI}", "identity_pct": f"{ident:.2f}" if ident else "", "aligned_bp": n,
                     "note": "clip contig (ONT, Flye/racon)" if iso in ("CEZ-047", "DF5111") else "verified germline assembly"})
    pairs = []
    shared = ["CEZ-047", "CEZ-138", "CEZ-156", "CEZ-263", "DF5111", "DF5123"]
    for i, a in enumerate(shared):
        for b in shared[i + 1:]:
            pairs.append((a, b, "carriers_sharing_J32199"))
    for a in ("CEZ-138", "CEZ-156", "CEZ-263", "DF5123"):
        for b in ("CEZ-010", "CEZ-077", "CEZ-119", "CEZ-166", "DF5110"):
            pairs.append((a, b, "carrier_vs_noncarrier"))
    for a, b in (("DF5103", "DF5110"), ("CEZ-010", "CEZ-077"), ("CEZ-010", "CEZ-119"), ("CEZ-077", "CEZ-166"), ("CEZ-138", "DF5123")):
        pairs.append((a, b, "pair_baseline"))
    for a, b, kind in pairs:
        if flank[a] and flank[b]:
            ident, n = blast_pair(flank[a], flank[b], tmpdir)
            rows.append({"comparison": kind, "a": a, "b": b, "a_group": "", "region": f"I:{FLANK_LO}-{FLANK_HI}",
                         "identity_pct": f"{ident:.2f}" if ident else "", "aligned_bp": n, "note": "assembly-assembly (clip contig for CEZ-047, DF5111)"})
    # mosaic (inserted segment) vs its CEW1 source and vs the carrier's own other-contig copy
    for iso in CARRIERS:
        r = next(x for x in tsd if x["carrier"] == iso)
        seq, hs = r["_seq"], r["_hs"]
        qR = int(r["right_flank_q"])
        mos = [h for h in hs if h["chrom"] in ("V", "IV") and h["qe"] < qR and h["len"] >= 100 and
               ((h["chrom"] == "V" and 19000 <= min(h["ss"], h["se"]) <= 29000) or (h["chrom"] == "IV" and 25000 <= min(h["ss"], h["se"]) <= 29000))]
        ident, n = weighted_ident(mos)
        rows.append({"comparison": "mosaic_V_IV_L_blocks_vs_CEW1_source", "a": iso, "b": "CEW1 V:19-29kb/IV:25-29kb", "a_group": "carrier",
                     "region": ";".join(f"{h['chrom']}:{min(h['ss'], h['se'])}-{max(h['ss'], h['se'])}" for h in mos)[:300],
                     "identity_pct": f"{ident:.2f}" if ident else "", "aligned_bp": n,
                     "note": f"{r['contig_source']} contig; {len(mos)} blocks"})
        # own-assembly source: other-contig V/IV left-end segments
        segs = [(h, q) for h, q in read_fasta_pairs(os.path.join(outdir, "inputs", "extract", f"{iso}.vl_segments.fa.gz"))]
        own_contig = by[iso]["contig"]
        others = [(h, q) for h, q in segs if own_contig not in h]
        if others and mos:
            msq = "N" * 50 + "NNNNN".join(seq[h["qs"] - 1:h["qe"]] for h in mos)
            ssq = "NNNNN".join(q for _, q in others)
            ident2, n2 = blast_pair(msq.replace("N" * 50, ""), ssq, tmpdir)
        else:
            ident2, n2 = None, 0
        rows.append({"comparison": "mosaic_V_IV_L_blocks_vs_own_assembly_other_contigs", "a": iso, "b": f"{len(others)} other-contig V/IV segments",
                     "a_group": "carrier", "region": "", "identity_pct": f"{ident2:.2f}" if ident2 else "", "aligned_bp": n2,
                     "note": "no V/IV left-end segment on another contig" if not others else ""})
    return rows


def read_fasta_pairs(path):
    return list(read_fasta(path))


def copy_vs_move_rows(outdir, refs, arr):
    """Test 1b: do the three CEW1 FAM10 copies (V-L.4 V:21236, V-L.2 V:26127, IV-L.3 IV:26256) still sit in their own V/IV left-end context?"""
    I, V, IV = refs
    fam10 = V[FAM10_V_L4[0] - 10000:FAM10_V_L4[0] - 10000 + 33]
    rows = []
    for iso in ISOLATES20:
        segs = read_fasta_pairs(os.path.join(outdir, "inputs", "extract", f"{iso}.vl_segments.fa.gz"))
        n_f10 = 0
        covered = {"V:21236": 0, "V:26127": 0, "IV:26256": 0}
        for h, q in segs:
            hs = blast_hsps(outdir, q, "seg") if len(q) < 80000 else []
            f10 = scan_kmer(q, fam10, 3, limit=len(q))
            n_f10 += len(f10)
            for key, (chrom, c) in {"V:21236": ("V", 21236), "V:26127": ("V", 26127), "IV:26256": ("IV", 26256)}.items():
                if any(x["chrom"] == chrom and min(x["ss"], x["se"]) <= c - 150 and max(x["ss"], x["se"]) >= c + 183 and x["pident"] >= 85 for x in hs):
                    covered[key] += 1
        rows.append({"isolate": iso, "group": "carrier" if iso in CARRIERS else "non_carrier", "n_vl_segments": len(segs),
                     "FAM10_33mer_copies_in_V_IV_L_segments_le3mm": n_f10, "V-L.4_V21236_flank_colinear": covered["V:21236"],
                     "V-L.2_V26127_flank_colinear": covered["V:26127"], "IV-L.3_IV26256_flank_colinear": covered["IV:26256"]})
    return rows


def polarity_rows(outdir):
    lin = lineages()
    d = os.path.join(outdir, "inputs", "illumina_probe_counts")
    rows = []
    for f in sorted(os.listdir(d)):
        iso = f.split(".")[0]
        c = {r["probe"]: int(r["n_spanning"]) for r in read_tsv(os.path.join(d, f))}
        a32199 = c["A_32199"]
        dele = c["DEL_27253_32199"]
        cez = c["G_C_CEZ_outer"]
        df = c["G_C_DF_32199"]
        d62 = c["C_DF5062_outer"]
        d03 = c["C_DF5103_outer"]
        d2 = c["DEL_27994_28205"]
        MIN_MOSAIC, MIN_STATE = 10, 5
        calls = []
        if cez >= MIN_MOSAIC:
            calls.append("FAM10_mosaic_CEZ_type_I:32199")
        if d62 >= MIN_MOSAIC:
            calls.append("FAM10_mosaic_DF5062_type_I:31293")
        if d03 >= MIN_MOSAIC:
            calls.append("FAM10_mosaic_DF5103_type_I:28205")
        if df >= MIN_MOSAIC:
            calls.append("FAM10_mosaic_DF5111_DF5123_type_I:32199")
        if not calls:
            if a32199 >= MIN_STATE and dele < MIN_STATE:
                calls.append("CEW1_continuous_I:32199")
            elif dele >= MIN_STATE and a32199 < MIN_STATE:
                calls.append("deletion_27253_32199_I-L.1_side")
            elif dele >= MIN_STATE and a32199 >= MIN_STATE:
                calls.append("mixed_CEW1_and_deletion")
            else:
                calls.append("none_of_the_probes")
        rows.append({"isolate": iso, "lineage": lin.get(iso, "NA"), "A_CEW1_continuous_I32199": a32199, "DEL_I27253_to_I32199": dele,
                     "DEL_I27994_to_I28205": d2, "mosaic_CEZ_type": cez, "mosaic_DF5062_type": d62, "mosaic_DF5103_type": d03,
                     "mosaic_DF5111_DF5123_type": df, "I28205_block_depth_proxy": c["A_28205"],
                     "arrangement_call": ";".join(calls)})
    return rows


def run_analyze(outdir):
    import tempfile
    refs = load_ref(outdir)
    arr, kept_cew1 = arrangement_rows(outdir, refs)
    cols = [k for k in arr[0] if not k.startswith("_")]
    write_tsv(os.path.join(outdir, "il_arrangement_assemblies.tsv"), cols, [[r[k] for k in cols] for r in arr])
    tsd = tsd_rows(outdir, refs, arr)
    cols = [k for k in tsd[0] if not k.startswith("_")]
    write_tsv(os.path.join(outdir, "il_junction_tsd.tsv"), cols, [[r.get(k, "") for k in cols] for r in tsd])
    with tempfile.TemporaryDirectory() as tmp:
        dv = divergence_rows(outdir, refs, arr, tsd, tmp)
    cols = ["comparison", "a", "b", "a_group", "region", "identity_pct", "aligned_bp", "note"]
    write_tsv(os.path.join(outdir, "il_divergence.tsv"), cols, [[r.get(k, "") for k in cols] for r in dv])
    cm = copy_vs_move_rows(outdir, refs, arr)
    cols = list(cm[0])
    write_tsv(os.path.join(outdir, "il_source_copy_vs_move.tsv"), cols, [[r[k] for k in cols] for r in cm])
    pol = polarity_rows(outdir)
    cols = list(pol[0])
    write_tsv(os.path.join(outdir, "il_arrangement_by_isolate.tsv"), cols, [[r[k] for k in cols] for r in pol])


def run_finish(outdir):
    """Recompute the polarity table, add the ONT family_heal copy-vs-move evidence, write lineage summary and il_fam10_tests.tsv."""
    pol = polarity_rows(outdir)
    cols = list(pol[0])
    write_tsv(os.path.join(outdir, "il_arrangement_by_isolate.tsv"), cols, [[r[k] for k in cols] for r in pol])
    # lineage summary
    summ = defaultdict(lambda: defaultdict(list))
    for r in pol:
        for call in r["arrangement_call"].split(";"):
            summ[r["lineage"]][call].append(r["isolate"])
    rows = []
    for lin in sorted(summ):
        for call, isos in sorted(summ[lin].items()):
            rows.append((lin, call, len(isos), ",".join(isos)))
    write_tsv(os.path.join(outdir, "il_arrangement_by_lineage.tsv"), ["lineage", "arrangement_call", "n_isolates", "isolates"], rows)
    # copy vs move: assembly FAM10 33-mers on other contigs + ONT intact FAM10 reads (family_heal)
    cm = read_tsv(os.path.join(outdir, "il_source_copy_vs_move.tsv"))
    fh = defaultdict(lambda: [0, 0])
    for r in read_tsv(os.path.join(BMO, "cbm_isolate_sites", "family_heal", "FAM10", "summary.tsv")):
        fh[r["isolate"]][0] += int(r["intact"])
        fh[r["isolate"]][1] += int(r["rev_healed"])
    seg_k = "n_vl_segments" if "n_vl_segments" in cm[0] else "n_V_IV_left_end_assembly_segments_all_contigs"
    f10_k = "FAM10_33mer_copies_in_V_IV_L_segments_le3mm" if "n_vl_segments" in cm[0] else "FAM10_33mer_copies_in_those_segments_le3mm"
    rows = [(r["isolate"], r["group"], r[seg_k], r[f10_k], fh[r["isolate"]][0], fh[r["isolate"]][1]) for r in cm]
    write_tsv(os.path.join(outdir, "il_source_copy_vs_move.tsv"),
              ["isolate", "group", "n_V_IV_left_end_assembly_segments_all_contigs", "FAM10_33mer_copies_in_those_segments_le3mm",
               "ONT_reads_intact_FAM10_33mer_family_heal", "ONT_reads_telomere_joined_to_FAM10_positions_18_33_family_heal"], rows)
    carriers_cm = {r[0]: r for r in rows if r[1] == "carrier"}
    tsd = {r["carrier"]: r for r in read_tsv(os.path.join(outdir, "il_junction_tsd.tsv"))}
    dv = read_tsv(os.path.join(outdir, "il_divergence.tsv"))
    span = {(r["isolate"], r["label"]): r for r in read_tsv(os.path.join(outdir, "ont_span.tsv"))}
    ps = {r["isolate"]: r for r in pol}

    def ident(cmp, a, b=None):
        for r in dv:
            if r["comparison"] == cmp and r["a"] == a and (b is None or r["b"] == b):
                return r["identity_pct"]
        return ""

    nb = ["CEZ-010", "CEZ-061", "CEZ-077", "CEZ-083", "CEZ-107", "CEZ-119", "CEZ-166", "CEZ-274"]
    span_nb = "; ".join(f"{i}:{span[(i, 'noncarrier_outward150_to_I32199')]['n_spanning_primary']}" for i in nb if (i, 'noncarrier_outward150_to_I32199') in span)
    span_c = "; ".join(f"{i}:{span[(i, 'carrier_assembly_right_flank_to_I32199')]['n_spanning_primary']}" for i in ("CEZ-138", "CEZ-156", "CEZ-263", "DF5123"))
    cew1_span = span[("CEW1", "cew1_continuity_I27100_32300_nxOscTipu1.2")]["n_spanning_primary"]
    mos = {r["a"]: r for r in dv if r["comparison"] == "mosaic_V_IV_L_blocks_vs_CEW1_source"}
    own = {r["a"]: r for r in dv if r["comparison"] == "mosaic_V_IV_L_blocks_vs_own_assembly_other_contigs"}
    cez_pair = [float(r["identity_pct"]) for r in dv if r["comparison"] == "carriers_sharing_J32199" and r["a"].startswith("CEZ") and r["b"].startswith("CEZ")]
    cez_nc = [float(r["identity_pct"]) for r in dv if r["comparison"] == "carrier_vs_noncarrier" and r["a"].startswith("CEZ")]
    def mx(d, k):
        return d[k]["identity_pct"] or "NA"
    f = "il_arrangement_assemblies.tsv;il_arrangement_by_isolate.tsv;ont_span.tsv"
    T = []

    def add(j, carriers, test, verdict, evidence, files):
        T.append((j, carriers, test, verdict, evidence, files))

    # ---------------- J32199 CEZ type
    cz = "CEZ-047,CEZ-138,CEZ-156,CEZ-263"
    add("I:32199 (CEZ type)", cz, "empty_site", "supports_relocation",
        f"The junction is the inward end of a 5.0 kb CEW1 segment (I:27254-32198) missing in every non-CEW1 assembly (I:27253 joins I:32199 through a 20 bp linker); "
        f"carriers add the FAM10 mosaic outward of I:27196, inside the I-L.1 block. Non-carrier haplotype = I-L.1 kept half 88 bp outward of I:32199 with continuous flank across I:27196 "
        f"(assemblies CEZ-010,-077,-119,-166); ONT reads spanning outward-150..I:32199+100 in non-carriers: {span_nb}; in carriers' own assemblies (right flank to I:32199): {span_c}; "
        f"CEW1: {cew1_span} ONT reads span I:27100-32300 on nxOscTipu1.2. Illumina reads over the deletion junction (non-carrier allele): see DEL_I27253_to_I32199 in il_arrangement_by_isolate.tsv. "
        f"Caveat: the empty site is an I-L.1-bearing allele (the motif is replaced, not absent) and the read-level junction I:32199 is not the insertion junction (outer junction I:27196).", f)
    add("I:32199 (CEZ type)", cz, "source_copy_vs_move", "supports_relocation",
        "Source V-L/IV-L FAM10 copies persist: carriers show intact FAM10 33-mer ONT reads (CEZ-047 "
        f"{carriers_cm['CEZ-047'][4]}, CEZ-138 {carriers_cm['CEZ-138'][4]}, CEZ-156 {carriers_cm['CEZ-156'][4]}, CEZ-263 {carriers_cm['CEZ-263'][4]}) and FAM10 33-mer copies on other assembly contigs "
        f"(CEZ-047 {carriers_cm['CEZ-047'][3]}, CEZ-156 {carriers_cm['CEZ-156'][3]}, CEZ-263 {carriers_cm['CEZ-263'][3]}, CEZ-138 {carriers_cm['CEZ-138'][3]}). Copy, not move [INFERENCE: V-L.2/V-L.4/IV-L.3 are identical, so the specific source copy is not resolved].",
        "il_source_copy_vs_move.tsv;../../cbm_isolate_sites/family_heal/FAM10/summary.tsv")
    add("I:32199 (CEZ type)", cz, "tsd", "untestable",
        "Distal end of the insertion is the cut/telomere end, so only the inner boundary (I:27196) exists in CEZ-047,-156,-263 (no chr I flank outward of the mosaic in their contigs). "
        f"CEZ-138 has a weak left chr I block (I:26366-26438, 74 bp, 90.5%): replaced CEW1 interval {tsd['CEZ-138']['cew1_interval_replaced']} ({tsd['CEZ-138']['cew1_interval_len']} bp), insert {tsd['CEZ-138']['insert_length_bp']} bp, "
        "0 bp microhomology and no 2-20 bp direct repeat at either end. Right-boundary microhomology 0 bp in all four.", "il_junction_tsd.tsv")
    add("I:32199 (CEZ type)", cz, "divergence_flank", "supports_relocation",
        f"I:28900-44318 flank identity among CEZ carriers {min(cez_pair):.2f}-{max(cez_pair):.2f}% (n={len(cez_pair)} pairs); carriers vs non-carriers {min(cez_nc):.2f}-{max(cez_nc):.2f}%; non-carrier pairs 99.8-99.97%; carriers vs CEW1 ~97.9%. "
        "[INFERENCE] the mosaic sits on one derived haplotype shared by all carriers, so the copy event predates their common ancestor and is not a recent isolate-private event.", "il_divergence.tsv")
    add("I:32199 (CEZ type)", cz, "divergence_source", "supports_relocation",
        f"Mosaic V/IV-L blocks vs CEW1 source: CEZ-138 {mx(mos,'CEZ-138')}%, CEZ-156 {mx(mos,'CEZ-156')}%, CEZ-263 {mx(mos,'CEZ-263')}% (CEZ-047: no assembled V/IV block in clip contig); vs the carrier's own other-contig copies: "
        f"CEZ-156 {mx(own,'CEZ-156')}%, CEZ-263 {mx(own,'CEZ-263')}%. Divergence from source (3-11%) far exceeds carrier-carrier flank divergence (<=0.1%): the mosaic was copied before the carrier clade split and has diverged from CEW1's copies [INFERENCE].", "il_divergence.tsv")
    add("I:32199 (CEZ type)", cz, "polarity", "untestable",
        "JU75 (outgroup) has no spanning read for any probe at I:32199 (CEW1-continuous 0, deletion 0, all carrier junctions 0) although 195 reads span the I:28205 block, so the outgroup state is unresolved. "
        "CEZ-type junction reads occur only in NML (CEZ-047,-144,-156,-263 in NML, plus CEZ-138 of unassigned lineage) while the I-L.1 deletion allele and CEW1-continuous allele occur in NML, SML and LL: I-L.1 arrangement is the more widespread [INFERENCE: ancestral], but rooting by the outgroup is not possible. "
        "CEZ-144 also carries the CEZ-type junction (30 Illumina reads, 19 ONT reads span it; also 12 deletion-junction reads) and is a ninth carrier candidate.", "il_arrangement_by_isolate.tsv;il_arrangement_by_lineage.tsv")
    # ---------------- J32199 DF type
    dfc = "DF5111,DF5123"
    add("I:32199 (DF5111/DF5123 type)", dfc, "empty_site", "supports_relocation",
        "Non-carrier haplotype as above (SML non-carriers have CEW1-continuous I:32199 in CEW1, JU1005, JU136; deletion allele in JU1431). DF5111/DF5123 carry a 2353 bp insert between I:27015 and I:32199 (CEW1 I:27016-32198 replaced) "
        "with the 20 bp linker of the non-carrier deletion allele (TTCAAAAGTCAAGGAAGCGA) at its inner end; FAM10 33-mer copy 12.5 kb outward in DF5123. DF5123: 63 ONT reads span the assembled right flank to I:32199. No same-lineage SML assembly without the arrangement is available (CEW1 reference only).", f)
    add("I:32199 (DF5111/DF5123 type)", dfc, "source_copy_vs_move", "supports_relocation",
        f"Intact FAM10 33-mer ONT reads DF5111 {carriers_cm['DF5111'][4]}, DF5123 {carriers_cm['DF5123'][4]}; FAM10 33-mer on other contigs DF5111 {carriers_cm['DF5111'][3]}, DF5123 {carriers_cm['DF5123'][3]}. Source persists (copy).", "il_source_copy_vs_move.tsv")
    add("I:32199 (DF5111/DF5123 type)", dfc, "tsd", "against",
        f"Two chr I boundaries exist (left I:27015, right I:32199): {tsd['DF5111']['insert_length_bp']} bp insert, microhomology 0 bp at both ends, no 2-20 bp direct repeat at insert ends that also lies in the CEW1 target site (DF5111 and DF5123). The insert starts TGTTGGAACAAGCATAATTA.", "il_junction_tsd.tsv")
    add("I:32199 (DF5111/DF5123 type)", dfc, "divergence_flank", "supports_relocation",
        f"DF5111 vs DF5123 flank {ident('carriers_sharing_J32199','DF5111','DF5123')}% (shared haplotype); vs CEZ carriers 96.5-97.6%, equal to NML-SML divergence (DF5123 vs CEZ non-carriers 98.1-98.2%). The arrangement predates the DF5111/DF5123 split and arose independently of the CEZ carriers (different mosaic content) [INFERENCE].", "il_divergence.tsv")
    add("I:32199 (DF5111/DF5123 type)", dfc, "divergence_source", "supports_relocation",
        f"Mosaic vs CEW1 source: DF5111 {mx(mos,'DF5111')}%, DF5123 {mx(mos,'DF5123')}%; vs own other-contig copies: DF5111 {mx(own,'DF5111')}% (clip contig), DF5123 {mx(own,'DF5123')}%. Older than the split (flank 99.1%).", "il_divergence.tsv")
    add("I:32199 (DF5111/DF5123 type)", dfc, "polarity", "untestable",
        "Type found in 2 of 6 SML isolates (DF5111, DF5123) and no other lineage; JU75 has no probe state. I-L.1 alleles (CEW1-continuous: CEW1, JU1005, JU136; deletion: JU1431) fill the other SML isolates [INFERENCE: I-L.1 ancestral, FAM10 derived]; outgroup cannot root it.", "il_arrangement_by_isolate.tsv;il_arrangement_by_lineage.tsv")
    # ---------------- J31293
    add("I:31293", "DF5062", "empty_site", "untestable",
        "DF5062 is the only assembled LL isolate. Its contig (clip contig) joins I:27317-28790 to I:32105 and carries the mosaic outward of I:27317; read junction I:31293 is not the insertion junction. LL non-carriers lack assemblies and only Illumina is available; "
        f"JU495 (LL, Illumina only) carries the same junction ({ps['JU495']['mosaic_DF5062_type']} reads vs {ps['DF5062']['mosaic_DF5062_type']} in DF5062) but no LL isolate without it has an assembled empty site.", "il_arrangement_assemblies.tsv;il_arrangement_by_isolate.tsv")
    add("I:31293", "DF5062", "source_copy_vs_move", "supports_relocation",
        f"Intact FAM10 33-mer ONT reads {carriers_cm['DF5062'][4]}; FAM10 33-mer copies on other contigs {carriers_cm['DF5062'][3]}. Source persists (copy).", "il_source_copy_vs_move.tsv")
    add("I:31293", "DF5062", "tsd", "untestable", f"One boundary only (right flank I:27317; no chr I flank outward of the mosaic on the single-read contig); microhomology {tsd['DF5062']['right_junction_microhomology_bp']} bp.", "il_junction_tsd.tsv")
    add("I:31293", "DF5062", "divergence_flank", "untestable", "Single assembled LL isolate; DF5062 flank vs CEW1 98.3% over 13.0 kb, no same-junction assembled partner (JU495 is Illumina only).", "il_divergence.tsv")
    add("I:31293", "DF5062", "divergence_source", "supports_relocation", f"Mosaic vs CEW1 source {mx(mos,'DF5062')}% and vs own other-contig copies {mx(own,'DF5062')}% (single-read racon contig, ONT error inflates divergence).", "il_divergence.tsv")
    add("I:31293", "DF5062", "polarity", "untestable",
        "Type found in 2 of 14 LL isolates (DF5062, JU495); 11 LL isolates carry the I-L.1 deletion allele; JU75 has no probe state. I-L.1 arrangement is the common LL state [INFERENCE: ancestral], not rooted by the outgroup.", "il_arrangement_by_isolate.tsv;il_arrangement_by_lineage.tsv")
    # ---------------- J28205
    add("I:28205", "DF5103", "empty_site", "supports_relocation",
        "DF5110 (NML) assembly: contig starts at I-L.1 (I:27187) and runs I:27463-27994 then I:28205 (the same 211 bp deletion I:27995-28204 that DF5103 has), i.e. continuous chr I outward of the DF5103 insertion point I:27927 through I-L.1. "
        f"Illumina: the 211 bp deletion allele occurs in DF5103 ({ps['DF5103']['DEL_I27994_to_I28205']}), DF5110 ({ps['DF5110']['DEL_I27994_to_I28205']}), JU177, JU178, JU2551 (all NML); DF5110/JU177/JU178/JU2551 have no DF5103-type junction.", "il_arrangement_assemblies.tsv;il_arrangement_by_isolate.tsv")
    add("I:28205", "DF5103", "source_copy_vs_move", "supports_relocation",
        f"Intact FAM10 33-mer ONT reads {carriers_cm['DF5103'][4]}; no FAM10 33-mer on other assembled V/IV segments (0), so the source is carried by reads only. Copy [INFERENCE].", "il_source_copy_vs_move.tsv")
    add("I:28205", "DF5103", "tsd", "untestable", f"One boundary: right flank I:27927 (100% over 68 bp) preceded by the mosaic; no chr I block outward. Microhomology {tsd['DF5103']['right_junction_microhomology_bp']} bp.", "il_junction_tsd.tsv")
    add("I:28205", "DF5103", "divergence_flank", "supports_relocation",
        f"DF5103 vs DF5110 flank I:28900-44318 {ident('pair_baseline','DF5103','DF5110')}% (DF5103 vs CEW1 {ident('flank_vs_CEW1','DF5103')}%, DF5110 vs CEW1 {ident('flank_vs_CEW1','DF5110')}%): DF5103 sits within the DF5110/JU177/JU178/JU2551 NML sub-clade. The insertion arose after that clade's shared 211 bp deletion [INFERENCE].", "il_divergence.tsv")
    add("I:28205", "DF5103", "divergence_source", "supports_relocation", f"Mosaic vs CEW1 source {mx(mos,'DF5103')}% and vs own other-contig copies {mx(own,'DF5103')}% (8-9% vs 0.2% flank): source copy is older than the DF5103-DF5110 split, so the mosaic block was assembled from diverged copies [INFERENCE].", "il_divergence.tsv")
    add("I:28205", "DF5103", "polarity", "supports_relocation",
        "Within the NML sub-clade defined by the 211 bp deletion (DF5103, DF5110, JU177, JU178, JU2551), four isolates keep the I-L.1-bearing end and only DF5103 the FAM10 mosaic, so FAM10 is derived in DF5103 [INFERENCE]; JU75 has no probe state and the outgroup is uninformative.", "il_arrangement_by_isolate.tsv;il_arrangement_by_lineage.tsv")
    write_tsv(os.path.join(outdir, "il_fam10_tests.tsv"), ["junction", "carriers", "test", "verdict", "evidence", "files"], T)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "probes":
        cmd_probes(sys.argv[2])
    elif cmd == "classify":
        cmd_classify(sys.argv[2])
    elif cmd == "finish":
        run_finish(sys.argv[2])
    elif cmd == "analyze":
        run_analyze(sys.argv[2])
    else:
        sys.exit(__doc__)
