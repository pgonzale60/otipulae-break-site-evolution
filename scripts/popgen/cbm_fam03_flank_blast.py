#!/usr/bin/env python3
"""Is FAM03 present in the 20 isolates? Each CEW1 FAM03 copy with its flanks, blastn against every germline T2T
assembly (#98, REPORT cbm_isolate_sites §7). Farm22 host python3; samtools and blast from containers.

Usage: cbm_fam03_flank_blast.py SITE_IDS_TSV VARIANT_TABLE GENOMES_TSV OUT_DIR
  SITE_IDS_TSV   results/UNFROZEN/popgen/break_motif_origin/site_ids/site_ids.tsv (family FAM03 rows: the six copies)
  VARIANT_TABLE  cbm_isolate_sites/variant_table.tsv (start1, strand and 33-mer of each copy: the core)
  GENOMES_TSV    isolate<TAB>fasta; nxOscTipu1.2 is added as CEW1, the positive control

Per copy the query is one nxOscTipu1.2 window, cut into segments in the end's frame (distal = towards the tip):
  distal    FLANK bp beyond the unit's distal edge
  unit      the FAM03 unit, UNIT_DISTAL bp distal to UNIT_INTERIOR bp interior of the site (cbm_unit_distribution.py)
  interior  FLANK bp beyond the unit's interior edge
  core      the site 33-mer (inside unit)
blastn -task blastn -dust no -soft_masking false (evalue 1e-20) against each genome. HSPs >= MIN_ID identity and
>= MIN_LEN bp count. Per (genome, copy), each contig's query coverage per segment is the union of its HSPs; the best
contig is the one covering most of the two flanks, then the unit. Calls (best contig):
  present        both flanks >= HALF covered and unit >= HALF: the copy sits between its own flanks
  empty_site     both flanks >= HALF, unit < LOW, and the flank HSPs lie within ADJ bp of each other on the contig
  partial        both flanks >= HALF, any other unit state
  one flank only (end_bp: bp from that flank's hit to the contig end on the side where the unit should follow):
    unit_one_flank      unit >= HALF on the same contig (the unit sits next to only one of its CEW1 flanks)
    no_unit_past_flank  unit < LOW and UNIT_LEN <= end_bp <= END_ZONE: the contig runs on past where the copy would be,
                        near the chromosome end, without it (absent at that position, or the end is rearranged)
    truncated           end_bp < UNIT_LEN: the assembly stops before the copy; untestable
    flank_off_end       end_bp > END_ZONE: the flank matches away from a chromosome end (a paralogous flank)
    one_flank_other     any other unit coverage
  flanks_absent  neither flank >= HALF on any contig
core_seq is the genome's sequence aligned to the 33 core columns, on the nxOscTipu1.2 + strand (best-contig HSP
covering the whole core), core_mm its mismatches/indels to the CEW1 copy. unit_loci: genome loci (contig, 20 kb
bins) where the unit is >= LOW covered, any copy, i.e. FAM03 unit copies anywhere in the assembly.
Outputs: queries.tsv, hits.tsv, calls.tsv, unit_loci.tsv
"""
import csv
import os
import subprocess
import sys
from collections import defaultdict

site_tsv, vt_tsv, genomes_tsv, out = sys.argv[1:5]
S, PG17 = os.environ["SCRATCH"], os.environ["PG17"]
REF12 = f"{S}/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa"
PY = f"{PG17}/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img"
BLAST = "/nfs/treeoflife-01/teams/shared/nextflow/cache/nxf_singularity/blast-2.16.0--h66d330f_5.img"
X = "singularity exec -B /lustre -B /nfs"
UNIT_DISTAL, UNIT_INTERIOR, FLANK = 385, 4700, 2000
MIN_ID, MIN_LEN, HALF, LOW, ADJ, BIN, END_ZONE = 85.0, 100, 0.5, 0.2, 1000, 20000, 100000
UNIT_LEN = UNIT_DISTAL + UNIT_INTERIOR + 1
COLS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore slen qseq sseq"
COMP = str.maketrans("ACGTNacgtn-", "TGCANtgcan-")


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


def union(iv):
    n, end = 0, 0
    for a, b in sorted(iv):
        a = max(a, end + 1)
        if b >= a:
            n += b - a + 1
            end = b
    return n


os.makedirs(f"{out}/db", exist_ok=True)
sites = [r for r in csv.DictReader(open(site_tsv), delimiter="\t") if r["family"] == "FAM03"]
vt = {r["site"]: r for r in csv.DictReader((l for l in open(vt_tsv) if not l.startswith("#")), delimiter="\t")}
segs = {}  # copy -> {segment: (q_lo, q_hi)}, 1-based on the + strand window
with open(f"{out}/queries.fa", "w") as fa, open(f"{out}/queries.tsv", "w") as qt:
    qt.write("copy\tcontig\twin_start\twin_end\tsegment\tq_start\tq_end\n")
    for r in sites:
        c, pos, left = r["contig"], int(r["pos_nxOscTipu1.2"]), r["end"].endswith("-L")
        if left:
            d = (pos - UNIT_DISTAL - FLANK, pos - UNIT_DISTAL - 1)
            u = (pos - UNIT_DISTAL, pos + UNIT_INTERIOR)
            i = (pos + UNIT_INTERIOR + 1, pos + UNIT_INTERIOR + FLANK)
        else:
            d = (pos + UNIT_DISTAL + 1, pos + UNIT_DISTAL + FLANK)
            u = (pos - UNIT_INTERIOR, pos + UNIT_DISTAL)
            i = (pos - UNIT_INTERIOR - FLANK, pos - UNIT_INTERIOR - 1)
        lo, hi = min(d + u + i), max(d + u + i)
        seq = "".join(sh(f"{X} {PY} samtools faidx {REF12} {c}:{lo}-{hi}").splitlines()[1:]).upper()
        s1 = int(vt[r["site_id"]]["start1"])
        core = seq[s1 - lo:s1 - lo + 33]
        assert core == (vt[r["site_id"]]["seq"] if vt[r["site_id"]]["strand"] == "+" else
                        vt[r["site_id"]]["seq"].translate(COMP)[::-1]), (r["site_id"], core)
        sg = {k: (a - lo + 1, b - lo + 1) for k, (a, b) in (("distal", d), ("unit", u), ("interior", i))}
        sg["core"] = (s1 - lo + 1, s1 - lo + 33)
        segs[r["site_id"]] = sg
        fa.write(f">{r['site_id']}\n{seq}\n")
        for k in ("distal", "unit", "interior", "core"):
            qt.write(f"{r['site_id']}\t{c}\t{lo}\t{hi}\t{k}\t{segs[r['site_id']][k][0]}\t{segs[r['site_id']][k][1]}\n")

genomes = [("CEW1", REF12)] + [tuple(l.split("\t")[:2]) for l in open(genomes_tsv).read().split("\n") if l]
hits_out = open(f"{out}/hits.tsv", "w")
hits_out.write("genome\t" + COLS.replace(" ", "\t").replace("\tqseq\tsseq", "") + "\n")
calls, loci = [], []
for g, fa in genomes:
    db = f"{out}/db/{g}"
    if not os.path.exists(f"{db}.ndb"):
        sh(f"{X} {BLAST} makeblastdb -in {fa} -dbtype nucl -out {db}")
    raw = sh(f"{X} {BLAST} blastn -task blastn -dust no -soft_masking false -evalue 1e-20 -num_threads 4 "
             f"-max_target_seqs 500 -query {out}/queries.fa -db {db} -outfmt '6 {COLS}'").splitlines()
    hsps = defaultdict(list)  # copy -> hsp dicts
    for l in raw:
        f = l.split("\t")
        if float(f[2]) < MIN_ID or int(f[3]) < MIN_LEN:
            continue
        hits_out.write(g + "\t" + "\t".join(f[:11]) + "\n")
        h = dict(zip(COLS.split(), f))
        for k in ("qstart", "qend", "sstart", "send", "slen"):
            h[k] = int(h[k])
        hsps[h["qseqid"]].append(h)
    for cp, sg in segs.items():
        by_contig = defaultdict(list)
        for h in hsps[cp]:
            by_contig[h["sseqid"]].append(h)

        def cov(hs, seg):
            a, b = sg[seg]
            return union([(max(h["qstart"], a), min(h["qend"], b)) for h in hs if h["qend"] >= a and h["qstart"] <= b]) / (b - a + 1)

        best, bc = None, {"distal": 0.0, "unit": 0.0, "interior": 0.0}
        for ctg, hs in by_contig.items():
            cv = {k: cov(hs, k) for k in ("distal", "unit", "interior")}
            if (cv["distal"] + cv["interior"], cv["unit"]) > (bc["distal"] + bc["interior"], bc["unit"]):
                best, bc = ctg, cv
        hs = by_contig.get(best, [])
        call, tip, gap = "flanks_absent", "", ""
        fl = {k: [h for h in hs if h["qend"] >= sg[k][0] and h["qstart"] <= sg[k][1]] for k in ("distal", "interior")}
        if bc["distal"] >= HALF and bc["interior"] >= HALF:
            dpos = [p for h in fl["distal"] for p in (h["sstart"], h["send"])]
            ipos = [p for h in fl["interior"] for p in (h["sstart"], h["send"])]
            gap = min(abs(a - b) for a in dpos for b in ipos)
            call = "present" if bc["unit"] >= HALF else ("empty_site" if bc["unit"] < LOW and gap <= ADJ else "partial")
        elif bc["distal"] >= HALF or bc["interior"] >= HALF:
            call = "one_flank_other"
            side = "distal" if bc["distal"] >= HALF else "interior"
            h0 = max(fl[side], key=lambda h: float(h["bitscore"]))
            # direction from the flank towards where the unit should be, in query (+ window) coordinates
            unit_lower_q = (side == "interior") == (sg["distal"][0] < sg["unit"][0])
            plus = h0["sstart"] <= h0["send"]
            s_lo, s_hi = min(h0["sstart"], h0["send"]), max(h0["sstart"], h0["send"])
            tip = s_lo - 1 if unit_lower_q == plus else h0["slen"] - s_hi
            if bc["unit"] >= HALF:
                call = "unit_one_flank"
            elif tip < UNIT_LEN:
                call = "truncated"
            elif tip > END_ZONE:
                call = "flank_off_end"
            elif bc["unit"] < LOW:
                call = "no_unit_past_flank"
        core_seq, core_mm = "", ""
        ca, cb = sg["core"]
        for h in sorted(hs, key=lambda h: -float(h["bitscore"])):
            if h["qstart"] <= ca and h["qend"] >= cb:
                q, s, qp, got = h["qseq"], h["sseq"], h["qstart"], []
                for qc, sc in zip(q, s):
                    if ca <= qp <= cb:
                        got.append((qc, sc))
                    if qc != "-":
                        qp += 1
                core_seq = "".join(sc for _, sc in got)
                core_mm = sum(qc != sc for qc, sc in got)
                break
        calls.append([g, cp, best or "", f"{bc['distal']:.2f}", f"{bc['unit']:.2f}", f"{bc['interior']:.2f}", call,
                      gap, tip, core_seq, core_mm])
    # unit copies anywhere: unit coverage per (contig, BIN) from all six queries' unit segments
    bins = defaultdict(list)
    for cp, sg in segs.items():
        a, b = sg["unit"]
        for h in hsps[cp]:
            if h["qend"] >= a and h["qstart"] <= b:
                bins[(h["sseqid"], min(h["sstart"], h["send"]) // BIN)].append((max(h["qstart"], a) - a, min(h["qend"], b) - a))
    for (ctg, bn), iv in sorted(bins.items()):
        c = union(iv) / (UNIT_DISTAL + UNIT_INTERIOR + 1)
        if c >= LOW:
            loci.append([g, ctg, bn * BIN, f"{c:.2f}"])
hits_out.close()
with open(f"{out}/calls.tsv", "w") as fh:
    fh.write("genome\tcopy\tbest_contig\tdistal_cov\tunit_cov\tinterior_cov\tcall\tflank_gap_bp\tend_bp\tcore_seq\tcore_mm\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in calls)
with open(f"{out}/unit_loci.tsv", "w") as fh:
    fh.write("genome\tcontig\tbin_start\tunit_cov\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in loci)
print(sum(r[6] == "present" for r in calls), "present of", len(calls))
