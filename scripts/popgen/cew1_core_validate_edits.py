#!/usr/bin/env python3
"""Validate the nxOscTipu1.2 edits by comparing reads mapped to nxOscTipu1.1 and nxOscTipu1.2 with the same mapper.

  cew1_core_validate_edits.py prep  EDITS_TSV OUT_DIR
      Writes OUT_DIR/edits_map.tsv (id, contig, pos11, pos12, ref, alt, class, run) and OUT_DIR/windows.bed (edit +/-
      WINDOW bp in 1.1 coordinates, merged, 0-based) used to extract reads.
  cew1_core_validate_edits.py check OUT_DIR REF11 REF12 ONT11 ONT12 ILL11 ILL12
      For every edit and each read set: reads that fully span the edit window ([site - run - 1, site + len + run + 1] in the
      reference of that mapping) and carry any mismatch or indel in it are discordant. A good edit drops the Illumina
      discordant fraction. Illumina verdict: pass (<= 0.2), weak (<= 0.5), fail, nodata (< 5 spanning reads). ONT is
      reported for reference only: its homopolymer indel errors survive a correct reference.
      Also scans Illumina pileups over every edit's +/-WINDOW bp for positions with >= 50% non-reference reads (depth >= 10)
      outside all edit windows, and compares the two mappings after mapping 1.1 coordinates to 1.2: positions that appear
      only on 1.2 were introduced by the patch.
Outputs in OUT_DIR: edits_validation.tsv, residual_only_12.tsv, residual_only_11.tsv. Needs samtools on PATH.
"""
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict

CG = re.compile(r"(\d+)([MIDNSHP=X])")
WINDOW = 300
MIN_SPAN = 5
MIN_BQ = 20
MIN_MQ = 10


def load_fasta(p):
    d, n, b = {}, None, []
    for line in open(p):
        if line[0] == ">":
            if n:
                d[n] = "".join(b).upper()
            n, b = line[1:].split()[0], []
        else:
            b.append(line.strip())
    d[n] = "".join(b).upper()
    return d


def classify(ref, alt, note):
    run = re.search(r"homopolymer run (\d+)", note)
    run = int(run.group(1)) if run else 0
    if abs(len(alt) - len(ref)) >= 100:
        return "sv", run
    if "core SNV" in note:
        return "core_snv", run
    if note.startswith("core Clair3"):
        return ("core_indel_hp4plus" if run >= 4 else "core_indel_short"), run
    if "homopolymer run" in note:
        return ("window_indel_hp4plus" if run >= 4 else "window_indel_short"), run
    return "junction", run


def shifts(edits):
    per = defaultdict(list)
    for c, p, r, a, *_ in edits:
        per[c].append((p, len(a) - len(r)))
    for c in per:
        per[c].sort()
    return per


def to12(per, c, pos):
    """1.1 coordinate -> 1.2 coordinate for a position that is not inside an edit."""
    return pos + sum(d for q, d in per.get(c, []) if q < pos)


def prep(edits_tsv, out_dir, contig=None):
    edits = []
    for line in list(open(edits_tsv))[1:]:
        f = line.rstrip("\n").split("\t")
        if contig is None or f[0] == contig:
            edits.append((f[0], int(f[1]), f[2], f[3], f[5]))
    per = shifts(edits)
    wins = defaultdict(list)
    with open(f"{out_dir}/edits_map.tsv", "w") as fh:
        for c, p, r, a, note in edits:
            cls, run = classify(r, a, note)
            fh.write("\t".join(map(str, [f"{c}:{p}", c, p, to12(per, c, p), r, a, cls, run])) + "\n")
            wins[c].append((max(0, p - WINDOW - 1), p + WINDOW))
    with open(f"{out_dir}/windows.bed", "w") as fh:
        for c in sorted(wins):
            cur = None
            for s, e in sorted(wins[c]):
                if cur and s <= cur[1]:
                    cur[1] = max(cur[1], e)
                else:
                    if cur:
                        fh.write(f"{c}\t{cur[0]}\t{cur[1]}\n")
                    cur = [s, e]
            fh.write(f"{c}\t{cur[0]}\t{cur[1]}\n")


def reads(bam, c, lo, hi):
    out = subprocess.run(["samtools", "view", "-F", "2308", "-q", str(MIN_MQ), bam, f"{c}:{lo}-{hi}"],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        yield line.split("\t")


def walk(f):
    """Yield (kind, refpos, readbase, bq) for aligned bases ('M'), deleted ref bases ('D') and insertions ('I', before refpos)."""
    r, q = int(f[3]), 0
    seq, qual = f[9], f[10]
    for n, op in CG.findall(f[5]):
        n = int(n)
        if op in "M=X":
            for k in range(n):
                yield "M", r + k, seq[q + k], (ord(qual[q + k]) - 33 if qual != "*" else 40)
            r += n
            q += n
        elif op == "I":
            yield "I", r, None, 0
            q += n
        elif op == "S":
            q += n
        elif op in "DN":
            if op == "D":
                for k in range(n):
                    yield "D", r + k, None, 0
            r += n


def aln_end(f):
    r = int(f[3])
    for n, op in CG.findall(f[5]):
        if op in "MDN=X":
            r += int(n)
    return r - 1


def disc_stats(bam, ref, c, lo, hi, illumina):
    """(spanning reads, discordant reads) for window lo..hi (1-based, inclusive) on contig c of reference seq ref."""
    n = d = 0
    for f in reads(bam, c, lo, hi):
        if int(f[3]) > lo or aln_end(f) < hi:
            continue
        n += 1
        hit = False
        for kind, pos, base, bq in walk(f):
            if pos < lo or pos > hi:
                continue
            if kind == "M":
                if base != ref[pos - 1] and (not illumina or bq >= MIN_BQ):
                    hit = True
            elif kind == "D" or (kind == "I" and pos > lo):
                hit = True
            if hit:
                break
        d += hit
    return n, d


def scan(bam, ref, c, lo, hi):
    """Per position (depth, non-reference reads) of Illumina reads, MAPQ >= MIN_MQ, base quality >= MIN_BQ; deletions count."""
    dep, alt = Counter(), Counter()
    for f in reads(bam, c, lo, hi):
        for kind, pos, base, bq in walk(f):
            if pos < lo or pos > hi or kind == "I":
                continue
            if kind == "D":
                dep[pos] += 1
                alt[pos] += 1
            elif bq >= MIN_BQ:
                dep[pos] += 1
                alt[pos] += base != ref[pos - 1]
    return dep, alt


def check(out_dir, ref11, ref12, ont11, ont12, ill11, ill12):
    r11, r12 = load_fasta(ref11), load_fasta(ref12)
    emap = [l.rstrip("\n").split("\t") for l in open(f"{out_dir}/edits_map.tsv")]
    per = defaultdict(list)
    for _id, c, p11, _p12, r, a, _cls, _run in emap:
        per[c].append((int(p11), len(a) - len(r)))
    for c in per:
        per[c].sort()
    rows, win11, win12 = [], defaultdict(set), defaultdict(set)
    scan11, scan12 = {}, {}
    for eid, c, p11, p12, r, a, cls, run in emap:
        p11, p12, run = int(p11), int(p12), int(run)
        w = max(run, 2) + 1
        lo11, hi11 = p11 - w, p11 + len(r) - 1 + w
        lo12, hi12 = p12 - w, p12 + len(a) - 1 + w
        res = [disc_stats(ont11, r11[c], c, lo11, hi11, False), disc_stats(ont12, r12[c], c, lo12, hi12, False),
               disc_stats(ill11, r11[c], c, lo11, hi11, True), disc_stats(ill12, r12[c], c, lo12, hi12, True)]
        n12, d12 = res[3]
        f12 = d12 / n12 if n12 else -1
        verdict = "nodata" if n12 < MIN_SPAN else "pass" if f12 <= 0.2 else "weak" if f12 <= 0.5 else "fail"
        rows.append([eid, cls, run, *[x for t in res for x in t], f"{f12:.2f}", verdict])
        win11[c].update(range(lo11, hi11 + 1))
        win12[c].update(range(lo12, hi12 + 1))
        for tag, bam, ref, lo, hi, store in (("11", ill11, r11, p11 - WINDOW, p11 + WINDOW, scan11),
                                             ("12", ill12, r12, p12 - WINDOW, p12 + WINDOW, scan12)):
            dep, alt = scan(bam, ref[c], c, max(1, lo), hi)
            for pos in dep:
                store[(c, pos)] = (dep[pos], alt[pos])
    hdr = ["id", "class", "run", "ont11_n", "ont11_disc", "ont12_n", "ont12_disc", "ill11_n", "ill11_disc", "ill12_n",
           "ill12_disc", "ill12_frac", "verdict"]
    with open(f"{out_dir}/edits_validation.tsv", "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")

    def residual(store, wins):
        return {k: v for k, v in store.items() if k[1] not in wins[k[0]] and v[0] >= 10 and v[1] / v[0] >= 0.5}

    res11, res12 = residual(scan11, win11), residual(scan12, win12)
    res11_in12 = {(c, to12(per, c, p)): v for (c, p), v in res11.items()}
    only12 = {k: v for k, v in res12.items() if k not in res11_in12}
    only11 = {k: v for k, v in res11_in12.items() if k not in res12}
    for name, d in (("residual_only_12.tsv", only12), ("residual_only_11.tsv", only11)):
        with open(f"{out_dir}/{name}", "w") as fh:
            for (c, p), (dp, al) in sorted(d.items()):
                fh.write(f"{c}\t{p}\t{dp}\t{al}\n")
    print(f"residual Illumina sites outside edit windows: 1.1={len(res11)} 1.2={len(res12)} "
          f"only_in_1.2={len(only12)} only_in_1.1={len(only11)}")
    summarise(rows)


def summarise(rows):
    by = defaultdict(list)
    for row in rows:
        by[row[1]].append(row)
    print("class\tn\tpass\tweak\tfail\tnodata\tmedian_ill11_frac\tmedian_ill12_frac\tmedian_ont11_frac\tmedian_ont12_frac")
    for cls, rs in sorted(by.items()):
        v = Counter(r[-1] for r in rs)

        def med(i_n, i_d):
            xs = [r[i_d] / r[i_n] for r in rs if r[i_n] >= MIN_SPAN]
            return f"{statistics.median(xs):.2f}" if xs else "NA"
        print(f"{cls}\t{len(rs)}\t{v['pass']}\t{v['weak']}\t{v['fail']}\t{v['nodata']}\t{med(7, 8)}\t{med(9, 10)}\t{med(3, 4)}\t{med(5, 6)}")


if __name__ == "__main__":
    if sys.argv[1] == "prep":
        prep(*sys.argv[2:5])
    elif sys.argv[1] == "summary":
        allrows = []
        for d in sys.argv[2:]:
            for line in list(open(f"{d}/edits_validation.tsv"))[1:]:
                f = line.rstrip("\n").split("\t")
                allrows.append(f[:3] + [int(x) for x in f[3:11]] + f[11:])
        summarise(allrows)
    else:
        check(*sys.argv[2:9])
