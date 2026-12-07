#!/usr/bin/env python3
"""Short-read tests for the chromosome III left end (III-L) of O. tipulae natural isolates (issue #98).

Subcommands (all coordinates nxOscTipu1.2, 1-based, unless a column says _1p1):

  s6 XLSX EDITS MEME OUTDIR
      Dockendorff et al. 2022 Table S6 -> candidate III-L replacement breaks: SFEs with telomere-read frequency
      > 0 in a III-L-lacking strain, 0 in CEW1 and CEW1_germ and > 0 in at most MAX_OTHER of the 16 other strains.
      Lifts nxOscTipu1.1 -> 1.2 (rule below), scores the SFE sequence with the CBM PWM, writes
      OUTDIR/s6_strain_specific_sfes.tsv and OUTDIR/inputs/slices.tsv (reference slices for the read pull).
        lift rule: pos_1p2 = pos_1p1 + sum(len(alt) - len(ref)) over every correction in edits_nxOscTipu1.1_to_1.2.tsv on
        the same contig whose 1.1 position is < pos_1p1. S6 start/end are BED-style (0-based start); the 1-based
        position of a one-base site is `end`. Check: III-L canonical 16300 -> 16304 (the III-L.1 site on 1.2).

  pileup SLICES_TSV ISOLATE OUTPREFIX     (reads SAM on stdin; run on Farm22 inside the LSF array)
      From reads mapped to the slice FASTA: MAPQ>=20 depth in 1-kb windows, zero-depth runs and soft-clipped
      telomere junctions (>= 2 tandem TTAGGC/GCCTAA units in a clip, within JUNC_TOL bp of the aligned end).

  refscan OUTDIR SLICES_FA MEME
      CBM score of the nxOscTipu1.2 reference around each candidate (best 33-mer on either strand within +-REF_PAD bp of
      the lifted site) -> s6_ref_context_scores.tsv. The S6 sequence is only 51 bp, so this checks the motif that sits
      near, not at, the telomere-healed base.

  private OUTDIR
      Junctions (>= PRIV_MIN reads, >= 1 MAPQ>=20 read) in a III-L-lacking isolate that are absent (< 2 reads) from CEW1 and
      present (>= 2 reads) in <= PRIV_MAX_OTHER of the other non-lacking isolates (+-3 bp clusters, same side)
      -> iiil_private_junctions.tsv. Run after report.

  report OUTDIR
      Merges the per-isolate pileup outputs into iiil_depth_profile.tsv, iiil_telomere_junctions.tsv,
      iiil_absent_intervals.tsv, iiil_isolate_summary.tsv.
"""
import csv
import math
import os
import re
import sys
from collections import defaultdict

MAX_OTHER = 3          # candidate SFEs: telomere reads in <= 3 of the 16 non-lacking, non-CEW1 strains
HIGH_FREQ = 10.0       # normalised frequency above which support is called "high"
THRESH = 28.06         # weakest of the 25 END-seq sites (min_substitutions/thresholds.tsv)
REF_PAD = 100
LACKING = ["JU1881", "DF5062", "JU495", "PS320", "JU1355", "BC4783", "JU1094"]
PAD = 5000
LEFT_SLICE = (1, 100000)
CONTROL = ("III", 5000000, 5100000)
WIN = 1000
DEPTH_MAX = 80000
JUNC_TOL = 8
MIN_CLIP = 12
ZERO_MIN = 20
TELO = re.compile(r"(?:TTAGGC){2,}|(?:GCCTAA){2,}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def load_edits(path):
    ed = defaultdict(list)
    for r in csv.DictReader(open(path), delimiter="\t"):
        ed[r["contig"]].append((int(r["pos"]), len(r["alt"]) - len(r["ref"])))
    for v in ed.values():
        v.sort()
    return ed


def lift(ed, contig, pos):
    return pos + sum(d for p, d in ed.get(contig, []) if p < pos)


def cmd_s6(xlsx, edits, meme, out):
    import numpy as np
    import pandas as pd
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cbm_min_substitutions import encode, kmin, read_meme
    ed = load_edits(edits)
    L = np.asarray(read_meme(meme), dtype=np.float64)
    W = L.shape[0]
    mats = {"+": L, "-": L[::-1, ::-1].copy()}
    colmax = {s: m.max(1) for s, m in mats.items()}
    rows_idx = np.arange(W)
    d = pd.read_excel(xlsx)
    strains = list(d.columns[12:])
    others = [c for c in strains if c not in LACKING + ["CEW1", "CEW1_germ"]]
    assert len(others) == 16 and all(c in strains for c in LACKING)

    def score(seq):
        codes = encode(seq.upper())
        best = (-1e9, "", -1, 99)
        if len(codes) < W:
            return best
        for st in "+-":
            for i in range(len(codes) - W + 1):
                win = codes[i:i + W]
                if (win == 4).any():
                    continue
                per = mats[st][rows_idx, win]
                s = float(per.sum())
                if s > best[0]:
                    cum = np.cumsum(-np.sort(-(colmax[st] - per)))
                    best = (s, st, i, int(kmin(np.array([s]), cum[None, :], THRESH)[0]))
        return best

    outr = []
    for _, r in d.iterrows():
        lack = [s for s in LACKING if r[s] > 0]
        oth = [s for s in others if r[s] > 0]
        if not lack or r["CEW1"] != 0 or r["CEW1_germ"] != 0 or len(oth) > MAX_OTHER:
            continue
        contig = r["chr"].replace("chr", "")
        s1, e1 = int(r["start"]) + 1, int(r["end"])      # 1-based, BED -> 1-based
        sc, st, off, k = score(str(r["sequence (stranded)"]))
        mx = max(r[s] for s in LACKING)
        outr.append({
            "sfe": r["SFE Name"], "contig": contig, "start_1p1": s1, "end_1p1": e1, "strand": r["strand"],
            "start_1p2": lift(ed, contig, s1), "end_1p2": lift(ed, contig, e1),
            "closest_end": r["closest chromosome end"],
            "dist_to_canonical_bp": int(r["distance to the nearest Canonical SFEs"]),
            "support": "high" if mx >= HIGH_FREQ else "low",
            "n_lacking_strains_pos": len(lack), "n_other_strains_pos_of_16": len(oth),
            "other_strains_pos": ";".join(f"{s}={r[s]:.3g}" for s in oth) or ".",
            "others_max": f"{max(r[o] for o in others):.3f}", "others_mean": f"{np.mean([r[o] for o in others]):.3f}",
            "CEW1": f"{r['CEW1']:.3f}", "CEW1_germ": f"{r['CEW1_germ']:.3f}",
            **{s: f"{r[s]:.3f}" for s in LACKING},
            "cbm_score": f"{sc:.2f}", "cbm_strand": st, "cbm_offset_in_seq": off,
            "min_subs_to_28.06": k,
            "seq_len": len(str(r["sequence (stranded)"])), "sequence": r["sequence (stranded)"],
        })
    outr.sort(key=lambda x: (x["support"] != "high", -max(float(x[s]) for s in LACKING)))
    os.makedirs(f"{out}/inputs", exist_ok=True)
    with open(f"{out}/s6_strain_specific_sfes.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(outr[0]), delimiter="\t")
        w.writeheader()
        w.writerows(outr)
    # slices: III-L, control, candidates +-PAD merged per contig
    iv = defaultdict(list)
    for r in outr:
        iv[r["contig"]].append((max(1, r["start_1p2"] - PAD), r["end_1p2"] + PAD, r["sfe"]))
    sl = [("III_L", "III", LEFT_SLICE[0], LEFT_SLICE[1], "left end"), ("CTRL", CONTROL[0], CONTROL[1], CONTROL[2], "control")]
    n = 0
    for c, lst in sorted(iv.items()):
        lst.sort()
        cur = None
        for a, b, name in lst:
            if cur and a <= cur[1]:
                cur[1] = max(cur[1], b)
                cur[2].append(name)
            else:
                if cur:
                    n += 1
                    sl.append((f"C{n:03d}", c, cur[0], cur[1], ",".join(cur[2])))
                cur = [a, b, [name]]
        n += 1
        sl.append((f"C{n:03d}", c, cur[0], cur[1], ",".join(cur[2])))
    with open(f"{out}/inputs/slices.tsv", "w") as fh:
        fh.write("slice\tcontig\tstart\tend\tcontent\n")
        for s in sl:
            fh.write("\t".join(map(str, s)) + "\n")
    print(f"{len(outr)} candidate SFEs, {len(sl)} slices", file=sys.stderr)


def cmd_refscan(out, fa, meme):
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cbm_min_substitutions import encode, kmin, read_meme
    from numpy.lib.stride_tricks import sliding_window_view
    L = np.asarray(read_meme(meme), dtype=np.float64)
    W = L.shape[0]
    mats = {"+": L, "-": L[::-1, ::-1].copy()}
    seqs, name = {}, None
    for line in open(fa):
        if line[0] == ">":
            name = line[1:].strip()
            seqs[name] = []
        else:
            seqs[name].append(line.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    sl = load_slices(f"{out}/inputs/slices.tsv")
    rows = np.arange(W)
    with open(f"{out}/s6_ref_context_scores.tsv", "w") as fh:
        fh.write("sfe\tcontig\tsite_1p2\tbest_score\tstrand\tstart_1p2\toffset_from_site\tmin_subs_to_28.06\twindow_plus\n")
        for r in csv.DictReader(open(f"{out}/s6_strain_specific_sfes.tsv"), delimiter="\t"):
            k = next(k for k, (c, a, b, _) in sl.items() if k[0] == "C" and c == r["contig"] and a <= int(r["start_1p2"]) <= b)
            _, s0, _, _ = sl[k]
            site = int(r["start_1p2"])
            lo = max(0, site - s0 - REF_PAD)
            sub = seqs[k][lo:site - s0 + REF_PAD + 1]
            codes = encode(sub)
            best = (-1e9, "", 0, 0)
            for st in "+-":
                win = sliding_window_view(codes, W)
                bad = (win == 4).any(1)
                per = mats[st][rows, np.where(win == 4, 0, win)]
                sc = np.where(bad, -np.inf, per.sum(1))
                i = int(sc.argmax())
                if sc[i] > best[0]:
                    cm = (mats[st].max(1) - per[i])
                    cum = np.cumsum(-np.sort(-cm))
                    best = (float(sc[i]), st, i, int(kmin(np.array([sc[i]]), cum[None, :], THRESH)[0]))
            sc, st, i, kk = best
            fh.write(f"{r['sfe']}\t{r['contig']}\t{site}\t{sc:.2f}\t{st}\t{lo + s0 + i}\t{lo + s0 + i - site}\t{kk}\t{sub[i:i + W]}\n")


PRIV_MIN = 5
PRIV_MAX_OTHER = 3


def cmd_private(out):
    rows = list(csv.DictReader(open(f"{out}/iiil_telomere_junctions.tsv"), delimiter="\t"))
    lack_all = LACKING + ["DF5111", "CEZ-107", "CEZ-047", "CEZ-061"]
    by = defaultdict(list)
    for r in rows:
        if r["locus"] != "III_L" and int(r["position_1p2"]) < 600:
            continue
        by[(r["contig"], r["side"])].append(r)
    outr = []
    for (c, side), lst in by.items():
        lst.sort(key=lambda r: int(r["position_1p2"]))
        clusters = []
        for r in lst:
            if clusters and int(r["position_1p2"]) - clusters[-1][-1]["_p"] <= 3:
                clusters[-1].append({**r, "_p": int(r["position_1p2"])})
            else:
                clusters.append([{**r, "_p": int(r["position_1p2"])}])
        for cl in clusters:
            tot = defaultdict(lambda: [0, 0])
            for r in cl:
                tot[r["isolate"]][0] += int(r["n_reads"])
                tot[r["isolate"]][1] += int(r["n_mapq20"])
            top = max(cl, key=lambda r: int(r["n_reads"]))
            if tot.get("CEW1", [0])[0] >= 2:
                continue
            others = [i for i, v in tot.items() if i not in lack_all and i != "CEW1" and v[0] >= 2]
            for iso, (n, n20) in tot.items():
                if iso in lack_all and n >= PRIV_MIN and n20 >= 1 and len(others) <= PRIV_MAX_OTHER:
                    outr.append((iso, c, top["_p"], side, top["unit"], n, n20, len(others), ";".join(others) or ".",
                                 top["locus"], top["nearest_s6_sfe"], top["dist_to_sfe_bp"]))
    outr.sort(key=lambda x: (x[0], -x[5]))
    with open(f"{out}/iiil_private_junctions.tsv", "w") as fh:
        fh.write("isolate\tcontig\tposition_1p2\tside\tunit\tn_reads\tn_mapq20\tn_other_nonlacking_isolates_with_junction\tother_isolates\tslice\tnearest_s6_sfe\tdist_to_sfe_bp\n")
        for r in outr:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(outr)} private junctions", file=sys.stderr)


def load_slices(path):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        out[r["slice"]] = (r["contig"], int(r["start"]), int(r["end"]), r["content"])
    return out


def cmd_pileup(slices_tsv, iso, prefix):
    sl = load_slices(slices_tsv)
    n = {k: v[2] - v[1] + 1 for k, v in sl.items()}
    cov20 = {k: [0] * (n[k] + 2) for k in sl}
    covany = {k: [0] * (n[k] + 2) for k in sl}
    junc = defaultdict(lambda: [0, 0, [], [0, 0]])     # key -> reads, q20, mapqs, strand counts
    nread = 0
    for line in sys.stdin:
        if line[0] == "@":
            continue
        f = line.rstrip("\n").split("\t")
        flag, rname, pos, mapq, cigar, seq = int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9]
        if flag & 0x904 or rname not in sl:
            continue
        nread += 1
        ops = [(int(a), b) for a, b in CIG.findall(cigar)]
        # depth over M/=/X
        p = pos
        for ln, op in ops:
            if op in "M=X":
                covany[rname][p] += 1
                covany[rname][p + ln] -= 1
                if mapq >= 20:
                    cov20[rname][p] += 1
                    cov20[rname][p + ln] -= 1
                p += ln
            elif op in "DN":
                p += ln
        ref_end = p - 1
        # telomere junctions in soft clips
        if seq == "*":
            continue
        contig, s0, _, _ = sl[rname]
        lead = ops[0][0] if ops[0][1] == "S" else 0
        trail = ops[-1][0] if ops[-1][1] == "S" else 0
        for side, ln in (("left", lead), ("right", trail)):
            if ln < MIN_CLIP:
                continue
            clip = seq[:ln] if side == "left" else seq[len(seq) - ln:]
            for m in TELO.finditer(clip):
                near = (m.end() >= ln - JUNC_TOL) if side == "left" else (m.start() <= JUNC_TOL)
                if near:
                    jp = pos if side == "left" else ref_end
                    key = (rname, contig, jp + s0 - 1, side, m.group()[:6])
                    j = junc[key]
                    j[0] += 1
                    j[1] += mapq >= 20
                    j[2].append(mapq)
                    j[3][1 if flag & 0x10 else 0] += 1
                    break
    # depth
    def depth(arr, ln):
        d, c = [], 0
        for i in range(1, ln + 1):
            c += arr[i]
            d.append(c)
        return d
    with open(f"{prefix}.depth.tsv", "w") as fh:
        fh.write("isolate\tslice\tcontig\twin_start\twin_end\tmean_q20\tmean_anyq\n")
        for k, (contig, s0, e0, _) in sl.items():
            if k == "III_L":
                lim, step = DEPTH_MAX, WIN
            elif k == "CTRL":
                lim, step = n[k], WIN
            else:
                continue
            d20, dany = depth(cov20[k], n[k]), depth(covany[k], n[k])
            for a in range(0, min(lim, n[k]), step):
                b = min(a + step, n[k])
                fh.write(f"{iso}\t{k}\t{contig}\t{a + s0}\t{b + s0 - 1}\t"
                         f"{sum(d20[a:b]) / (b - a):.3f}\t{sum(dany[a:b]) / (b - a):.3f}\n")
    with open(f"{prefix}.zero_runs.tsv", "w") as fh:
        fh.write("isolate\tslice\tcontig\tstart\tend\tlen\tlevel\n")
        for k, (contig, s0, e0, _) in sl.items():
            if k != "III_L":
                continue
            for lvl, arr in (("q20", cov20[k]), ("anyq", covany[k])):
                d = depth(arr, n[k])
                i = 0
                while i < len(d):
                    if d[i] == 0:
                        j = i
                        while j + 1 < len(d) and d[j + 1] == 0:
                            j += 1
                        if j - i + 1 >= ZERO_MIN:
                            fh.write(f"{iso}\t{k}\t{contig}\t{i + s0}\t{j + s0}\t{j - i + 1}\t{lvl}\n")
                        i = j + 1
                    else:
                        i += 1
    with open(f"{prefix}.telo.tsv", "w") as fh:
        fh.write("isolate\tslice\tcontig\tposition_1p2\tside\tunit\tn_reads\tn_mapq20\tmapq_min\tmapq_median\tmapq_max\tn_fwd\tn_rev\n")
        for (rname, contig, jp, side, unit), (c, c20, mq, st) in sorted(junc.items(), key=lambda x: (x[0][0], x[0][2])):
            mq.sort()
            fh.write(f"{iso}\t{rname}\t{contig}\t{jp}\t{side}\t{unit}\t{c}\t{c20}\t{mq[0]}\t{mq[len(mq) // 2]}\t{mq[-1]}\t{st[0]}\t{st[1]}\n")
    print(f"{iso}: {nread} primary alignments on slices", file=sys.stderr)


def cmd_report(out):
    pd_dir = f"{out}/inputs/pileup"
    sl = load_slices(f"{out}/inputs/slices.tsv")
    isos = sorted({f.split(".")[0] for f in os.listdir(pd_dir) if f.endswith(".depth.tsv")})
    lineage = {}
    sh = os.path.join(os.path.dirname(out), "..", "site_history", "site_history.tsv")
    for r in csv.DictReader(open(sh), delimiter="\t"):
        lineage[r["isolate"]] = r["lineage"]
    # depth
    ctrl, rows = {}, []
    for iso in isos:
        cw = [float(r["mean_q20"]) for r in csv.DictReader(open(f"{pd_dir}/{iso}.depth.tsv"), delimiter="\t")
              if r["slice"] == "CTRL"]
        cw = sorted(cw[1:-1])
        ctrl[iso] = cw[len(cw) // 2]
        for r in csv.DictReader(open(f"{pd_dir}/{iso}.depth.tsv"), delimiter="\t"):
            if r["slice"] == "III_L":
                rows.append((iso, int(r["win_start"]), int(r["win_end"]), float(r["mean_q20"]), float(r["mean_anyq"])))
    with open(f"{out}/iiil_depth_profile.tsv", "w") as fh:
        fh.write("isolate\tlineage\twin_start_1p2\twin_end_1p2\tdepth_q20\tdepth_anyq\tcontrol_median_q20\tnorm_q20\tnorm_anyq\n")
        for iso, a, b, d20, dany in rows:
            c = ctrl[iso]
            fh.write(f"{iso}\t{lineage.get(iso, 'NA')}\t{a}\t{b}\t{d20:.3f}\t{dany:.3f}\t{c:.3f}\t{d20 / c:.4f}\t{dany / c:.4f}\n")
    # telomere junctions, annotated with S6 candidates
    s6 = list(csv.DictReader(open(f"{out}/s6_strain_specific_sfes.tsv"), delimiter="\t"))
    tel = []
    for iso in isos:
        tel += list(csv.DictReader(open(f"{pd_dir}/{iso}.telo.tsv"), delimiter="\t"))
    with open(f"{out}/iiil_telomere_junctions.tsv", "w") as fh:
        cols = ["isolate", "lineage", "locus", "slice", "contig", "position_1p2", "side", "unit", "n_reads", "n_mapq20",
                "mapq_min", "mapq_median", "mapq_max", "n_fwd", "n_rev", "nearest_s6_sfe", "dist_to_sfe_bp"]
        fh.write("\t".join(cols) + "\n")
        for r in tel:
            p = int(r["position_1p2"])
            best = min(((abs(p - (int(s["start_1p2"]) + int(s["end_1p2"])) // 2), s["sfe"]) for s in s6
                        if s["contig"] == r["contig"]), default=(None, "."))
            locus = "III_L" if r["slice"] == "III_L" else r["slice"]
            vals = {**r, "lineage": lineage.get(r["isolate"], "NA"), "locus": locus,
                    "nearest_s6_sfe": best[1], "dist_to_sfe_bp": best[0] if best[0] is not None else "NA"}
            fh.write("\t".join(str(vals[c]) for c in cols) + "\n")
    # absent intervals around the canonical site
    site = 16304
    with open(f"{out}/iiil_absent_intervals.tsv", "w") as fh:
        fh.write("isolate\tlineage\tlevel\tzero_run_start\tzero_run_end\tlen\tcontains_16304\tnote\n")
        for iso in isos:
            runs = list(csv.DictReader(open(f"{pd_dir}/{iso}.zero_runs.tsv"), delimiter="\t"))
            for lvl in ("q20", "anyq"):
                hit = [r for r in runs if r["level"] == lvl and int(r["start"]) <= site + 5000 and int(r["end"]) >= site - 5000]
                if not hit:
                    fh.write(f"{iso}\t{lineage.get(iso, 'NA')}\t{lvl}\t.\t.\t0\tFalse\tno zero run >= {ZERO_MIN} bp within +-5 kb of III:{site}\n")
                for r in hit:
                    c = int(r["start"]) <= site <= int(r["end"])
                    fh.write(f"{iso}\t{lineage.get(iso, 'NA')}\t{lvl}\t{r['start']}\t{r['end']}\t{r['len']}\t{c}\t\n")
    # per-isolate summary at the canonical site and at the JU1094 SFE (III:16,943)
    zr = defaultdict(list)
    for iso in isos:
        for r in csv.DictReader(open(f"{pd_dir}/{iso}.zero_runs.tsv"), delimiter="\t"):
            if r["level"] == "anyq":
                zr[iso].append((int(r["start"]), int(r["end"])))
    jc = defaultdict(lambda: [0, 0, 0])
    for r in tel:
        if r["slice"] == "III_L" and r["side"] == "left":
            p, i = int(r["position_1p2"]), r["isolate"]
            if 16298 <= p <= 16312:
                jc[i][0] += int(r["n_reads"])
            if 16940 <= p <= 16948:
                jc[i][1] += int(r["n_reads"])
                jc[i][2] += int(r["n_mapq20"])
    w16, w17 = {}, {}
    for iso, a, b, d20, dany in rows:
        if a == 16001:
            w16[iso] = dany / ctrl[iso]
        if a == 17001:
            w17[iso] = dany / ctrl[iso]
    with open(f"{out}/iiil_isolate_summary.tsv", "w") as fh:
        fh.write("isolate\tlineage\tgroup\tzero_run_anyq_containing_or_ending_nearest_16304\trun_end_minus_16304\t"
                 "canonical_16298_16312_left_telomere_reads\treads_at_16940_16948_left_telomere\tn_mapq20_at_16940_16948\t"
                 "norm_anyq_16001_17000\tnorm_anyq_17001_18000\n")
        for iso in isos:
            run = [z for z in zr[iso] if z[0] <= site + 2 and z[1] >= 15800]
            run = max(run, key=lambda z: z[1]) if run else None
            fh.write("\t".join(map(str, [iso, lineage.get(iso, "NA"), "lacking" if iso in LACKING + ["DF5111", "CEZ-107", "CEZ-047", "CEZ-061"] else "other",
                     f"{run[0]}-{run[1]}" if run else ".", run[1] - site if run else ".", *jc[iso], f"{w16[iso]:.4f}", f"{w17[iso]:.4f}"])) + "\n")
    print(f"{len(isos)} isolates; wrote profile, junctions, absent intervals", file=sys.stderr)


if __name__ == "__main__":
    cmds = {"s6": (cmd_s6, 4), "pileup": (cmd_pileup, 3), "report": (cmd_report, 1), "private": (cmd_private, 1), "refscan": (cmd_refscan, 3)}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds or len(sys.argv) - 2 != cmds[sys.argv[1]][1]:
        sys.exit(__doc__)
    cmds[sys.argv[1]][0](*sys.argv[2:])
