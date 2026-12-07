#!/usr/bin/env python3
"""6a: triage Clair3 PASS calls (non-healed ONT, GRS windows) against Illumina and the reference context.

Usage: cew1_6a_clair3_triage.py OUT_DIR REF_FA ILLUMINA_BAM [CLAIR3_SUBDIR=clair3] > clair3_triage.tsv
Tiers (first match): D within 50 bp of an edit already in ref/edits.tsv; L ONT depth < MIN_DP (low coverage, includes
germline-only sequence in eliminated regions); A ONT AF >= 0.8 and >= 5 Illumina reads with >= 80% on the alt allele
(reference-error candidate); B ONT AF >= 0.8 but Illumina does not confirm (disagrees or < 5 reads); E ONT AF < 0.8 but
Illumina >= 80% alt with >= 5 reads (discordant, ONT homopolymer undercalling likely); C everything else (variation).
GT is not used: Clair3 writes 1/1 at AF 0.3 on noisy ONT data. Needs samtools on PATH.
"""
import glob, gzip, os, re, subprocess, sys
from collections import Counter
CG = re.compile(r"(\d+)([MIDNSHP=X])")
HOM_AF, MIN_ILL, ILL_FRAC, MIN_DP = 0.8, 5, 0.8, 10

def load_fasta(p):
    d, n, b = {}, None, []
    for l in open(p):
        if l[0] == ">":
            if n: d[n] = "".join(b).upper()
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    d[n] = "".join(b).upper(); return d

def ill_counts(bam, c, pos, ref, alt):
    out = subprocess.run(["samtools", "view", "-q", "20", "-F", "2308", bam, f"{c}:{pos}-{pos + max(len(ref), 2)}"],
                         capture_output=True, text=True, check=True).stdout
    cnt = Counter()
    for line in out.splitlines():
        f = line.split("\t"); p = int(f[3]); seq, qual = f[9], f[10]; q = 0; r = p
        base = None; after = None   # base at pos; what follows pos (M, D len, I len)
        ops = [(int(n), o) for n, o in CG.findall(f[5])]
        for k, (n, o) in enumerate(ops):
            if o in "M=X":
                if r <= pos < r + n:
                    i = q + pos - r; base = (seq[i], ord(qual[i]) - 33)
                    if pos == r + n - 1:
                        nxt = ops[k + 1] if k + 1 < len(ops) else None
                        after = (nxt[1], nxt[0]) if nxt and nxt[1] in "ID" else ("M", 0)
                    else: after = ("M", 0)
                r += n; q += n
            elif o in "DN": r += n
            elif o in "IS": q += n
        if base is None or base[1] < 20: continue
        if len(ref) == 1 and len(alt) == 1:
            cnt["alt" if base[0] == alt else "ref" if base[0] == ref else "other"] += 1
        elif len(ref) > len(alt):
            cnt["alt" if after[0] == "D" and after[1] == len(ref) - len(alt) else "ref" if after[0] == "M" else "other"] += 1
        elif len(alt) > len(ref):
            cnt["alt" if after[0] == "I" and after[1] == len(alt) - len(ref) else "ref" if after[0] == "M" else "other"] += 1
        else: cnt["ref" if base[0] == ref[0] else "other"] += 1
    return cnt

def homopolymer(s, pos, ref, alt):
    i = pos  # 0-based index of base after anchor
    j = pos + 1 if len(ref) != len(alt) else pos - 1
    k = pos if len(ref) != len(alt) else pos - 1
    b = s[k]; n = 1
    a = k - 1
    while a >= 0 and s[a] == b: n += 1; a -= 1
    a = k + 1
    while a < len(s) and s[a] == b: n += 1; a += 1
    return n

def main():
    out_dir, ref_fa, ill = sys.argv[1:4]
    clair_dir = sys.argv[4] if len(sys.argv) > 4 else "clair3"
    ref = load_fasta(ref_fa)
    edits = []
    for l in list(open(os.path.join(out_dir, "ref", "edits.tsv")))[1:]:
        f = l.split("\t"); edits.append((f[0], int(f[1])))
    junc = []
    for l in list(open(os.path.join(out_dir, "ref_artifact_candidates.tsv")))[1:]:
        f = l.split("\t")
        if int(f[2]) >= 5: junc.append((f[0], int(f[1])))
    print("\t".join(["contig", "pos", "ref", "alt", "type", "qual", "gt", "ont_dp", "ont_af", "ill_ref", "ill_alt", "ill_other",
                     "homopolymer_run", "dist_junction", "dist_edit", "tier"]))
    for vcf in sorted(glob.glob(os.path.join(out_dir, clair_dir, "*", "merge_output.vcf.gz"))):
        for line in gzip.open(vcf, "rt"):
            if line[0] == "#": continue
            f = line.rstrip("\n").split("\t")
            if f[6] != "PASS": continue
            c, pos, r, a = f[0], int(f[1]), f[3], f[4].split(",")[0]
            fm = dict(zip(f[8].split(":"), f[9].split(":")))
            gt, dp, af = fm["GT"], int(fm["DP"]), float(fm["AF"].split(",")[0])  # multi-allelic: AF of the first alt, as `a`
            typ = "SNV" if len(r) == len(a) == 1 else "INS" if len(a) > len(r) else "DEL" if len(a) < len(r) else "MNV"
            cn = ill_counts(ill, c, pos, r, a)
            dj = min([abs(pos - s) for cc, s in junc if cc == c], default=-1)
            de = min([abs(pos - s) for cc, s in edits if cc == c], default=-1)
            hom = af >= HOM_AF
            n_ill = cn["ref"] + cn["alt"]
            ill_alt = n_ill >= MIN_ILL and cn["alt"] / n_ill >= ILL_FRAC
            if 0 <= de <= 50: tier = "D"
            elif dp < MIN_DP: tier = "L"
            elif hom: tier = "A" if ill_alt else "B"
            elif ill_alt: tier = "E"
            else: tier = "C"
            print("\t".join(map(str, [c, pos, r, a, typ, f[5], gt, dp, af, cn["ref"], cn["alt"], cn["other"],
                                      homopolymer(ref[c], pos, r, a), dj, de, tier])))

if __name__ == "__main__":
    main()
