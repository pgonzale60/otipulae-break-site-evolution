#!/usr/bin/env python3
"""Is the CEZ-047 culture mixed with CEZ-061? Read fractions of CEZ-061-private SNP alleles in CEZ-047 reads.

Usage: cez047_mix_check.py select JOINT_VCF_QUERY_TSV SAMPLES_TXT CHROM_SIZES_1P1 OUT_DIR
       cez047_mix_check.py tally SET_NAME SAMPLE PLATFORM PILEUP_QUERY_TSV SITES_TSV >> tally.tsv

select: biallelic SNPs (QUAL >= 30, query of the 43-isolate joint call on nxOscTipu1.1) where the donor isolate is 1/1 with
DP >= 5 and every other isolate except CEZ-047 is 0/0 with DP >= 3 (at most 2 missing), outside 200 kb of chromosome ends.
Donors: CEZ-061 (test) and CEZ-274 (control: an isolate not suspected of mixing with CEZ-047). CEZ-047 is unconstrained,
so a mixture is not filtered out.
Illumina and ONT reads are both mapped to nxOscTipu1.1, the frame of the joint call.
tally: per site, reads with the donor allele and with the reference allele (bcftools mpileup -a AD); prints one summary row.
"""
import statistics
import sys

DONORS = ("CEZ-061", "CEZ-274")
TARGET = "CEZ-047"
END_MARGIN = 200_000


def select(query_tsv, samples_txt, sizes, out_dir):
    names = open(samples_txt).read().split()
    size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sizes)}
    outs = {d: open(f"{out_dir}/sites_{d}.tsv", "w") for d in DONORS}
    for line in open(query_tsv):
        chrom, pos, ref, alt, *gts = line.rstrip("\n").split("\t")
        p = int(pos)
        if p <= END_MARGIN or p > size[chrom] - END_MARGIN:
            continue
        g = {}
        for n, f in zip(names, gts):
            gt, dp = f.split(":")
            g[n] = (gt.replace("|", "/"), int(dp) if dp not in (".", "") else 0)
        for d in DONORS:
            gt, dp = g[d]
            if gt != "1/1" or dp < 5:
                continue
            miss = 0
            ok = True
            for n in names:
                if n in (d, TARGET):
                    continue
                gt2, dp2 = g[n]
                if gt2 == "0/0" and dp2 >= 3:
                    continue
                if gt2 in ("./.", ".") or dp2 < 3:
                    miss += 1
                    if miss > 2:
                        ok = False
                        break
                    continue
                ok = False
                break
            if ok:
                outs[d].write(f"{chrom}\t{pos}\t{ref}\t{alt}\n")


def tally(set_name, sample, platform, pileup, sites):
    want = {}
    for line in open(sites):
        f = line.rstrip("\n").split("\t")
        want[(f[0], int(f[1]))] = (f[2], f[3])
    fracs, n_alt_sites, tot_ref, tot_alt, n = [], 0, 0, 0, 0
    for line in open(pileup):
        c, p, ref, alts, ad = line.rstrip("\n").split("\t")
        key = (c, int(p))
        if key not in want or ad in (".", ""):
            continue
        wref, walt = want[key]
        if ref.upper() != wref.upper():
            continue
        alleles = [ref.upper()] + alts.upper().split(",")
        counts = [int(x) for x in ad.split(",")]
        r = counts[0]
        a = counts[alleles.index(walt.upper())] if walt.upper() in alleles else 0
        if r + a < 5:
            continue
        n += 1
        tot_ref += r
        tot_alt += a
        fracs.append(a / (r + a))
        n_alt_sites += a > 0
    pooled = tot_alt / (tot_ref + tot_alt) if n else float("nan")
    med = statistics.median(fracs) if fracs else float("nan")
    print(f"{set_name}\t{sample}\t{platform}\t{len(want)}\t{n}\t{tot_ref}\t{tot_alt}\t{pooled:.4f}\t{med:.4f}\t{n_alt_sites}")


if __name__ == "__main__":
    cmd, *a = sys.argv[1:]
    {"select": select, "tally": tally}[cmd](*a)
