# fig2c_xl_copy_resolution: which X-L outer site breaks in pdeDf106[sfe-XL]?
Script `scripts/popgen/figure_handover/xl_copy_resolution.py` (LSF 45853, 46016 [failed: empty allele class], 46140 final; queue yesterday, -n 1, 4 GB; local `analyze` mode for the mixture test). `.tsv` = 22 healed reads / 21 fragments (SRR21641098: 10 clip at X:25,124, 12 at X:46,702; telomere clip 12-96 bp, all MAPQ 0, all mates recovered). Both ends of fragment .1987761 are healed (counted as 2 rows).
BAMs (nxOscTipu1.2, `.../analysis/nxOscTipu1.2/read_mapping/wgs/`): pdeDf106 `CEW1_pdeDf106.illumina.nxOscTipu1.2.bam`; pre-elimination WT `CEW1_WT_embryo_0min.illumina...bam`; post-elimination WT `CEW1_WT_larvae_L1...bam` (also `CEW1_WT_2017...bam`).

## 1. Diagnostic positions: none usable
minimap2 asm5 of unit 2 (21,578 bp) on unit 1 (21,572 bp): 99.89% identical, **0 SNPs, 24 indels** (u1 offset = pos - 8,229): 255, 993, 1084, 1900, 2562, 2857, 3476, 3966, 4104, 4243, 4410, 4418, 8834, 10675, 12811, 13416, 14376, 15216, 15283, 19011, 20370, 20391, 20494, 20739 (20 of 24 are 1-bp homopolymer indels).
- **Offsets 16,400-17,900: no difference.** Nearest are 15,283 (X:23,512, 1.6 kb on the eliminated side of X-L.3) and 19,011 (X:27,240, 2.1 kb right). Both are beyond a read or its mate.
- Check in pre-elimination WT (21-bp context per allele, both strands): in every variant only one allele is present in reads (e.g. 12811: u1 144 / u2 0; 19011: u1 0 / u2 255); the other allele is an assembly error. Seven early variants (offsets 255-3476) have contexts repeated 2-9x in X:1-90k (counts 7x flank). None has both alleles >=5 reads, so the short reads cannot tell the units apart. Tails: unit 1 runs into unit 2 (X:29,798), unit 2 into unique sequence (X:51,376); no healed read reaches either.
- Result: all 22 healed reads = `undetermined(no_diagnostic)`. Counts 10 vs 12 at the two sites only reflect which copy the aligner chose (MAPQ 0).

## 2. Depth test (copy-number of units, mutant vs WT; 21-mer window counts, any MAPQ, each normalised to flank X:52,000-72,000, then to embryo 0 min)
b = mutant/embryo Q0 GRS ratio at the other 9 fully eliminated ends = **0.43** (0.37-0.48); L1/embryo = 0.045. Relative depth = b + (1-b)c/cmax.
| class (n windows) | observed | expected X-L.3 | expected X-L.2 | L1 WT |
|---|---|---|---|---|
| shared front, offsets <16,875 (131) | 0.43 (0.41-0.45) | 0.71 | 0.43 | 0.044 |
| shared tail, offsets >16,924 (39) | 0.87 (0.79-0.96) | 1.00 | 0.71 | 0.038 |
| J1 junction u1 tail -> u2 front (11 vs 73 reads) | 0.40 (0.17-0.71) | 1.00 | 0.43 | 0.075 |
Offset profile (1-kb bins, mutant/embryo): 0.32-0.52 across offsets 3,000-16,999 (<=0.57 at 16 kb), then 0.91 (17 kb), 0.81, 0.62, 1.03, 1.09. The step sits at the site offset (16.9 kb).
Mixture fraction at X-L.2 (pi): front 0.99 (0.84-1.17); J1 1.04 (0.52-1.47); tail 0.46 (0.16-0.76). Unit-specific allele counts were not possible (section 1). J2 (u2 tail -> unique) is not used: its context is a GCCTAAGCCTAAG telomere-like repeat (mutant/embryo 2.3).
Power: front tests X-L.3 well (0.71 vs 0.43 against +-0.02 sampling error; window-bootstrap, ends spread +-0.05). J1 has 11 reads (low power, still rejects 1.00).

## 3. Conclusion
**X-L.2 predominantly; X-L.3 not supported as the main site; per-read assignment not determinable.** 0 of 22 healed reads can be assigned (no diagnostic variant within reach). The depth test: the unit-1 front plus unit-2 front keeps no more depth than fully eliminated ends (0.43 vs 0.43; X-L.3 predicts 0.71), and the u1-tail/u2-front junction is eliminated (0.40; X-L.3 predicts 1.0), i.e. pi ~ 0.84-1.0 for X-L.2. Caveat: the tail (offsets >16.9 kb) keeps 0.87, above the X-L.2 value of 0.71 and below X-L.3's 1.0; it fits a mixture (pi ~ 0.5) but not the front and J1; the excess is unexplained [INFERENCE: heterogeneity of tail windows or extra reads from other X-L-like repeats]. All 22 healed reads are therefore best read as arising at X-L.2 (up to a minor X-L.3 share <~16%, front upper bound).
