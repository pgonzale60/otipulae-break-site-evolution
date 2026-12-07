# pwm_bar: how robust is the "narrow mutational target" claim? (#98)

Reference PWM = the 33-bp MEME model. k = exact minimum substitutions for a nxOscTipu1.2 33-mer (either strand) to reach a bar; windows within ±50 bp of the 25 CEW1 sites are excluded. Counts are window starts (overlapping windows of one locus count separately). Scorer reproduces FIMO (24.21 and 26.79 alleles score identically; best non-site 12.97 vs 12.98). Substitutions only.

## (a) Reference PWM, three bars (`tables/kmin_by_bar.tsv`, `tables/k_le1_windows.tsv`)
| bar (what) | ret k0 | k1 | k2 | GRS k0 | k1 | k2 | median k |
|---|---|---|---|---|---|---|---|
| 28.06 weakest CEW1 site | 0 | 0 | 3 | 0 | 0 | 0 | 13 |
| 26.79 DF5062 FAM10 allele | 0 | 0 | 4 | 0 | 0 | 0 | 13 |
| 24.21 IV-L.1 clade allele | 0 | 0 | 15 | 0 | 0 | 3 | 13 |
| 21.83 weakest functional allele (X-R.1 CEZ-119)* | 0 | **1** | 25 | 0 | 0 | 14 | 12 |

No non-site window is at or above any bar (k0 = 0). No window is at k=1 for 28.06, 26.79 or 24.21. At 21.83 one retained window is: I:8,315,236 (+; score 12.97, the best non-site locus; `GAGATCGTGCTTTGGGCCGGGCCGAAACCCAAC`), nearest site I-R.1 (FAM04, 10 mismatches).
*21.83 is the lowest score among the functional alleles of (b2), assembly+locus evidence only; without it the lowest is 24.21.

## (b) One representative per family (`refit/`, `tables/run_summary.tsv`)
The 12 canonical sites already lie in 12 distinct flank families (FAM01–FAM14 minus the two non-canonical-only), so a flank-family representative set is the existing training set (refit with fixed width 33 reproduces it exactly: E 4.9e-72, same matrix). Descent is only visible at the 33-mer level: 5 canonical sites (I-L.1, I-R.1, III-R.1, V-L.1, V-R.1) form one ≤5-mismatch family. The refit keeps the 7 other canonical sites plus one of those 5 (all five picks run; ZOOPS, -w 33, no revcomp, genome background).
| model | weakest of 25 sites | best non-site | margin | 24.21 allele | 26.79 allele | ret k1 | ret k2 |
|---|---|---|---|---|---|---|---|
| original (12 sites) | 28.06 | 12.97 | 15.09 | 24.21 | 26.79 | 0 | 3 |
| refit, pick I-L.1 | 25.26 | 16.36 | 8.90 | 27.11 | 28.25 | 0 | 12 |
| pick I-R.1 | 23.95 | 15.69 | 8.26 | 27.62 | 28.36 | **1** | 18 |
| pick III-R.1 | 24.53 | 15.70 | 8.83 | 27.37 | 28.27 | 0 | 14 |
| pick V-L.1 | 28.69 | 15.63 | 13.06 | 27.05 | 30.07 | 0 | 5 |
| pick V-R.1 | 28.03 | 16.36 | 11.67 | 27.11 | 28.25 | 0 | 8 |
Under the I-L.1 pick the weakest site is the non-training IV-L.2. Picks I-L.1, I-R.1 and III-R.1 keep both alleles above the weakest site; picks V-L.1 (27.05 vs 28.69) and V-R.1 (27.11 vs 28.03) leave the 24.21 allele below it. The one k1 window (pick I-R.1) is IV:8,542,348, a tandem-telomere window. [INFERENCE] the alleles gain under the refit because it down-weights the positions where they differ from CEW1.
Information content (bits, `ic_per_position.tsv`; total 40.9 original, 38.6–39.2 refit): positions 31–33 4.01 original vs 4.10 (3.69 for pick V-L.1) refit; positions 1–3 2.42 vs 2.04–2.27. The IV-L.1 clade allele differs from CEW1 at PWM positions 1 and 3, which are genomic positions 31 and 33 because IV-L.1 is scored on the reverse strand. So the PWM-orientation 31–33 are not the replaced bases.

## (b2) Functional-allele PWM (`b2/functional_alleles.tsv`, `models/`)
24 distinct alleles: CEW1 alleles of the 25 sites, plus variant alleles at the isolate's own calibrated somatic-end site (I-L.1 a; II-L.1 DF5062; III-R.1 DF5111; IV-R.1 a, c; X-R.1 CEZ-119) and the two given alleles. Excluded (`b2/excluded_variants.tsv`): variants where the somatic end is another site, and V-R.1 CEZ-274 (own ONT reads give CEW1). Matrix = weighted counts (nsites = total weight), pseudocount 0.1 × background, log-odds as FIMO. Weights: flank family each total 1 (`b2_weighted`); 33-mer family each total 1 (`b2_kmer33`); Henikoff position weights rescaled to 14 families (`b2_henikoff`).

## (c) Model × width table (`tables/model_width_summary.tsv`; bar = weakest functional allele, ret = retained)
Width 33 = positions 1–33; 30 = positions 4–33 (drops 1–3, the IV-L.1 clade substitutions); 30b = positions 1–30.
| model | width | weakest functional | best non-site | gap | ret k0/k1/k2 | GRS k1/k2 |
|---|---|---|---|---|---|---|
| reference | 33 | 21.83 | 12.97 | +8.86 | 0/1/25 | 0/14 |
| reference | 30 | 17.89 | 21.03 | **−3.14** | 1/7/175 | 1/713 |
| reference | 30b | 19.39 | 16.93 | +2.46 | 0/12/175 | 159/469 |
| one-per-family (I-L.1) | 33 | 25.26 | 16.36 | +8.90 | 0/0/12 | 0/10 |
| one-per-family | 30 / 30b | 21.83 / 22.46 | 18.34 / 18.20 | +3.49 / +4.26 | 0/3/82, 0/9/117 | 0/319, 0/602 |
| b2 weighted | 33 | 20.46 | 16.69 | +3.77 | 0/4/61 | 1/734 |
| b2 weighted | 30 | 20.16 | 20.32 | **−0.16** | 1/5/132 | 12/22175 |
| b2 weighted | 30b | 17.27 | 16.94 | +0.33 | 0/24/532 | 232/22848 |
| b2 33-mer-family weights | 33 / 30 / 30b | 30.52 / 27.52 / 28.23 | 19.29 / 18.57 / 20.31 | +11.2 / +9.0 / +7.9 | 0/0/5, 0/0/14, 0/1/17 | 0/9, 0/290, 0/192 |
| b2 Henikoff | 33 / 30 / 30b | 29.13 / 27.94 / 25.66 | 18.34 / 18.60 / 19.38 | +10.8 / +9.3 / +6.3 | 0/0/6, 0/0/10, 0/2/45 | 0/13, 0/47, 14/21767 |
Weakest functional allele is the training CEW1 II-R.1 (down-weighted to 1/3 inside FAM06) for b2 weighted and Henikoff, X-R.1 CEZ-119 (assembly-only) for the reference and the 33-mer-family model; excluding assembly-only alleles raises the reference bars to 24.21 (33; gap +11.2, k1 0) and 25.82 (30; +4.8, k1 1) and the 33-mer-family bars to 32.43 / 29.44.
Best non-site loci: I:8,315,236–8,315,239 (a FAM12-like 30-mer; positions 1–3 are what keep it low at width 33), IV:8,542,348–355 (telomere-repeat windows) and V:3,610,673.

## (d) Leave-one-family-out, b2 weighted (`lofo_results/`; held-out family's alleles and all genome windows)
Flank families, width 33: held-out minimum gap to best non-site per fold ranges +30.7 to −12.8; 3 of 14 folds fail (FAM05 −7.5, 6 non-site windows ≥ its minimum; FAM06 −9.1, 25 windows; FAM14 −12.8, 13 windows); overall minimum gap −12.76 (X-R.1). Width 30: 3 fail, min −19.7 (FAM14, 418 windows). 33-mer families (the 8-allele I-L.1 family held out as one): width 33 min gap −10.1 (X-R.1), 4 of 10 folds fail (II-L.1, II-R.1, IV-L.1, X-R.1); width 30 min −14.7. The failing folds hold the sequence-isolated families (II-L.1, II-R.1, X-R.1, IV-L.1), whose weakest allele scores 4–16 when unseen; the separation does not extend to them. [INFERENCE] with ≤24 alleles, one family cannot be predicted from the others; this limits what the PWM predicts, not whether break sites are motif-bound.

## (e) Leave-one-family-out, published MEME fit (`lofo_reference/`; held-out family's CEW1 sites and all genome windows)
Each fold refits the published model (MEME ZOOPS, w 33, genome background) without the family's canonical members and scores all of the family's CEW1 sites; fold `none` reproduces the published fit (weakest site 28.06, best non-site 12.97). Flank families: the held-out minimum stays above the best non-site window in 13 of 14 folds; FAM09 (IV-L.1) fails at −1.32 (13.07 against I:8,315,236, one non-site locus); FAM07 (III-L.1, +1.14) and FAM14 (X-R.1, +0.77) pass narrowly. FAM03 and FAM10 have no canonical member, so their folds equal the published fit (28.06 and 35.86). 33-mer families: 9 of 10 pass, the same IV-L.1 fold fails; with the five canonical members of the eight-site I-L.1 family held out at once (7 training windows) its weakest site scores 22.84, gap +5.95. The six sequence-isolated families score 13.07–27.72 when unseen (II-L.1 23.87, II-R.1 27.72, III-L.1 16.22, IV-L.1 13.07, IV-R.1 26.34, X-R.1 14.72); four fall below the 24.21 detection bar: ranking mostly holds, the threshold does not transfer to an unseen family. Compared with (d), the published fit transfers better than the b2 weighted matrix (1 against 3 failing flank folds).
With MEME choosing the width (8–40 bp; `family_heldout/folds.tsv`), the same folds give FAM09 −1.33 and also FAM14 −1.49 (width 34): 12 of 14 flank folds pass. Manuscript Table S4 shows both.

## Verdict
"No non-site window within one substitution of a break-site-level motif" holds for the reference PWM at 28.06, 26.79 and 24.21 (k1 = 0, retained and GRS; nearest windows need 2: 3, 4 and 15 retained windows). It fails only at 21.83, by one window (I:8,315,236, the best non-site locus; GRS none). It holds for the one-per-family refit at its weakest-site bar for four of five picks (I-R.1 pick: one telomere-repeat window), for b2 Henikoff and the 33-mer-weighted b2 at width 33, but not for b2 flank-weighted at its 20.46 bar (4 retained k1 windows, including I:8,315,236 and V:3,610,673). The separation claim (every site above every non-site window) survives width 33 under every model (gaps +3.8 to +13.1), but not width 30 (positions 4–33) for the reference at the weakest functional allele or flank-weighted b2 (−3.1, −0.2), and fails leave-one-family-out for 3–4 families. Wording: "the weakest of the 25 CEW1 sites (28.06) and the used alleles down to 24.21 have no non-site 33-mer within one substitution"; do not claim a functional cutoff or a family-independent motif model.
