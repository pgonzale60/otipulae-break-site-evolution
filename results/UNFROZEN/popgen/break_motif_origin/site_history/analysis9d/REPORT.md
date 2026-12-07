# Analysis 9d: per-copy turnover of TEs and CBM sites across 20 isolate assemblies (nxOscTipu1.2 frame)

#98. Method, inputs (sha256), job IDs: `MANIFEST.yaml`. Script: `scripts/popgen/cbm_te_per_copy_turnover.py`. Every number below comes from the file named in its heading or table caption (all in this directory).

## Answer

Per standing copy near chromosome ends, **CBM sites are not shown to be more stable than TEs: the matched-callability comparison is unresolved, with point estimates below 1 (CBM turns over about half as often as TEs) and confidence intervals that span 1.** The primary ratio CBM/TE is 0.47 (exact 95% CI 0.10-1.39; isolate-and-copy bootstrap 0-1.67), because only 46 of 500 near-end CBM site x isolate cells are callable under the same rule that makes 7,074 of 9,960 TE copy x isolate pairs callable. Where CBM callability is taken from the 9b read states instead (266 cells), the ratio is 0.49-0.63 (exact CI 0.29-0.95; bootstrap upper bound 0.95-1.14), i.e. CBMs are at most comparable to TEs and probably somewhat more stable. Counting CBM gains without the callability test, as the paper does, instead pushes the ratio above 1 (1.7-2.5 against 46 pairs), which is the unmatched version of the comparison. Polarity is unknown throughout: a difference from CEW1 may be a CEW1 gain or an isolate loss. A claim of "CBMs change less than TEs per copy" is therefore not supported at the matched level and a claim of "about as often" is not excluded; the deciding datum would be long-read callability of the I-L, IV-L and V-L ends, where 7 of the 9 deleted CBM cells cannot be called from the assemblies.

## Primary table (`summary_results.tsv`, scenario `P_primary`; near-end = GRS + <= 200 kb inward of the GRS boundary, 1.2 frame)

| quantity | TE | CBM |
|---|---|---|
| CEW1 copies in compartment | 498 (100 GRS + 398 subtelo; `te_copies.tsv`) | 25 sites (14 GRS + 11 subtelo; `cbm_sites_turnover.tsv`) |
| callable isolate x copy pairs | 7,074 of 9,960 (`summary_results.tsv`) | 46 of 500 (`summary_results.tsv`); 266 by 9b states (scenario `S5`) |
| copy absent in a callable isolate (pairs) | 325 (0.046; `te_loss_by_stratum.tsv`, `near_end`) | 2 (IV-L.1 DF5123, V-L.3 DF5062; `cbm_sites_turnover.tsv`) |
| copies absent in >= 1 callable isolate | 29 of 447 callable copies (0.065; `te_loss_by_stratum.tsv`) | 2 of 14 callable sites (`summary_results.tsv` `cbm_sites_lost_ge1`, `cbm_sites_callable_ge1`) |
| new positions (callable-restricted) | 650 isolate-level INS occurrences (119 loci; `locus_level_counts.tsv`), all called inside alignments | 1 (DF5110 III-L FAM03; `cbm_gains.tsv`); 14 isolate occurrences / 9 distinct events unrestricted |
| differences per copy per isolate (Poisson 95% CI) | 0.138 (0.129-0.147) | 0.065 (0.014-0.191) |
| ratio CBM/TE (exact conditional-binomial 95% CI) | | 0.47 (0.10-1.39) |
| ratio, bootstrap 95% CI (B=2000, seed 9; isolates and copies resampled) | | 0-1.67 |
| per unit patristic distance to CEW1 (core.nwk) | 1.18 (1.11-1.25) | 0.61 (0.13-1.79); ratio 0.52 (0.11-1.52; bootstrap 0-2.01) |

Differences = losses (absent in a callable isolate) + new positions, both relative to CEW1; the denominator is callable copy x isolate pairs. Locus-level counts from `locus_level_counts.tsv`: near-end TE copies 498, DEL loci 54, INS loci 119, copies lost in >= 1 callable isolate 29; CBM sites 25, sites with a deletion 2 callable (4 sites by the 9b list), new positions 9 (minimal) to 14 (maximal). Within 200 kb of a tip there are 435 TE copies (matches the back-of-envelope), 50 DEL loci and 92 INS loci.

## Primary and sensitivity results (`summary_results.tsv`, `copy_isolate_pairs` exposure)

CBM gains are given as minimal (distinct junctions or units, split across isolates sharing a junction) unless marked maximal (isolate occurrences). "Loss+gain" is the difference count. S3, S12 and S13/S14-unrestricted count CBM gains that are not callability-tested and are therefore not matched.

| scenario (CBM new positions) | TE copies | TE callable pairs | TE loss+gain | TE diff/copy/isolate (95% CI) | CBM sites | CBM callable pairs | CBM loss+gain | CBM diff/site/isolate (95% CI) | ratio CBM/TE (exact 95% CI) | bootstrap 95% CI |
|---|---|---|---|---|---|---|---|---|---|---|
| **P primary** near-end, callable-matched, gains callable-restricted (minimal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.473 (0.0974-1.39) | 0-1.67 |
| S1 without V-L.3 cells | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 45 | 1+1.00 | 0.0444 (0.00538-0.161) | 0.323 (0.039-1.17) | 0-1.31 |
| S2 + provisional deletions | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.473 (0.0974-1.39) | 0-1.67 |
| S3 CBM gains unrestricted (minimal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+9.00 | 0.239 (0.119-0.428) | 1.74 (0.863-3.12) | 0.639-4.49 |
| S3 CBM gains unrestricted (maximal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+14.00 | 0.348 (0.199-0.565) | 2.52 (1.44-4.12) | 1.1-6.45 |
| S4 loss only | 498 | 7074 | 325+0 | 0.0459 (0.0411-0.0512) | 25 | 46 | 2+0.00 | 0.0435 (0.00526-0.157) | 0.946 (0.114-3.45) | 0-4.23 |
| S5 CBM callable by 9b states, gains unrestricted (minimal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 266 | 9+9.00 | 0.0677 (0.0401-0.107) | 0.491 (0.29-0.78) | 0.184-0.952 |
| S5 CBM callable by 9b states, gains unrestricted (maximal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 266 | 9+14.00 | 0.0865 (0.0548-0.13) | 0.627 (0.396-0.947) | 0.292-1.14 |
| S5b 9b callability, gains restricted | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 266 | 9+1.00 | 0.0376 (0.018-0.0691) | 0.273 (0.13-0.504) | 0.0257-0.706 |
| S6 TE fragments merged (<=200 bp) | 501 | 7213 | 325+650 | 0.135 (0.127-0.144) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.482 (0.0993-1.41) | 0-1.73 |
| S7 TE absent also by alignment gap | 498 | 7074 | 680+650 | 0.188 (0.178-0.198) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.347 (0.0714-1.02) | 0-1.19 |
| S8 near-end = within 200 kb of tip | 435 | 5911 | 286+469 | 0.128 (0.119-0.137) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.511 (0.105-1.5) | 0-1.96 |
| S9 TE excluding structural-edit copies | 493 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.473 (0.0974-1.39) | 0-1.68 |
| S10 TE named classes only | 147 | 1437 | 136+271 | 0.283 (0.256-0.312) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.23 (0.0473-0.678) | 0-0.802 |
| S11 TE Unknown only | 351 | 5637 | 189+379 | 0.101 (0.0926-0.109) | 25 | 46 | 2+1.00 | 0.0652 (0.0135-0.191) | 0.647 (0.133-1.9) | 0-2.44 |
| S12 no callability matching (all pairs) (minimal) | 498 | 9960 | 325+650 | 0.0979 (0.0918-0.104) | 25 | 500 | 2+9.00 | 0.022 (0.011-0.0394) | 0.225 (0.112-0.404) | 0.0845-0.426 |
| S12 no callability matching (all pairs) (maximal) | 498 | 9960 | 325+650 | 0.0979 (0.0918-0.104) | 25 | 500 | 2+14.00 | 0.032 (0.0183-0.052) | 0.327 (0.186-0.534) | 0.158-0.556 |
| S13 CBM gains = I-L junctions only, unrestricted (minimal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+3.00 | 0.109 (0.0353-0.254) | 0.789 (0.256-1.85) | 0.16-2.19 |
| S13 CBM gains = I-L junctions only, unrestricted (maximal) | 498 | 7074 | 325+650 | 0.138 (0.129-0.147) | 25 | 46 | 2+8.00 | 0.217 (0.104-0.4) | 1.58 (0.754-2.91) | 0.605-4.14 |
| S14 GRS only, restricted | 100 | 252 | 1+20 | 0.0833 (0.0516-0.127) | 14 | 8 | 1+1.00 | 0.25 (0.0303-0.903) | 3 (0.341-12.3) | 0-14.5 |
| S14 GRS only, gains unrestricted (minimal) | 100 | 252 | 1+20 | 0.0833 (0.0516-0.127) | 14 | 8 | 1+5.00 | 0.75 (0.275-1.63) | 9 (2.97-23.1) | 1.83-50.8 |
| S14 GRS only, gains unrestricted (maximal) | 100 | 252 | 1+20 | 0.0833 (0.0516-0.127) | 14 | 8 | 1+5.00 | 0.75 (0.275-1.63) | 9 (2.97-23.1) | 1.83-50.8 |
| S15 subtelo (<=200 kb) only, restricted | 398 | 6822 | 324+630 | 0.14 (0.131-0.149) | 11 | 38 | 1+0.00 | 0.0263 (0.000666-0.147) | 0.188 (0.00476-1.05) | 0-1.2 |
| S15 subtelo only, gains unrestricted (minimal) | 398 | 6822 | 324+630 | 0.14 (0.131-0.149) | 11 | 38 | 1+4.00 | 0.132 (0.0427-0.307) | 0.941 (0.305-2.2) | 0.284-2.99 |
| S15 subtelo only, gains unrestricted (maximal) | 398 | 6822 | 324+630 | 0.14 (0.131-0.149) | 11 | 38 | 1+9.00 | 0.263 (0.126-0.484) | 1.88 (0.899-3.48) | 0.749-6.1 |

Per unit patristic distance (`summary_results.tsv`, `copy_isolate_pairs_x_distance`; exposure = callable pairs x patristic distance to CEW1, `isolate_summary.tsv`):

| scenario (CBM new positions) | TE copies | TE callable pairs | TE loss+gain | TE diff/copy/isolate (95% CI) | CBM sites | CBM callable pairs | CBM loss+gain | CBM diff/site/isolate (95% CI) | ratio CBM/TE (exact 95% CI) | bootstrap 95% CI |
|---|---|---|---|---|---|---|---|---|---|---|
| P primary per unit patristic distance | 498 | 7074 | 325+650 | 1.18 (1.11-1.25) | 25 | 46 | 2+1.00 | 0.613 (0.126-1.79) | 0.52 (0.107-1.52) | 0-2.01 |
| S5 per unit distance (minimal) | 498 | 7074 | 325+650 | 1.18 (1.11-1.25) | 25 | 266 | 9+9.00 | 0.579 (0.343-0.915) | 0.491 (0.29-0.78) | 0.184-0.955 |
| S5 per unit distance (maximal) | 498 | 7074 | 325+650 | 1.18 (1.11-1.25) | 25 | 266 | 9+14.00 | 0.74 (0.469-1.11) | 0.627 (0.396-0.947) | 0.291-1.14 |

## Reading the sensitivities

- **Matched callability (P, S1, S2, S4, S6-S11).** Every ratio is below 1 and every exact CI spans 1 except named-class TEs (S10, 0.23, CI 0.05-0.68), where TEs turn over faster than the pooled set. The Unknown class (S11, 0.65) is the more relevant comparator for CBMs and does not separate. Dropping V-L.3 (S1) or adding the provisional cells (S2) changes the CBM numerator by one, so nothing hangs on V-L.3.
- **CBM callability from 9b states (S5, S5b).** With CBM gains counted (S5) the ratio is 0.49 (minimal) and 0.63 (maximal), exact CI excludes 1 (0.29-0.78; 0.40-0.95) but the bootstrap over isolates and sites does not for the maximal count (0.29-1.14). With gains restricted to alignment-callable space (S5b) it is 0.27 (0.13-0.50). The 9b states use reads, so this callability is not the same rule as for TEs; it is a sensitivity column, not the primary.
- **Unmatched gains (S3, S13, S14-unrestricted).** Counting CBM gains that lie outside callable space against a callable denominator gives ratios of 1.6-9; this is not a like-for-like comparison. Of the 14 CBM gain occurrences, only 1 (DF5110 III-L FAM03) falls in callable space (`cbm_gains.tsv`).
- **Compartment split.** CBM sites in the GRS compartment have almost no callable pairs (8 of 280, S14), against 252 of 2,000 for GRS TE copies; the subtelo compartment (S15, 38 of 220 CBM cells, 1 loss) gives ratio 0.19 (0.005-1.05). The near-end pool mixes GRS-heavy CBMs with subtelo-heavy TEs, which is one reason the primary is under-powered.
- **Loss only (S4).** 325/7,074 for TEs against 2/46 for CBMs: ratio 0.95 (0.11-3.45).
- **Distance-normalised.** Dividing by patristic distance leaves ratios 0.52 (P) and 0.49-0.63 (S5) unchanged (`summary_results.tsv`, `x_distance` rows); per-isolate values are in `isolate_summary.tsv` (the two shortest-branch isolates, DF5123 d=0.048 and DF5111 d=0.076, have fewer differences per copy, 0.043 and 0.086 against 0.12-0.16 elsewhere, and similar rates per unit distance).

## Stratified TE loss (`te_loss_by_stratum.tsv`; absent / callable pairs)

| stratum | copies | callable pairs | absent pairs | per pair | copies absent in >= 1 / callable |
|---|---|---|---|---|---|
| GRS | 100 | 252 | 1 | 0.004 | 1 / 58 |
| subtelo (<= 200 kb) | 398 | 6,822 | 324 | 0.047 | 28 / 389 |
| arm (<= 1 Mb) | 1,637 | 24,754 | 1,111 | 0.045 | 94 / 1,501 |
| centre | 5,143 | 72,852 | 4,029 | 0.055 | 340 / 4,592 |
| near-end named classes | 147 | 1,437 | 136 | 0.095 | 11 / 111 |
| near-end Unknown | 351 | 5,637 | 189 | 0.034 | 18 / 336 |
| near-end DNA / LINE / LTR / RC / Satellite | 60 / 30 / 5 / 37 / 15 | 781 / 414 / 100 / 84 / 58 | 79 / 56 / 0 / 1 / 0 | 0.101 / 0.135 / 0 / 0.012 / 0 | per class in file |

## Denominators and counts

- Earl Grey copies 200 bp-20 kb: 7,278 (`te_copies.tsv`); 100 GRS, 398 subtelo, 1,637 arm, 5,143 centre; 435 within 200 kb of a tip. Merging same-family fragments <= 200 bp apart gives 7,316 units (498 -> 501 near-end; S6). **TEGROUP merging is a no-op:** the 1,274 TEGROUP values in the 200 bp-20 kb set are each carried by one row (and 1,801 of 26,541 rows overall), i.e. Earl Grey already merged those fragments.
- Isolate alignments to nxOscTipu1.2: 20/20 (minimap2 2.28, `-x asm20 -c --eqx --secondary=no`; primary, MAPQ >= 20, aligned_len >= 5 kb). Near-end callable Mb per isolate (alignment interiors, 1 kb trimmed) is 2.3-2.4 Mb, of which GRS only 0-0.09 Mb (`isolate_summary.tsv`).
- CBM deleted cells: 9 primary (IV-L.1 DF5123; IV-L.3 CEZ-077, -107, -144, -166; V-L.1 CEZ-061; V-L.3 DF5062, CEZ-047, CEZ-156) plus 2 provisional (IV-L.3 CEZ-138, V-L.1 CEZ-047). Only 2 primary cells have both 1 kb flanks anchored in kept alignments (IV-L.1 DF5123, V-L.3 DF5062), so 7 of 9 deletions are outside the matched rule (`cbm_sites_turnover.tsv`, `deleted_not_callable`; listed with basis in `callability_pairs.tsv.gz`).
- CBM new positions (`cbm_gains.tsv`): a, 3 junctions in 8 isolates (I:32,199 x6, I:31,293, I:28,205); b, CEZ-083 IV:11,180,783; c, 5 FAM03 units (CEZ-083 IV-L, CEZ-138 I-L, DF5062 III-L, DF5110 III-L, DF5111 I-R). Minimal 9 = 3 + 1 + 5; maximal 14 = 8 + 1 + 5. Callability anchors: the junction coordinate for a and b, the GRS boundary of the end for c (no CEW1 position exists for units in non-collinear sequence).
- Compartments were recomputed on nxOscTipu1.2 (`grs_intervals_1p2.bed`).

## Caveats

1. **The compartment labels in `polymorphic_te_loci.tsv` do not match the 1.1/1.2 frame.** `te_polymorphism_control.py` hard-codes chromosome lengths and GRS breakpoints from another frame (I = 10.65 Mb, X = 10.0 Mb against 8.92 and 11.32 Mb in 1.2). Re-labelled on 1.2, only 17 of 83 control "GRS" loci stay GRS and 125 of 151 "subtelo" loci stay subtelo; right-end loci are mislabelled (`compartment_label_concordance.tsv`). All numbers here use the 1.2 labels (`te_loci_1p2.tsv`); the earlier back-of-envelope counts (70 lost, 164 new) came from the control labels and are replaced by 54 DEL and 119 INS loci (near-end) or 50 and 92 (within 200 kb of a tip) in `locus_level_counts.tsv`.
2. **Structural corrections.** Five CEW1 copies overlap the three structural edits (II:20,624 -332, II:22,671 +334, X:11,279,634 +187; `structural_edit_flags.tsv`; no polymorphic locus does). Removing them leaves the ratio unchanged (S9).
3. **Callability is the limiting factor for CBMs.** CBM sites sit in tip-proximal, repeat-rich sequence where 1 kb flanks at MAPQ >= 20 are rarely aligned (46 of 500 cells; GRS sites 8 of 280), so the matched CBM denominator is small and the primary CI is wide. The TE rule is the same but TEs sit mostly in the subtelo compartment.
4. **CBM gains lie mostly in sequence not collinear with CEW1** (I-L FAM10 junctions, FAM03 units at other ends) and are found from reads or contig ends rather than from kept alignments; 13 of 14 occurrences fail the callability test. TE gains are INS calls inside kept alignments and are callable by construction, so restricted CBM gains are an underestimate and unrestricted ones are not matched. Neither the TE nor the CBM count is polarised.
5. **Polarity unknown.** Differences are against CEW1, not direction. Of the 650 TE INS occurrences, many are insertions shared by most isolates and are better read as CEW1-lineage losses; the same ambiguity applies to the I-L arrangement.
6. **The Unknown class may include copied end blocks** (Earl Grey Unknown copies in the GRS: 40 of 100); the Unknown class has lower per-copy loss (0.034 against 0.095 for named near ends), so pooled TE rates are dominated by it.
7. **Non-independence.** Isolates share ancestry and deletions are shared (e.g. one IV-L.3 deletion in four isolates), so Poisson CIs are anti-conservative; the bootstrap over isolates and copies is the more cautious interval but is also coarse with 2-9 CBM events.
8. **TE absence is a locus-level call.** A copy counts absent when a same-family DEL locus from the TE control (1.1 alignments) covers >= 50% of it. Using any alignment gap >= 50% of the copy in the 1.2 alignments (any family) raises near-end TE loss from 325 to 680 pairs (S7, ratio 0.35, CI 0.07-1.02).
9. Substitution alleles of CBM sites (`a`, `b`, ... in `site_x_isolate.tsv`) are not counted as differences; only deletions and new positions are.
