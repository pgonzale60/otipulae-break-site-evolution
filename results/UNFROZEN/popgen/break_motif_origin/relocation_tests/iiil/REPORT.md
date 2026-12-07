# Chromosome III left end (III-L) in 20 non-CEW1 germline assemblies (issue #98)
All CEW1 coordinates are nxOscTipu1.2 (III-L.1 = III:16304, FAM07, GRS = III:1-16304); assembly coordinates are oriented 1-based on the end contig (base 1 = III-L tip). Files named below sit in this directory. `[INFERENCE]` marks interpretation. Verdicts: `iiil_tests.tsv` (junction x test); per-isolate calls: `iiil_assemblies.tsv`.

## 1. Classes (20 assemblies, `iiil_assemblies.tsv`)

| class | isolates | what the assembly shows |
|---|---|---|
| CEW1-like, III-L.1 intact (33-mer 35.68 = CEW1, k=0) | CEZ-061, -083, -119, -224, -263, DF5103, DF5110 | CEW1 III:14.6-16.3 kb GRS flank continues distal of the site (not CEZ-263); 17-86 healed ONT reads end at III:16303 |
| CEW1-like flanks, motif degraded (k=4) | CEZ-274 (-7.56), DF5123 (0.16) | healed reads still end at III:16303-16307 (113 and 66 reads) |
| contig begins at the III-L.1 cut position | CEZ-010, CEZ-138, CEZ-253 | CEW1 resumes at III:16306-16307 after 656/0/759 bp of non-CEW1 tip; GRS not assembled (healed reads 16/0/32). Unresolved, not derived |
| **in-place deletion of the distal half of III-L.1** | CEZ-047 (III:16166-16302), CEZ-144 (16110-16302), CEZ-156 (16031-16302), CEZ-166 (16100-16302), CEZ-077 (16265-16306, 42 bp) | flanks and CEW1 collinearity retained; motif score -15 to -42 (k=5-8); healed reads (21-167) still end at the deletion junction = III:16303-16307. **Reads refute it: assembly artefact in 4 of 5, 1 unresolved (section 6)** |
| **canonical region absent, new junction (relocation)** | CEZ-107, DF5062, DF5111 | CEW1 III collinearity starts at III:16943 / 18611 / 19366; III-L.1 flanks absent |

The three relocation isolates are the three assemblies with zero Illumina depth at III-L.1 (`iiil_polarity.tsv`). CEZ-047's partial depth (0.57x) is explained by the 137 bp deletion; CEZ-061 is intact (27 healed reads), so its partial depth is not structural.

## 2. Arrangement types and junctions

| type | isolates | collinear start (assembly -> CEW1) | somatic break (healed ONT reads) | motif at the break |
|---|---|---|---|---|
| A, FAM10 tip | CEZ-107 (NML) | q19783 -> III:16943; 639 bp of CEW1 (III:16304-16942) gone | q104, 41 reads (all MAPQ>=20) | intact FAM10 33-mer (35.86 vs 35.85 in CEW1), maps to V-L.4 / V-L.2 / IV-L.3 (identical copies), BLAST 94.5% |
| B, X-L (FAM03) mosaic | DF5062 (LL) | q72725 -> III:18611; 2307 bp gone | q48771, 73 reads; maps X:24657 / X:46235 (left edge of a 466 bp deletion that removes X-L.3 / X-L.2 cut sites) | assembly chimera (-13.91); with the CEW1 distal half 28.23 (section 7) |
| C, X-L (FAM03) mosaic | DF5111 (SML) | q17063 -> III:19366; 3062 bp gone | q6651, 65 reads; maps X:25120 / X:46698 (2 bp from the X-L.3 / X-L.2 CEW1 sites) | assembly chimera (-20.27); with the CEW1 distal half 28.23, ONT unresolved (section 7) |
| D, deletion ending at the cut | CEZ-047, -144, -156, -166, -077 | deletion junction at III:16303 (CEZ-077 16307) | same coordinate, 21-167 reads | no motif at the junction (k 5-8) |

Between the break and the collinear start the retained (somatic) sequence is foreign to III: A 19.7 kb (IV-/V-/II-internal repeat copies 2.3 kb, V-L/IV-L FAM10 block 2 kb at the tip, 14.0 kb no hit anywhere in CEW1); B 24.0 kb; C 10.4 kb (X-L and X-R blocks, 93-96% identity). Distal of the break (GRS) are 48.8 kb (B), 6.7 kb (C), 0.1 kb (A). `iiil_distal_blocks.tsv` lists every block (whole-reference minimap2, `inputs/ends_vs_wholeref.paf.gz`). Unclipped ONT reads span the A, B, C junctions (35, 48, 68 reads, `inputs/ont_span.tsv`). For D, alignment span says nothing about the allele (phase-1 claim withdrawn): see section 6.

## 3. Is III-L a relocation like I-L?
- **A is the same kind of event as I-L**: an intact FAM10 copy is the somatic break of a chromosome end whose III-L.1 is gone. Copy, not move: V-L.4 is present and intact in CEZ-107 (4 conserved ONT reads); IV-L.3 is deleted and V-L.2 has no data, and the three FAM10 copies are identical, so the exact donor is unresolved (`iiil_source_copy_vs_move.tsv`).
- **B and C attach an X-L-derived terminal block to III-L with a FAM03 cut site** (X-L.2/X-L.3 are identical copies, so the donor is not separable). The "degraded half-site" in the assembly is a chimera artefact (section 7). DF5062 keeps X-L.2, X-L.3 and X-R.2 intact (copy); DF5111 copy-vs-move is untestable.
- **D is not a relocation, and probably not a deletion** (section 6): germline reads carry the intact CEW1 allele, which explains why the cut stays at III:16303.
- **TSD:** untestable for A, B, C (one boundary; the other is the cut). D deletions have 0-3 bp microhomology and no insert.
- **Divergence:** A 0.893 and B 0.925 mean identity of distal blocks to their CEW1 source vs 0.940 / 0.951 for the III flank (blocks older than the CEW1 split or from diverged copies; ONT assemblies overstate divergence). C is 0.953 vs 0.940 (against: X blocks as close to CEW1 as the flank). Carrier flanks vs same-lineage relatives: CEZ-107 0.958-0.967 to NML assemblies.
- **Empty site:** 9-12 CEW1-like assemblies carry CEW1 sequence continuous across each junction (`iiil_tests.tsv`); same-lineage non-carrier assemblies exist for A (10 NML) and C (DF5123), none for B (only LL assembly).

## 4. Polarity (`iiil_polarity.tsv`, 42 isolates)
Zero Illumina depth at III-L.1: LL 5/14 (DF5062, JU1881, JU495, JU1355, PS320), NML 3/21 (CEZ-107, BC4783, JU1094), SML 1/6 (DF5111). Every lineage has isolates that keep III-L.1 (18 NML, 9 LL, 5 SML with depth). [INFERENCE] III-L.1 is the ancestral state and the replacement arose at least three times (A in NML, B in LL, C in SML); the within-NML pattern (CEZ-107 beside 10 CEW1-like assemblies) fits a single derived isolate.

## 5. Open points and limits
- JU1881, JU1355, PS320, BC4783 have zero depth at III-L.1, no healed read at III:16944 and no A-D probe read: unresolved (section 8). JU495 carries A; JU1094 is "other" (section 8).
- DF5111 copy-vs-move and the C/B mosaic donor copy (X-L.2 vs X-L.3 are a tandem duplicate in CEW1) are unresolved.

## 6. Phase 2: Illumina arrangement calls, type D artefact test, B/C consensus
**Arrangement calls from Illumina probes, 44 isolates** (`iiil_illumina_probe_counts.tsv`, `iiil_arrangement_by_isolate.tsv`; >=10 reads on a junction probe; job 760402, 44/44 done):
- **A (CEZ-107 junction): CEZ-107 (27 reads) and JU495 (LL, 46 reads)**. B: DF5062 only (92). C: DF5111 only (51). No other isolate has any A/B/C/D junction read.
- **JU1881, JU1355, PS320, BC4783, JU1094 (zero depth at III-L.1) carry none of A, B, C or D**: a different, unassembled arrangement (probes have no read in 14-76x data; `none_of_the_probes`). JU495 is thereby explained as A.
- CEW1 III-L.1 site probe (5 reads) is called in CEW1, CEZ-047, CEZ-156, JU136 only: germline-side reads are scarce in whole-animal DNA, so absence is not evidence.
**Type D and the degraded alleles are mostly assembly artefacts** (`iiil_typeD_verdicts.tsv`, evidence `inputs/ont_alleles.tsv`, job 742828; `site_history.tsv` III-L.1 row): ONT reads on the isolate's own assembly are scored for isolate-flanked junction k-mers (15-mers) of the assembly allele vs the CEW1 allele (deleted CEW1 sequence between the isolate's own flanks). Illumina assembly-allele probes have 0 reads in every isolate.

| isolate | ONT assembly allele : CEW1 allele | Illumina assembly : CEW1 site | earlier site genotype | verdict |
|---|---|---|---|---|
| CEZ-047 | 1 : 8 | 0 : 6 | intact_reads (10 conserved) | assembly artefact |
| CEZ-077 | 0 : 17 | 0 : 2 | intact_ont, assembly allele refuted | assembly artefact |
| CEZ-156 | 0 : 9 | 0 : 6 | intact_reads (9) | assembly artefact |
| CEZ-166 | 0 : 7 | 0 : 4 | intact_reads (3) | assembly artefact |
| CEZ-144 | 0 : 1 | 0 : 2 | intact_window, no reads | unresolved (low coverage; no read supports the deletion) |
| DF5123 | 2 : 44 | 0 : 1 | assembly allele refuted | assembly artefact (motif intact) |
| CEZ-274 | 6 : 12 (71 reads match both sets) | 0 : 0 | assembly allele refuted | unresolved here; earlier layer refutes the assembly allele |

[INFERENCE] The assembly deletions end at the cut because the assembly joined somatic reads (telomere-healed ends) to the germline flank. [INFERENCE] Class D and the `degraded` class therefore collapse to the CEW1 III-L.1 allele: 14 assemblies carry it (the 7 intact; DF5123, CEZ-047, -077, -156, -166 confirmed by reads; CEZ-144 and CEZ-274 probable), 3 are contig tips (CEZ-010, -138, -253), 3 are relocations (A, B, C). `germline_check` in `iiil_assemblies.tsv` carries the verdicts.
**B and C: the Illumina consensus equals the assembly, but that does not test the distal half** (`iiil_junction_consensus.tsv`; job 760405): 0 reads cross the junction (reads all/across/healed: DF5062 730/0/91, DF5111 322/0/7), so the 16 distal bp of the 33-mer (DF5062 `CGTGGAGATGTTAGCCCTAAGCCACAGCCTAAA` -13.91; DF5111 `TAAGTTGCAAACATCTCTAAGCCACAGCCTAAA` -20.27) rest on the assembly alone. An earlier version of this report said "assembly plus ONT spanning reads"; that was wrong, the ONT spanning reads (`ont_span.tsv`) test the inner junction, not the cut. Section 7 resolves it.
**A is the positive control**: consensus 33-mer = assembly, score 35.86, 33/33 aligned with V-L.4 and V-L.2 (identity 1.0), 3 mismatches to IV-L.3; Illumina reads across the junction 8, healed 17.

## 7. Round 3: B/C distal half, JU495
**B and C are chimeras at the cut: the assembly deleted the motif segment.** In both, the window aligns to CEW1 X-L with a deletion that ends at the cut: DF5062 X:24658-25119 (462 bp, retained half from X:25120), DF5111 X:24892-25119 (228 bp, 2 bp microhomology); the 33-mer straddles that join. ONT allele test (`inputs/ont_alleles_bc.tsv`, isolate-flanked 15-mers, job 767989):

| isolate | chimera allele | CEW1 distal allele | both | verdict |
|---|---|---|---|---|
| DF5062 | 0 | 8 | 0 | assembly chimera; germline reads carry [distal block][CEW1 X:24658-25119][B retained half] (X-L.2 or X-L.3, identical) |
| DF5111 | 2 | 2 | 11 | unresolved (Illumina: 0 reads on the C cut probe, 3-5 on the CEW1 X-L cut probes) |

Raw ONT (all reads, `iiil_ontraw_B_C.tsv`, jobs 765225): DF5062 0 reads cross the chimera (57 reads start at the junction unclipped, 10 telomere-healed); DF5111 7 reads align across it, but an alignment across does not show the allele. Scored with the CEW1 distal half the intact allele is **28.23, k=0** for both (`iiil_BC_intact_allele_scores.tsv`; X-L.3 itself 28.06), so the B/C verdict is **retained half = FAM03 (X-L.2/X-L.3 type, B carries a +1 A: 84 of 91 DF5062 healed Illumina reads); distal half = CEW1 X-L sequence in DF5062 (8 ONT reads), unread for DF5111**. The chimera score is an assembly artefact, as in type D. Not found: any germline read with the chimeric distal sequence.
**JU495 FAM03 (`iiil_round3_probe_counts.tsv`, `iiil_healed_retained_halves.tsv`, `iiil_healed_mates.tsv`; jobs 765220, 768909):** JU495 has 51 healed Illumina reads on FAM03 retained halves (14x the CEW1 rate per read of depth) and also A probe reads (46 strict / 54 relaxed). It has 0 reads on the B probes and on the C probes (strict and relaxed), 0 on the B/C cut probes and 0 on every CEW1 FAM03 cut probe (CEW1 15-28). Its healed retained half is its own haplotype (consensus `AGCCTAAAAACTCGCATACACGCTAATTGGGCGCGAACCCAGGGCTTGTAGGAGCTAAGC`, 91.7% to the X-L/X-R/III-R/V-R copies, not the B +1 A form). Mates of the healed reads map to X (24) and III (8) at MAPQ<20 and 20 are unmapped, so the end is not resolved. **JU495 therefore carries A at III-L and a second, separate FAM03 end that is neither B nor C and has no CEW1-like distal sequence; which chromosome end is unresolved** (also FAM10 healed reads: 8 vs 1-2 in CEW1).

## 8. Round 4: JU1094 and the other zero-depth isolates (`iiil_zero_depth_verdicts.tsv`; job 774954, 7/7)
JU1094 has 66 Illumina reads (24-26 in the short-read run) that join a telomere repeat to III:16944 with 0-1 bp between CEW1 and the repeat (the 1 bp is the repeat phase, `inputs/round4/ju1094_out/JU1094.healed.tsv`); CEW1 itself has 372 reads at III:16303 with ~5 bp. There is no FAM10 half-site and no other non-CEW1 sequence in the clips (the one clip with a foreign tail is an adapter read-through). No 33-mer around the junction scores (best -51.44, k=11; distal 60 bp -57.14, retained 60 bp -49.47). CEZ-107's A tip has CEW1 resuming at the same base (assembly `TCGTTACAGAGAACC...` = III:16944+) but with 19.7 kb of foreign sequence and an intact FAM10 copy distal of it (`CGATTTCAACCAGGAGCTG...`, not CEW1). JU1094's short-read zero-depth run ends at III:16943. A probes at strict and relaxed stringency: 0/0 on JU1094, BC4783, JU1881, JU1355, PS320 (B and C probes also 0/0; CEZ-107 and JU495 positive).

| isolate | healed reads at III:16944 | A/B/C probes (strict/relaxed) | verdict |
|---|---|---|---|
| JU1094 | 66 | 0/0 | **other**: direct telomere addition at the A boundary III:16944; not A-like (no FAM10, no foreign sequence). [INFERENCE] III:16944 is a recurrent break/boundary; JU1094 is a terminal truncation there |
| BC4783, JU1881, JU1355, PS320 | 0 | 0/0 | **unresolved** (no III-L junction in short reads; needs assemblies) |
