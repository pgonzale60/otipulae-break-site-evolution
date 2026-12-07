# Relocation tests for the chromosome I left end (I-L) made at a FAM10 CBM (issue #444)

Candidate: 8 isolates (CEZ-047, -138, -156, -263, DF5062, DF5103, DF5111, DF5123) make I-L at a FAM10 copy, not at CEW1's I-L.1. All coordinates are nxOscTipu1.2. Verdicts are in `il_fam10_tests.tsv` (24 rows: 4 junction groups x 6 tests). `[INFERENCE]` marks interpretation.

## 0. What the junction coordinates are

The read-level junctions (I:32199, I:31293, I:28205) are where nxOscTipu1.2-mappable sequence ends, not where the FAM10 mosaic is attached.

- I:32199 is the inward end of a 5.0 kb CEW1 segment (I:27254-32198, holding I-L.1 at I:27188) that every non-CEW1 assembly except DF5110 lacks. There, I:27253 joins I:32199 through a 20 bp linker (`TTCAAAAGTCAAGGAAGCGA`). `il_arrangement_assemblies.tsv`: CEZ-010, -061, -077, -107, -119, -166, -274 carry I-L.1's kept half 88 bp outward of I:32199 (class B). CEZ-083, -144, -224, -253 are unresolved (contig starts within ~100 bp of I:32199 or the 17-mer is not within 1 mismatch). DF5110 is continuous through (class A).
- The carrier mosaic is attached further out. CEZ-047/-138/-156/-263: the outermost chr I block is I:27196-27253 (58 bp, 94.8%), inside the I-L.1 block, with the mosaic outward of it. DF5062: I:27317. DF5103: I:27927 (68 bp, 100%). DF5111/DF5123: I:32199 with a 2353 bp insert outward, bounded by I:27015 (`il_junction_tsd.tsv`).
- The I:28205 junction is a 211 bp deletion (I:27995-28204) shared with DF5110 (NML), which continues outward through I-L.1.

## 1. Empty site and source copy (`il_fam10_tests.tsv`, `ont_span.tsv`, `il_arrangement_assemblies.tsv`)

| junction | empty-site call | evidence |
|---|---|---|
| I:32199 CEZ type | yes (qualified) | non-carrier haplotype = I-L.1 beside I:32199, flank continuous across I:27196 in CEZ-010, -077, -119, -166; ONT reads spanning outward-150..I:32199+100: 1-12 per non-carrier assembly (CEZ-010 2, -061 2, -077 2, -083 2, -107 3, -119 3, -166 12, -274 1); CEW1: 36 ONT reads span I:27100-32300; carriers' own assemblies: 58-67 spanning reads (CEZ-138 58, -156 67, -263 21, DF5123 63) |
| I:32199 DF5111/DF5123 | yes (qualified) | same non-carrier allele (the 20 bp linker is the inner end of the 2353 bp insert); no same-lineage SML assembly without the arrangement |
| I:31293 DF5062 | untestable | only assembled LL isolate; LL non-carriers are Illumina only |
| I:28205 DF5103 | yes | DF5110 contig starts at I-L.1 (I:27187), runs I:27463-27994, then I:28205 |

Caveat: the empty site carries I-L.1 (the motif is replaced), it is not a site lacking a motif-bearing segment.

Source copy: V-L.2, V-L.4 and IV-L.3 are identical, so the exact source is not resolved. Carriers still have FAM10: intact 33-mer ONT reads 2-35 per carrier (`il_source_copy_vs_move.tsv`, from `family_heal/FAM10/summary.tsv`) and FAM10 33-mer copies on other assembly contigs in 5 of 8 carriers (CEZ-047 3, -156 3, -263 4, DF5062 4, DF5111 1). Copy, not move. The per-site "flank colinear" check was dropped: it failed in non-carriers too (assemblies often end before V-L.2/IV-L.3).

## 2. TSD / junction structure (`il_junction_tsd.tsv`)

- Only one chr I boundary exists in CEZ-047, -156, -263, DF5062 and DF5103: the distal end is the cut/telomere end or the contig begins inside the mosaic. Right-boundary microhomology is 0 bp in all 8.
- Two boundaries are visible in CEZ-138 (left I:26438, a 74 bp, 90.5% block), DF5111 and DF5123 (left I:27015). In all three, microhomology is 0 bp at both ends and no 2-20 bp direct repeat sits at both ends of the insert and in the CEW1 target site.
- Verdicts: `against` for DF5111/DF5123 (two clean boundaries, no TSD); `untestable` for the CEZ type (3 of 4 one boundary, the fourth has a weak left block), I:31293 and I:28205.

## 3. Divergence (`il_divergence.tsv`, flank = I:28900-44318)

- **CEZ carriers share one haplotype.** The four CEZ carriers (CEZ-047 via clip contig) are 99.90-99.99% identical in the flank. They are 97.8-98.0% identical to CEZ non-carriers (class B), and CEW1 is ~97.9% from them. Non-carrier pairs are 99.8-99.97% identical. [INFERENCE] The arrangement sits on one derived haplotype, so the event predates the carriers' common ancestor.
- **Mosaic divergence is much larger.** The mosaic's V/IV-L blocks are 89-94% identical to CEW1's source (CEZ-138 94.5, -156 89.4, -263 91.1, DF5123 91.7, DF5111 93.8, DF5103 92.0, DF5062 86.9) and 90-99% to the carrier's own other-contig copies (`il_divergence.tsv` has the table). The mosaic was copied well before the carrier split, or from diverged copies. The ONT contigs (DF5062, DF5103, DF5111) overstate divergence.
- **DF5111 and DF5123.** The pair is 99.14% identical and 96.5-97.6% to the CEZ carriers, as far as the NML-SML divergence (DF5123 vs CEZ non-carriers 98.1-98.2%). The mosaics differ in content from the CEZ ones, so these are separate arrangements at the same junction [INFERENCE].
- **DF5103.** It is 99.79% identical to DF5110 (CEW1 99.59% and 99.47%), so it nests in the DF5110/JU177/JU178/JU2551 clade, which keeps I-L.1.
- **DF5062.** There is no assembled partner (JU495 is Illumina only), so the flank test is `untestable`.

## 4. Polarity (`il_arrangement_by_isolate.tsv`, `il_arrangement_by_lineage.tsv`)

Raw Illumina (all 44 isolates in `genomic_data` with `illumina/`, including JU75) was filtered with k=25 against junction probes (`inputs/probes.fa`) and mapped to them. No registered Illumina BAM exists on nxOscTipu1.2 for these isolates, so the probe route replaces a BAM. Calls need ≥ 10 reads over a mosaic junction (≥ 5 for the A and deletion states); every carrier call has ≥ 23 reads (CEZ-047 26, -138 26, -144 30, -156 23, -263 38; DF5062 147; DF5103 97; DF5111 93; DF5123 97) and the largest non-carrier count at a mosaic probe is 4, from low coverage.

| lineage | FAM10 mosaic | I-L.1 deletion allele | CEW1-continuous | none |
|---|---|---|---|---|
| NML (21 rows) | 5 CEZ type (CEZ-047, -144, -156, -263; CEZ-138 has lineage NA), 1 DF5103 type | 11 | 4 (DF5110, JU177, JU178, JU2551) | JU1094 |
| SML (6) | 2 (DF5111, DF5123) | 1 (JU1431) | 3 (CEW1, JU1005, JU136) | 0 |
| LL (14) | 2 (DF5062, JU495) | 11 | 0 | JU1796 |
| outgroup | JU75 | none of the probes | | |

- **The outgroup is uninformative.** JU75 shows none of the probe states at I:32199, although 195 reads cover the I:28205 block. The I:32199 neighbourhood in JU75 is a third state or too diverged for the probes. Polarity is `untestable` by the outgroup for I:32199 and I:31293.
- **I-L.1 arrangements span all three lineages; each FAM10 type is a subset of one.** [INFERENCE] I-L.1 is the ancestral state and FAM10 is derived several times (CEZ type in NML, DF5111/DF5123 type in SML, DF5062 type in LL, DF5103 type in NML).
- **CEZ-144 is a ninth carrier candidate.** 30 Illumina reads and 19 ONT reads (assembly) span the CEZ-type junction, in addition to 12 deletion-allele reads. It was counted as an I-L.1 isolate with a weak placement in REPORT §4.
- **I:28205 is the one case with a derived-in-clade call.** Within the DF5103/DF5110/JU177/JU178/JU2551 clade, defined by the shared 211 bp deletion, only DF5103 carries the mosaic.

## Verdict table

| junction (carriers) | empty site | source copy/move | TSD | flank divergence | source divergence | polarity |
|---|---|---|---|---|---|---|
| I:32199 CEZ type (CEZ-047, -138, -156, -263) | supports_relocation | supports_relocation (copy) | untestable | supports_relocation | supports_relocation | untestable |
| I:32199 DF type (DF5111, DF5123) | supports_relocation | supports_relocation (copy) | against | supports_relocation | supports_relocation | untestable |
| I:31293 (DF5062) | untestable | supports_relocation (copy) | untestable | untestable | supports_relocation | untestable |
| I:28205 (DF5103) | supports_relocation | supports_relocation (copy) | untestable | supports_relocation | supports_relocation | supports_relocation |

## Limits

- `supports_relocation` means the observation fits a terminal replacement of the I-L.1-bearing tip by a FAM10 mosaic, with the FAM10 source copies still present. It is not a mechanism call. Without a TSD or microhomology at any two-boundary junction, a recombination or end-capture route is not excluded.
- Clip contigs are ONT assemblies (Flye or racon on one read) and carry 1-3% error; DF5062's is one polished read. Divergences that use them (CEZ-047, DF5062, DF5103, DF5111) are upper bounds.
- Probe read counts count both mates. Short-read evidence comes from whole-animal DNA, so germline-restricted sequence has low coverage; the I:27100-27300 intactness probe (`ILL1_intact`, ≤ 13 reads in any isolate) and the `A_28205` and `DEL_28790_32105` probes are not specific and are not used for calls (columns kept in the per-isolate table).
- The CEZ-type empty-site flank (I:27196) rests on 4 of the non-carrier assemblies (CEZ-010, -077, -119, -166). CEZ-083, -144, -224, -253 are unresolved in the assembly layer.
