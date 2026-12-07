# CEZ-083 V-L candidate relocation (issue #444)

Verdicts: `0` characterised, `1` empty site **against**, `2` TSD **against** (weak), `3` divergence **against**, `4` polarity **untestable**. Table: `cez083_vl_tests.tsv`. Coordinates: CEZ-083 contig `ENA|JASJZN010000005|JASJZN010000005.1` (0-based unless stated), CEW1 = nxOscTipu1.2.

**Bottom line.** The CEZ-083 V-L somatic end is not an IV-R.1 relocation. Telomere is added inside a FAM10 half-site; the "IV-R-like" 1-kb block lies 67 bp upstream on the eliminated side, belongs to a multi-copy repeat family, and sits next to the same left flank in other isolates. "Candidate" can be dropped in the sense that the claim should read: the V-L end uses a FAM10-type half-site, and the IV:11,180,783 lift is an alignment to one member of a repeat family.

## 0. What the V-L end is (`heal_reads.tsv`, `motif_char.tsv`, `landmarks.json`)
- Contig left end (`contig_layout_vs_cew1.tsv`): IV:19.7-24.5 kb and IV:28.1-32.6 kb GRS pieces, then the block (12099-13121), a 233-bp unmapped piece, the V:26,323-28,191 FAM10 block, a III piece, and chromosome V from V:30,739 (contig 19552). CEW1 V-L.1 (V:30,654-30,686) is not on the contig.
- 39 ONT reads join (GCCTAA)n to this contig; 33 are placed by local alignment: retained sequence begins at contig 13186 (range 13172-13197).
- The retained side starts with `GCCGAAACCCAAT` = FAM10 positions 21-33 (0 mismatches to V-L.2/V-L.4/IV-L.3, PWM over positions 21-33 19.08 of max 22.20); IV-R.1 (FAM11) differs at 3 of 13 positions. Telomere replaced positions 1-20, as for the FAM10 I-L ends in REPORT §4 of `cbm_isolate_sites`.
- The germline contig has no intact CBM there: positions 1-20 differ from FAM10 at 16 of 20 bases and the 33-mer scores -47.67 (weakest CEW1 site 28.06; best 33-mer within ±600 bp -28.9).
- The block ends 67 bp before the kept half; the healed point is not inside it. The lift to IV:11,180,783 is the contig coordinate 13,108 mapped through the block alignment edge, which the healed reads' soft-clip boundary (13109) falls on because the telomere repeat is ambiguous with contig sequence (`GCCTAAGCCTAAG`, 13109-13121).

## 1. Empty site: against
- Left flank (ctg 9097-12097) and right flank (13354-16354) joined with no block: 0 of 21 assemblies (`asm_relatives.tsv`; GRS pieces are scrambled in every isolate).
- Instead the block follows the left flank in CEW1 II-R (II:9,006,709 to block 9,005,412, 1,297 bp apart) and in CEZ-047, -107, -274, DF5103, DF5110 and others (spacers 1,371-1,741 bp). CEZ-083 and CEZ-144 (gap 93 bp) lack the spacer: relative to them, the junction is a deletion, not an insertion into a clean site [INFERENCE].
- ONT reads spanning left flank-block-right flank continuously: CEZ-083 2, CEZ-144 2, CEZ-138 1 (`ont_relatives.tsv`). A single CEZ-253 read joins left flank to right flank without block.
- Source retained: CEZ-083 IV-R.1 is canonical (ONT 51 reads; `break_matrix_illumina` IV-R canonical, 6 mq20 pairs). Copy, not move. CEZ-083's IV-R alignment ends at IV:11,180,160 in all assemblies, so the block interval at IV-R is not assembled.

## 2. TSD: against (weak)
`tsd_scan.tsv`: no direct repeat at the exact block boundaries; best 4 bp (`CAGC`) with ±10 bp boundary slack, reached by 74% of random position pairs at the same span. Same for block-to-kept-half. The telomere is not an insertion boundary. No empty site exists to compare against, so the result is only that no TSD stands out.

## 3. Divergence: against
- Block vs CEW1 IV-R: 3.3% substitutions (`flank_divergence.tsv`; global alignment 3.05%, `block_vs_own_source.tsv`). CEZ-083 vs CEW1 on the adjacent chromosome V flank (V:30,739 onward): median 0.8% over 40 1-kb windows (max 9.6%).
- Source is a repeat family (`block_vs_sources.tsv`): IV-R (IV:11,180,770-11,181,796, MAPQ 3, 96.7%), II-R (II:9,004,405-9,005,412, 97.4%, MAPQ 0), III-L (III:13,493-14,415, 95.9%). By blastn bit score IV-R is best (1643 vs 1446 and 1405), so the lift picks the longest, not a clearly nearest, copy.
- [INFERENCE] A 3-4% divergent member of a multi-copy family, 4x the flank divergence between CEZ-083 and CEW1, is older than the NML/SML split rather than a recent copy. Own IV-R copy comparison is not possible (not assembled).

## 4. Polarity / prevalence: untestable
`vl_arrangement_by_isolate.tsv` (43 Illumina isolates incl. JU75; exact 31-mer counts in all reads). The diagnostic is JV, the retained-side junction (III piece to V:30,739); JL/JR/continuity k-mers lie on the eliminated side, are rare in whole-worm DNA and are listed but not used.
- CEZ-083-like (JV ≥ 2): CEZ-083 (14), CEZ-144 (23), CEZ-224 (16), all NML. CEZ-138 (no Illumina) shows block-spanning and healed ONT reads like CEZ-083/-144.
- 36 isolates, including all SML and LL, have no JV and a canonical V-L.1 call; 3 NML (CEZ-047, -061, DF5110) have no JV and V-L.1 `unresolved`.
- JU75 is unclassified: its control k-mers are absent (divergent outgroup), so the ancestral state cannot be read. Pairs were not used; calls come from junction-spanning reads only.

## Caveats
- ONT/Illumina are whole-worm somatic DNA; eliminated-side sequence is seen in few reads.
- Assemblies break within GRS in most isolates; "not adjacent" can reflect assembly breaks.
