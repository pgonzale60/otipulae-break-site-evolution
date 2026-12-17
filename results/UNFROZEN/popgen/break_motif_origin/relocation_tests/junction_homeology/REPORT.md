# Junction homeology and junction position at copied chromosome-end blocks

Question: do the copied CBM-bearing blocks at I-L, III-L and other ends carry the signature of homology-directed repair (BIR or gene conversion between ends), or of joining without homology, and where are they attached relative to the resident break site?
Coordinates are nxOscTipu1.2 (1-based); carriers are oriented telomere-left. Script: `scripts/popgen/junction_homeology.py run <this dir>`. `[INFERENCE]` marks interpretation.

## 1. Junctions of the I-L and III-L copy arrangements (`junctions.tsv`, `junction_alignments.txt`)

For each recipient/donor switch: the recipient base at the switch, its distance from the CEW1 somatic healing position (modal healed-read position: I-L.1 I:27,184; III-L.1 III:16,298; `site_usage_matrix/junctions_raw.tsv`), the donor sequence adjacent to the switch, non-templated bases between them, exact microhomology (bases identical in carrier, recipient and donor at the switch), and parental homeology: local alignment score of recipient ±150 bp against donor ±150 bp centred on the switch, against 400 random genomic 301-bp windows (`null_p`).

| junction | recipient | from CEW1 heal (bp) | donor next to switch | non-templated bp | microhomology bp | homeology score (null median) | null p | telomeric repeats ±80 bp |
|---|---|---|---|---|---|---|---|---|
| CEZ-047/-138/-156/-263 I-L | I:27,196 | +11 | IV:7,414,621, ~160-bp dispersed repeat (≥6 copies ≥96%) | 8 | 0 | 20 (18) | 0.27 | 1× TTAGGC |
| DF5062 I-L | I:27,317 | +132 | V:8,237,614, internal | 31 | 0 | 18 (18) | 0.64 | 0 |
| DF5103 I-L | I:27,927 | +742 | IV:28,148, inner end of the IV-L.3-type FAM10 unit (its ITS) | 5 | 0 | 16 (18) | 0.93 | 4× GCCTAA |
| DF5111/DF5123 I-L, inner side | I:27,246 (non-CEW1 allele) | +61 | X:11,142,099, internal (180 kb from X-R) | 11 | 0 | 17 (18) | 0.81 | 0 |
| DF5111/DF5123 I-L, outer side | I:27,015 | −170 | X:11,145,964, internal | 0 | 0 | 16 (18) | 0.93 | 0 |
| CEZ-107 III-L (A) | III:16,943 | +644 | V:1,301,506, ~200-bp repeat | 63 | 0 | 27 (18) | 0.0075 | 0 |
| DF5062 III-L (B) | III:18,611 | +2,312 | III:212,584 (weak, 81%) | 67 | 0 | 18 (18) | 0.61 | 0 |
| DF5111 III-L (C) | III:19,366 | +3,067 | III:21,159, 1.8 kb inward, same orientation | 0 | 1 | 20 (18) | 0.30 | 0 |

- **No junction has homology at the switch.** Exact microhomology is 0–1 bp everywhere. Parental homeology is at background in 12 of 13; the CEZ-107 local alignment (p 0.0075) does not pass through the switch (`best_local_aln_spans_switch` False in all 13). Ten of 13 junctions carry 5–67 non-templated bases.
- **The sequence attached to the recipient is not the CBM-bearing unit**, except in DF5103. In the CEZ, DF5062, DF5111/DF5123 and III-L arrangements the recipient joins internal or dispersed-repeat fragments of the mosaic; the copied CBM lies kilobases further out.
- **Junction position.** Only the CEZ type (+11 bp) and the DF5111/DF5123 inner side (+61 bp) lie within ~100 bp of the CEW1 healing position. The others lie 0.13–3.1 kb inward. The DF5111/DF5123 insert replaces I:27,016–27,245, a 230-bp interval spanning the I-L.1 cut, with I sequence kept on both sides.
- **DF5103 is a telomere-repeat junction.** The FAM10 unit (IV:26,256 → 28,148, from the IV-L.3 cut inward) ends at its own interstitial telomeric repeat (ITS, `GCCTAAGCCTAAG` at IV:28,136), and the carrier continues with `GCCTAAGCCTAAGCCTAAG` (in left-end telomere orientation) straight into I:27,927. The parental I sequence has no telomeric repeat. [INFERENCE] The recipient was a telomere-capped end at I:27,926, and the donor unit was joined at its telomeric repeat. This fits invasion of a telomeric 3′ overhang into a donor ITS.

## 2. Relocated FAM10 blocks: what bounds them (`fam10_block_edges.tsv`)

The 60 assembly windows around FAM10 anchors (`fam10_blocks_by_end.tsv`; ±14 kb) were aligned to CEW1 V:17,000–31,000 and IV:24,500–29,500 (minimap2 asm20). For 46 distinct anchored blocks (38 relocated, 8 at CEW1 positions), each edge was checked for (GCCTAA)≥2 in the carrier, and the 400 bp beyond the inner edge were placed by BLAST.

- **Edges recur at fixed donor coordinates.** Inner edges fall at V:23,293 in 21 blocks and at V:23,041–23,133 in 9 more, whatever the recipient end. The outer edge is V:19,140 in most V-L.4-type blocks.
- **Inner edges end at an ITS.** 30 of 46 inner edges have a (GCCTAA)≥2 run within −50 to +350 bp; 21 of those runs lie 169–182 bp past the aligned edge. This matches CEW1's own ITS at V:23,491, 198 bp past V:23,293. All three FAM10 unit types carry one ITS 1.9–2.3 kb inward of their CBM in CEW1: V-L.4 → V:23,491; V-L.2 → V:28,389; IV-L.3 → IV:28,136. Background rate of such a run in 400 bp of the reference is 0.0065, so ~0.3 of 46 are expected by chance.
- **Outer edges mostly lack one:** 9 of 41 in the carriers. In CEW1, V-L.4's unit has a long telomere-like array (V:18,742–19,140) immediately outward.
- **What lies beyond the inner edge is other end-shared sequence, not a resident CBM.** Of 40 classifiable inner flanks, 2 start within 50 bp of a CEW1 break site (CEZ-263 X-L at I-L.2, 11 bp; CEZ-083 II-R at V-L.2, 7 bp, a non-FAM10 block). The rest are subtelomeric sequence of other ends (II-L GRS at II:21,188 in 7; I-R, IV-R, III-R, X-R, IV-L) or internal sequence.

## 3. Reading

[INFERENCE]
- **No homology-initiated repair at these junctions.** A Rad51-dependent strand invasion (BIR or gene conversion) at the recipient junctions would leave parental homology at the switch. None has any, and non-templated insertions are common. This fits end joining, or microhomology-mediated or Rad51-independent template switching (Kramara et al. 2018, Fig. 2 and 4). The draft's assignment of BIR to the CEZ terminal block is not supported at the I-L junction itself.
- **The copied unit is defined by telomeric repeats.** FAM10 units are bounded inward by an ITS, and copies end there. In DF5103 the ITS is the junction, and an expanded telomeric tract joins it to a recipient with no telomeric sequence of its own. Telomere-repeat-mediated exchange copies sequence outward of an ITS onto a telomere-capped end: telomerase-independent survivors that amplify Y′ in yeast, and TALT in *C. elegans*. That process predicts units ending at ITSs and junctions made of telomeric repeat; it does not require a cut at a CBM.
- **Two kinds of event.** One adds or moves end units bounded by telomeric repeat (DF5103; the 38 relocated FAM10 blocks). The other joins recipient chromosome sequence to mosaic DNA without homology at 0.01–3 kb from the old cut (the CEZ, DF5062, DF5111/DF5123 and III-L arrangements). Only the CEZ type (+11 bp) and the DF5111/DF5123 inner junction (+61 bp) sit where a germline cut at I-L.1 followed by joining would put them.

## 4. Limits

- **Assemblies.** DF5062, DF5103 and DF5111 I-L sequences are ONT clip-contig consensuses (1–3% error). An error at the switch would hide a few bases of microhomology, but not hundreds of bp of homeology.
- **Parental sequence.** It is CEW1 for the recipient, and the non-CEW1 I-L allele for DF5111/DF5123's inner side. The true parental haplotypes are unknown, and the exact donor copy is unknown for multicopy donors.
- **Older junctions.** The donor-side blocks are 87–94% identical to CEW1 (`il_fam10/REPORT.md` §3), so junctions may be old and later mutated. That would erode microhomology but not long homeology.
- **ITS calling.** Only (GCCTAA)≥2 in left-end orientation is counted. Inner-edge "ITS present" is within 350 bp of the aligned edge, not at a base-exact boundary.
