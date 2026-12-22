# Figure specification

What each figure claims, how it is drawn, where its numbers come from, and the checks a re-render must pass. One main figure per Results section. Scripts are `scripts/popgen/gbe_figures/<stem>.py` (`build_all.py` runs them); renders, legends (`<stem>.legend.md`) and alt text go to `results/UNFROZEN/popgen/gbe_figures_v2/`, which `build_pdf.py` reads.

## Conventions for every figure

- **Numbers** on a figure come only from the files listed; never from the draft text. If a file and the draft disagree, flag it instead of choosing.
- **Coordinates** are `CEW1-patched` (a local working derivative of `nxOscTipu1.1` / `GCA_013425905.1`; legacy internal shorthand `nxOscTipu1.2` / `1p2`) unless a file says `nxOscTipu1.1` (gene and repeat annotations); the two differ by 1-bp indels near the ends (`frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv`), invisible at figure scale.
- **Site names** come from `site_ids/site_ids.tsv` (`IV-L.1`, `X-R.2`, `FAM10` …). Never use `common_NN`, `chr*_ref`, `g1–g5`, "canonical" or "alternative" as labels.
- **Vocabulary:** CBM (the sequence class), break site (a place where DNA is cut, from END-seq or telomere addition), retention boundary (the innermost break site of an end; it separates eliminated from retained DNA), outer site (a break site inside eliminated DNA), somatic end (the telomere-healed retained side). See `docs/bio/break_site_glossary.md`.
- **Orientation:** every chromosome end is drawn with the telomere on the left and the retained chromosome on the right, whatever the end (L or R), so that "outward" always points left.
- **Fixed encodings:** one colour per CBM family (FAM01–FAM14) and one per lineage (NML, SML, LL; `results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv`), reused in every figure; eliminated DNA shaded, retained DNA unshaded; unknown or unread cells left visibly empty, never drawn as "absent". The detection threshold (24.21 bits) and weakest CEW1 site (28.06 bits) use the same line styles wherever they appear.
- **Isolate order:** the tip order of `site_history/analysis9/core.nwk` (JU75-rooted), set in Figure 1A and reused for every isolate axis.
- **Read counts are not usage.** Healed reads at outer sites (in eliminated DNA) are not drawn as quantities; show only whether the somatic end is placed and where.
- **Copy, not move:** a copied site is shown only as a new healed end together with an intact family member in the same isolate. Sequence identity does not identify a unique donor; label sources at family level.
- **Legends explain the figure; they do not present results.** Title sentence, then what each panel shows and how it is encoded. No result numbers beyond those needed to read the figure. Plain text, no code font, "position-weight matrix" in full at first use, bits for scores. Each figure has an `Alt text:` line of at most two sentences. Supplementary legends start with `# Title` (no number; the build adds "Fig. S*n*.").
- **In-figure annotation is minimal:** label a thing once, either on the figure or in the legend, never both; nothing that reads as an observation; no text overlapping marks or other text. Keep interpretive limitations in the Discussion.
- **GBE format,** enforced by `save_figure` in `style.py` and `tests/test_gbe_figures_style.py`: no visible text below 6 pt, sans-serif, ≥ 300 dpi, saved size within 180 × 230 mm. Make room by abbreviating labels the legend explains, sharing keys or enlarging panels, never by shrinking text; keep one font size per role across figures.

## Data locations

Paths are relative to `results/UNFROZEN/popgen/break_motif_origin/` unless they start with `results/`, `docs/` or `data/`. Adjudicated per-panel inputs are in `figure_inputs/handover/`; each TSV has a sibling `.md` naming its sources. Draw from supplied calls, counts, coordinates and tree assignments; do not call alleles, infer donors or reconstruct tree events in a figure script.

## Figure 1 — `fig1_panel`: a population panel of germline ends, somatic junctions and break-site nomenclature

**Claim:** germline ends rebuilt from each isolate's own reads recover the sequence beyond the break at most ends, and somatic ends placed from short reads sit at the CEW1 retention boundary at almost every end.

- **A, the panel.** The 43-isolate core-SNP tree rooted with JU75; lineage and long-read assembly membership (21 assemblies; JU75 is not one), with the lineage and LR key beside/below A in column 0. Each ingroup tip aligns with its row in C; JU75 has an outgroup row with no C cells.
  - Data: `site_history/analysis9/core.nwk`; `results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv`; `t6_ont_validation/t6_all21_ends.tsv`; `site_usage_matrix/somatic_end/somatic_end_calls.tsv`.
- **B, germline ends recovered.** 21 assemblies × 12 ends; bp recovered beyond the break, hatching for < 250 bp recovered, circles for a spanning long read (MAPQ ≥ 60).
  - Data: `t6_ont_validation/t6_all21_ends.tsv`.
- **C, short-read placement.** 43 isolates × 12 ends: at the CEW1 retention boundary (reference arrangement, or the rearranged IV-L.1 allele, grouped under one heading), at another position, unplaced (white). X-axis arm ticks sit directly under the heatmap columns, with the strip of unplaced ends per arm immediately below and aligned to them.
  - Data: `site_usage_matrix/somatic_end/{somatic_end_calls.tsv,non_canonical_somatic_ends.tsv,somatic_end_totals_by_end.tsv}`.
- **D, break-site nomenclature.** Schematic of one chromosome end (telomere left, per orientation convention): germline chromosome showing eliminated DNA (shaded) vs retained DNA (unshaded), outer sites `.3` and `.2`, the retention boundary `.1`, CBM triangles coloured by family, and the healed somatic end below with telomere addition at `.1` (reusing Figure 4 glyphs).
- **Check:** CEZ-138 is included; JU75 is not counted among the 516 ends; the four disjoint counts (475 + 5 at the boundary, 2 elsewhere, 34 unplaced) sum to 516. The five rearranged IV-L cells read as a changed allele at an unmoved boundary. The legend says C is panel-wide short-read placement and that white is not evidence against relocation.

## Figure 2 — `fig2_breakage_confined`: in CEW1, breakage is confined to 25 CBMs

**Claim:** END-seq finds 25 break sites; a matrix fitted on the 12 retention boundaries separates all 25 from every other window in the genome; removing a boundary moves the break only to an existing outer site; and no non-site window is one substitution from a CBM.

- **A, break sites from END-seq alone.** Observed opposite-strand peak pairs within 5 bp versus the strand-shift null (25 versus mean 0.15). No per-locus plot; the legend states that duplicated loci can share reads, so the 25 pairs are not 25 independently resolved cuts.
  - Data: `figure_inputs/endseq_peaks/` (`endseq_nxOscTipu1.2.summary.txt`, `.peaks.tsv`, `.loci.tsv`).
- **B, the 25 sites against the genome.** Non-site histogram of best-strand window scores (`min_substitutions/score_histogram.tsv`, 1-bit bins, log count axis, full score range); the 25 sites on a separate strip, identical scores stacked, fitted sites (circles) distinguished from the 13 scored after fitting (diamonds); the two threshold lines; motif logo on its own axis clear of the lines.
  - Data: `min_substitutions/score_histogram.tsv`, `frame_1p2/panscan_1p2.tsv`, `family_heldout/model_comparison.tsv`, `cbm_permutation/{observed_sites.tsv,null.tsv,summary.json}`.
- **C, boundary mutants.** X-R, X-L and II-L, wild type against mutant: telomere-addition junctions as ticks, distal-to-flank coverage as labels. X-R.1 loss moves the end to X-R.2 and the DNA between them becomes retained; X-L is drawn at X-L.2, placed by coverage of the unique 400 bp X:51,400–51,800 (healed reads map equally to its copy X-L.3); II-L, with no outer site, stays retained.
  - Data: `figure_inputs/handover/fig2c_mutant_depth.tsv`, `fig2c_xl_copy_resolution.md`; `docs/bio/cbs_mutant_cryptic_site_audit.md` (Table S5 values).
  - Ratios are MAPQ ≥ 20, as in Table S5: X-R pdeDf6 0.76×, pdeDp22 0.78×, wild type 0.06×; II-L pdeDf61 0.93×, wild type 0.08×; X-L pdeDf106 1.11×, wild type 0.08×.
- **D, CBMs are a narrow target.** Minimum substitutions to the weakest-site score and to the detection threshold, retained and GRS windows separately; explicit ticks at 0, 1, 2; zero non-site windows at one substitution.
  - Data: `min_substitutions/thresholds.tsv`; `pwm_bar/tables/kmin_by_bar.tsv`.
- **Check:** all 25 site marks, including six equal-scoring FAM03 copies, are countable; most of the non-site histogram lies below zero; the newly retained X-R interval is visible from shading alone; unresolved X-L copies are not drawn as individually proven cuts.

## Figure 3 — `fig3_site_conservation`: break-site sequences are conserved across isolates

**Claim:** no read-supported substitution disables any of the 25 CBMs in the 20 assemblies; a CBM rearranged beyond the cut still breaks.

- **A, germline state of the 25 sites.** Rows: sites grouped by end, outer to inner, labelled with family. Columns: CEW1 and the 20 assemblies in tree order. Fill = germline call (reference across the bases read; variant ≥ 24.21; deleted; deleted and intact, split cell; unresolved; unscored, white); outline = somatic retention boundary. † the one-read CEZ-119 X-R.1 allele; ‡ variants identical to another site (I-L.1 = V-R.1; II-R.2 = IV-L.2); § the DF5110 IV-L.1 allele drawn in B.
  - Data: `figure_inputs/handover/fig3a_cell_states.tsv` (525 cells; the adjudicated states). DF5110 × IV-L.1 is a variant (24.21); CEZ-047 V-L.1 is `both`; CEZ-119 × X-R.1 is unresolved.
- **B, a rearranged CBM that still breaks.** CEW1 and clade IV-L.1 33-mers aligned with both scores; the rearrangement junction (IV:39,803) and the main healing position (IV:39,788, 46 of 58 healed DF5110 long reads) marked as distinct, 15 bp apart; the DF5110 IV-L contig below, telomere left, blocks coloured by end of origin.
  - Data: `site_usage_matrix/somatic_end/ivl_round5/{df5110_structure_blocks.tsv,df5110_33mer_allele.tsv,df5110_ont_healed_junctions.tsv}`.
- **C, the rearranged allele is one clade.** Labelled subtree in Figure 1 tip order: DF5110 (assembled allele) distinguished from JU1094, JU177, JU178 and JU2551 (short-read junction support).
  - Data: `site_history/analysis9/core.nwk`; `site_usage_matrix/somatic_end/ivl_round5/telo_df5110_counts.tsv`.
- **Check:** totals over the 500 nonreference cells are 211 / 21 / 9 / 25 / 234, and all 21 variants are ≥ 24.21; A and B cannot be read as incompatible full-motif calls; C does not imply five assembled alleles.

## Figure 4 — `fig4_boundary_movement`: retention boundaries move when their CBM is deleted or a copy arrives

**Claim:** a boundary moves by deletion of its CBM, the next outer site taking over as in the mutants, or by arrival of a copy of another end's CBM while a family member stays in place, with the same signature at I-L and III-L.

- **A, deletion.** IV-L in CEW1 and DF5123 (IV:24–58 kb): CBMs IV-L.3, IV-L.2, IV-L.1; genes IVG4 and IVG6; the Helitron/RTE nest; the 7,795-bp deletion hatched; somatic ends at IV-L.1 (CEW1) and IV-L.2 (DF5123). The 6.7-kb boundary shift is distinguished from the 2,151 bp that DF5123 newly retains (CEW1 IV:33,044–34,871, 1,828 bp, + 395 bp DF5123-only − 72 bp CEW1-only), with the IVG6 fragment in it. The X-R.1 mutant is not redrawn; the legend points to Figure 2C. The other site deletions (V-L.1, IV-L.3, V-L.3) are cells of Figure 3A.
  - Data: `cbm_isolate_sites/site_events.tsv`; `site_usage_matrix/somatic_end/non_canonical_somatic_ends.tsv`; `results/UNFROZEN/popgen/gbe_grs_review/nxOscTipu1.polished.gff3.gz`; `ivl_te_nest/nest_annotation.tsv`; `results/UNFROZEN/popgen/t10_segment_genes/segment_genes.tsv`.
- **B, copies at I-L.** CEW1, a non-carrier and the carrier arrangements, blocks coloured by end of origin, the three read-level junctions (I:28,205, I:31,293, I:32,199; where CEW1-mappable sequence ends, not where the copy attaches). CEZ-156's new I-L end beside the intact FAM10 copy in the same assembly. Strip of each isolate's I-L arrangement in tree order, outgroup separated.
  - Data: `figure_inputs/handover/{fig4bc_new_end_and_source.tsv,fig4bc_strip_calls.tsv}`; `relocation_tests/il_fam10/` tables.
- **C, copies at III-L.** CEW1; CEZ-107 with its intact V-L.4; DF5062 with its intact X-L.2/X-L.3 (both sources from spanning reads, drawn without a position); DF5111 as an open "FAM03-type block" mark (no source evidence); JU1094 as a telomere junction at III:16,944 with no CBM. Strip of short-read probe calls (A: CEZ-107, JU495; B: DF5062; C: DF5111); "none" means no tested junction detected.
  - Data: `figure_inputs/handover/fig4bc_strip_calls.tsv`; `relocation_tests/iiil/` and `relocation_tests/iiil_shortreads/` tables.
- **Check:** the key sits beside the first chromosome pair, with origin colours separate from DNA-fate shading; a reader can point to the newly retained interval in A and to the new end **and** intact source in the same isolate in B and C.

## Figure 5 — `fig5_copied_sites`: break sites spread by tandem duplication within ends and by copying between them

**Claim:** tandem duplications make outer sites within an end; between ends, copies travel on a ≤ 310-bp CBM-bearing repeat (FAM10) or a 5.1-kb unit (FAM03), keep their orientation to the telomere, and a copy outward of the boundary adds an outer site.

- **A, copies within an end.** CEW1 V-L 4.8-kb tandem (units V:21,162–26,002 with V-L.4, V-L.3 and V:26,053–30,904 with V-L.2, V-L.1; .4 ↔ .2, .3 ↔ .1) and X-L 21.6-kb tandem (X-L.3 | X-L.2; X-L.1 outside), with percent identity; the legend links X-L to Figure 2C. Top row.
  - Data: `figure_inputs/handover/fig5b_tandem_units.tsv`; `site_relations/{selfdup.tsv,unit_hits.tsv,synteny_onset.tsv}`.
- **B, FAM10 copies between ends.** Each copy of the ≤ 310-bp repeat in the 21 assemblies, grouped by chromosome end, pointing outward (53 placed of 58; unplaced copies counted in the key, with no position or orientation); bars for longer shared FAM10 blocks (≥ 1 kb). The short repeat is drawn within its block, not stretched to block length.
  - Data: `figure_inputs/handover/fig5a_fam10_copies.tsv`.
- **C, the FAM03 unit.** The 5.1-kb unit against matching spans near the tips of other ends in five isolates; labels give the best-matching CEW1 site, not a donor.
  - Data: `figure_inputs/handover/fig5a_fam03_units.tsv`.
- **D, orientation.** Shared end blocks (1,652 of 1,736 keep their orientation) kept separate from placed FAM10 repeats (53 of 53 outward).
  - Data: the shared-block count from Table S9 (S9b), set as a constant in the script; FAM10 orientation from `figure_inputs/handover/fig5a_fam10_copies.tsv`.
- **E, a copy outward of the boundary adds an outer site.** CEZ-274 IV-L with a FAM10 copy 2.96 kb outward of IV-L.1 and the somatic end still at IV-L.1, in Figure 4's glyphs; no read-count bar.
  - Data: `site_usage_matrix/somatic_end/CEZ-274_IV-L_evidence.tsv`.
- **Check:** the short repeat, the larger block and the 5.1-kb unit can be told apart without comparing unrelated scales; the CEZ-274 copy is not marked as the boundary; site ticks in A are placed from the unit coordinates.

## Supplementary figures

Numbered in the order the text cites them.

### Figure S1 — `figS1_isolate_alleles`: break-site alleles score apart from other loci

Cited for B with the 350 catalogue positions (CBM Results section) and for A with the variant-allele scores (site-conservation section).

- **A, isolate alleles.** One score axis matching Figure 2B: the 25 CEW1 sites; site alleles read from Illumina spanning pairs; alleles read from assemblies or long reads, including the rearranged DF5110 IV-L.1 (24.21) and the one-read CEZ-119 X-R.1 allele as an open "unresolved" mark; the best non-site locus in each isolate. Assembly-only alleles refuted by Illumina reads are not drawn (Table S7).
  - Data: `cbm_isolate_sites/isolate_alleles.tsv`; `site_usage_matrix/somatic_end/ivl_round5/df5110_33mer_allele.tsv`.
- **B, published catalogue.** The 399 telomere-junction positions of Dockendorff et al. (2022, their Table S6), rescored on CEW1-patched: 25 at a break site, 24 within 500 bp of one, 350 elsewhere. The title does not name the Dockendorff table.
  - Data: `s6_reanalysis/class_summary.tsv`.
- **Check:** legend numbers match the source tables; 24.21 is called the detection threshold.

### Figure S2 — `figS2_xl_swap`: isolates without the CEW1 FAM03 tandem at X-L carry GRS from other ends

Cited from the X-L.2 interior flank (Table S9, S9d).

- **A, X-L tips.** The seven isolates without a FAM03 unit past the X-L.2 flank (CEZ-083, CEZ-119, CEZ-156, CEZ-263, CEZ-274, DF5062, DF5103) against CEW1. Germline assemblies CEZ-156, CEZ-263 and DF5103 leave CEW1 about 250 bp distal of X-L.1 into V-L sequence (87–90% identity) or the block CEW1 has distal of IV-L.3, V-R.2 and I-R.1 (90–92%); that block is drawn as unaligned unless `xl2_tip/hits_cew1.tsv` shows ≥ 500 bp at ≥ 90% identity to the CEW1 FAM03 tandem unit. For the somatic assemblies CEZ-274, CEZ-083 and DF5062 draw the one uncut read per isolate, not the assembled tail past the telomere; CEZ-119 has none.
- **B, somatic joints.** Read classes: 298 reads ending in telomere; 7 crossing into the assembled tail; 1 folded V read in CEZ-119. The legend says the assembled sequence past the telomere is not used.
  - Data: `site_relations/fam03/xl2_tip/{tips,hits_cew1,hits_self}.tsv`, `site_relations/fam03/xl_joint/{summary,reads}.tsv`.
- **Check:** isolate lists, identities and read counts match Table S9, S9d; the legend does not say "swap" or "replacement" (which arrangement is ancestral cannot be told).

### Figure S3 — `figS3_te_screen`: polymorphic transposable elements carry no CBM

**Claim:** TEs that differ among isolates carry no CBM, at the genome scale and at IV-L.1. No rate comparison (that is Table S12).

- **A, TEs carry no CBM.** Best 33-mer score per polymorphic TE-associated indel instance (17,337), instances at the 173 near-end loci highlighted through the instance-to-locus map; the 25 CEW1 sites on a strip on the same axis; lines at the TE maximum (5.92), 24.21 and 28.06.
- **B, IV-L.1 across TE states.** The IV-L.1 region in CEW1, the eight isolates lacking the Helitron/RTE nest (one lane) and DF5111 (partial, ≈ 8.9 kb), each with the somatic end at IV-L.1.
  - Data: `figure_inputs/handover/{fig6a_te_instances.tsv,fig6a_ivl_nest_states.tsv}`; `frame_1p2/te_svs_1p2.tsv`; `site_history/analysis9d/te_loci_1p2.tsv`; `ivl_te_nest/nest_annotation.tsv`.
- **Check:** the histogram counts instances and 173 is labelled as distinct loci; no plot or legend claims that CBMs turn over more slowly than TEs.

### Figure S4 — `figS4_derived_tree`: derived ends on the isolate tree

**Claim:** site changes on the isolate tree are deletions and copies; the tree orders isolates and does not test independent origins.

- **Tree.** Figure 1 topology and order. The four site-presence reconstructions (only DF5123 IV-L.1 a forced loss) kept distinct from the 24 minimum derived-end state changes (13 copy/relocation, 1 rearranged allele, 2 losses, 8 unresolved); the two sets share tips and are not summed. Undirected marks for unpolarised changes; I-L FAM10 {DF5111, DF5123} gets an undirected bracket. The CEZ carriers of the I:32,199 arrangement (CEZ-047, -156, -263 and CEZ-138, -144) are joined by their shared flank haplotype without altering the tree.
  - Data: `figure_inputs/handover/fig6b_tree_marks.tsv`; `site_history/analysis9/{core.nwk,motif_tree_summary.tsv,motif_tree_edges.tsv}`; `site_history/derived_events/{derived_events_by_arrangement.tsv,derived_events_states_by_isolate.tsv}`.
- **Check:** no plot or legend claims that tree changes are independent origins.
