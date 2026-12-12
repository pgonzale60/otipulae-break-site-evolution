# Figure outline (for the figure author)

One figure per Results section. Each numbered outline gives the biological question, panel IDs and source files. **For the next render, follow the panel-by-panel change orders below the outlines.** They specify what to change from the existing artwork and supersede older layout instructions. Preserve everything not targeted; do not redesign the other figures or repeat the spec review.

## Conventions for every figure

- **Numbers** on a figure come only from the files listed; never from the draft text. If a file and the draft disagree, flag it instead of choosing.
- **Coordinates** are `CEW1-patched` (a local working derivative of `nxOscTipu1.1` / `GCA_013425905.1`; legacy internal shorthand `nxOscTipu1.2` / `1p2`) unless a file says `nxOscTipu1.1` (gene and repeat annotations); the two differ by 1-bp indels near the ends (`frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv`), invisible at figure scale.
- **Site names** come from `site_ids/site_ids.tsv` (`IV-L.1`, `X-R.2`, `FAM10` …). Never use `common_NN`, `chr*_ref`, `g1–g5`, "canonical" or "alternative" as labels.
- **Vocabulary:** CBM (the sequence class), break site (a place where DNA is cut, from END-seq or telomere addition), retention boundary (the innermost break site of an end; it separates eliminated from retained DNA), outer site (a break site inside eliminated DNA), somatic end (the telomere-healed retained side). See `docs/bio/break_site_glossary.md`.
- **Orientation:** draw every chromosome end with the telomere on the left and the retained chromosome on the right, whatever the end (L or R), so that "outward" always points left.
- **Fixed encodings across figures:** one colour per CBM family (FAM01–FAM14), reused in every figure; one colour per lineage (NML, SML, LL; `lineage_pi_dstat/isolate_lineage.tsv`); eliminated DNA shaded, retained DNA unshaded; unknown or unread cells left visibly empty, never drawn as "absent".
- **Isolate order:** the tip order of `site_history/analysis9/core.nwk` (JU75-rooted), set in Figure 1A and reused for every isolate axis.
- **Read counts are not usage.** Healed reads at outer sites (in eliminated DNA) are not drawn as quantities; show only whether the somatic end is placed and where.
- **Legends explain the figure; they do not present results.** Title sentence, then what each panel shows and how it is encoded (shapes, colours, lines, shaded regions). No result numbers beyond those needed to read the figure; the Results text carries the findings. Plain text, no code font. Each figure also needs a GBE `Alt text:` line of at most two sentences.
- **In-figure annotation is minimal:** label a thing once, either on the figure or in the legend, never both; nothing that reads as an observation ("best non-site", "matched control null…"); no text overlapping marks or other text.

## Data locations

Paths are relative to `results/UNFROZEN/popgen/break_motif_origin/` unless they start with `results/`, `docs/` or `data/`. Every file is on branch `feat/issue-98-abstract-voice`. Analysis-owner inputs for the next render are in `figure_inputs/handover/`; each TSV has a sibling `.md` that names its sources.

## Figure 1 (§1). A population panel of germline ends and somatic junctions

**Claim:** germline ends rebuilt from each isolate's own reads recover the sequence beyond the break at most ends, and the somatic ends placed from short reads sit at the CEW1 retention boundary at almost every end.

- **A `[F:panel-tree]`: the panel.** The 43-isolate core-SNP tree with JU75 as outgroup. Mark lineage and long-read assembly membership (21 assemblies used here; JU75 is not one). All panel isolates have Illumina data; JU75 Illumina reads provide its outgroup genotype. This tip order is reused in every later figure.
  - Data: `site_history/analysis9/core.nwk`; `results/UNFROZEN/popgen/lineage_pi_dstat/isolate_lineage.tsv`; assembly membership from `t6_ont_validation/t6_all21_ends.tsv`; Illumina membership from `site_usage_matrix/somatic_end/somatic_end_calls.tsv` (43 isolates after CEZ-138 was added) plus JU75.
- **B `[F:panel-ends]`: germline ends recovered.** Grid of 21 assemblies × 12 ends. Cell value: bp recovered beyond the break (colour scale, cells below 250 bp marked "not recovered"); a glyph where the end is anchored by a single uniquely placed read.
  - Data: `t6_ont_validation/t6_all21_ends.tsv`.
- **C `[F:panel-breaks]`: where each isolate's somatic end lies.** Grid of all 43 panel isolates × 12 ends, in tree order. Categories: at the CEW1 retention boundary; at the boundary on a rearranged allele (the IV-L.1 clade); at another position; not placed. Counts per category in the margin.
  - Data: `site_usage_matrix/somatic_end/somatic_end_calls.tsv`, `non_canonical_somatic_ends.tsv`, `somatic_end_totals_by_end.tsv`.

## Figure 2 (§2). In CEW1, breakage is confined to 25 CBMs

**Claim:** END-seq finds exactly 25 break sites; a motif model fitted on the 12 retention boundaries ranks all 25 as the 25 best matches in the genome; removing a boundary moves the break only to an existing outer site; and point mutation almost never creates a CBM.

- **A `[F:pool-endseq]`: break sites from END-seq alone.** Opposite-strand END-seq peak pairs within 5 bp, against the number expected by chance; the 25 pairs labelled by site name.
  - Data: `figure_inputs/endseq_peaks/` (`endseq_nxOscTipu1.2.summary.txt` for the counts, `endseq_nxOscTipu1.2.peaks.tsv` and `.loci.tsv` for the pairs; staged from Farm22); site names from `site_ids/site_ids.tsv`.
- **B `[F:pool-pwm]`: the 25 sites are the 25 best matches.** Genome-wide score distribution of 33-bp windows (log count axis), with the 25 sites as ticks coloured by family, the 12 training sites distinguished from the 13 held out, the weakest CEW1 site (28.06) and the detection threshold (24.21, the lowest confidently sequenced allele at a confirmed break) as lines and the best non-site window marked. Inset: the 33-bp motif logo.
  - Data: `frame_1p2/panscan_1p2.tsv`, `family_heldout/model_comparison.tsv`, `cbm_permutation/{observed_sites.tsv,null.tsv,summary.json}`.
- **C `[F:pool-mutants]`: removing a boundary moves the break to the next outer site.** X-R, X-L and II-L drawn telomere-left: wild type against each mutant, with telomere-addition junctions as ticks and coverage of eliminated DNA as a track. Show X-R.1 → X-R.2 (106.9 kb) and X-L.1 → X-L.2 (5.1 kb; placed by coverage, `figure_inputs/handover/fig2c_xl_copy_resolution.md`; X-L.3 is its duplicate), and II-L, where no outer site exists and the end stays in the soma.
  - Data: `docs/bio/cbs_mutant_cryptic_site_audit.md` (Table S5 values); per-library tables in `figure_inputs/cbs_instability/` (staged from Farm22) if tracks are needed.
- **D `[F:pool-substitutions]`: CBMs are a narrow target.** Histogram of the minimum number of substitutions needed to reach the weakest-site score, for retained and GRS windows separately; the 25 sites at 0; the bar at 24.21 (weakest allele that still breaks) as a second, lighter series.
  - Data: `min_substitutions/thresholds.tsv`; `pwm_bar/tables/kmin_by_bar.tsv`.

## Figure 3 (§3). Break-site sequences are conserved across isolates

**Claim:** no read-supported substitution disables any of the 25 CBMs in the 20 assemblies; a CBM rearranged beyond the cut still breaks.

- **A `[F:ends-heatmap]`: germline state of the 25 break sites (¶1).** Rows: the 25 sites grouped by end, outer to inner. Columns: CEW1 and the 20 assemblies in tree order. Cell states: CEW1 allele; variant CBM (≥ 24.21, the detection threshold); deleted; both deleted and intact (CEZ-047 V-L.1, split cell); unresolved; unscored (blank). A bold outline marks the site that is the retention boundary in each isolate. The unresolved one-read allele (CEZ-119 X-R.1, 21.83, one R9.4.1 read) gets a footnote mark; the two variants that equal another site (I-L.1 = V-R.1; II-R.2 = IV-L.2) get a second mark. No read counts.
  - Data: `cbm_isolate_sites/site_x_isolate.tsv`, `isolate_alleles.tsv`, `site_events.tsv`; boundary from `site_usage_matrix/somatic_end/somatic_end_calls.tsv`.
- **B `[F:ivl-clade]`: a rearranged CBM that still breaks (¶2).** (i) The CEW1 IV-L.1 33-mer aligned with the clade allele, motif positions 1 and 3 highlighted, scores 24.21 vs CEW1. (ii) The DF5110 IV-L contig as coloured blocks by origin, telomere-left: IV:38.5–39.8 kb | IV:233 kb | IV-L.1 fragment with its 86-bp deletion | V:1.29 Mb | IV:56.9 kb onward. (iii) The telomere glyph at the healed position (IV:39,788).
- **C `[F:ivl-clade]`: the rearranged allele is one clade (¶2).** The Figure 1A tree with the five clade isolates (DF5110, JU1094, JU177, JU178, JU2551) marked; its own panel, not an inset of B.
  - Data: `site_usage_matrix/somatic_end/ivl_round5/{df5110_structure_blocks.tsv,telo_df5110_counts.tsv}`; allele score from `cbm_isolate_sites/isolate_alleles.tsv`; tree `site_history/analysis9/core.nwk`.

## Figure 4 (§4). Retention boundaries move when their CBM is deleted or a copy arrives from another end

**Claim:** a boundary moves by two routes: its CBM is deleted and the next outer site takes over, as in the mutants; or a copy of another end's CBM arrives and becomes the boundary while the source stays in place, with the same signature at I-L and III-L.

- **A `[F:short-DF5123-vs-mutant]`: a deletion moves the boundary, as in the mutants (¶1, ¶2).** ¶2 (what the moved boundary keeps) is the gene and repeat track of this panel rather than a panel of its own, because it is the same locus. The other three deletions of ¶1 (V-L.1, IV-L.3, V-L.3) are cells of Figure 3A, not drawn here; CEZ-047 V-L.1, which carries both the deleted and the intact allele, gets a split cell there. Two aligned lanes, telomere-left.
  - IV-L in CEW1 and DF5123, IV:24–58 kb. Tracks: CBMs IV-L.3, IV-L.2, IV-L.1; genes IVG4 and IVG6 (OG0001161) as arrows; the Helitron/RTE nest IV:40,109–56,866 as a repeat block; the DF5123 deletion (IV:34,872–42,666, from `cbm_isolate_sites/site_events.tsv`) as a bracket; eliminated DNA shaded for each isolate; the somatic end of each isolate as a telomere glyph (CEW1 at IV-L.1, DF5123 at IV-L.2). Mark the stretch that DF5123 keeps and CEW1 eliminates, with the IVG6 fragment in it, and label its accounting: 2,151 bp of DF5123 = CEW1 IV:33,044–34,871 (1,828 bp) + 395 bp DF5123-only insertions − 72 bp CEW1-only (draft §4).
  - No mutant lane: the X-R.1 mutant is drawn once, in Figure 2C; the legend points there.
  - Data: `cbm_isolate_sites/REPORT.md` §3 (a section of that report, not of the draft) and `site_events.tsv` (deletion); `site_usage_matrix/somatic_end/non_canonical_somatic_ends.tsv` (DF5123 at IV-L.2); `results/UNFROZEN/popgen/gbe_grs_review/nxOscTipu1.polished.gff3.gz` (genes, nxOscTipu1.1); `ivl_te_nest/nest_annotation.tsv` (repeats); `results/UNFROZEN/popgen/t10_segment_genes/segment_genes.tsv` (IVG6 fragment).
- **B `[F:reloc-IL]`: a FAM10 copy becomes the I-L boundary (¶3, with C).** B and C serve one paragraph: the same signature at two ends, drawn in the same visual grammar so the reader sees the match. CEW1 I-L against the carrier arrangements, telomere-left, blocks coloured by end of origin; the three junction positions; I-L.1 present in non-carriers; somatic end on the FAM10 copy; the FAM10 sources drawn in place in a carrier, to show a copy, not a move. Tree strip marking carriers by arrangement.
  - Data: `relocation_tests/il_fam10/REPORT.md` and its tables; `site_history/site_history.tsv`; `site_usage_matrix/somatic_end/somatic_end_calls.tsv`.
- **C `[F:reloc-IIIL]`: copies at III-L.** Compare CEW1 with CEZ-107 and DF5062, each paired with its own intact source evidence. Distinguish the DF5111 block from a confirmed motif and the JU1094 telomere junction from a proven developmental break. The short-read strip gives arrangement probe calls, not break-site genotypes. DF5110 V-L is supporting material, not a main-panel lane.
  - Data: `relocation_tests/iiil/REPORT.md` and its tables; `relocation_tests/iiil_shortreads/`; DF5110 V-L from `site_usage_matrix/somatic_end/ivl_round5/{df5110_structure_blocks.tsv,df5110_ont_healed_junctions.tsv}`.

## Figure 5 (§5). Copied break sites ride on sequence shared among chromosome ends

**Claim:** copies travel on a ≤310-bp CBM-bearing repeat (FAM10) or a 5.1-kb unit (FAM03), keep their orientation to the telomere, and change the somatic end only when they arrive inward of the boundary; tandem duplications add outer sites within an end.

- **A `[F:carrier-copies]`: what the copies ride on (¶1).** (i) The ≤310-bp CBM-bearing repeat: positions of its 53 placed copies at the 12 ends across the 21 assemblies, all pointing outward (arrows). (ii) The 5.1-kb FAM03 unit: copies at the tips of other ends in five isolates. (iii) Orientation of shared end blocks relative to the telomere (1,652 of 1,736 conserved) as a simple bar. (iv) A copy outward of the boundary changes nothing: CEZ-274 IV-L with the FAM10 copy 2.96 kb outward of IV-L.1 and the somatic end at IV-L.1.
  - Data: `part_b_df_fix_rebuild/cassettes_summary.tsv`; `site_relations/fam03/{flank_blast_calls.tsv,earlgrey_native_overlap.tsv}`; `site_usage_matrix/somatic_end/fam10_blocks_by_end.tsv`; `t9_t4_sfe_blocks/t4_altsite_groups.tsv`.
- **B `[F:VL-dup]`: copies within an end (¶2).** The V-L 4.8-kb tandem duplication (V-L.4 + V-L.3 | V-L.2 + V-L.1; V-L.4 and V-L.2 at the same offset, see `figure_inputs/handover/fig5b_tandem_units.tsv`) and the X-L 21.6-kb duplication (X-L.3 | X-L.2), with percent identity; link X-L.2/X-L.3 to Figure 2C.
  - Data: `site_relations/{selfdup.tsv,unit_hits.tsv,synteny_onset.tsv}`.

## Figure 6 (§6). Polymorphic transposable elements near chromosome ends do not carry break sites

**Claim:** TEs that differ among isolates carry no CBM, at the genome scale and at IV-L.1; site changes on the isolate tree are deletions and copies. No rate comparison (that lives in Table S12).

- **A `[F:tempo-TE]`: TEs carry no CBM (¶1).** (i) Best 33-mer score in each of the 17,337 polymorphic TE-associated indel instances (instances at the 173 near-end loci highlighted) against the 25 sites, with the 28.06 and 24.21 lines. (ii) IV-L.1 in CEW1 and the nine other readable isolates, telomere-left: the 16.8-kb Helitron with its nested RTE present (CEW1), absent (eight) or partial (DF5111), and the somatic end at IV-L.1 in all ten.
  - Data: `frame_1p2/te_svs_1p2.tsv`; `site_history/analysis9d/te_loci_1p2.tsv`; `ivl_te_nest/nest_annotation.tsv` and its isolate table.
- **B `[F:tempo-tree]`: site changes on the tree (¶2).** Figure 1A tree with events on branches: the four site deletions (IV-L.1 forced loss in DF5123; IV-L.3, V-L.1, V-L.3 single changes of unresolved direction), the derived-end events (copies/relocations at I-L, III-L, V-L; the IV-L.1 clade allele; unresolved ends), the two recurrent junctions (I:32,199; III:16,943). Label them state changes; mark the CEZ carriers that share the I:32,199 flank haplotype so two changes visibly share one haplotype.
  - Data: `site_history/analysis9/{core.nwk,motif_tree_summary.tsv,motif_tree_edges.tsv}`; `site_history/derived_events/{derived_events_by_arrangement.tsv,derived_events_states_by_isolate.tsv}`.

## Change orders for the next render

Assign one figure per worker. For all six, the baseline is `results/UNFROZEN/popgen/gbe_figures_v2/<stem>.png`; edit the matching `scripts/popgen/gbe_figures/<stem>.py` (`fig5_copied_sites`, `fig6_tes_and_tree` for 5–6). The legacy main-figure images in the main checkout's `results/UNFROZEN/popgen/gbe_figures/` are superseded. Use the current tables above, not values digitised from old plots. Figure 6 owns the TE score plot; Figure 5 must not regenerate it. No new analyses. If the source cannot support a mark, report the specific discrepancy rather than inventing a value or silently changing the manuscript.

**Worker boundary: Gemini renders; the analysis owner resolves evidence.** The checks below are acceptance conditions, not requests to call alleles, reconcile assays, infer donors, reconstruct tree events or join biological records by proximity. Draw from supplied calls, counts, coordinates and tree assignments. If an input below has not been supplied, use the stated display option or flag that panel; continue with the rest.

| Panel | Handed over (`figure_inputs/handover/`) | Decision for the render |
|---|---|---|
| 2C | `fig2c_mutant_depth.tsv` | The v2 "0.98×" is pdeDf61 at MAPQ ≥ 0. Print the MAPQ ≥ 20 ratios that Table S5 and §2 use: X-R pdeDf6 0.76×, pdeDp22 0.78×, wild type 0.06×; II-L pdeDf61 0.93×, wild type 0.08×. X-L uses the unique 400 bp X:51,400–51,800 (rows `X-L unique`): wild type 0.08×, pdeDf106 1.11×; the whole interval is MAPQ-0 repeat (0.33× at MAPQ ≥ 0, 0.045× at MAPQ ≥ 20). |
| 3A | `fig3a_cell_states.tsv` (525 cells) | Draw states from this table. DF5110 × IV-L.1 is a variant ≥ 24.21 (the rearranged allele, linked to B). The v2 "CEW1 allele" came from pooled Illumina bases at the rearrangement's second junction; see the read trace in the `.md`. CEZ-047 V-L.1 is `both`. CEZ-119 × X-R.1 (one-read allele) is unresolved. The §3 totals are 211 / 21 / 9 / 25 / 234, and all 21 variants are ≥ 24.21. |
| 4B/4C | `fig4bc_new_end_and_source.tsv`, `fig4bc_strip_calls.tsv` | 4B names **CEZ-156**: its new I-L end, junction and an intact FAM10 copy are all in one germline assembly. CEZ-047's new end exists only in a clip contig. Use family level, not donor. For 4C, CEZ-107 intact V-L.4 and DF5062 intact X-L.2/X-L.3 rest on spanning reads with no assembled coordinate: draw "intact (spanning reads)" without a position. DF5111 has no source evidence. Build the strips from `fig4bc_strip_calls.tsv`: 43 isolates plus JU75 as outgroup. The v2 III-L "none" column does not match the probe calls (A: CEZ-107, JU495; B: DF5062; C: DF5111). |
| 5A | `fig5a_fam10_copies.tsv` (58 copies, 53 placed outward, 12 ends), `fig5a_fam03_units.tsv` | Draw individual copy marks. The FAM03 unit is 5.1 kb, not 9 kb, and lies within 7 kb of the tips. |
| 5B | `fig5b_tandem_units.tsv` | The V-L units are V:21,162–26,002 (V-L.4, V-L.3) and V:26,053–30,904 (V-L.2, V-L.1). V-L.4 corresponds to V-L.2 and V-L.3 to V-L.1. X-L units hold X-L.3 and X-L.2 at matching offsets; X-L.1 is outside. |
| 6A | `fig6a_te_instances.tsv` (17,337 instances, 3,244 loci, 173 near-end), `fig6a_ivl_nest_states.tsv` | Highlight instances with `near_end` = yes; label 173 as distinct loci. Max 5.92 is CEZ-083_DEL_1068. Nest lanes: CEW1; the eight absent isolates as one grouped lane; DF5111 partial (≈8.9 kb). All ten end at IV-L.1. Draw in CEW1-patched (nest IV:40,115–56,882). |
| 6B | `fig6b_tree_marks.tsv` | There are 4 site-presence changes and 24 derived-end changes; the two sets share two tips, so do not sum them. 23 placements are unique. I-L FAM10 arr.1 {DF5111, DF5123} is ambiguous: one gain plus a reversal, or two gains. Give it an undirected bracket. Polarity is assumed except for the forced DF5123 IV-L.1 loss. The CEZ I:32,199 shared-haplotype carriers are on Inner28 {CEZ-047, -156, -263} and Inner33 {CEZ-138, -144}. |

Return the render, its matching caption and alt text, and the result of the **Pass** check for that figure. Inspect the exported figure at manuscript width: labels, keys and marks must be legible without zooming. Keep interpretive limitations in Discussion; define ambiguous marks locally. A number needed to distinguish two quantities belongs next to those marks, not in a second recital of the Results.

### Figure 1 — `fig1_panel`

- **A/C:** Keep the tree and both matrices. Remove the uniform SR dots; state Illumina coverage once. Align each ingroup tip horizontally with its C row; give JU75 an outgroup row with no C cells. Keep B compact in the same tip order.
- **B:** Keep the length scale and read-support circles. Label hatching “<250 bp recovered”; add one compact summary, “178/252 recovered; 175/178 supported by a spanning long read”, after checking the B table.
- **C:** Group the teal and gold keys under “At the CEW1 retention boundary (480)”: 475 reference arrangements and five rearranged alleles. Keep “At another position (2)” and “Unplaced (34)” separate. Replace the multicoloured stacked bars and unexplained numbers with one strip labelled “Unplaced ends per arm”; use the space for row alignment and the C key.
- **Pass:** CEZ-138 is included; JU75 is not counted among the 516 ends. The four disjoint counts sum to 516; a reader can follow the five gold IV-L cells back to their clade and cannot mistake them for moved boundaries.

### Figure 2 — `fig2_breakage_confined`

- **A:** Keep observed opposite-strand pairs versus strand-shift null (25 versus mean 0.15). Move the named per-locus enrichment plot and its key to supplementary artwork; use the released space for B/C.
- **B:** Replace the grey count rectangle and arbitrary-height ticks with the real retained/GRS non-site histogram: `min_substitutions/score_histogram.tsv`, one count per best-strand window start in each 1-bit bin, log count axis, full score range (about −160 to 55 bits). Keep the 25 sites on a separate strip; stack identical scores vertically without changing x. Distinguish the 12 sites fitted (circles) and the 13 scored after fitting (diamonds) in **B's own key**. State the gap once (12.98 to 28.06); label the lines “weakest CEW1 site” and “detection threshold” (24.21). Put the logo on a separate base-position axis, clear of the score lines. Omit the control-fit narrative and repeated count labels.
- **C:** For X-R, move the mutant's shaded/open transition to X-R.2; the DNA between X-R.2 and disrupted X-R.1 is now retained. For X-L draw the mutant end at X-L.2 (coverage resolves the copy; see `fig2c_xl_copy_resolution.md`). For II-L keep the fully retained mutant end. Use the depth labels in the 2C handover row. Separate site labels from the deletion and scale annotations.
- **D:** Give 0, 1 and 2 explicit ticks. Mark zero **non-site** windows one substitution away at either threshold. Keep the two distinct thresholds and their rare two-substitution counts, without covering bars.
- **Pass:** All 25 site marks, including six equal-scoring FAM03 copies, are countable. Most of the non-site histogram is visible below zero; thresholds do not cross the logo. The new retained interval is visible from shading alone; unresolved X-L copies are not drawn as individually proven cuts.

### Figure 3 — `fig3_site_conservation`

- **A:** Draw cell states from `figure_inputs/handover/fig3a_cell_states.tsv`. DF5110 × IV-L.1 is the rearranged variant (24.21); link it to B. Keep the CEZ-047 split cell and variant footnotes. Thin the borders; “Fill = germline call; outline = somatic retention boundary.” Replace the 14-colour lookup key with family IDs alongside rows, retaining family colours.
- **B:** On the alignment distinguish “Somatic healing, IV:39,788” from “Retained sequence changes, IV:39,803”; mark their 15-bp separation. Cite the support at the healing mark (46 of 58 healed DF5110 long reads at that position; `ivl_round5/df5110_ont_healed_junctions.tsv`). Number highlighted bases consistently with the displayed strand, or omit their numbers. Keep both scores and the telomere-left contig; mute its borders and separate the shading key from the diagram.
- **C:** Add the missing panel letter. Replace the filename and full-tree highlight rectangle with a labelled subtree in Figure 1 tip order and a bracket at the shared node. Distinguish DF5110 (assembled allele) from its four relatives (short-read junction support); no bold box through the labels.
- **Pass:** A and B cannot be read as incompatible full-motif calls. Rearrangement and somatic healing are visibly different junctions, and C identifies all five isolates without implying five assembled alleles.

### Figure 4 — `fig4_boundary_movement`

- **A:** Delete the repeated X-R mutant diagram; refer to Figure 2C. On the aligned IV-L rows distinguish the **6.7-kb boundary shift** from the **2.15 kb newly retained in DF5123**, including the IVG6 fragment. Keep the 7,795-bp deletion hatched so deleted sequence cannot be counted as retained.
- **B:** Replace the composite “V-L / IV-L intact” source lane with CEZ-156's new I-L end beside CEZ-156's intact FAM10 copy (`fig4bc_new_end_and_source.tsv`). Do not claim it is the unique donor. Keep other carrier arrangements compact. Key the tree-strip states, separating outgroup from panel; if too small at print size, replace the strip with the eight long-read carriers plus two probe-supported carriers.
- **C:** Pair CEZ-107 III-L with its intact V-L.4, and DF5062 III-L with its intact X-L.2/X-L.3. Change “JU1094 truncation / no CBM” to “Telomere junction at III:16,944”; retain its guide to the edge of the CEZ-107 block. Change DF5111's solid motif mark to an open mark labelled “FAM03-type block”. Move the DF5110 V-L lane to supplementary artwork. In any retained probe key, “none” means no match to the tested arrangements, not absence of a CBM.
- **Pass:** Put the key next to the first chromosome pair: origin colours in a separate band or outline, shading/hatching for DNA fate, and a consistent glyph for the somatic telomere. A reader can point to the newly retained interval in A and to the new end **and** intact source in the same isolate in B and C.

### Figure 5 — `fig5_copied_sites`

- **A, between ends:** Replace the old compartment bars (which mix placement, orientation and compartment) with outward-pointing FAM10 marks grouped by chromosome end. Show 53 placed of 58 copies across 21 assemblies, covering all 12 end identities; five unplaced copies have no orientation assignment. Use per-copy placements behind the summary for individual marks; if only grouped counts are available, use counts rather than inventing coordinates. Draw the **≤310-bp repeat within a longer shared block**, not a ≤310-bp repeat stretched to the ≥1-kb block length. For FAM03 replace the old percentage bars with a labelled 5.1-kb unit and its occurrence at other end tips in five isolates. Do not equate an aligned fragment length in the legacy labels with the length of the unit.
- **A, consequence:** Keep the 1,652/1,736 shared-block orientation count separate from the 53/53 oriented FAM10 repeats. Add CEZ-274 IV-L: new FAM10 copy 2.96 kb **outward** of IV-L.1, telomere glyph still at IV-L.1 (`site_usage_matrix/somatic_end/CEZ-274_IV-L_evidence.tsv`). Contrast with Figure 4B by using the same glyphs; no read-count or usage bar.
- **B, within ends:** Keep the two tandem diagrams but rebuild the site ticks from coordinates. The legacy V-L lane groups .4 with .3 and .2 with .1; that grouping is correct: the duplicate units contain **.4 + .3 | .2 + .1**, and .4 corresponds to .2, .3 to .1 (`fig5b_tandem_units.tsv`). Show corresponding sites across units with matching family marks; match each X-L.3/X-L.2 tick to its own duplicate unit, with X-L.1 outside the pair. Keep unit lengths and identities; link X-L to Figure 2C. Remove legacy D (TE histogram) entirely; its evidence belongs to Figure 6A.
- **Pass:** It is possible to identify the short repeat, the larger block and the 5.1-kb unit without comparing unrelated scales. The CEZ-274 copy is not marked as the boundary. Verify V-L unit membership against the source intervals **before** drawing; flag a disagreement rather than swapping site labels for appearance.

### Figure 6 — `fig6_tes_and_tree`

- **A, TE cargo first:** Move the legacy 5D histogram here and regenerate it from the corrected scores: best 33-mer per polymorphic TE-associated indel **instance**, with the 25 CEW1 site scores on a separate strip on the same axis. Mark the TE maximum (5.92), the detection threshold (24.21) and the weakest CEW1 site (28.06), using Figure 2B's threshold encodings. Highlight instances belonging to near-end loci by a documented instance-to-locus mapping, not by treating the 173 loci as 173 rows. If no mapping is available, show the genome-wide histogram and label the locus count separately; report the missing mapping. No CBM-bearing TE insertion is required to explain the observed copies.
- **A, locus example:** Align CEW1, the eight isolates lacking the IV-L Helitron/RTE nest (one grouped lane) and DF5111 (partial). Draw the same IV-L.1 somatic-end glyph in all three lanes; show the changing TE on the retained side. This compares TE presence with boundary position, not rates.
- **B, tree second:** Retain the Figure 1 topology and isolate order, not the legacy four-column callability audit. Distinguish the four site-presence reconstructions (only DF5123 IV-L.1 is a forced loss) from the derived-end reconstruction. Label the latter **minimum state changes on this tree**; 13 copy/relocation, one rearranged allele, two losses and eight unresolved sum to 24, not 24 independent origins. Do not add the four site reconstructions to 24. Use undirected marks for unpolarised changes; if equally parsimonious branches exist, do not pick one as fact. Connect the CEZ I:32,199 carriers by their shared flank haplotype without altering the genome tree.
- **Remove:** Both legacy turnover/ratio plots, confidence intervals and denominator-sensitivity cases belong in Table S12, not this figure.
- **Pass:** The histogram counts 17,337 instances; 173 is explicitly a count of distinct near-end loci. The IV-L example shows different TE states with one unchanged boundary. No plot or caption claims that CBMs turn over more slowly than TEs or that the genome tree counts independent copying events.

## GBE compliance render (all eight figures; do this first)

GBE: "labels should never [be] smaller than 6 pt at final magnification", sans-serif fonts, at least 300 dpi, final width at most 180 mm (double column) and height at most 230 mm. Every current script except `figS1_isolate_alleles` sets text below 6 pt. This render changes type size and layout only: no data, marks, encodings, wording or panel content change, and the change orders above stay satisfied.

- **Enforce it in code, once.** In `scripts/popgen/gbe_figures/style.py`, make `save_figure` fail before writing if any visible `Text` artist in the figure (titles, tick labels, legends, annotations, panel letters) is below 6.0 pt, or if the saved width exceeds `DOUBLE_COL_IN` or the height `MAX_HEIGHT_IN`. With `bbox_inches="tight"` the saved size can exceed `figsize`: measure the tight bbox, not `figsize`. Extend `tests/test_gbe_figures_style.py` with one test that a 5.9-pt label is rejected and a 6.0-pt label passes.
- **Raise every label to ≥ 6 pt** in each script. Current sizes below 6 pt:

| Script | Sizes below 6 pt |
|---|---|
| `fig1_panel` | 5.0–5.9 |
| `fig2_breakage_confined` | 4.6–5.9 |
| `fig3_site_conservation` | 5.2–5.8 |
| `fig4_boundary_movement` | 4.0–5.6 |
| `fig5_copied_sites` | 4.3–5.8 |
| `fig6_tes_and_tree` | 4.4–5.6 |
| `figS2_xl_swap` | 5.5–5.8 |

- **Make room instead of shrinking text:** abbreviate in-figure labels that the legend already explains, move repeated labels into a shared key, widen panels within 180 mm, or increase height within 230 mm. Do not drop labels that carry site names or isolate names. Keep one font size per role across figures (tick labels, axis labels, annotations, panel letters).
- **S2, one encoding fix:** in the CEZ-156 and CEZ-263 rows, the short block just distal of X:51,581 is drawn as FAM03 tandem unit. Supplementary Table S8, S8d says these assemblies leave CEW1 about 250 bp distal of X-L.1; draw that block in the "Unaligned" colour unless `xl2_tip/hits_cew1.tsv` shows an alignment of at least 500 bp at ≥ 90% identity to the CEW1 FAM03 tandem unit itself (distal of X:51,581, toward the X-L tip); report the alignment you used either way.
- **Pass:** every script runs through the new `save_figure` check; the style test passes; each PNG inspected at 100% at 180 mm width shows no overlapping text and no clipped labels. Return the eight renders and, per figure, any label you abbreviated or moved.

## Supplementary figures

Two supplementary figures, numbered in the order the text cites them. The scripts were ported from `feat/issue-98-gbe-figures` and render to `results/UNFROZEN/popgen/gbe_figures_v2/`; `build_pdf.py` reads `<stem>.png` and `<stem>.legend.md` from there. The first legend line is `# Title` (no figure number; the build adds "Figure S*n*."). Legends follow the main-figure conventions: plain text, no backticked identifiers or file names, "position-weight matrix" in full at first use, bits for scores. The former S2 (site-state matrix; duplicates Figure 3A) and S4 (ciliate schematic; the comparison is made in the Discussion) are dropped. **Status:** the change orders below are applied in the current renders; keep them as the acceptance checks for any re-render.

### Figure S1 — `figS1_isolate_alleles` (cited in §2 as Figure S1A and S1B)

- **Title:** "Break-site alleles in the isolates and in a published junction catalogue score apart from other loci". Do not name "Dockendorff Table S6" in the title; cite Dockendorff et al. (2022) in the legend.
- **A, isolate alleles:** one score axis matching Figure 2B. Marks: the 25 CEW1 sites (28.06–50.23); site alleles read from Illumina spanning pairs in the 20 CEZ/DF isolates (lowest 26.79, the DF5062 FAM10 16G>A allele); the lower allele read from an assembly and long reads, labelled DF5110 IV-L.1, rearranged, 24.21; the one-read CEZ-119 X-R.1 allele (21.83) as an open mark labelled unresolved; the best locus that is not a copy of a site in each isolate (maximum 20.36, CEZ-083 and CEZ-107). Lines: detection threshold 24.21 and weakest CEW1 site 28.06, with Figure 2B's encodings. Sources: `cbm_isolate_sites/isolate_alleles.tsv`, `cbm_isolate_sites/REPORT.md` §5–6, `site_usage_matrix/somatic_end/ivl_round5/df5110_33mer_allele.tsv`.
- **A, remove:** the five assembly-only alleles refuted by Illumina reads (not alleles under the calling rule; Table S6) and the shaded "empty 20.36–28.06 gap" (the unresolved CEZ-119 X-R.1 allele lies in it).
- **B, published catalogue:** the 399 candidate positions catalogued from telomere-junction reads (Dockendorff et al. 2022, their Table S6), rescored on CEW1-patched, in three groups: 25 at a break site, 24 within 500 bp of one, 350 elsewhere (maximum −1.50). Source: `s6_reanalysis/class_summary.tsv`. Drop the per-isolate spanall/germall/healed sets (164, 4,412, 4,056, 200); the text does not use them.
- **Legend, remove:** "Note: raw 25-site END-seq strand profiles…"; "read-supported" in the title.
- **Pass:** every number in the legend appears in the §2 sentences that cite S1A and S1B; 24.21 is called the detection threshold.

### Figure S2 — `figS2_xl_swap` (formerly S3; cited in Table S8, S8d)

- **A, X-L tips:** keep the seven isolates without a FAM03 unit past the X-L.2 flank (CEZ-083, CEZ-119, CEZ-156, CEZ-263, CEZ-274, DF5062, DF5103) against CEW1. Germline assemblies CEZ-156, CEZ-263 and DF5103 leave CEW1 about 250 bp distal of X-L.1 (X:51,581) into V-L sequence (87–90% identity) or the block CEW1 has distal of IV-L.3, V-R.2 and I-R.1 (90–92%; not "91%"). Somatic assemblies CEZ-274, CEZ-083 and DF5062: draw the one uncut read per isolate, not the assembled tail past the telomere; CEZ-119 has no uncut read. Contig extents 5.6–17 kb towards the tip. Sources: `site_relations/fam03/xl2_tip/{tips,hits_cew1,hits_self}.tsv`, `site_relations/fam03/xl_joint/{summary,reads}.tsv`.
- **B, somatic joints:** keep the read classes (298 reads ending in telomere; 7 crossing into the assembled tail; 1 folded V read in CEZ-119). Legend states that the assembled sequence past the telomere is not used; do not call it a "confirmed fold-back artefact" (S8d does not claim it).
- **Direction:** do not write "swap" or "replacement" in the legend: which arrangement is ancestral cannot be told (S8d). "Carry GRS from other ends" is the claim.
- **Pass:** isolate lists, identities and read counts match Table S8, S8d.

## Open items for the figure author

- Every older PDF under `results/UNFROZEN/popgen/gbe_grs_review/figure_*.pdf` predates CEW1-patched and the site IDs; none is reusable as is.

## Reviewer feedback on the v2 artwork

**Recommendation: major revision before submission.** I compared the four rendered figures and their accompanying legends with Results §§1–4 and the embedded manuscript captions. Figures 5–6 are cited in §§5–6 but have no artwork in `gbe_figures_v2`; their outlines are not reviewed renders. The panel change orders above address much of the artwork. The following points concern what a reader can conclude from it.

1. **Figure 1 — distinguish placement from discovery.** A reader comparing 1C with 4B could reasonably ask how there can be only two ends “at another position” when several isolates carry a copied I-L boundary. Add one sentence to the caption: C reports placement by the panel-wide short-read assay; native assemblies and arrangement-specific probes resolve additional ends in Figure 4. White is not evidence against relocation. Group the five gold IV-L cells with the 475 teal calls when reporting position: what differs in gold is the allele, not the boundary. Correct the standalone legend's “substitutions per site” to the manuscript's “mismatches per ascertained core SNP”; the scale bar is not genome-wide divergence.

2. **Figure 2 — separate detection, prediction and consequence.** In A, only V-L.3 has an asterisk, although §2 also qualifies X-L.2 and X-L.3. Wherever the locus plot appears, mark all three as sharing reads; 25 paired loci are not 25 independently resolved cuts. In B the shaded rectangle shows an upper bound, not the score distribution promised by the caption. Use the specified histogram and identify fitted versus held-out sites locally; the 13 held-out sites are not 13 independent families. In C the X-R mutant telomere moves left but the eliminated shading still extends to the old boundary. Correct that transition before polishing labels: as drawn it contradicts the experiment. In D, scope the conclusion to substitutions in surveyed CEW1 windows, not a measured rate of motif birth.

3. **Figure 3 — make callability part of the conservation claim.** Exclude the CEW1 reference column from the comparison denominator. Of 500 nonreference cells, 234 were unscored; even “CEW1 allele” includes reads informative only up to the cut. Define that fill as *reference across the bases read*, not a verified identical 33-mer. Keep the one-read CEZ-119 allele distinct from a demonstrated loss of function. The DF5110 × IV-L.1 reference-coloured cell contradicts B's 24.21-bit allele. Use the adjudicated cell, and flag §2 for the authors: “every site allele … at least 26.79” does not describe the §3 call set without a qualification. In the caption call IV:39,803 the **rearrangement junction**, not “the cut”; IV:39,788 is the predominant healing position. That distinction is the point of B.

4. **Figure 4 — show the evidence for a copy rather than a move.** Keep the deletion example visually distinct from copy arrival: in A identify what is newly retained in DF5123, not just the distance between CEW1 sites. In B/C, the decisive comparison is a new healed end *and an intact family member in the same isolate*. Use the named pairs in the handover; a composite source row cannot establish this and sequence identity cannot identify a unique donor. The standalone legend calls JU1094 a “CBM-less truncation,” and its alt text implies sources remain in place for all examples. Neither follows from the JU1094 telomere junction or the unresolved DF5111 motif. Reserve confirmed-copy language for the supported pairs; identify probe negatives as “no tested junction detected.” Mark B/C as schematic where widths or coordinate guides do not represent physical distances.

**Caption check for the next export:** Read the exported legend, alt text and manuscript caption against the same artwork. At present the Figure 3 tree is called C only in the manuscript, while the Figure 4 standalone legend describes an X-R lane the manuscript assigns to 2C. Resolve those discrepancies with the rerender, not with two different descriptions of the same figure.
