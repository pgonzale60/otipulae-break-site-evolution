# popgen

## Purpose
Calculates nucleotide diversity (pi), Watterson's theta, Tajima's D, interspecific divergence (dxy) and indel polymorphism rate for loci grouped into CBM compartments.

## Inputs
| Path | Produced by | Notes |
|---|---|---|
| `--vcf` (variant calls) | unknown | Read by `parse_vcf_records`. |
| `--bed` (genomic compartments) | unknown | Columns: chrom, start, end, name, compartment, [strand]. |
| `--outgroup-samples`, `--focal-samples` | command line | Comma-separated sample names. Focal samples default to all non-outgroup samples. |
| `registry/samplesheets/otipulae_popgen_panel.csv` | registry | The validated panel the source document refers to. The script does not read this file: its use in the pipeline is unknown. |
| PRJNA974388 (public, NCBI/ENA) | public archive | Natural isolates of *O. tipulae* from the source document, plus the outgroup *Oscheius sp. 3 JU75* (SRR24686391, SRR24686414). The outgroup is named as the sister taxon for dxy. |
| PRJNA882448 (public, NCBI/ENA) | public archive | Natural wild isolates of *O. tipulae* plus the laboratory reference strain CEW1. |

The `--empirical-run` option does not read these inputs. It runs `run_empirical_otipulae_pipeline`, which uses a locus list hard-coded in the script.

## Outputs
| File | One row is | Key columns |
|---|---|---|
| `--out-tsv` (default `results/W2/popgen/tables/cbm_selection_vs_drift_metrics.tsv`) | one locus | unknown (the header list is written by the script; not checked here) |

The script also aggregates the per-locus results by compartment.

## Method
Per locus, nucleotide diversity, Watterson's theta and Tajima's D are estimated from allele frequencies in the focal samples, and interspecific divergence is measured against the outgroup sample.

- Loci are grouped into compartments: primary boundary motifs that define somatic telomere healing junctions, eliminated backup motifs inside germline-restricted sequence, and two neutral or control classes (synonymous coding sites and retained non-coding regions).

Parameters and thresholds are defined in the code.

## How to run
No documented run command: unknown. Options (from the script's argparse): `--vcf`, `--bed`, `--outgroup-samples`, `--focal-samples`, `--out-tsv`, `--empirical-run`. To list them: `python3 scripts/popgen/calculate_cbm_popgen_statistics.py --help`

Tests: `tests/test_popgen_statistics.py` (unit and integration tests for the functions above).

## Status
stub — README created from existing documentation and script headers; not reviewed by the owner.

## Known limitations
- Diversity is estimated from short reads mapped to a reference; at subtelomeres this is confounded by sequence reshuffling. The owner regards the results as unverified.
- `--empirical-run` uses a locus list hard-coded in `run_empirical_otipulae_pipeline`, not a roster or BED file.

## History
Method text distilled from docs/minipapers/MP5_cbm_selective_pressures.md (lines 17–21, 25–32, 36–57, 63), formerly labelled MP5.

---

## INSDC Chromosome-End Diagnosis (`diagnose_insdc_ends.py`)

### Purpose
Diagnoses all 12 chromosome ends across the 20 *Oscheius tipulae* `PRJNA974388` deposited isolate assemblies (15 CEZ + 5 DF; DF pairing `DF5062=GCA_037178855.1`, `DF5103=GCA_037178875.1`, `DF5110=GCA_037178805.1`, `DF5111=GCA_037178765.1`, `DF5123=GCA_037178795.1`; `GCA_037178755.1` is JU75, *Oscheius* sp. 3, and is excluded) plus `CEW1` (`nxOscTipu1.primary`) as a positive control, completely independent of `germline_patched/`. Identifies whether somatic or germline telomere tracts (`TTAGGC`/`GCCTAA`), germline-restricted sequences (GRS), or internal telomere artifacts are already assembled into each FASTA, and locates soma-vs-germline divergence points (`TELO_CLIP` vs `NON_TELO_CLIP` and coverage drops).

### Inputs
| Path | Produced by | Notes |
|---|---|---|
| `registry/taxa/Oscheius_tipulae.json` | `pde_registry.py` | Target assemblies, `PRJNA974388` ONT/Illumina FASTQs (each DF isolate is paired with its own reads; `CEZ-138` is ONT-only in the deployed registry), and `CEW1` control BAM |
| `$TOL/Oscheius_tipulae/assembly/curated/nxOscTipu1.1/nxOscTipu1.1.primary.fa.gz` | curation | `CEW1` reference for synteny assignment |
| `$TOL/Oscheius_tipulae/analysis/nxOscTipu1.1/cbm/nxOscTipu1.1.breaks_sites.bed.gz` | pdefinisher/cbm | `CEW1` canonical break coordinates |

### Outputs
- Farm22 per-assembly: `$TOL/Oscheius_tipulae/analysis/popgen_insdc_end_diagnosis/<RUN_ID>/per_assembly/<assembly_id>.{end_diagnosis.tsv,telomere_tracts.tsv,contigs_audit.tsv,end_profiles.json.gz,end_diagnosis.provenance.tsv}`
- Collected summary: `results/UNFROZEN/popgen/insdc_end_diagnosis/<RUN_ID>/{cohort_end_diagnosis.tsv,isolate_summary.tsv,class_by_end_matrix.tsv,telomere_tracts_summary.tsv,detached_grs_candidates.tsv,insdc_end_diagnosis_matrix.png,prototype_end_profiles_*.png}`

### How to run
```bash
# On Farm22 (after deploying dev to $WF/otipulae-break-site-evolution):
RUN_ID=run_YYYYMMDDTHHMMSSZ bsub -J "otip_insdc_diag[1-21]%12" < "$WF/otipulae-break-site-evolution/scripts/popgen/run_insdc_end_diagnosis.sh"

# Local summary after collecting per_assembly outputs into raw/:
.venv/bin/python scripts/popgen/summarize_insdc_diagnosis.py \
  --raw-dir results/UNFROZEN/popgen/insdc_end_diagnosis/<RUN_ID>/raw \
  --out-dir results/UNFROZEN/popgen/insdc_end_diagnosis/<RUN_ID>
```

### Status
Active diagnostic pipeline (Q2 / `#98`).

---

## Phase 2 Prototype CBM/GRS Reconstruction (`reconstruct_prototype_cbms.py`, `summarize_prototype_cbms.py`)

### Purpose
Reconstructs and verifies germline-restricted sequences (GRS) and 29 bp Chromosome Breakage Motifs (CBMs) across all 12 chromosome ends (`I-L`–`X-R`) for prototype or registered biological *O. tipulae* targets, then aggregates, compares against `CEW1`, and visualizes the verified reconstructions (Q2 / `#98`).

### Components & Inputs
| Path | Role | Notes |
|---|---|---|
| `scripts/popgen/reconstruct_prototype_cbms.py` | Reconstruction pipeline | Target listing (`list-prototype-targets`), synthetic CEW1 trim benchmark (`make-synth-cew1`), deterministic sanitization (`sanitize-assembly`), Stage 4A end reconstruction (`reconstruct-ends`), Stage 4B germline ONT pooling (`extract-germline-ont`), Flye 2.9.5 `--meta` + iterative ONT read-walk GRS extension (`extend-germline-grs`), verification (`verify-ends`), and final grading (`finalize-cbms`) |
| `scripts/popgen/run_prototype_cbms.sh` | Farm22 LSF launcher | Runs per-target Phase 2 v4 prototype reconstruction (within-isolate reconstruction, synteny scaffolding, and verification) for the selected panel |
| `scripts/popgen/scaffold_prototype_ends.py` | Synteny scaffolding | Evaluates detached same-isolate contigs after Stage 4B using the Phase 1 CEW1 PAF and original ONT alignments |
| `scripts/popgen/summarize_prototype_cbms.py` | Summary & visualization | Aggregates `<target_id>.cbm_reconstruction.tsv` and `<target_id>.verified_profiles.json.gz` into master/comparison tables, FASTA, scorecard, and 12-panel per-target plots |
| `configs/motifs/nxOscTipu1.1.sfe_foci_r50.meme` | Staged SFE motif (1.1) | 33 bp foci-anchored MEME motif (`R50_oriented`, #154) used for FIMO scoring of reconstructed break junctions in the runs listed here; its threshold 23.1743 is a 1.1 value. New scoring uses the 1.2 motif below |
| `configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme` | 1.2 CBM motif | 33 bp MEME motif retrained on the 12 canonical sites of `nxOscTipu1.2` (`R25_oriented`; `$SCRATCH/Oscheius_tipulae/popgen_6a/motif/hit_meme_1.2/out/best_motif.meme`, matrix and background copied unchanged); the working model of #98 |

### Scaffold pass

Wild isolates first reconstruct and extend with their own reads. The workflow uses ONT alone when the registry lists no paired Illumina dataset. The scaffold pass then uses CEW1 to place unassigned contigs next to unresolved tips. A join requires consistent same-isolate ONT split-read orientation, component cuts, and a positive read-space gap estimate. CEW1 supplies order and orientation. All assembled bases come from the isolate. The join is projected onto the within-isolate assembly using a unique unchanged inward flank. The pass preserves previously extended ends outside the truncated class and declines competing joins, overlaps, and joins that would remove a clip-supported break in the original assembly. It evaluates single-contig terminal joins. Repeat-dominated or strain-specific paths without a unique CEW1 placement can remain unresolved.

Accepted joins are represented by Ns and the reads are remapped to the scaffold for end verification. A scaffold gap remains unresolved even when the attached contig contains a terminal telomeric repeat. The CBM grade describes the break junction evidence. Profiles show scaffold gaps separately from terminal repeat tracts.

### Outputs
- Per-target (`<input_dir>/per_isolate/<target_id>/`): `<target_id>.cbm_reconstruction.tsv`, `<target_id>.verified_profiles.json.gz`, `<target_id>.germline_assembly_summary.tsv` (Stage 4B Flye/walk extension summary)
- Natural-isolate scaffold pass: candidate evidence/status in `<target_id>.synteny_scaffold.tsv` and layout in `<target_id>.synteny_scaffold.agp`. If a join is accepted, `<target_id>.within_isolate.fa.gz` retains the component assembly used to build the verified scaffold.
- Collected summary (`--out-dir`): `prototype_cbms_master.tsv`, `prototype_cbm_vs_cew1.tsv`, `prototype_cbms_29bp.fa`, `prototype_cbm_scorecard.png`, `verified_end_profiles_<target_id>.png`

### How to run
```bash
# On Farm22 (after deploying dev to $WF/otipulae-break-site-evolution):
RUN_ID=run_YYYYMMDDTHHMMSSZ bsub -J "otip_proto_cbm[1-5]" < "$WF/otipulae-break-site-evolution/scripts/popgen/run_prototype_cbms.sh"

# Full registered panel in Phase 1 order, including the biological CEW1 reference
recipe="$WF/otipulae-break-site-evolution/scripts/popgen/run_prototype_cbms.sh"
targets=$(python3 "$WF/otipulae-break-site-evolution/scripts/popgen/reconstruct_prototype_cbms.py" list-prototype-targets \
  --registry "$WF/otipulae-break-site-evolution/registry/taxa/Oscheius_tipulae.json" --cohort --no-header | wc -l | tr -d ' ')
PANEL=cohort RUN_ID=run_YYYYMMDDTHHMMSSZ bsub -J "otip_cohort_cbm[1-${targets}]%6" < "$recipe"

# Local summary after collecting per_isolate outputs:
.venv/bin/python scripts/popgen/summarize_prototype_cbms.py \
  --input-dir results/UNFROZEN/popgen/prototype_cbms/<RUN_ID> \
  --out-dir results/UNFROZEN/popgen/prototype_cbms/<RUN_ID>/summary
```

### Status
Active Phase 2 reconstruction pipeline (Q2 / `#98`).


## Per-strain small variants and read-backed phasing

`run_strain_variant_phasing.sh` uses the registered biological panel in Phase 1 order. It realigns each strain's ONT reads to that strain's verified reconstruction FASTA. The CEW1 input comes from the registry's existing ONT BAM, which is converted to reads for remapping. Clair3 calls diploid SNVs and small indels with the bundled R9.4.1 Guppy 3/4 HAC model. WhatsHap phases PASS SNVs and indels and records phase sets supported by the reads.

The raw Clair3 VCF retains the caller's filters. The phased VCF contains the PASS records, including calls that remain unphased. Each strain has a separate coordinate system. Phase sets can stop wherever heterozygous variants or spanning reads are sparse, particularly near germline-restricted ends and scaffold gaps. Calls use DNA from mixed worms, so phase sets do not establish individual-worm or chromosome-scale haplotypes.

Each strain publishes both indexed VCFs, WhatsHap statistics and block intervals, and provenance under `$TOL/Oscheius_tipulae/analysis/popgen_strain_variants/<RUN_ID>/per_isolate/`. The VCFs use the exact verified FASTA recorded by provenance.

```bash
# Farm22, with the Clair3 v1.2.0 image staged in the Farm22 container cache
repo="$WF/otipulae-break-site-evolution"
n=$(python3 "$repo/scripts/popgen/diagnose_insdc_ends.py" list-targets \
  --registry "$repo/registry/taxa/Oscheius_tipulae.json" --no-header | wc -l | tr -d ' ')
RUN_ID=run_YYYYMMDDTHHMMSSZ RECON_RUN_ID=run_YYYYMMDDTHHMMSSZ_cohort \
  bsub -J "otip_strain_phase[1-${n}]" -oo 'phase.%J.%I.out' -eo 'phase.%J.%I.err' \
  < "$repo/scripts/popgen/run_strain_variant_phasing.sh"
```

## First-pass strain variant and depth QC

`run_strain_phase_qc.sh` summarizes PASS records on each strain's verified reconstruction. SNV densities use assembled A/C/G/T bases as their denominator and describe detected calls. Estimating diversity requires callable-site masks and orthologous coordinates. Phase-block spans are inclusive intervals between the first and last phased sites. The span N50 weights blocks by their own lengths.

The depth screen uses indexed Phase 1 alignments against the original strain assemblies. It compares internal, sequence-filtered bins on long contigs to the within-strain median, retaining consecutive shifts and reporting ONT and Illumina support where available. Evidence classes can overlap because the two single-platform scans can extend beyond concordant segments. The screen targets broad relative depth shifts. It does not genotype CNVs or test rearrangements, short events or distal sequence. Depth extremes can arise from repeats, divergence and library bias.

Run the LSF array using the Phase 1 indices for the desired strains with `RUN_ID`, `RECON_RUN_ID`, `VARIANT_RUN_ID`, and `DIAG_RUN_ID` set. It writes genome-level, window-level and block tables with a provenance record under the run's `popgen_strain_variant_qc` directory.

## Positional SNV distribution

`summarize_variant_positions.py` uses the wild strains' own verified assemblies and PASS biallelic SNVs. It counts heterozygous and homozygous-alt genotypes separately. Arm deciles use contigs with both ends assigned to the same chromosome, from the physical assembly tip to the midpoint. Fixed tip distances also include singly assigned ends on sufficiently long contigs. These measures use assembled A/C/G/T exposure.

The elimination comparison pairs symmetric windows around each verified Gold or Silver breakpoint. It masks telomeric tracts, gaps and the near-junction buffer, and reports sensitivity to ONT depth and depth balance. Paired windows describe the assembled GRS where retained and eliminated exposures are both available. The coverage filters use alignment-bin depth and provide a proxy for exposure. Variant-only VCFs cannot establish per-base callability or population nucleotide diversity.

### Illumina sensitivity at verified breaks

The positional summary accepts `--coverage-platform illumina` to reapply the symmetric depth gates to the ONT-discovered SNVs using the saved Illumina profiles. The Illumina-only analysis in `run_illumina_break_pairs.sh` instead remaps the primary short-read library to each verified assembly and calls SNVs in the paired break windows. It compares positions where both the GRS and its symmetric retained base have at least five Illumina reads after mapping- and base-quality filtering. Heterozygous genotypes require support for both alleles. The ONT-only strain has no Illumina comparison.

## Whole-genome Cactus alignment of reconstructed strains

`run_cohort_cactus.sh` aligns the complete verified assemblies of the biological panel. The guide pass builds a midpoint-rooted FastTree topology from CEW1 autosomal core windows with unique, near-full-length alignments in all strains. If too few columns survive, it uses a midpoint-rooted neighbor-joining tree from all-pairs Mash distances and records the fallback in guide provenance. The alignment pass uses the same Progressive Cactus container as Q3 and RED soft-masking across all assemblies. Q3's between-species tree and coordinate-specific repeat tracks belong to a different panel.

The guide uses core sequence only. The HAL input retains full contigs and gaps. `contig_aliases.tsv` maps HAL-safe names to the original FASTA identifiers without changing positions. Once validation succeeds, the run publishes the HAL, guide tree, source-assembly manifest, and HAL checks under `$TOL/Oscheius_tipulae/analysis/popgen_cactus/<RUN_ID>/`.

Submit with `RUN_ID`, `RECON_RUN_ID` and `CACTUS_COMMIT` set. Submit the guide with `CACTUS_PHASE=guide` and a smaller LSF resource request, then the alignment with `CACTUS_PHASE=align` and a successful-guide dependency. Toil logs and the job store stay under the corresponding scratch run.

## Cactus cohort figure tracks

`cactus_figure_tracks.py plan` reads the validated HAL manifest and guide tree. It preserves every extant contig and gives each isolate the preceding Newick leaf as its directional comparison. Chromosome assignments and orientation come from the verified end records. Unassigned contigs retain their own sequence IDs in the layout table.

`run_cactus_figure_tracks.sh` runs two LSF arrays in that leaf order. The alignment phase projects the HAL onto each isolate and calculates predecessor identity and pairwise nucleotide diversity from unambiguous, single-copy consensus columns. The reads phase maps ONT reads to each exact reconstruction, bins depth, clusters directional telomere-positive soft clips, and scans both strands for CBMs. It retains motif scores strictly above the weakest Gold or Silver break-site motif in that isolate. Read ALT fractions come from high-confidence biallelic heterozygous SNVs. The tables have finer bins at the termini for the chromosome-end figure.

The assembly overview uses a visible minimum width for short sequences and compares each isolate with the row above it. The end atlas uses two panels per chromosome, with a separate shared scale for each end. The scale includes the longest Gold or Silver distal region and a retained flank. Candidate junctions outside that scale are annotated. The renderer requires both extraction completion markers per isolate unless explicitly asked for a preview. Preview end coverage and clip peaks can come from the saved verification profiles. The numeric profile collector bundles plotting inputs without copying assembly sequence or reads.

The structural ribbon array projects each isolate against its predecessor with additional Cactus alignments retained. Inversion ribbons connect reversed intervals on the same assigned chromosome. Interchromosomal ribbons connect different assigned chromosomes. Multi-copy ribbons show one-to-many aligned loci and can include repeats or assembly ambiguity. These ribbon classes are alignment observations. Each proposed rearrangement requires support from the underlying sequence and reads. The separate single-copy projection supplies identity and diversity.

The assembly overview orders only unplaced contigs within each row's unplaced group. It bundles visible links between each contig pair, then sweeps the rows using both neighbors to minimize bundle crossings, with aligned support breaking ties. Unlinked contigs retain their relative input order at the end of their group. Display order does not change the input assemblies or contig assignments.

The assembly view can show a formerly unplaced contig beside its likely chromosome, using single-copy Cactus alignments to both adjacent guide-tree rows. It first votes against verified chromosome anchors, then allows one hop through a strongly supported fragment with a stricter vote. Aligned intervals are merged before assessing support. Within each chromosome group, projected coordinates determine the slot around verified pieces, which keep their relative order. Dashed bars mark provisional display placements. The renderer does not change the underlying assembly or end assignments.

The end atlas searches unassigned contigs for single-copy links into each neighboring isolate's end window. It evaluates support across the contig's aligned intervals and selects one end per fragment when the evidence is concentrated. Adjacent isolates' retained alignments establish the projected coordinates, with verified breakpoints as a fallback. Where neither anchor is available the bar uses the neighboring isolate's tip coordinates and carries a dagger. The atlas draws only linked spans in a separate lane. Distal projections can indicate sequence missing from the end contig and do not estimate gap length. The companion table records each contig, its anchor isolate, and the projected intervals.

The end atlas uses a shared coordinate for each end. It estimates the offset between adjacent rows from an aligned-base-weighted median of collinear chain offsets. Each connected group is translated to its median assembled tip. A black tick marks each assembled tip in that shared frame. Open circles identify rows outside the connected group. Only translations are applied, so local distances remain in kilobases.

`screen_cactus_break_shifts.py` projects the existing primary telomere-clip peak through local single-copy Cactus alignment columns. It uses nearby, unique, orientation-consistent bases on the retained flank. An exploratory shift can be nominated from one direction. The table records reciprocal estimates, clip counts, flanking relative depth and assembly-tip cases. Gold and Silver grades remain visible alongside needs-inspection peaks. A projected shift is a review candidate, and is not a breakpoint call or evidence of its evolutionary direction.

## Break-motif origin and GRS homology (`break_motif_origin.py`)

Q2 (#98). Both subcommands read the verified reconstruction (`per_isolate/<strain>/<strain>.verified_genome.fa`) and the cactus-figure `end_profiles.json.gz`; thresholds are constants and `--` options in the script, and each run writes `provenance.tsv`.

- `motif-loci` takes each break site named in the reviewable shortlist rows (`inspect_shift`, `inspect_shift_check_coverage`), from either strain of a pair, and places it in every strain. The site's source window (distal 300 bp, retained 1.5 kb, tip-oriented) is located with minimap2, then tiled (40 bp every 10 bp) and each tile placed by seed voting on its best diagonal. Per strain it records how far inward of the break homology to the source starts (`first_homology_rel_break`, 10 bp resolution), the fraction of distal tiles that are homologous, indel-like diagonal shifts on the retained side, the junction sequence, the longest telomere-repeat run on each side, the best inverted-repeat stem (`stem_pairs_of_12`), the `nxOscTipu1.1` PWM score, and the strain's own break state at the site (`break_at_site`, `retained_no_break`, `eliminated_distal_to_own_break`).
- `grs-homology` takes every GRS (verified break at least 500 bp from the tip), aligns it to every assembly including unplaced fragments and the strain's own genome (excluding its own GRS), and labels each hit's context against the target's own ends. `unique` requires at least 1 kb aligned and no other hit in that genome sharing at least 20% of the query span; everything else is `repeat_or_competing`.

Limitations:
- Tiling replaced a single-chain alignment that reported a non-homologous "block" of 135-640 bp inward of many breaks. That was an artefact: a short indel split the homologous region and the chain started past the segment before the indel. Do not use single-chain start positions for this.
- `tel_run_retained` of 18 bp or more marks a site whose retained side is a telomere-repeat array (interstitial telomere array). Such a site is either an array that is not cut, or a real germline break at an array, and the alignment alone cannot say which. Check the strain's own `ver_ont_telo_clips`, `ver_ont_spanning` and `ver_outward_ont_rel` in `verified_profiles.json.gz`; a break is supported when telomere-clipped reads coincide with outward depth falling well below the genome median. Sites at 0-2 bp from the contig tip say nothing about interstitial arrays. `tel_run_distal` of 18 bp or more is what a healed or germline-capped end looks like.
- The PWM score is descriptive. The matrix was trained on CEW1 sites; isolate sites differ from it at several positions, so a low relative score is not evidence that a site is not a break motif.
- Junction position in other strains assumes collinearity through any divergent tract, so it is uncertain by the tract length. `break_at_site` uses a 100 bp window around that position.
- Break state comes from the existing primary clip peaks; low-usage sites in a strain are not called. Read support for sequence differences is not recomputed here.
- Local ancestry at a few-hundred-bp tract need not follow the genome-wide tree (LD decays within about 50 bp in this species). Do not run parsimony on the guide tree over these alleles.
- minimap2 `asm20` may miss diverged (below about 80% identity) GRS homology; the default identity floor is 0.75. Source/destination direction of GRS homology is not inferred.
- `motif-loci` places each site on the best-matching contig of every genome, not on the same end. About one placement in five (136 of 734 in the first run) landed on a different end, where a repeat family carries the same junction sequence. Use `end_compare.py` for any question about the same end.

## Same-end site comparison (`end_compare.py`)

Q2 (#98). Whole-chromosome alignment (cactus) does not place a short region reliably, so this takes the terminal 60 kb (more if the break is deeper) of every end of every strain, aligns all regions against all with minimap2 `asm20`, and projects each strain's break onto every other strain's copy of the same end through those alignments. Ends without a verified break (`-1` in the end table) are included: they form no site, but every site is placed on them by homology (`no_verified_break`), so GRS assembled at those ends is not lost. A missing GRS is read as not observed, never as absent: the source data were not sequenced for germline-restricted sequence.

- `site_groups.tsv`: breaks that project onto each other within 100 bp are one site. `d` is not comparable between strains, because it includes the strain's own GRS length, so the same site can sit at very different `d`. Per site, `n_paralog_copies` counts copies of its retained arm at other ends of any strain, and `n_paralog_copies_at_a_break` those that are also a break.
- `site_states.tsv`: every site in every strain: `break_at_site`, `site_in_own_GRS`, `site_in_retained`, `no_verified_break` (placed on an end without a verified break), `no_anchor` (no alignment within 300 bp inward of the projected position), the first aligned base inward of the junction and the retained-arm identity. `ont_clips_at_site` and `ill_clips_at_site` are the reads in the strongest telomere-clip peak within 100 bp of the placed site, from the verified profile, which keeps every called peak and not only the one chosen as the verified break: a strain can use a site it was not called at. For `no_anchor` rows whose tip-ward flank still aligns, `empty_junction_d` and `empty_junction_gap` give where that flank ends in the strain, the junction as it looks with the site absent. With `--motif`, placed junctions and empty junctions are scored with fimo: `motif_p` (`empty_motif_p`) is the best p-value of either strand within 45 bp (1 if none at 0.05), `*_offset` and `*_strand` locate the hit, and `*_null_frac` is the fraction of 3,000 random windows of the same length from the same regions that score as well. Sites within 45 bp of the tip are not scored.
- `site_pairs.tsv`: pairs of sites on one end, ordered by sequence (outer/inner) from strains that carry both. For each, whether the users of one site have homologous sequence at the other (`homologous`, `diverged`, `absent`), and how much of the sequence between the two sites, in an outer user, aligns to an inner user, to other strains' copy of the end, and to other ends.
- `duplicate_ends.tsv`: contig ends that the end table assigns to two end labels. One contig end is one chromosome end, so it is kept under the label whose copy in `--reference` (default CEW1) it aligns to best, by matching bases, and dropped from the other.

Limitations:
- `homologous` means alignment reaches the junction and the 14 bp retained arm matches at 80% or better. It says nothing about the motif, which can be lost by a few substitutions inside aligned sequence: use `motif_p`. A site with no called break in a strain is not shown to be unused: low-usage breaks are not called.
- `absent` means no alignment of at least 100 bp and 70% identity reaches the junction. Sequence more diverged than that is also called absent.
- The motif was trained on CEW1 sites, so a weak `motif_p` is not proof that a site cannot break.
- Sites at 50 bp or less from the tip are skipped. Break calls inside or at the edge of a telomere-repeat array are ambiguous by the array length: the telomere tail of a somatic read aligns through the array and clips at its outer edge, whichever edge is the true break. Compare `sites_apart_bp` with the telomere-repeat extent inward of the call before reading a shift as a new site.
- Only the terminal region is compared; homology deeper than the region is not seen.
- Ordering of two sites needs a strain in which both project; pairs without one are dropped.

### End-centred site map (`end_compare_figure.py`)

Draws `end_map_<end>.{png,pdf}` for each end from an `end_compare.py` run: one row per strain in the coordinates of `--reference` (default CEW1, whose GRS is assembled at every end). x is the distance from the reference tip; each other strain is shifted through its forward alignment to the reference, read at the block of an alignment of 2 kb or more nearest its copy of the site shared by most strains (dotted line). Every strain that aligns to the reference is drawn whether or not that site can be placed in it, so a short indel next to the junction no longer drops a strain, and the wide panel spans the longest GRS. Rows are coloured by where the sequence aligns (same end of other strains, other ends only, nothing), the strain's own GRS is faded (ends without a verified break are solid), and stretches of 60 bp or more of telomere repeat are marked. Lollipops above the bar are fimo hits of the motif along the whole row, GRS included. Stem height and dot size grow with significance and are drawn weakest first, so a strong hit stands above and in front of weaker neighbours. They share one colour scale with the site markers, -log10 p from 3 to 9, and are drawn down to p = 0.001 with no further cutoff. The motif is palindromic, so strand is not shown and the two strands' hits are merged. Navy lines are telomere-clip peaks from the verified profile (default at least 5 reads, ONT solid and Illumina dashed), so a second break in a strain shows. Hits within 45 bp of the site marker are not drawn, the marker already reports that window. Where the site itself is absent, a square marks where its tip-ward flank ends in the strain. Telomere repeat is taken from perfect repeats in the sequence and from the verified profile's tolerant tracts, so degenerate arrays are included. Those bins are drawn pink and their alignments are not counted as homology, because telomere arrays align to each other at any end, and hits overlapping them are not drawn: the motif has telomere-like arms and scores there by construction. Shorter or imperfect repeats outside the annotation still produce hits. The right panel is a zoom on the first few kb around the site. Strains with no forward alignment to the reference are listed in the title and left out. Run with the same `--genomes` and `--tracks` as `end_compare.py` plus `--end-compare <its output dir>` and `--motif`.

- The reference site is the largest group on the end. It is not necessarily the oldest or the functional one.
- Colours use 50 bp bins and a half-covered rule, so alignments shorter than that are not drawn.
- Row positions come from one alignment block, so indels between that block and a feature shift the feature by the indel length. Rows stay in register near the reference site and drift further away.

### Inter-end blocks and the CBM at their boundaries (`interend_blocks.py`)

Q2 (#98). Asks whether the teal-to-orange changes on the end maps (sequence shared with the same end of other strains next to sequence found only at other ends) sit at the break motif, which would tie the motif to the movement of segments between ends. Rebuilds the end regions and alignments of `end_compare.py` and the bin classes of `end_compare_figure.py`, scans every region with fimo, and writes to `--out` (parameters and column definitions: `--help` and the script docstring):

- `interend_blocks.tsv`: runs of other-ends-only sequence per strain-end, with their compartment, flanking classes and every copy at another end.
- `boundaries.tsv`: class changes along each end, with the best motif hit nearby, the projection onto the same end of other strains, homology clusters and block edges mapped onto their copies.
- `boundary_cbm_test.tsv`: motif enrichment at shared/other-ends boundaries against matched random positions, shared/private boundaries, block-internal positions and, for block edges, internal positions mapped onto the same copies.
- `boundary_motif_profile.png`: motif signal against distance from the boundary, with the matched random band and shared/private boundaries for comparison.

- Boundaries of one homologous site recur in many strains, so they are not independent: use the cluster-weighted columns. Fisher contrasts are not weighted.
- The end maps colour a bin teal also when it aligns only to another part of the same end (a self-only tandem copy), so some teal flanks have no other strain behind them. These are flagged, cannot be projected onto other strains, and have dedicated test rows that drop them.
- Classes come from 50 bp bins, so a boundary is placed only to bin precision; windows smaller than a bin are not meaningful.
- Projections onto other strains are limited to the `end_compare` anchor window; boundaries outside it are not projected.
- The motif has telomere-like arms; telomere is masked, but degenerate telomere-like sequence that the tract caller misses can still score.
- Copy edges are mapped through the alignment and clamped to it: when the alignment to the other end stops before the class boundary, the copy position is the alignment end.
- Only the terminal region of each end (as in `end_compare.py`) is searched for copies; copies elsewhere in the genome are not seen.

### Origin of new break sites (`break_site_origin.py`)

Q2 (#98). A sensitive screen for how a strain comes to break where another does not. From an `end_compare.py` run it pairs every breaker of a site with every strain that carries the site without breaking there, aligns the breaker junction to the retainer's homologous window, and scores what differs at the site; break state and motif allele are then polarised on the strain tree by parsimony. Thresholds and window sizes: `--help` and the script docstring.

- Inputs: `--genomes`, `--tracks`, `--motif` as for `end_compare.py`; `--end-compare` (that run's output directory); `--tree` a rooted newick strain tree (the cohort cactus `guide.nwk`, rooted on DF5123).
- `site_pairs_origin.tsv`: one row per breaker/retainer pair, with motif, alignment, insertion, end-map and telomere evidence and the flags below.
- `site_origin_summary.tsv`: per site, breaker and retainer counts, flag counts, and parsimony direction of the break (gain, loss or ambiguous).
- `origin_nulls.tsv`: each pairwise signal against its random-window or random-position null.
- `junction_alignments.txt`: per site, multiple alignment of breaker and retainer windows with motif and junction marked.

Flags:
- `RETAINER_TELOMERE_AT_SITE`: telomere runs up to the site in the retainer, so it was cut and healed here; recoded as a breaker for parsimony.
- `MOTIF_PRESENT_BOTH`: the retainer has the motif as well as the breaker.
- `POINT_MUTATION_GAIN` / `INDEL_GAIN`: breaker motif strong, retainer's homologous window weaker through SNPs only / through an indel.
- `INSERTION_CARRIES_MOTIF`: the breaker motif lies in sequence the retainer lacks.
- `MOTIF_BLOCK_REPLACED`: motif window not homologous while both flanks align.
- `RETAINER_DISRUPTED`: no anchor, inverted, or a flank that does not align.
- `CRYPTIC_USE`: clipped reads or telomere at the retainer's site; `cryptic_evidence` says which.
- `BREAKER_NO_MOTIF`: the breaker has no strong motif at its junction.
- `UNRESOLVED`: none of the main classes.

Limitations:
- Pairs within a site are not independent: shared breakers or retainers repeat the same comparison. Count sites as well as pairs.
- The PWM score difference is biased upward against random windows: a window chosen for a high score in the breaker loses score under any change. Compare SNP counts, which do not carry that bias.
- Insertion in the breaker and deletion in the retainer are the same pairwise observation; only the tree polarises them. The guide tree is a whole-assembly mash NJ tree with DF5123 as a long outgroup branch, and a site carried by few strains has few informative tips.
- `CRYPTIC_USE` accepts weak support (a few clipped reads or a short tract). Read it with the chance columns in `origin_nulls.tsv`.
- The motif was trained on CEW1 sites; a weak motif is not proof that a site cannot break.

## Somatic telomere at a GRS tip (`tip_telomere_screen.py`)

Q2 (#98). A GRS that starts at the assembly tip with a telomere array and ends at a clear CBM may be an assembly error: the somatic telomere incorporated instead of germline sequence. The screen reports, for every verified end with a GRS, the evidence from the verified profile that separates this from a real germline telomere: the tip telomere array, reads in the telomere-clip peak at the tip (somatic reads that end there), ONT depth over the first kb against the interior, and the fimo p-value of the motif at the break from `end_compare.py`. `candidate` needs all four of a tip telomere of at least 100 bp, at least 5 clipped reads at the tip, a strong CBM at the break (p at most 1e-5) and a somatic-like tip (relative depth at least 0.5) over a GRS-like interior (at most 0.3). Cutoffs are constants in the script.

- It does not say which way the error runs. A GRS that is interstitial, between retained sequence with the somatic telomere really at the tip, looks the same. Reads that span from the tip telomere into the GRS separate them and are not used here.
- Depth comes from 250 bp profile bins; ends whose interior is under about 1.5 kb have no interior depth and cannot be called.

## Repeat and helitron content of end regions (`grs_te_annotation.py`)

Q2 (#98). Are the eliminated regions transposable elements, and Helitrons in particular? Takes the same tip-first end regions as `end_compare.py` and annotates them with one blast-based procedure applied identically to every strain, CEW1 included (`method = uniform`): the CEW1 EarlGrey repeat library, CEW1 satellite monomers, helitron proteins (tblastn), and self-blastn tandem arrays; TRF and RepeatMasker are not run. For CEW1 its native annotation is also intersected with the regions (`method = cew1_native`). Procedures, thresholds and class rules: script docstring and `--help`.

Inputs: genomes and end/break tracks from the `end_compare.py` run (`--genomes`, `--tracks`). CEW1 EarlGrey library and repeats, satellite monomers, gene models with TE tiers and the tolkit/otipu_chrom_assem helitron loci come from Farm22; helitron_db and WPS_helitron proteins from GitHub. All are fetched into `<out>/inputs/` when missing.

Outputs (in `--out`):
- `te_annotation.tsv` / `background_annotation.tsv`: every annotated feature on each end region (or background window), with its compartment relative to the verified break.
- `composition.tsv`: bp and fraction covered per repeat class for each strain x end x compartment and method.
- `composition_summary.tsv`: pooled class fractions per compartment and background, folds, and sign tests of GRS against retained flank.
- `helitron_pif1_by_end.tsv`: uniform-method Helitron and helitron-protein loci per strain x end x compartment.
- `cew1_helitron_loci.tsv`: native CEW1 Helitron/PIF1 loci genome-wide, placed against the nearest CEW1 end and break.
- `cew1_grs_genes.tsv`: CEW1 genes in GRS with TE tier, best helitron blastp hit and helitron-locus overlap.

Limitations:
- The library and the proteins are from CEW1 (and other nematodes for the WPS set); families absent from CEW1 are seen only as tandem arrays or not at all. Unassembled GRS is not observed, so per-strain coverage depends on how much GRS each assembly carries.
- blastn with a consensus library is less sensitive than RepeatMasker on old, diverged copies; folds against the background compare like with like only within the `uniform` method.
- Strains are not independent copies of an end: the label-level sign test is the conservative one.
- `PIF1_helicase` includes any protein that matches the Helitron/Helentron helicase consensus, which can include host PIF1-family helicases.

## GRS characterisation join (`grs_character_join.py`)

Q2 (#98). Joins the outputs of `grs_te_annotation.py` (`te/`), `interend_blocks.py` (`blocks/`) and `break_site_origin.py` (`origin/`), all under one `--grs-character` directory, using only the uniform-method annotation. Asks whether inter-end blocks are TE sequence, whether TE edges coincide with end-map class boundaries, and which TE classes sit at break junctions. Windows and draws: script constants and `--help`.

- `blocks_te.tsv` / `blocks_te_summary.tsv`: class coverage of each inter-end block, and pooled against the rest of the same strain-end compartment.
- `boundaries_te.tsv` / `boundaries_te_summary.tsv`: whether a TE feature edge lies near each clean class boundary, against random positions of the same compartment.
- `origin_te.tsv`: TE classes and top families around the breaker junction and the retainer's homologous site of every origin pair.
- `junction_te_summary.tsv`: TE class near distinct breaker junctions against random positions of the same end, also counted per site.
- `grs_character_join.png`: the four comparisons above.

Limitations:
- Breakers of one site share the same junction sequence, so breaker-level tests overstate independence; read the per-site counts.
- The retained comparison uses the retained flank only; retained blocks further inward are compared with that flank.
- Inherits the sensitivity limits of the uniform annotation (CEW1-derived library and proteins).

## Carrier-haplotype remap, divergence and SFE motif integrity (`p2c_haplotype_divergence.py`)

Reference: CEW1 primary chromosomes plus the verified end contigs of the carriers in `results/UNFROZEN/popgen/p2c_haplotype/loci_spec.tsv` (derived rows). Loci: canonical CEW1 breaks (I-L 27,184; III-L 16,298; V-L 30,663) and each carrier's own break (`own_d` from `site_states.tsv`). Motif = best 33 bp hit of `configs/motifs/nxOscTipu1.1.sfe_foci_r50.meme` within ±300 bp of the break.

- `run_p2c_build_reference.sh` (`RUN_ID`): builds reference, length table and motif loci.
- `run_p2c_haplotype_remap.sh` (`RUN_ID`, `LSB_JOBINDEX` 1–42 from `strains.tsv`): minimap2 `-ax sr --MD`, MAPQ ≥ 20, primary only; per-isolate `*.div.tsv` (5 kb windows, mismatches + indel bases / aligned bases; callable if ≥ 1,000 aligned bases) and `*.motif.tsv` (reads spanning each motif, exact vs variant).
- `p2c_haplotype_divergence.py aggregate`: concatenates per-isolate TSVs.

Limitations: mates are counted separately; motif "exact" means no mismatch or indel overlapping the 33 bp interval, from MD and CIGAR.

## Rebuilding CEW1-patched (`build_cew1_patched.py`)

To rebuild `CEW1-patched` (`nxOscTipu1.2.primary.fa`) from public data, run `python3 scripts/popgen/build_cew1_patched.py --out nxOscTipu1.2.primary.fa`. It downloads GCA_013425905.1 chromosomes I–X from ENA (or reads `--insdc-fasta`), applies `results/UNFROZEN/popgen/break_motif_origin/frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv` and stops unless the output SHA-256 is `7bbc821b…2f09`, the file every `1p2` analysis used. It writes the `.fai` alongside. The FASTA itself is not deposited.

## CEW1 END-seq on nxOscTipu1.2 (`cew1_endseq_*`)

Question (#98, analysis 6): do the canonical CBM break sites, the END-seq "alternative" sites and `common_01` carry END-seq ends, with multimapping handled and on the patched reference `nxOscTipu1.2` (`cew1_6a_patch_ref.py`)? The earlier analysis (`$TOL/Oscheius_tipulae/analysis/endseq_common01/`) counted R1 5′ ends at 25 hand-listed loci on `cew1.fa` (= `nxOscTipu1.1`), at MAPQ ≥ 20 or all, with no genome-wide caller and no handling of multimapped reads.

Inputs: the 16 CEW1 END-seq libraries (15 WT time course, `PRJNA882850`; one PdeSb29 mutant, `PRJNA1425020`) in `$TOL/Oscheius_tipulae/endseq/`; `cew1_endseq_run_meta.tsv` (time point and replicate per run); the 25 curated loci from `analyze_completed.py` (`cew1_endseq_loci.py`, lifted to 1.2 through `ref/edits.tsv`). Everything is written under `$SCRATCH/Oscheius_tipulae/popgen_6a/endseq/` and nothing is frozen (outputs gitignored).

Run order (LSF; parameters are in each script):
1. `cew1_endseq_index.lsf.sh`, `cew1_endseq_map.lsf.sh`: bwa 0.7.18 `mem` defaults on the 1.2 reference, same method as the original mapping so the two are comparable.
2. `cew1_endseq_delfies.lsf.sh`: DELFIES per library (foci from END-seq reads; not independent of the peaks).
3. `cew1_endseq_fivep_all.lsf.sh` (`.py`): stranded R1 5′-end counts at any MAPQ plus the bwa `XA` alternative locations of low-MAPQ reads; `frac` allocates one read across its locations. Column definitions and the `-h` limit on `XA` are in the script header.
4. `cew1_endseq_peaks.lsf.sh` (`.py`): the peak caller. Outputs `peaks/endseq_nxOscTipu1.2.{candidates,peaks,grid,sens,loci}.tsv`, `.summary.txt`, `.run_totals.tsv`.
5. Diagnostics: `cew1_endseq_loci.py` (counts at the 25 loci, per library), `cew1_endseq_cbm_control.py` (signal and summit offset at the 12 FIMO-hit sites), `cew1_endseq_pairs.py` (derives the strand-pair window; lower-threshold pair null), `cew1_endseq_vs_foci.py` (peaks against WGS/ONT DELFIES foci and telomere additions).

Related: `cew1_hit_foci.py` + `cew1_hit_meme_grid.lsf.sh` (MEME grid on FIMO-hit-centred windows via `scripts/cbm_motif_heldout/foci_motif.py`), `cew1_fimo_1112.lsf.sh`, `cew1_fimo_compare.py`, `cew1_fimo_rank25.{py,lsf.sh}` (FIMO ranking of the 25 loci with the 1.1 and the 1.2-retrained PWM), `cew1_wgs_delfies.lsf.sh` (WGS and ONT remap to 1.2 and DELFIES).

Method (caller): pooled WT weight per strand and position; candidates = positions above a read floor and a multiple of the local ±10 kb mean; summits merged per strand; each candidate annotated with library and time-point support, mutant/WT ratio and cut context (`motif_artifact`). The false-discovery estimate splits the WT libraries by replicate parity, calls in one half, tests for support in the other, and compares with the same test against a randomly shifted copy of the other half. The called set (`peaks.tsv`) applies the `SEL_*` constants; `paired` marks opposite-strand peaks within the `PAIR_*` window. Constants live in `cew1_endseq_peaks.py`.

Circularity (also in the script header): the pair window, the read cutoff and the artifact rule were fitted on the same 25 curated loci that are then used to report recovery. "All 25 loci recovered and paired" is therefore in-sample. The FIMO PWM is trained on the 12 canonical sites. The 12 alternatives and `common_01` were not in training, but four of them share a sequence family with a canonical site (`site_ids.tsv`, `family`), so only the two training-free families are independent of it. The independent evidence is: the genome-wide null for pairs, the reproducibility FDR from the library split, and the WGS/ONT DELFIES foci (12 canonical sites only).

Status: caller run on `nxOscTipu1.2`; results are in `peaks/endseq_nxOscTipu1.2.summary.txt` and the sidecar tables. Not reviewed by the owner.

Known limitations:
- Multi-copy sequence cannot be assigned per copy by R1 5′ ends. `common_01` is identical to the canonical chrV-L site over a 374 bp block, and several alternatives share read pools (identical `frac`). Mate (R2) placement resolves only fragments that leave the identical block; `common_01` has resolved ends on the `+` strand only. A mate-based assignment is not implemented.
- Only the 12 canonical sites have independent healing evidence (WGS/ONT DELFIES telomere additions). The alternatives and `common_01` have END-seq ends but no DELFIES focus; the cause is not established.
- The END-seq libraries show no evidence about enzyme recognition. A motif match with an END-seq end at the motif is consistent with cleavage there and nothing more.
- The reproducibility FDR does not cover artifacts or biology that replicate across libraries, and the artifact rule treats peaks absent from the (different-BioProject) mutant as artifacts when the cut context matches.
- Calls outside the 25 curated loci have no independent support.
- `nxOscTipu1.2` carries edits made from the same reads; remaining reference errors near break sites are not excluded.

History: a first caller used MAPQ ≥ 20 counts (blind to multimapped families) and a Poisson test that produced ~10^6 peaks; a second used per-library calls and a circular shift of the same array as the null, which is invalid (a shift moves peaks and leaves their count unchanged) and was removed. An artifact flag based on the cut context alone also flagged real CBM peaks (the CBM motif contains `GGGCC`); it now requires absence from the mutant as well. Five motif copies near the canonical sites were first used as negatives but are annotated END-seq alternatives in the original analysis.

## Minimum substitutions to CBM strength (`cbm_min_substitutions.py`)

Question (#98, analysis 3): how many base substitutions separate CEW1 sequence outside the 25 break sites from a cut-strength CBM, on `nxOscTipu1.2` with the 1.2 motif (`configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme`)?

Method: every 33-bp window, both strands, scored with FIMO's log-odds (pseudocount 0.1 × background). The score is additive per position, so the fewest substitutions to reach a threshold is exact: take the largest per-position gains until the threshold is met. Thresholds are the weakest of the 25 sites, the weakest canonical site and the canonical median, all computed by the same scorer. Windows are classed `site` (±50 bp of one of the 25), `grs` (distal of the canonical site of their end) or `retained`, and flagged `telo` when they hold two tandem telomere units. An optional sequence table scores isolate alleles at their best offset (used for the IV:2,018,770 locus). Run with `cbm_min_substitutions.lsf.sh` (inputs staged as in its header).

Limitations:
- A motif score is a proxy for cutting. A window that reaches the threshold after k substitutions is predicted cut only to the extent that score predicts cutting; no such variant has been tested.
- The motif is trained on 12 sites. Unseen bases at a column get a large penalty, so k depends on that sparse training set; a different model (for example the 1.1 foci model) ranks loci differently.
- Scores differ from FIMO by up to ~0.2 (FIMO scales the matrix to integers); `site_scores.tsv` shows both.
- Only substitutions are counted. Indels that shift the register, and changes outside the 33-bp window, are not.
- CEW1 only, except the allele table. Other isolates' genomes are not scanned.

## Dockendorff Table S6 on nxOscTipu1.2 (`s6_reanalysis.py`)

Question (#98, analysis 2): which of the 399 telomere-addition sites (SFEs) of Dockendorff et al. 2022 Table S6 carry a CBM on the 1.2 model, which are the 25 CEW1 sites, and which recur across the 42-isolate cbmdiscovery panel?

Method: each S6 position (nxOscTipu1.1) is shifted to 1.2 through the corrections, and its 51-mer is located within ±200 bp. The best 33-bp window within ±100 bp is scored with the `cbm_min_substitutions.py` scorer, with the minimum substitutions to the thresholds of `min_substitutions/thresholds.tsv`. Entries are `site` within 10 bp of one of the 25 sites, `near_site` within 500 bp, else `off`. Recurrence counts panel windows placed within 150 bp (placement as in `cbm_panel_site_recovery.py`). The null repeats the count with every S6 position shifted by ±5 and ±10 kb. Inputs and outputs: `results/UNFROZEN/popgen/break_motif_origin/s6_reanalysis/MANIFEST.yaml`.

Limitations:
- The table is a local copy (md5-pinned) and is not committed.
- Motif scores are a proxy for cutting, from a 12-site PWM (see the analysis 3 limitations). Dockendorff's own FIMO overlap columns are reported beside them as an independent call.
- Near-site windows include the adjacent site's motif. Scores describe the entry itself only for `off`.
- 24 panel isolates are Dockendorff's strains sequenced from the same libraries. Agreement there is not replication; only the 18 CEZ/DF isolates are independent.
- Multi-copy and GRS-repeat placements put the `any` tier near background. Recurrence is read from the `unique` tier, which misses multi-copy sites.
- CEW1 sequence only: an off-site entry with no CBM in CEW1 may carry one in the strain where it was seen.

## Strain alleles at S6 entries and the 25 sites (`s6_strain_alleles.py`)

Question (#98, analysis 2b): an off-site S6 entry has no CBM in CEW1. Does the strain in which it was seen carry one in its own sequence? And what allele does each Dockendorff strain carry at the 25 CEW1 sites?

Method: per strain, BBDuk pulls reads sharing a 31-mer with the ±2 kb windows; minimap2 remaps them to the full nxOscTipu1.2; pileup consensus over each region (51-mer or site ±100 bp) in five read sets (module docstring). Allele calls use `span20`/`spanall`: reads aligned across the motif interval ±20 bp with no telomere repeat anywhere. The other sets are kept as diagnostics. At used sites they mix in healed somatic reads whose short telomere tails align with mismatches. `score` gives the best 33-mer, its 1.2 PWM score and the minimum substitutions to the weakest site. Run with `s6_strain_alleles.lsf.sh` (`REUSE_READS=1` remaps an earlier read pull). Inputs and outputs: `results/UNFROZEN/popgen/break_motif_origin/s6_strain_alleles/MANIFEST.yaml`.

Limitations:
- Spanning germline reads are scarce in mixed-stage somatic DNA: a site allele is called in a minority of strain × site pairs. Uncalled is unknown, not absent.
- `spanall` at multi-copy families pools reads from identical copies; its allele is family-level.
- Substitutions and small indels only. A structural change at the site leaves no spanning reads and shows up as uncalled.

## Held-out specificity by family (`cbm_family_heldout.py`)

Question (#98, analysis 7): does the 1.2 PWM separate a site from all non-site sequence when no member of that site's sequence family was used for training? How do the Srinivasan 2026 models do on the same genome and sites?

Method:
- **Families on 1.2** at two levels:
  - flank: the `cbm_hunt_seedout_scan.py` blastn rule on the site 33-mer ±50 bp;
  - 33-mer: ≤5 mismatches.
- **Folds:** one per family with a canonical member, at either level. MEME is rerun exactly as for the 1.2 PWM on the original training windows of the remaining canonical sites. Each held-out member is scored against the best window outside the 25 sites. Fold `none` must reproduce the 1.2 PWM.
- **Srinivasan comparison:**
  - mismatches to their 29-bp consensus, with 4-bp-spacer sites aligned by one deletion as in their Fig. 1A;
  - `nxOscTipu1.1.sfe_pal12.meme`, the 29-bp palindromic PWM.

Inputs and outputs: `results/UNFROZEN/popgen/break_motif_origin/family_heldout/MANIFEST.yaml`.

Limitations:
- Training uses 7–11 windows per fold, so a fold also tests how stable MEME is on small sets. Motif width varies by fold (28–37 bp).
- Single linkage at the 33-mer level chains sites through intermediates. The 8-site group is not one sequence type.
- Srinivasan et al. publish a consensus, not a PWM. `sfe_pal12` is our reconstruction of a 29-bp palindromic model. It is in-sample for the canonical sites and was trained on 1.1.
- Specificity here is against CEW1 sequence only. It says nothing about cutting at sites that score low.

## History of every CBM: table from existing outputs (`cbm_site_history.py`)

Question (#98, analysis 9a): for each CEW1 site and each isolate, what do existing outputs say about the sequence (is the motif there, and does it score as a site?) and about usage (is it cut)? Which cells are unknown?

Method: one row per (site, isolate), 25 sites × 43 panel isolates plus the outgroup JU75. Sequence and usage are kept as separate layers. Every source is its own column, so a call can be traced back to where it came from. For the 20 CEZ/DF isolates the 9b genotyping (`cbm_isolate_site_matrix.py` output) adds ONT deletions over a site (`seq_call = deleted`, with breakpoints), Illumina spanning-pair and ONT alleles, and the assembly alleles that Illumina reads refute (`asm9b_refuted`). Its own-assembly healed-read checks (`cbm_locus_healed.py`, via `gains.tsv`) add a usage source, `use_own_asm`. Sources, parameters and counts: `results/UNFROZEN/popgen/break_motif_origin/site_history/MANIFEST.yaml`.

Limitations:
- `unknown` and `not_detected` are not absence. Assemblies stop 0–20 kb into the GRS, and panel recovery of a site varies by library.
- Assembly scores come from uncorrected assemblies. A low assembly score at a site that is used is an assembly error until reads show otherwise; 9b reads have refuted 17 such alleles.
- Identical copies are family-level.
- No tree, flank-context or age layer yet.

## CBM variants in CEW1 and per-isolate site alleles (`cbm_variant_table.py`, `cbm_isolate_sites.py`, `cbm_site_ont.lsf.sh`, `cbm_isolate_site_matrix.py`, `cbm_locus_healed.lsf.sh`)

Question (#98, analysis 9b part): what is the CEW1 CBM family's sequence variation, laid out like Hamilton et al. 2016 Table 2 (*Tetrahymena* Cbs)? And which allele does each of the 20 assembled CEZ/DF isolates carry at each CEW1 site, as in their Fig. 4B?

Method:
- **CEW1 table** (`cbm_variant_table.py`): best 33-mer of each of the 25 sites under the 1.2 PWM (±50 bp, motif strand). Consensus is the majority over the distinct sequences; tied columns are IUPAC codes.
- **Assembly layers** (`cbm_isolate_sites.lsf.sh`):
  - `asm`: 1.5 kb CEW1 flanks mapped to each assembly (minimap2 asm20); the allele is read between contiguously mapped flanks (`cbm_isolate_sites.py`).
  - `locus`: flanks of every isolate PWM locus in `frame_1p2/genome_loci_1p2.tsv` mapped back to nxOscTipu1.2; a locus is assigned to a site within 300 bp.
- **ONT layer** (`cbm_site_ont.lsf.sh`): each isolate's ONT reads mapped to nxOscTipu1.2 (MAPQ ≥ 20, primary). Reads aligned across the site 33-mer ±200 bp give a consensus over the site ±40 bp. The 200 bp keeps healed reads, whose telomere tail could otherwise align across the motif, out of the call.
- **Illumina layer** (`s6_strain_alleles.lsf.sh` with `S6_DIR`, the 2b pipeline on the same targets, run for the CEZ/DF isolates): pairs spanning the site 33-mer ±20 bp at MAPQ ≥ 20 with no telomere give the germline allele (`span20`). The `germall` consensus, healed reads included, reads the retained side of a used site up to the cut; it refutes assembly alleles whose substituted bases it reads as CEW1.
- **Own-assembly locus check** (`cbm_locus_healed.lsf.sh` + `cbm_locus_healed.py`, per isolate and locus): the isolate's registered ONT BAM against its own assembly (`pde_registry.py read-artifacts`), plus the 2b Illumina pulls mapped to that assembly. Reads with a telomeric soft clip give healed junctions; reads without one give uncut spans and a read consensus over the locus. It settles loci that the CEW1-frame layers cannot place, such as a gains.tsv locus next to a site. The join reads the consensus to class such a locus as `nearest_site_allele_in_reads`.
- **Own-assembly canonical layer** (`cbm_own_frame.lsf.sh` array over the 20 isolates, `cbm_own_frame.py ends`/`locate` + `cbm_locus_healed.py`): each of the 12 canonical sites is found in the isolate's own assembly. The search starts from the CEW1 retained flank and matches the motif's retained side (positions 1–17), so a contig that stops at the healed cut still places it. Where the flank gives no motif, as when it lands on a paralogous copy (I-L.1), the isolate's contig ends are aligned to nxOscTipu1.2. The search then runs at contig ends on the site's CEW1 chromosome near the site; this chromosome check separates sites with the same retained side (I-L.1 and V-R.1). The isolate's registered ONT BAM is read there, with no remapping. Healed reads give use; the consensus of all reads gives the retained side up to the cut (`h`); reads without a telomeric clip over all 33 positions give a full allele. It fills canonical cells where the isolate's sequence next to the site keeps reads off nxOscTipu1.2.
- **Relaxed-MAPQ site check** (`cbm_site_relaxed.lsf.sh` array over chosen isolates for one site, `cbm_locus_healed.py` + `cbm_end_junction.py`): for a canonical site that no layer places, all of an isolate's ONT reads are mapped to nxOscTipu1.2 and kept at any MAPQ near the site. It reports whether any read reaches the site, and where the chromosome end instead joins CEW1 sequence: junctions with outer soft clips, the clip length to the telomere, and the sequence next to the telomere compared with the site's retained side. Descriptive only; the join does not read it.
- **Clip assembly** (`cbm_clip_assembly.lsf.sh` array over the same isolates and site, `cbm_clip_assembly.py` names/fetch/scan/tally): the reads clipped at the relaxed check's main junction are fetched whole from the ONT fastqs and assembled (Flye; `--meta`, then the longest-clip read polished with racon, when Flye gives no contig). The contigs are aligned to nxOscTipu1.2 to show where the segment past the junction comes from. The contigs and each read are scanned with the PWM for 33-mers at or above the weakest CEW1 site, and next to each telomere for both halves a healed cut can keep. Positions 1–17 are kept in the canonical orientation; positions 18–33 are kept at a site in the opposite orientation, such as the FAM10 copies. The tally counts reads whose telomere joins either half. Descriptive only; the join does not read it.
- **Family healing check** (`cbm_family_heal.lsf.sh` array over the 20 isolates for one CBM family, `cbm_family_heal.py` pull/classify/summary): each isolate's ONT reads that carry a kept half of the family's 33-mer, or a telomere at an end, are scanned (`cbm_clip_assembly.py scan`) and mapped to nxOscTipu1.2. Each family event is classed as telomere joined to positions 18–33 (reverse orientation), telomere joined to positions 1–17 (canonical orientation), or an intact 33-mer. Events are placed at the nearest family copy and annotated with the chromosome ends the rest of the read reaches, which separates copies with identical flanks. Descriptive only; the join does not read it.
- **Join** (`cbm_isolate_site_matrix.py`, local): one row per (site, isolate) with every layer in its own columns. #347 read calls (`frame_1p2/panscan_1p2.tsv`) and flank status are added. Precedence and codes are in the module docstring. Two coordinate tables: `site_events.tsv`, the cells that differ from CEW1 with the change in nxOscTipu1.2 coordinates (substitutions and ONT deletions/insertions ≥ 50 bp); and `gains.tsv`, isolate loci at or above the weakest CEW1 site that sit away from every CEW1 site. Inputs, parameters and job IDs: `results/UNFROZEN/popgen/break_motif_origin/cbm_isolate_sites/MANIFEST.yaml`; findings: `REPORT.md` there.

Limitations:
- Most assemblies carry only the retained side of a canonical end. A cell without an allele is unknown, not absent.
- Assembly alleles come from uncorrected ONT assemblies: a lost or broken motif in an assembly is an assembly error until reads show otherwise.
- FAM03 and FAM10 copies cannot be told apart by assembly flanks or by the any-MAPQ Illumina consensus; those sites take ONT and Illumina `span20` calls only.
- Spanning ONT reads are scarce, and a consensus of 2–3 reads still carries ONT indel errors in homopolymers.
- Positions are in the CEW1 frame. An isolate-specific insertion longer than the flank windows, or a relocated motif, is not placed.

## Isolate tree and detectability for motif histories (analysis 9)

The genome-wide guide uses the completed, indexed `call_full/joint.vcf.gz` from `lineage_pi_dstat/MANIFEST.yaml`. Run `cbm_history_core_snps.awk` on the decompressed VCF once with `-v require_outgroup=1` for the JU75-rooted analysis and once without that option for the denser ingroup sensitivity analysis. The indexed joint archive predates the CEZ-138 short-read dataset. Use `pde_registry.py read-artifacts --taxon Oscheius_tipulae --isolate CEZ-138 --scope full_reads --reference nxOscTipu1.1 --kind bam` to obtain the existing CEZ-138 ONT BAM and its reference. Pile up the union of the two marker sets using the positions from columns `chrom` and `pos`, with `bcftools mpileup -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP`. Export the marker genotypes with `bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD\t%DP]\n'`.

```bash
b=results/UNFROZEN/popgen/break_motif_origin
python3 scripts/popgen/cbm_history_tree.py \
  --snps scratch/cbm-history/outgroup_snps.tsv \
  --ingroup-snps scratch/cbm-history/core_snps.tsv \
  --extra-isolate CEZ-138 --extra-pileup scratch/cbm-history/CEZ-138.all_pileup.tsv \
  --history "$b/site_history/site_history.tsv" \
  --te-catalog results/UNFROZEN/popgen/te_polymorphism_control/polymorphic_te_loci.tsv \
  --te-genomes "$b/cbm_hunt/inputs/genomes21.tsv" \
  --out "$b/site_history/analysis9"
```

Neighbour joining uses mismatch fractions on shared autosomal core SNPs. The rooted and midpoint trees are guides for testing branch placements, with branch lengths in units of mismatches per selected SNP. The autosomal jackknife tests sensitivity to chromosome choice. Subtelomeric haplotypes can have a different local ancestry from the guide tree. Site-level polarity from the outgroup requires a callable JU75 ortholog.

`motif_tree_summary.tsv` and `motif_tree_edges.tsv` describe the minimum-change histories for physical CEW1 loci. A plausible edge occurs in at least one optimum. A forced edge changes in every optimum on that tree. The read analysis accepts full motif calls for separately resolvable copies and read-spanned deletions at the reference position. The expanded analysis also admits uniquely assigned windows and assembly calls. Family-level and partial sequence calls, low PWM scores, and nondetection of healing leave the physical locus unresolved. A local deletion can be well supported even where the tree leaves more than one branch possible. CEZ-047 V-L.1 stays unresolved because its reads carry both the deletion and an intact allele. Mapping gains at non-reference positions requires a catalogue of orthologous recipient positions across the panel.

`detectability_audit.tsv` intersects the assembly panel with the isolate tree. For TE structural variants, a detected alternate allele and the CEW1 reference allele are the supported states. Unlisted carriers are unresolved. The TE catalogue was ascertained from polymorphic loci. A comparable turnover estimate needs reference and alternate calls plus the callable opportunity set, including invariant TE loci, in the same subtelomeric compartment. It also needs calibrated sensitivity for breakpoint size, repeat mappability, and germline coverage and a separate opportunity set for newly occupied sites.

For a candidate relocation, `cbm_history_relocation_reads.py` selects whole reads with continuous own-assembly alignments across the specified interval. Use `--allow-telomeric-clip` when the interval to be bridged lies on the retained side of a healed cut. Map the full reads and the assembly windows against the whole corrected CEW1 genome and retain alternative placements. Use the corrected INSDC-frame ONT BAMs from the `popgen_insdc_end_diagnosis` entries returned by `read-artifacts`, and get carrier coordinates from `gbe_grs_review/candidate_switch_evidence.tsv`. The DF5103 bridge supports the V-L-like segment joining chromosome I. A short best-hit window at CEZ-083 V-L has several subtelomeric homologues, and its apparent donor depends on window length. Source-copy identification, insertion polarity, target-site duplication and an age bracket require additional flank evidence.

### Matched structural-loss pilot (analysis 9c)

`cbm_matched_loss_catalog.py` starts from CEW1 motif positions and the same nxOscTipu1.1 Earl Grey annotation used in `site_relations`. The catalogue includes classified and unclassified elements at nearby positions, including invariant instances. Earl Grey fragments in the same annotated insertion are grouped, and features that overlap a motif are excluded from the TE controls. The pilot measures full physical deletion of the reference interval. Substitution and partial deletion can affect motif activity separately.

`cbm_matched_loss_fetch.sh` reads a BAM manifest and streams targeted counts from the existing indexed Farm22 BAMs. Use the `delfies_ont` whole-ONT alignments to nxOscTipu1.1 for the wild isolates and the registered CEW1 ONT alignment to nxOscTipu1.2 for the reference control. Check the DF read accessions against the corrected `gbe_grs_review/isolate_accession_crosswalk.tsv`. The CEW1 alignment header records the destination BAM name because the reads were streamed. The manifest takes `isolate`, `frame`, `bam`, `index`, and `header_token`. The optional corrected-frame recheck uses `popgen_6a/cbm_variant_table/ont` and is scoped to the four priority motif loci.

`cbm_matched_loss_calls.py` requires a single primary read with aligned flanks for either allele. For a deletion, the flanks must anchor the actual CIGAR deletion, which can extend beyond the focal interval. Conflicting alleles are tracked separately. Downsampling uses a deterministic read-name hash. `cbm_matched_loss_flanks.py` checks uniqueness of the reference anchors against the whole corrected CEW1 genome and supplies a separate mappability sensitivity input.

`cbm_matched_loss_report.py` counts an at-risk terminal opportunity where the focal isolate is callable and the two nearest sampled sister groups support the intact state. It pairs motif and TE opportunities on the same terminal branch, chromosome end and compartment. The near-boundary sensitivity admits loci on both sides of a cut. `co_deleted_features.tsv` identifies motif and TE calls sharing the same read-supported deletion interval. The pilot estimates how much matched evidence is available. A comparative rate requires replication across independent deletion events and a joint assessment of both gain and loss detectability for broader turnover.

The IV-L and V-L rescue uses `cbm_native_loss.py anchors` to export the corrected CEW1 arm windows. Align those windows against each full native assembly with `minimap2 -cx asm20 --eqx -N 15 -p 0.65` and prefix each assembly's PAF with `@@<isolate>`. Use `project` to retain two-flank models on the contig and in the orientation of the unique proximal arm anchor. `cbm_matched_loss_fetch.sh` accepts these projections in `native` mode with a BAM manifest whose sixth column gives the verified native assembly path. The source BAMs come from the registry's `issue353_cbm_hunt/ont_bam` entries. The model calls are physical interval states supported by spanning reads. In a fragmented or rearranged arm, the same-contig condition can leave an otherwise real deletion unresolved.

`cbm_loss_junction_models.py` also tests previously reported breakpoint sequences. It appends the proposed deletion haplotypes to the entire corrected CEW1 reference and remaps full reads from the targeted ONT archives. The follow-up adds reads from the full `delfies_ont` alignments at the provisional CEZ-138 IV-L.3 and the V-L.3 cases. Read IDs are deduplicated within each isolate and locus. A diagnostic read must align across both sides of a junction and place on the same reference arm in an independent alignment to CEW1. Longer model flanks and the local flank requirement are tested separately. A shared junction sequence supports an allele, while a distinct nested breakpoint in the same sample leaves the number and order of historical events open. The V-L tandem can leave alternative models unresolved even when a read crosses sequence shared by several copies.

## CEW1 CBS-mutant, WT, and CEW1×JU170 instability & cryptic break-site screen (`cbs_instability_aggregate.py`, `cbs_instability_test_hypotheses.py`)

Question (#98, popgen): do CBS/SFE mutants or `CEW1×JU170` crosses exhibit genome-wide TE expansion (H1a), chromosome-arm CNV/exchange (H1b), or motif-less ("cryptic") PDE break sites?

Method:
- 44 WGS BAMs (18 CBS mutants, 5 WT/CRISPR controls, 19 `CEW1×JU170` BSA pools, `JU170_WT_2017`, `CEZ-138`) aligned to `nxOscTipu1.2` (`minimap2 -ax sr` + `samtools 1.20`).
- **Phase 1A** (44 samples): 12-end GRS/flank depth (`Q0` and `Q20`), canonical/distal/flank clipped-telomere counts, 10 kb genome-wide CNV bins, discordant SV junctions, and projected EarlGrey TE-family copy depth; aggregated by `cbs_instability_aggregate.py` into `$TOL/Oscheius_tipulae/analysis/nxOscTipu1.2/pde/cbs_instability/*.tsv` and tested by `cbs_instability_test_hypotheses.py`.
- **Phase 1B** (21 samples: 19 `CEW1×JU170` pools + `CEW1_WT_2017` + `JU170_WT_2017`): fixed `CEW1`-vs-`JU170` SNPs and 50 kb `f_CEW1` flank/arm allele-frequency profiles.
- **Cryptic-site & `II-L` efficiency audit:** all-MAPQ (`Q0`) vs unique-MAPQ (`Q20`) depth profiles, telomere-clipped read clustering (`≥2×` hexamer repeat), and SFE PWM scoring across `X-R`, `X-L`, `I-R`, `II-L`, `Con_X_middle`, and all 12 ends of all 19 mutant/control BAMs. Full findings: `docs/bio/cbs_mutant_cryptic_site_audit.md`.

Limitations:
- `CEW1_PdeSb29_Con_17_19_CCC_2L` in the registered SRA run is an embryo/mixed-stage prep (median `0.615` GRS retention across the other 11 ends), limiting power to detect low-level (~10%) residual PDE at `II-L`.
- Short-read `MAPQ ≥ 20` tracks drop to zero across multi-copy subtelomeric repeats (e.g. distal to `X:51,000` on `X-L`); all-read (`Q0`) depth and `MAPQ = 0` telomere clips are required to resolve paralogous backup SFEs (`X:46,702`, `X:11,282,656`).

## CEW1 motif specificity against matched pseudo-sites

`cbm_permutation.py` tests whether the paper's 33-bp CBM PWM separates the CEW1 break windows on nxOscTipu1.2 from the rest of the assembly more strongly than the same procedure does for matched control windows. For the observed set and for every control set it fits one 33-bp MEME motif (ZOOPS, oriented windows, no `-revcomp`, `-w 33`) to the windows of the 12 canonical sites only, then scores all 25 windows and the two-strand genome outside them. The observed fit reproduces the PWM in `configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme`. The statistic is the weakest score among all 25 windows (12 fitted, 13 not) minus the best score outside them, so it tests both the gap to the genome and the transfer from the 12 fitted windows to the other 13. A positive separation margin and an empirical probability below the decision threshold are required.

Control windows come from the same chromosome arms and match sequence length, GC, annotation-based repeat coverage, and presence of tandem telomere sequence. For families with multiple copies, a shared central sequence from one sampled member is planted in the other members' windows. This controls for the opportunity a set of duplicated windows gives a motif search and preserves the family size distribution. The planted copies model exact shared cores with independently drawn genomic flanks. Repeat coverage refers to the native sampling coordinates, and post-copy GC and tandem telomere status are checked again. The null models an explicit form of duplication and uses the assembled reference as its background. Cleavage at individual copies and experimental activity require their own evidence.

Run with Python, NumPy, MEME 5.5.9 and a C compiler. Use the corrected primary assembly and the CEW1 Earl Grey BED. Pass the coordinate edits to lift a repeat BED that was annotated on 1.1.

```bash
python3 scripts/popgen/cbm_permutation.py NXOSCTIPU1_2.fa EARLGREY.bed OUTPUT \
  --repeat-edits results/UNFROZEN/popgen/break_motif_origin/frame_1p2/inputs/edits_nxOscTipu1.1_to_1.2.tsv \
  --workers 8
```

The run writes the observed PWM, results for each full control search, sampled window coordinates and scores, input checksums, and the empirical tail probability.

## Section-5 checks on the 1.2 motif (`cbm_rescore_1_2.py`)

Question (#98): do the TE-indel control (`te_polymorphism_control.py`, #359) and the read-based motif-conservation scan (`cbm_site_reads.py`, #349) still hold with the 1.2 motif? Both used the 1.1 foci motif and its 23.1743 line.

Method: the scorer and thresholds of `cbm_min_substitutions.py` (its `thresholds.tsv`).
- `te` (Farm22, `cbm_rescore_1_2.lsf.sh`): every indel in the #359 run's `all_svs.fa`, all windows on both strands; the TE call is recomputed from its `svs_vs_te.tsv` with the same rule (one family ≥ 70% of the indel). Reports best score and minimum substitutions to each threshold, for TE and non-TE indels.
- `panscan` (local): the 33-bp read consensus of each isolate × site in `cbm_pan_scan/site_consensus_reads.tsv`, mapped to a site ID by the nearest 1.2 site. The #349 status rule is reapplied with the weakest-site threshold; coverage and paralog statuses are kept.

Limitations:
- `panscan` scores only the 33 bp of the 1.1 window. Where CEW1's own window scores below its 1.2 site score, the 1.1 window is a different register or carries a 1.1 reference error; those rows are `register_shift` and not called. Reads are not realigned to 1.2.
- Identical copies share reads (e.g. `V-L.2`/`V-L.4`/`IV-L.3`), so a consensus can mix copies.
- `te` scans the indel sequence only, not the junctions it creates.
- A call against the weakest-site threshold is a motif-score call; whether a site below it is cut is not tested.
