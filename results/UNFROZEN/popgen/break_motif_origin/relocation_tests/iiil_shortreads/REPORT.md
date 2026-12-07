# III-L short-read tests (issue #98): what replaces III-L.1 in isolates lacking it

All coordinates nxOscTipu1.2 unless marked 1.1. Canonical III-L.1 = III:16,304. Reads: Illumina, 44 isolates, BBDuk pull (k=25, hdist=1) of III:1-100,000, a III:5.0-5.1 Mb control and 66 candidate-SFE slices (+-5 kb), minimap2 -ax sr (LSF 720864 arrays 1-2, 760428 arrays 3-44; MANIFEST.yaml). Depth normalised to the control-slice median of 1-kb MAPQ>=20 windows; zero-depth runs use any-MAPQ reads (MAPQ>=20 is zero across III:1-21 kb in everyone, repeats). Left-end clip junction = >=2 TTAGGC/GCCTAA units within 8 bp of the aligned end.

## 1. Table S6 candidates (`s6_strain_specific_sfes.tsv`, `s6_ref_context_scores.tsv`)
- 113 SFEs have telomere reads in >=1 of the 7 III-L-lacking strains, 0 in CEW1 and CEW1_germ, and in <=3 of 16 other strains: 95 in none, 15 with frequency >=10 ("high").
- Lift 1.1 -> 1.2: pos_1p2 = pos_1p1 + sum(len(alt)-len(ref)) of corrections on the same contig starting before pos_1p1; S6 coordinates are BED (1-based = end). Check: chrIII-L_ref 16300 -> 16304.
- Only two candidates lie in III:1-100,000: common_15 (1.2 III:16,943, JU1094 104.5, one other strain 2.1) and lowFreq_204 (III:14,381, BC4783 0.94). Others are on other chromosomes or >=0.9 Mb from III-L.
- No candidate sequence is CBM-like: best 33-mer in the 51-bp S6 sequence is -11.05 at most (threshold 28.06); only 1 of 113 needs <=5 substitutions. Best 33-mer within +-100 bp in the reference: common_15 -39.66 (8 subs to 28.06; same as the earlier III:16,900 locus), lowFreq_204 -30.62 (8 subs). Family assignment not made here (no copy is a CBM).

## 2. Absent interval at the canonical site (`iiil_absent_intervals.tsv`, `iiil_isolate_summary.tsv`, `iiil_depth_profile.tsv`)
CEW1 has no zero run and 180 left-end telomere reads at III:16,298-16,312. Isolates with the canonical site: zero run starts 15,880-15,891 and ends 16,297-16,302 (GRS side), canonical telomere reads median 12 (0-44, n=31). In the lacking isolates the zero run starts at the same ~15,883 but its right end moves past the site and canonical telomere reads are 0:

| isolate | lineage | zero run (any-MAPQ) | end beyond 16,304 | canonical reads | norm. depth 16.0-17.0 kb |
|---|---|---|---|---|---|
| JU1881 | LL | 15,883-16,352 | +48 | 0 | 0.13 |
| DF5062 | LL | 15,886-16,352 | +48 | 0 | 0.03 |
| JU495 | LL | 15,883-16,360 | +56 | 0 | 0.18 |
| PS320 | LL | 15,883-16,391 | +87 | 0 | 0.11 |
| JU1355 | LL | 15,880-16,449 | +145 | 0 | 0.04 |
| BC4783 | NML | 15,883-16,385 | +81 | 0 | 0.11 |
| JU1094 | NML | 15,880-16,375 | +71 | 0 (24 at III:16,944) | 0.07 |
| DF5111 | SML | 15,883-16,673 | +369 | 0 | 0.02 |
| CEZ-107 | NML | 15,886-16,409 | +105 | 0 | 0.12 |
| CEZ-047 | NML | none | - | 1 | 0.49 |
| CEZ-061 | NML | 15,880-15,910 | - | 2 | 0.45 |
(carriers' 16.0-17.0 kb depth 0.02-0.18 vs 0.25-0.97 elsewhere; JU75 outgroup has a 15,251-17,201 zero run.) Windows 17.0-19.0 kb are also depressed in JU1881, DF5062, DF5111 (0.04-0.36 at 18 kb), several 16.5-19.4 kb zero runs. So the interval absent from the CEW1 sequence is the site plus 48-369 bp to its right (1-kb resolution in the profile, bp-resolution in the zero runs); the zero-run start is shared with non-carriers, so it is not an edge of the loss. CEZ-047/-061 keep 1-2 canonical reads (partial, 0.4-0.6x per the matrix) and no extended zero run.

## 3. Replacement breaks (`iiil_telomere_junctions.tsv`, `iiil_private_junctions.tsv`)
- None of the lacking isolates has a telomere junction in III:600-100,000 with >=2 reads, except JU1094: III:16,944 (GCCTAA clip, 24 reads in the III_L slice, 26 in the overlapping C019 slice; 1 and 4 with MAPQ>=20, so the private-junction table sums 50 over two slices; S6 common_15, 639 bp right of III-L.1; motif -39.66, 8 subs). MAPQ is mostly 0 because the flank is repetitive.
- So for JU1881, DF5062, JU495, PS320, JU1355, BC4783, DF5111, CEZ-107 the III-L break is not within CEW1 III:1-100 kb: the replacement lies in sequence absent from CEW1 [INFERENCE] (needs the assemblies).
- Private internal breaks (>=5 reads, absent in CEW1, <=3 other non-lacking isolates) exist at S6 SFEs but are not III-L: JU1881 III:1,011,258 (unique_02, 44 reads, motif -12.2); DF5062 II:3,468,653 (unique_13, 65); JU495 IV:209,072 (unique_01, 29-33) and X:10,511,369 (unique_03, 32); JU1355 II:7,879,570 (unique_05, 33); JU1094 I:6,439,053, IV:1,316,424; PS320 X:1,419,754, III:2,230,414; BC4783 X:11,288,937/11,289,017, I:8,864,793, X:1,147,251 (`iiil_private_junctions.tsv`, 35 rows). All have closest end L/R but sit 0.17-3.4 Mb from the end; [INFERENCE] they are strain-specific interior breaks, not III-L replacements.
- Dockendorff's BC4783 III-L SFE (lowFreq_204, III:14,381): no BC4783 junction within 5 kb of it with >4 reads (best: III:12,580 and 12,666, 4 reads each, MAPQ 0), not located. JU1094 common_15 is located (III:16,944; 24 reads, same position as their frequency 104).

## Limits
Slice depth is inflated by multi-copy reads (control-normalised values reach 2-4 at repeats); isolate to isolate comparison at the same window is valid. IV slice C043 extends past the contig end (faidx truncated).
