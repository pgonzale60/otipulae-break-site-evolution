# Derived chromosome-end states on the core tree, and 9d callability (#98, section 5 tempo coda)

Inputs, scripts, commands: `MANIFEST.yaml`. Tree = `analysis9/core.nwk` (43 isolates + JU75; JU75 and isolates without an end call are missing). States per isolate and end: `derived_events_states_by_isolate.tsv`. Parsimony: unit-cost unordered (Fitch/Sankoff). Per derived state: carriers 1, all other known isolates 0, root fixed to canonical; fewest total changes, ties broken by fewest 0->1 origins. [INFERENCE] equally parsimonious reconstructions are not enumerated, so `origins_if_no_reversal` (every gain independent, no loss) is the upper bound. Lineage `*` = tree-inferred [INFERENCE] (CEZ-138 NA -> NML as sister of CEZ-144; JU993 excluded -> LL as sister of JU170/PS320).

## 1. Min changes per end (`derived_events_summary.tsv`)
| end | min changes | states with data | isolates with data (of 43) |
|---|---|---|---|
| I-L | 10 | 5 | 43 |
| III-L | 9 | 6 | 42 (CEZ-138 missing) |
| IV-L | 2 | 3 | 40 (CEZ-138, CEZ-144, JU993 missing) |
| V-L | 4 | 4 | 43 |

## 2. Arrangements (`derived_events_by_arrangement.tsv`; canonical rows there too)
| end | arrangement | carriers | mono? | min origins (no-reversal max) | lineage of each origin |
|---|---|---|---|---|---|
| I-L | FAM10 arr.1 I:32,199 | CEZ-047,-138,-144,-156,-263, DF5111, DF5123 | no | 3 (4) | {DF5111,DF5123} SML; {CEZ-047,-156,-263} NML; {CEZ-138,-144} NML* |
| I-L | FAM10 arr.2 I:31,293 | DF5062, JU495 | no | 2 (2) | LL; LL |
| I-L | FAM10 arr.3 I:28,205 | DF5103 | yes (n=1) | 1 | NML |
| I-L | other-unplaced | JU1094, JU1355, JU1796 | no | 3 (3) | NML; LL; LL |
| III-L | A (FAM10 copy) | CEZ-107, JU495 | no | 2 (2) | NML; LL |
| III-L | B (FAM03 X-L) | DF5062 | yes (n=1) | 1 | LL |
| III-L | C (X-L block) | DF5111 | yes (n=1) | 1 | SML |
| III-L | no-site telomere | JU1094 | yes (n=1) | 1 | NML |
| III-L | unresolved | BC4783, JU1355, JU1881, PS320 | no | 4 (4) | NML; LL; LL; LL |
| IV-L | IV-L.1 deletion | DF5123 | yes (n=1) | 1 | SML |
| IV-L | IV-L.1 rearranged allele (break unmoved) | DF5110, JU1094, JU177, JU178, JU2551 | yes | 1 | NML (clade) |
| V-L | shared CEZ arrangement | CEZ-083, -138, -144, -224 | no | 2 (2) | {CEZ-083} NML; {CEZ-138,-144,-224} NML* |
| V-L | DF5110 I-L segment (I:20,996-26,819) | DF5110 | yes (n=1) | 1 | NML |
| V-L | CEZ-061 V-L.1 deletion | CEZ-061 | yes (n=1) | 1 | NML |

Only the IV-L.1 rearranged allele is a multi-carrier clade (one origin). FAM10 arr.1 is the only arrangement whose parsimony is ambiguous (one reversal in the 3-origin solution, 4 origins without reversal). The six assemblies at I:32,199 are not one clade: DF5111/DF5123 are SML, the other five NML.

## 3. Total derived events on the tree (`derived_events_by_class.tsv`; sum of min origins, no-reversal upper bound in brackets)
| class | events | isolate-ends | composition |
|---|---|---|---|
| site loss (deletion) | 2 | 2 | IV-L.1 DF5123; V-L.1 CEZ-061 |
| rearranged-but-unmoved | 1 | 5 | IV-L.1 clade allele |
| copy/relocation | 13 (14) | 19 | I-L 3+2+1, III-L A 2 + B 1 + C 1, V-L shared CEZ 2, DF5110 segment 1 |
| unresolved | 8 | 8 | I-L other 3, III-L unresolved 4, JU1094 no-site 1 |
Total 24 (25) events in 34 isolate-ends. JU1094 no-site (III-L.1 gone, telomere added directly, no motif) is counted unresolved; counting it as site loss gives 3 / 7. Pooled "unresolved" states are heterogeneous; their count is isolates, not shared events.

## 4. Callability in 9d (`derived_event_callability.tsv`, `scripts/popgen/derived_events_callability.py`)
9d rule (`cbm_te_per_copy_turnover.py`): a CBM gain counts only if one kept 1.2 alignment (MAPQ>=20, >=5 kb, 20 assemblies) covers its anchor +-1 kb; a deletion needs both 1 kb flanks anchored on one contig; a site cell needs site +-1 kb covered. Anchors: junction (I-L a, V-L b) or GRS edge (c units).
| event | carriers tested | callable | reason |
|---|---|---|---|
| I-L FAM10 arr.1 I:32,199 | CEZ-047,-138,-144,-156,-263, DF5111, DF5123 | no | kept alignment starts I:32,198-32,841; the 1 kb flank is not collinear (junction in non-CEW1 end sequence). In `cbm_gains.tsv` as non-callable (CEZ-144 not listed) |
| I-L arr.2 I:31,293 / arr.3 I:28,205 | DF5062 / DF5103 | no | alignment starts at the junction (I:31,292 / I:28,204). JU495: no assembly in the 20 |
| III-L A | CEZ-107 | no | alignment starts III:16,942; GRS edge III:16,301 and III:16,943 uncovered. JU495: no assembly |
| III-L B / C | DF5062 / DF5111 | no | alignments start III:18,610 / 19,365; GRS-edge anchor III:16,301 absent from the assembly (B is the non-callable `c_FAM03_III-L` row) |
| III-L no-site (JU1094); unresolved (BC4783, JU1355, JU1881, PS320) | | no | JU1094, BC4783, JU1355, JU1881, PS320 have no assembly in the 20 (JU1094 III:16,944 anchor untestable); break in non-CEW1 sequence |
| IV-L.1 rearranged allele | DF5110 (+4 short-read isolates) | no | not a gain or loss; site present and cut, but IV:39,788 +-1 kb is not in a kept alignment (nearest IV:56,880); JU1094/JU177/JU178/JU2551: no assembly |
| V-L DF5110 segment | DF5110 | no | I:20,984-26,821 alignment is 12 bp from anchor I:20,996; V-L.1 cell: nearest alignment V:30,738 |
| V-L shared CEZ | CEZ-083,-138,-144,-224 | no | alignments start V:30,738-31,296 (V-L.1 not on contig); b anchor IV:11,180,783 lies 0.6 kb past alignment ends (IV:11,180,048-160) |
| CEZ-061 V-L.1 deletion | CEZ-061 | no | left flank not anchored (alignment starts V:30,803); not among the 2 callable 9d deletions |
| IV-L.1 deletion DF5123 | DF5123 | yes | already a 9d loss (numerator) |
| DF5110 III-L FAM03 unit | DF5110 | yes | the single callable gain, already in `cbm_gains.tsv`; not a derived end (III-L.1 intact and healed in DF5110) |
No derived end event is callable and missing from 9d, so there is no rerun: **P_primary is unchanged** (`analysis9d/summary_results.tsv`): CBM 0.0652 per site x isolate (exact 95% CI 0.0135-0.191; 2 losses + 1 gain over 46 callable cells), TE 0.1378 (0.129-0.147), CBM/TE ratio 0.473 (exact CI 0.097-1.39; bootstrap 0-1.67).

## Limits (read counts outward of a somatic end are not site usage and are not used here)
- Kept-alignment files are the Farm22 job 549764 outputs (`$SCRATCH/Oscheius_tipulae/te_per_copy_9d/aln`, CEZ-107 sha256 matches the 9d manifest); the `.fai` copy has a different checksum from the 9d manifest and is used only for compartment labels.
