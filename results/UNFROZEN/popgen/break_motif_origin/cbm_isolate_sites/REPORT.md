# CBM variants in CEW1 and their alleles across 20 *O. tipulae* isolates

#98, analysis 9b (part). Analogue of Hamilton et al. 2016 eLife (*Tetrahymena* Cbs): Table 2 (variant table) and Fig. 4B (site × strain alleles). Method, inputs and job IDs: `MANIFEST.yaml` and `scripts/popgen/README.md`. Where usage is cited, it comes from `../site_history/site_history.tsv` (9a).

## 1. CEW1 variant table (`variant_table.tsv`)

Each of the 25 sites contributes its best 33-mer under the nxOscTipu1.2 PWM. The 17 distinct sequences give the consensus `TTTTTTTAGGTTTGGGCTCGGCCGAAGCCYAAA`.

- **No site matches the consensus exactly.** Substitutions per site range from 2 (I-L.1, V-R.1) to 15 (II-R.1), median 9. Where *Tetrahymena* Cbs carry 0–3 changes from one consensus, the CBM is a degenerate family.
- **Twelve positions do not vary across the 17 sequences:** 6, 9, 10, 15–17, 21–23, 28, 29 and 31. All but two lie in the core `GG…GGC…GCC…CC`, which pairs i ↔ 38−i around position 19 (9↔29, 10↔28, 15↔23, 16↔22, 17↔21). The core is an inverted repeat; the variable positions sit in the AT-rich arms.
- **Copy families:** FAM03 has 6 identical copies (I-L.3, III-R.2, V-R.2, X-L.2, X-L.3, X-R.2), all at the weakest score. FAM10 (IV-L.3, V-L.2, V-L.4) and FAM06 (II-R.1, II-R.2, IV-L.2) have 3 copies each. FAM12 (V-L.1, V-L.3) and FAM02 (I-L.2, X-L.1) have 2 each.

## 2. Site × isolate alleles (`site_x_isolate.tsv`, `isolate_alleles.tsv`)

Calls come from these layers, in order of precedence:
- **ilmn:** Illumina pairs that span the site 33-mer ±20 bp, at MAPQ ≥ 20 and with no telomere in the read. These are germline (uncut) alleles. Each isolate's read set comes from one run (LSF 252371; CEZ-138 LSF 480491; DF5062, both its datasets, from the 2b run).
- **asm:** the allele read between the contiguous CEW1 flanks in each isolate's assembly.
- **locus:** an isolate PWM locus placed at the site by its own flanks.
- **ont:** the consensus of ONT reads aligned across the site ±200 bp at MAPQ ≥ 20.
- **own:** canonical sites only. Each isolate's registered ONT BAM on its own assembly, read at the site located there by its retained side, motif positions 1–17 (`cbm_own_frame.py`, LSF 291684). The search starts from the CEW1 flank hit, or from a contig end aligned to the site's chromosome when the flank gives no motif. It gives a full allele only from ≥ 2 reads without a telomeric clip over all 33 positions, and a partial consensus (healed reads included) otherwise.
- **h:** a partial consensus, healed reads included, used when nothing spans the site: Illumina first, else own-assembly ONT. It needs ≥ 12 called motif positions, all CEW1.
- **reads:** the #347 Illumina panscan calls.

An assembly allele is dropped wherever Illumina reads call the CEW1 base at one of its substituted positions. Codes are listed in the `cbm_isolate_site_matrix.py` docstring. Isolates run SML (DF5111, DF5123), LL (DF5062), then NML; CEZ-138 has no lineage assignment.

```
site     DF5111 DF5123 DF5062 CEZ-010 -047 -061 -077 -083 -107 -119 -138 -144 -156 -166 -224 -253 -263 -274 DF5103 DF5110
I-L.1*   .      >      >      >       >    h    a    h    >    h    >    >    >    a    h    h    >    >    .      ~
I-L.2    >      h      a      >       =    >    >    ~    >    >    >    >    =    >    >    >    >    >    h      =
I-L.3    >      >      >      .       .    .    .    >    .    <    >    .    .    .    .    .    .    .    .      >
I-R.1*   h      =      >      h       =    h    =    h    =    h    =    >    =    =    >    h    h    h    =      .
II-L.1*  h      ~      a      h       =    =    =    =    h    =    o    =    =    =    h    h    h    h    =      =
II-R.1*  =      =      =      =       =    >    =    =    ~    =    ~    =    =    =    >    =    =    =    >      h
II-R.2   =      a      >      .       a    >    >    b    c    .    >    >    >    a    .    .    >    a    a      a
III-L.1* .      h      .      >       =    =    =    =    >    =    h    h    =    =    =    h    =    h    =      =
III-R.1* a      =      =      ~       =    h    =    h    =    =    h    =    =    =    h    h    h    x    o      h
III-R.2  >      >      >      .       .    .    .    >    .    .    >    .    .    .    .    .    .    .    .      .
IV-L.1*  =      D      =      >       =    =    h    h    h    =    h    h    h    =    h    h    h    h    h      h
IV-L.2   >      =      >      .       =    =    h    >    a    .    >    =    h    =    .    .    .    =    =      =
IV-L.3   =      >      =      >       <    >    D    >    D    <    >    D    <    D    >    <    >    o    >      .
IV-R.1*  ~      x      =      =       =    h    =    a    =    h    b    >    =    =    h    >    =    c    >      h
V-L.1*   =      =      =      h       ~    D    h    >    x    h    >    >    o    =    >    ~    h    h    h      >
V-L.2    >      >      a-     >       =    >    >    o    >    <    >    >    =    <    >    <    >    >    >      .
V-L.3    >      h      D      >       D    >    h    o    >    >    >    >    D    h    >    h    >    >    h      <
V-L.4    ~      =      a-     =       =    =    =    ~    =    .    =    =    =    =    >    =    =    =    =      .
V-R.1*   =      =      =      h       =    =    =    h    ~    h    h    =    =    =    h    h    =    a    =      =
V-R.2    >      >      >      .       .    .    .    >    .    .    >    .    .    .    .    .    .    .    o      <
X-L.1*   =      h      =      h       =    >    =    >    >    >    >    >    =    =    >    >    =    >    =      h
X-L.2    >      >      >      .       .    .    .    >    .    .    >    .    .    .    .    .    .    .    .      >
X-L.3    >      >      >      .       .    .    .    >    .    .    >    .    .    .    .    .    .    .    .      >
X-R.1*   ~      =      =      h       =    h    =    h    =    a-   =    =    =    =    h    h    h    h    =      =
X-R.2    >      >      o      .       .    .    .    >    .    .    >    =    .    .    .    .    .    .    .      >
```
`*` marks a canonical site.

**Findings**
- **Sequence is called at 266 of 500 cells.** Of these, 132 are `=` (CEW1 allele) and 21 carry one of 15 variant alleles at 11 sites. The rest are 80 `h` (61 Illumina, 19 own-assembly ONT), 13 `~`, 9 `D`, 8 `o` and 3 `x`. Where a site is read, the CEW1 allele dominates, as Hamilton et al. found for Cbs across strains.
- **12 of the 15 variant alleles score at or above the weakest CEW1 site, 28.06.** The exceptions:
  - X-R.1 a in CEZ-119 (21.83). Its changes sit at positions 23, 32 and 33, past the cut, and a single uncut ONT read is the only read that reaches them (§5).
  - DF5062's FAM10 allele 16G>A (26.79), listed at both V-L.2 and V-L.4 (`a-`). The FAM10 copies share their flanks, so the pairs cannot be assigned to one copy; DF5062 pairs also read the CEW1 FAM10 allele (48 pairs at IV-L.3).
- **Illumina found four alleles the assemblies did not call. ONT had already shown III-R.1 a and IV-R.1 c, below the ONT acceptance rule, and ONT and #347 reads the DF5062 FAM10 allele:**
  - I-L.1 a (25C>T) in CEZ-077 and CEZ-166 is the V-R.1 sequence at I-L.1.
  - III-R.1 a (20G>A, 50.41) in DF5111.
  - IV-R.1 c (18C>G, 28.55) in CEZ-274, 21 ONT reads.
  - FAM10 a (16G>A, 26.79) in DF5062, 7 and 35 pairs at the V-L.2 and V-L.4 positions.
- **II-R.2 a is the IV-L.2 sequence, and II-R.2 tracks IV-L.2 within an isolate.**
  - II-R.2 a (25C>T, 26T>A) occurs in 6 isolates: SML (DF5123) and NML (CEZ-047, CEZ-166, CEZ-274, DF5103, DF5110). It is identical over all 33 bp to CEW1 IV-L.2, its FAM06 sibling, and Illumina spanning pairs confirm it in CEZ-166, DF5110 and DF5123.
  - In CEZ-107, II-R.2 c and IV-L.2 a are the same sequence: IV-L.2 with 7T>A, 8A>G. Within an isolate the two copies move together, which looks like gene conversion between FAM06 copies [INFERENCE].
  - II-R.2 b (CEZ-083) is a with 26A>G.
- **Two canonical sites are deleted outright, and in both cases the site is not used:** DF5123 IV-L.1 and CEZ-061 V-L.1. A missing break at these two means a missing site, not an unused one. Coordinates are in §3.

## 3. Where sites were lost or gained (nxOscTipu1.2 coordinates)

`site_events.tsv` has one row per cell that differs from CEW1, with the change in nxOscTipu1.2 coordinates:
- A substitution is written `contig:pos:<motif pos><CEW1>><isolate>`.
- An ONT deletion is written `D:contig:first-last:len:x<reads>`. Every distinct breakpoint is listed, most-supported first. ONT breakpoints can shift a few bp between reads in repeats, so the modal one is the call.
- `*_allele_refuted_by_reads` rows give the bases where an assembly allele disagrees with the Illumina reads.

Each row also carries the isolate assembly locus.

**Losses by deletion** (ONT spanning reads; `D`):

| site (CEW1 33-mer) | isolate | deleted in nxOscTipu1.2 | reads | 9a usage |
|---|---|---|---|---|
| IV-L.1* IV:39774–39806 | DF5123 | IV:34872–42666 (7,795 bp) | 7/7, same breakpoints | not detected |
| V-L.1* V:30654–30686 | CEZ-061 | V:30364–30779 (416 bp) | 9/11 exact, 2 within 11 bp | not detected |
| V-L.1* | CEZ-047 | V:30364–30779 (same deletion) | 2/6; the other 4 are intact | not detected |
| IV-L.3 IV:26240–26272 | CEZ-077, CEZ-107, CEZ-144 | IV:25933–26710 (≈778 bp) | 2, 2, 3 | not detected / CEZ-107 top non-canonical |
| IV-L.3 | CEZ-166 | IV:25934–30732 (≈4.8 kb); 2 reads ≈778 bp | 9 | not detected |
| V-L.3 V:25753–25785 | DF5062, CEZ-047, CEZ-156 | right end V:26047–26053; left end 23517–25668 varies by read | 13, 4, 4 | family-level |

- **CEZ-061 and CEZ-047 share the V-L.1 deletion exactly, so it is one event.** CEZ-047 carries it in 2 of 6 spanning reads, so the isolate is polymorphic for presence of the canonical V-L.1 site [INFERENCE: mixed or heterozygous culture].
- **The ≈778 bp IV-L.3 deletion is one event (IV:25933–26710) in four NML isolates.** CEZ-166 also carries a longer 4.8 kb allele with the same left end.
- **The V-L.3 deletions share a right end but not a left end.** The left end falls in the FAM10/FAM12 repeat block (V-L.4, V-L.3 and V-L.2 lie within 5 kb, V:21220–26143), so the alignment cannot fix it.

**Losses by substitution or assembly break:** `site_events.tsv` has:
- 21 substitution rows with per-base coordinates, e.g. II-R.2 a = II:9006309 C>T and II:9006308 T>A in 6 isolates;
- 3 `broken_in_assembly` rows with no read-based call;
- 21 rows where reads refute an assembly allele.

**Candidate gains** (`gains.tsv`): isolate PWM loci at or above 28.06 that sit more than 300 bp from every CEW1 site.

| placed on nxOscTipu1.2 | allele | isolates | class / note |
|---|---|---|---|
| I:32436, 5.3 kb inward of I-L.1 | V-R.1 sequence (48.29) | CEZ-077 | `allele_of_nearest_site`: Illumina pairs spanning I-L.1 carry this exact 33-mer (I-L.1 a), so it is I-L.1 placed 5.3 kb off by its flank |
| I:32436 | same (48.29; CEZ-010 39.22, 1 sub) | CEZ-119, CEZ-010 | `candidate_gain` by rule; the contig-end placement (§4) puts I-L.1 on these loci, with 60 and 26 healed ONT reads, so it is I-L.1 |
| X:51165, 0.7 kb from X-L.1 | FAM02, 6 mismatches (31.69) | CEZ-047 | `nearest_site_allele_in_reads`: reads on CEZ-047's own contig carry the CEW1 X-L.1 allele here; the 6 mismatches are a 1-bp assembly deletion |
| III:12958 / I:8864235 | FAM06 = II-R.2 a / IV-L.2 (38.26) | CEZ-138 / CEZ-083 | flank placement ambiguous |
| V:23546 / IV:28269 | FAM10 variant (29.09) | CEZ-156 / CEZ-263 | ambiguous / 2 kb from IV-L.3 |
| IV:7783577 | FAM09-like (30.4) | CEZ-138 | chromosome interior |

- **The earlier I-L "FAM13 gain" is I-L.1 itself.** I-L.1 in CEZ-077 and CEZ-166 carries 25C>T, which makes it identical to CEW1 V-R.1. CEZ-119 has the same 33-mer at its own-assembly I-L.1, and CEZ-010 has it with one more change (23C>T). There is no evidence of a new site at I:32436.
- **The CEZ-047 "X-L.1 copy" is X-L.1 itself, and CEZ-047 uses it.** The reads were mapped to CEZ-047's own contig `JASJZQ010000008` (`cbm_locus_healed.lsf.sh`; per-read tables in `inputs/locus_healed/CEZ-047/`). There they carry an extra C in the `GCCTAAGC` run: 50 of 56 ONT reads and 5 of 5 Illumina reads. With that C, the consensus is the CEW1 X-L.1 33-mer. The assembly dropped one base, which put the allele 6 mismatches from X-L.1, outside the 5-mismatch site rule. Healed reads join telomere repeats at contig 53114–53132: 63 ONT reads (all MAPQ ≥ 20) and 6 Illumina reads. Only 2 ONT reads span the locus uncut. The telomere is added inside the motif's own `GGCTTAGGCC` (positions 9–18), so the exact base of addition is not resolved. The X:51165 placement and the HAL lift (contig 52867, no reads end there) were both off by the flank projection. DF5123's FAM02 locus near X-L.1 has the X-L.1 sequence and no call at the site (`same_family_near_site`).
- **Gain coordinates are ±300 bp.** A one-flank projection lands within a few hundred bp; the I-L.1 case shows it can miss by kb when the flank carries an indel.

## 4. What the read passes added

| | cells | asm + locus | + ONT | + Illumina | + own-assembly ONT |
|---|---|---|---|---|---|
| all | 500 | 106 | 169 | 247 | 266 |
| canonical (12 sites) | 240 | 87 | 117 | 180 | 199 |
| FAM03 + FAM10 copies | 180 | 0 | 27 | 31 | 31 |

- **Illumina spanning pairs give 88 germline site alleles in all 20 isolates** (≥ 1 site in 18; CEZ-119 and CEZ-224 none). DF5062 comes from the 2b run (both datasets, same targets); CEZ-138 from its Illumina run SRR24686406, registered on 2026-12-03 (LSF 480491).
  - They match the assembly allele in 15 of 20 asm cells and 35 of 38 locus cells. Every mismatch is a broken assembly 33-mer, a FAM10 copy, or CEZ-156 I-R.1 (§5).
  - They match the ONT allele in 33 of 43 cells. The 10 mismatches come from 2–5-read ONT consensuses, which supports keeping ONT as a fill layer.
  - The CEZ-138 reads refute its III-R.1 locus allele (b, 29.01; the germline reads give CEW1 at 24, 27, 28 and 31) and its X-R.1 assembly allele. The DF5062 reads refute its III-R.1 assembly allele.
- **ONT rescues 7 assembly `x` cells.** In III-L.1 CEZ-077, III-R.1 CEZ-047, V-L.1 DF5111, V-R.1 DF5103, and X-R.1 in CEZ-047 and CEZ-138, the spanning reads carry the CEW1 allele. At II-R.1 CEZ-107 they are within 1 edit of it. At DF5111 V-L.1 the assembly carries `TAGGCTTAGGCTTAGGCT` at the site, a healed somatic end. All 7 sites are used (9a), so these were assembly errors, not losses.
- **`h` cells read the uncut side of the motif.**
  - In 30 of the 61 Illumina `h` cells, the reads, healed set included, stop after motif position 17–18. They carry the CEW1 sequence up to there.
  - Positions 19–33 sit on the eliminated side and are not seen in somatic DNA.
  - The healing point is the centre of the core inverted repeat (around position 19, §1).
- **Own-assembly ONT fills 19 canonical cells, all `h`:** I-R.1 7, I-L.1 5, IV-R.1 4, II-L.1 2, X-L.1 1. It runs on each isolate's registered ONT BAM (no remapping) at the canonical site located in its own assembly. It reaches cells the nxOscTipu1.2 layers miss because the isolate's sequence next to the site differs from CEW1, so reads there do not align to nxOscTipu1.2. Two checks:
  - Where another layer already calls the cell, the own-assembly reads agree with it at positions 1–17 in 105 of 107 located cells. The two exceptions are V-R.1 CEZ-274 (the read consensus is shifted 1 bp in the leading poly-T run) and IV-R.1 DF5123 (`x`).
  - Past position 17 they often disagree with Illumina, because healed and somatic sequence follows the cut. They therefore fill only `h` cells. Uncut reads rarely cover all 33 positions: there is a full own allele in 9 cells, all already called by other layers.
- **Canonical cells with sequence now:** I-L.1 8 (was 3), X-L.1 11, V-L.1 15, I-R.1 16 (was 9); the other 8 sites have 16–20.
  - **I-L.1 is placed by its motif at chromosome I contig ends.** Its CEW1 retained flank misleads in most isolates: the best hit lies about 1.1 Mb into a long contig, with no I-L.1 retained side within 3 kb, 0–1 healed reads and 9–62 uncut reads [INFERENCE: a paralogous copy of the flank]. In CEZ-107, -224, -253 and -274, the contig end that carries I-L.1 aligns to CEW1 only from I:32202, 5 kb inward of the site, so the flank region is absent or diverged there. The contig-end anchor (`cbm_own_frame.py`, flank_side `end`) aligns every contig end to nxOscTipu1.2 and searches chromosome I contig ends near the site for the retained side. It places I-L.1 in 11 isolates, and DF5110 is already placed by its flank:
    - Each placed locus has 4–127 healed ONT reads.
    - In the assembly, positions 1–17 are CEW1 in 9 of the 11. CEZ-083 differs at 15–17, which its reads leave uncalled. CEZ-144 has 3 mismatches in a telomere-like run, and its 4 healed reads are the weakest evidence of use.
    - The assembly reaches 0.8–12.8 kb past the motif in 9 of them; CEZ-224 and CEZ-253 start at motif position 15.
    - Five become `h`: CEZ-061, -083, -119, -224 and -253. CEZ-010, -107 and -274 stay `>`, because their reads differ from CEW1 past position 17; so does CEZ-144.
    - I-L.1 is not placed in 8 isolates: CEZ-047, -138, -156, -263, DF5062, DF5103, DF5111 and DF5123. In CEZ-138 and DF5123 the chromosome I contig start aligns to CEW1 I:14.8 kb, outward of the site, yet no 33-mer within 3 kb of the projected site has ≤ 3 retained-side mismatches.
    - **ONT reads at any MAPQ do not reach I-L.1 in these 8** (`inputs/relaxed/<isolate>/I-L.1.ends.tsv`, LSF 298726). All ONT reads were mapped to nxOscTipu1.2 and kept at any MAPQ within 30 kb of the site. No read overlaps the I-L.1 33-mer in any of the 8. Instead, 20–62 reads per isolate (all but one at MAPQ ≥ 20) end at one junction 1–5 kb inward, each with a soft clip of non-CEW1 sequence on the outer side:
      - I:32199 in CEZ-047, -138, -156, -263, DF5111 and DF5123. The telomere sits 2.96 kb out in the four CEZ isolates and 12.4–14.1 kb out in DF5111 and DF5123.
      - I:31293 in DF5062, with the telomere 16.2 kb out (in the 11 of 48 clips long enough to reach it).
      - I:28205 in DF5103, with the telomere 69 bp out in 55 of 62 reads.
      - Next to the telomere, the clips of the seven isolates other than DF5103 start `GCCGAAACCCAA`. Their best 17-mer there is 4 mismatches from the I-L.1 retained side, and DF5103's is 8. Neither meets the ≤ 3-mismatch rule, so the 8 cells stay unknowns.
      - [INFERENCE] In these isolates the CEW1 sequence outward of the junction, I-L.1 included, is absent or too diverged to map. Their chromosome I left end is a different, non-CEW1 segment, and its healed end is not an I-L.1 copy.
    - **Past the junction, chromosome I ends at a FAM10 site cut in the opposite orientation** (`inputs/relaxed/<isolate>/I-L.1.clip_{contigs.fa,contigs.paf,scan.tsv}` and `I-L.1.read_{scan,tally}.tsv`; assembly LSF 344512 and 349626, scans LSF 354387). The reads clipped at the junction (22–68 per isolate) were assembled with Flye. DF5062's 60 reads gave no Flye contig, so its contig is the longest-clip read polished twice with racon. Each contig runs from chromosome I across the junction, and its alignment to nxOscTipu1.2 shows pieces of other chromosome ends:
      - CEZ-047, -138, -156, -263: a multicopy repeat of about 120 bp, then III:17.2–18.4 kb, inward of III-L.1 (sequence CEW1 keeps). CEZ-138 continues into V:19.1–23.3 kb, and CEZ-047 and CEZ-263 into the repeats at the left ends of IV and X.
      - DF5111 and DF5123: the same mosaic (X:11.14 Mb, V, IV:11.04 Mb over 5.8 kb, III:1.53 Mb), ending in V:21–28 kb (DF5111) or IV:26–28 kb (DF5123). DF5123 also has 44 bp of I:26971–27015, outward of I-L.1.
      - DF5103: V:21–28 kb and IV:26–28 kb. DF5062: I:27317–28781, which stops about 110 bp short of I-L.1, then V:8.23 Mb and V:21–28 kb.
      - V:21–28 kb and IV:26–28 kb hold the three identical FAM10 copies V-L.4, V-L.2 and IV-L.3, outward of V-L.1 and IV-L.1 in CEW1. They lie on the + strand at left ends, so motif positions 18–33 face inward, the reverse of every canonical site. The telomere-proximal V alignment in DF5103 and DF5111 stops at V:21252 and V:21247, the last bases of V-L.4. The contig then carries FAM10 positions 21–33 (1–2 mismatches) and the telomere: telomere replaced positions 1–20. CEZ-156's contig ends the same way. Its kept half has 2 mismatches and ties FAM10 with FAM05 (II-L.1), but positions 21–32 match FAM10 exactly. This is the `GCCGAAACCCAA` next to the telomere in the read clips above; read against positions 1–17 it scored 4–5 mismatches.
      - In the junction reads (`read_tally.tsv`), the telomere joins a FAM10 kept half (positions 18–33, ≤ 3 mismatches and fewer than to telomere repeat) in 2–15 reads per isolate, all 8 included. No read joins telomere to positions 1–17 of any site. Most other telomere-carrying reads go uncalled because their best 18–33 match lies more than 10 bp from the detected tract boundary [INFERENCE: read errors in the telomere move that boundary]. One or two reads in CEZ-138, -156 and -263 carry an intact FAM10 33-mer, as does the CEZ-138 contig (35.86, in the V:19–23 kb stretch).
      - The CEZ-047 and CEZ-263 contigs end in IV and X terminal repeats and telomere, with no FAM10 there, and the DF5062 and DF5123 contigs carry no telomere [INFERENCE: these assemblies follow the minority of reads that run past the cut, as the intact-FAM10 reads do].
      - [INFERENCE] In all 8 isolates, the somatic left end of chromosome I is made at a FAM10 CBM on a segment shared with the V-L and IV-L subtelomeres. It is cut and healed like a canonical site, but in the opposite orientation. I-L.1 itself is never observed, so the 8 cells stay unknowns. Which arrangement is ancestral, CEW1's or these isolates', is not known.
  - **X-L.1:** in 6 isolates (CEZ-061, -107, -119, -144, -224, -253) the assembly starts inside the motif, with only positions 1–8 on the contig. 21–71 healed reads join telomere there, so X-L.1 is cut within positions 9–17 and used (`site_history`). Eight positions are below the 12 needed for `h`. In CEZ-083 the assembly carries telomere from position 18, and CEZ-274 has an assembly indel; their reads leave CEW1 at positions 18 and 19–20.
  - **I-R.1:** 4 cells are left. DF5062 has 11 positions on its contig, CEZ-144 and CEZ-224 reads differ from CEW1 past position 17, and DF5110 has no mapped flank.
  - The contig-end anchor also places IV-L.1 in 14 isolates and V-L.1 in DF5111 where their flanks gave no motif. This adds IV-L.1 CEZ-138 (`h`).
- **FAM10 is cut and healed in the reverse orientation across isolates, not only at the I-L junction** (`family_heal/FAM10/summary.tsv`, per-read `family_heal/FAM10/<isolate>/FAM10.events.tsv`, LSF 358173 and 360028). Each isolate's ONT reads were pulled if they carry a kept half of the FAM10 33-mer exactly or a telomere at an end. They were scanned for telomere joined to either half and for the intact 33-mer, and mapped to nxOscTipu1.2:
  - 142 reads in 15 of the 20 isolates join telomere to positions 18–33, keeping the inward side at these left-end copies. Four reads (CEZ-107, -166, -253, -274, all at V-L.4) join it to positions 1–17. CEZ-010, -061, -077, -253 and DF5110 have no reverse-healed read; 168 reads across the isolates carry an intact FAM10 33-mer.
  - In the 8 isolates without I-L.1, most anchored reverse-healed reads continue into chromosome I (anchor_ends `I-L`) or into the mosaic pieces of §4. The kept half reads `…CCCAAG` (33 G) in the CEZ isolates and places at III:14–18 kb; in the DF isolates it reads `…CCAAT` and places at the V-L.2/V-L.4 or IV-L.3 copy. CEZ-138, DF5062 and DF5111 also have reverse-healed reads at the V-L FAM10 block that do not reach chromosome I.
  - 7 of the 12 isolates with I-L.1 also have reverse-healed FAM10 reads: CEZ-083 10, CEZ-107 7, CEZ-144 12, and CEZ-119, -166, -224 and -274 1–2 each. They place at V-L.2, V-L.4 and IV-L.3. Most carry no other MAPQ ≥ 20 alignment, because the V-L FAM10 block is repeated; those that do continue into the III-L, II-L/II-R, V-L or I-R ends. CEZ-144 also has 3 reverse-healed reads continuing into I-L with the CEZ `…CCCAAG` half [INFERENCE: CEZ-144 carries both chromosome I left-end arrangements, matching its weak I-L.1 placement].
  - [INFERENCE] FAM10 copies are used as somatic ends in most isolates, nearly always with the telomere on the positions 1–17 side. V-L.2 and V-L.4 have identical flanks for several kb, so reads rarely tell them apart (the motif's own alignment has MAPQ ≥ 20 in 38 of the 142 events).
- **FAM03 and FAM06 run through the same check** (`family_heal/{FAM03,FAM06}/summary.tsv` and per-read events, LSF 415931 and 415932, 20/20 each):
  - **FAM06 (II-R.1 canonical; II-R.2 and IV-L.2 in reverse orientation to their ends).** II-R.1 is healed in the canonical orientation in all 20 isolates: 222 reads, telomere joined to positions 1–17, 4–20 per isolate. It has 1 reverse-healed read (CEZ-274). II-R.2 (43 reads in 11 isolates) and IV-L.2 (27 reads in 7 isolates) occur only as intact 33-mers, with no healed read in either orientation. The 3 other reverse-healed FAM06 reads place at no FAM06 copy (I:0.03 Mb, II:0.03 Mb, X:11.18 Mb).
  - **FAM03 (6 copies, all non-canonical, all in reverse orientation to their ends).**
    - 39 healed FAM03 reads, all reverse-healed: telomere joined to positions 18–33. No read joins the telomere to positions 1–17.
    - 34 of the 39 are in DF5062 (18) and DF5111 (16), at X-R.2, X-L.3, X-L.2 and III-R.2. 4 of the 39 have MAPQ ≥ 20 at the motif, so the copy is placed by the rest of the read. Anchored reads reach III-L, III-R, IV-L or X-L.
    - DF5123, CEZ-083 and CEZ-166 have 1 reverse-healed read each, at no FAM03 copy.
    - Intact FAM03 33-mers are almost absent: 4 reads, in DF5062 and DF5111. The other 18 isolates have no ONT read carrying an intact FAM03 33-mer. [INFERENCE: FAM03 copies are diverged, absent or uncovered there; `site_x_isolate` has no FAM03 sequence for them (`.`).]
    - **The FAM03 unit is in 5 of the 20 germline T2T assemblies, never at a CEW1 FAM03 position** (`../site_relations/fam03/flank_blast_{calls,unit_loci,hits,queries}.tsv`, `cbm_fam03_flank_blast.py`, LSF 495866). Each CEW1 copy was blasted as one window: 2 kb distal flank, the 5.1 kb unit, 2 kb interior flank. CEW1 itself calls all six copies `present` with their own 33-mers.
      - **Near-complete units** (≥ 85% coverage, ≥ 85% identity) sit at contig tips of other ends: CEZ-083 IV-L, CEZ-138 I-L, DF5062 III-L and DF5110 III-L, plus DF5111 I-R (about 10 kb from the tip; partial units also start its X contig and end a 2.5 Mb V contig). CEZ-077 and CEZ-119 have about a fifth of a unit. The other 13 assemblies have no unit sequence.
      - **Their 33-mers differ.** DF5111 I-R carries FAM03 33-mers identical to CEW1's. CEZ-138 I-L carries one with 2–3 changes (`AATAGCAGGGC…`); a telomere tract ends about 250 bp distal of it. DF5062 III-L is a somatic end healed at FAM03: telomere joined to positions 21–33 (`…GCCTAAGCCTAAG|CCACAGCCTAAA`). In DF5110 III-L positions 17–33 continue from other sequence without telomere. The CEZ-083 IV-L unit starts 135 bp interior of the motif.
      - **No copy sits between its own CEW1 flanks in any isolate.** Where a unit is found, only its distal flank comes with it. That flank is shared by the copies, and the interior flank is not there.
      - **X-L.2 is missing at its CEW1 position in 3 isolates; in 4 more the assembled X-L is a somatic end.** In 7 isolates (`no_unit_past_flank`) the X-L.2 interior flank lies on X, and the contig runs on 5.6–17 kb towards the tip without the unit. That flank hit is CEW1 X:52,260, 412 bp interior of X-L.1. The run was characterized by blastn against nxOscTipu1.2 and against itself (`../site_relations/fam03/xl2_tip/`, `cbm_xl2_tip_blast.py`, LSF 499473). In all 7, X-L is the unpatched ENA contig (AGP).
        - **Germline X-L that leaves CEW1 just past X-L.1 (CEZ-156, CEZ-263, DF5103).** X-L.1 is present: the assembly has 1–6 differences in the core, but the reads give `=`. Collinearity with CEW1 stops at X:51,581, about 250 bp distal of X-L.1. CEW1 continues there into the 43 kb X_unit tandem that carries X-L.3 and X-L.2. Instead, these contigs carry GRS of other CEW1 ends, and none ends in telomere.
          - CEZ-156 and CEZ-263: a 0.6 kb X_unit fragment (84–87%), then V-L GRS (V:19.1–22.4 kb, 87–90%), then 4.9 and 8.5 kb with no CEW1 hit. In CEZ-156 that V-L stretch carries the V-L.4 FAM10 33-mer unchanged, 2.6 kb distal of X-L.1.
          - DF5103: 11.3 kb of a GRS block that CEW1 has distal of IV-L.3 (IV:14.6–25.9 kb), V-R.2 (V:10.79–10.80 Mb) and I-R.1 (I:8.87 Mb), at 90–92%.
        - **Somatic X-L healed at X-L.1, with an assembled tail past the telomere (CEZ-119, CEZ-274, DF5062; CEZ-083 in the reads only).**
          - In the assemblies of CEZ-119, CEZ-274 and DF5062, telomere is joined to X-L.1 positions 1–17, exact in at least one copy per contig. The telomere run (1.5–2.4 kb) carries the degenerate repeat array of the CEW1 X-L tip.
          - CEZ-274 and DF5062: past the telomere, the contig repeats the healed end in reverse. X:52.3–61.2 kb (CEZ-274) or X:52.3–65.2 kb (DF5062) recurs inverted, and the two arms are 95% / 92% identical over 10.3 / 10.8 kb.
          - CEZ-119: past the telomere, the contig continues into 3 kb of internal V (V:807–809 kb).
          - CEZ-083: X:52.0–58.8 kb recurs inverted around a 365 bp centre with no CEW1 hit (arms 98.7% identical over 3.7 kb). This contig carries neither X-L.1 positions 1–17 (≤ 3 mismatches) nor telomere.
          - **The ONT reads support none of these tails: in all four isolates X-L is a linear end healed near X-L.1** (`../site_relations/fam03/xl_joint/{reads,summary}.tsv`, `cbm_xl_joint_reads.py`, LSF 502223 and 504867). Every read with a record on the tip run was realigned whole to nxOscTipu1.2, which has no fold.
            - **Most reads end past the tip without coming back to X** (`healed` + `other_tip`): 142 in CEZ-274, 62 in DF5062, 66 in CEZ-119 and 28 in CEZ-083. Most start at X:51,848–52,028 and run into the telomere and degenerate subtelomeric array, often through a 0.5 kb stretch matching I:20,975–21,485.
            - **Few reads cross into a tail.** 3 in CEZ-274, 2 in DF5062 and 2 in CEZ-083 cross the joint into the inverted arm. In all 7, both arms end at the same X position (0–94 bp apart): X:61,166 twice in CEZ-274, where its assembly arm ends, and X:58,812 twice in CEZ-083, where its contig starts. One molecule read twice, template then complement through a hairpin, gives exactly that. Two independent arms of a palindrome would not end together.
            - **The CEZ-119 V tail rests on 1 read**, which itself repeats the V stretch inverted (V:807.5–809.3 kb, then V:807.5–809.0 kb in reverse).
            - **Fold reads are common in these libraries.** Besides the joint crossers, there are fold reads without telomere at the fold, nearly all with the fold point inside X: 11 in CEZ-274 (2 fold at the X-L tip), 28 in DF5062, 9 in CEZ-119 and 5 in CEZ-083.
            - **Uncut reads cross X-L.1 into other ends' GRS.** One read each in CEZ-274, DF5062 and CEZ-083 runs from X-L.1 collinearly towards the tip without a cut (`uncut`). In CEZ-274 and CEZ-083 it runs into V-L GRS (V:20.2–23.5 kb); in DF5062 into the I-R / X-R subtelomeric block (I:8.88 Mb). These are the other ends' GRS seen in CEZ-156, CEZ-263 and DF5103. CEZ-119 has no uncut read.
        - The other `no_unit_past_flank` rows find the interior flank on another chromosome, so they are not orthologous positions. Most remaining copy × isolate pairs are untestable (`flanks_absent`, `truncated`, `flank_off_end`), as `grs_mask` found: 9–17 of the 20 assemblies end at or before each FAM03 site, and I-L.3 is unplaced in all 20.
      - [INFERENCE] FAM03 is not part of a repertoire shared with CEW1. Outside CEW1 its unit occurs in 5 isolates, at other ends and in different numbers. The CEW1 X-L GRS that carries X-L.3 and X-L.2 is replaced by other ends' GRS in the 3 isolates where the germline X-L is assembled.
        - The sequence past the telomere in the 4 somatic X-L ends says nothing about the germline. It is assembly artefact from fold-back or chimeric reads: 7 crossing reads, with arms that end together, against 298 reads that end tipward without returning, plus 1 folded read for the CEZ-119 V tail. One uncut read each places the germline X-L of CEZ-274, CEZ-083 and DF5062 among the "other ends' GRS" isolates, which makes 6 of the 7.
        - This fits the ONT reads: FAM03 is used in DF5062 and DF5111, and DF5062's III-L assembly end is one such use.
  - [INFERENCE] The reverse orientation of a copy does not, on its own, give its isolates a somatic end. FAM10 and FAM03 are used that way. FAM06's two reverse copies are present as intact sequence in 7–11 isolates and are never healed, although CEW1 END-seq places ends at both. In the ONT reads, FAM03 use is confined to DF5062 (LL) and DF5111 (SML).

## 5. Does the score still separate sites from non-sites?

In CEW1 the 25 break sites score 28.06–50.23, and the best other 33-mer in the genome scores 12.97: a 15-bit gap. The same PWM, applied to the isolates:

| isolate | site alleles from Illumina spanning pairs | lowest | best locus elsewhere (> 5 mismatches from every site) |
|---|---|---|---|
| CEW1 (reference) | 25 sites | 28.06 | 12.97 |
| DF5111 | 4 | 31.09 | 12.97 |
| DF5123 | 4 | 29.44 | 12.97 |
| DF5062 | 10 | 26.79 (FAM10 16G>A; 29.44 at the other sites) | 12.67 |
| CEZ-010 | 1 | 35.86 | 12.97 |
| CEZ-047 | 9 | 29.44 | 12.97 (the 31.69 locus beside X-L.1 is X-L.1, §3) |
| CEZ-061 | 4 | 31.09 | 15.32 |
| CEZ-077 | 6 | 29.44 | 17.80 |
| CEZ-083 | 2 | 35.68 | 20.36 |
| CEZ-107 | 3 | 34.56 | 20.36 |
| CEZ-119 | 0 | – | 13.71 |
| CEZ-138 | 1 | 35.86 | 12.97 |
| CEZ-144 | 6 | 29.44 | 12.97 |
| CEZ-156 | 9 | 29.44 | 12.97 |
| CEZ-166 | 13 | 31.09 | 12.97 |
| CEZ-224 | 0 | – | 12.97 |
| CEZ-253 | 1 | 35.86 | 13.71 |
| CEZ-263 | 3 | 35.86 | 12.97 |
| CEZ-274 | 2 | 28.55 | 19.08 |
| DF5103 | 6 | 35.68 | 12.97 |
| DF5110 | 4 | 34.56 | 15.27 |

- **The lowest allele from Illumina spanning pairs is 26.79, DF5062's FAM10 allele; elsewhere it is 28.55** (CEZ-274 IV-R.1 c). The FAM10 allele was already read by ONT and #347 reads and is used as a non-canonical break (FAM10 usage is family-level). Loci away from sites reach 20.36 at most. The gap, 20.36 to 26.79 or 28.55, is 6–8 bits rather than CEW1's 15, but it is still empty.
- **The 19–24 site alleles came from the assemblies, and reads refute five of them:**
  - CEZ-156 I-R.1 (20.87): spanning pairs read CEW1 at 28, 31 and 33.
  - CEZ-263 V-L.1 (19.75): reads give `GGC`, not `AAA`, at 15–17.
  - CEZ-274 X-R.1 (19.37): reads give CEW1 at 8 and 13.
  - DF5110 IV-L.1 (24.21): reads give CEW1 at 1 and 3.
  - DF5111 II-L.1 (23.32): reads give CEW1 at all seven of its substituted positions.

  All five were assembly errors (`site_events.tsv`, `*_allele_refuted_by_reads`).
- **One stays open:** CEZ-119 X-R.1 a (21.83). Its three changes all lie in positions 19–33. The reads were mapped to CEZ-119's own contig `JASJZL010000012` (`cbm_locus_healed.lsf.sh`; `inputs/locus_healed/CEZ-119/`). There, 59 ONT and 17 Illumina healed reads end at contig 11,194,213–11,194,223, mostly at 11,194,218, which is motif position 18, and all read positions 1–18 as CEW1. Only 1 ONT read (MAPQ ≥ 20) spans the locus uncut. It carries the assembly allele, so it is probably the read the assembly took the allele from. No Illumina read reaches past position 18. One ONT read cannot separate a germline variant from ONT error. Two of the changes (`CCAAGT` → `CCAAAG` at 30–33) look like a 1-bp insertion in an A run, the commonest ONT error [INFERENCE].
- **So, without End-seq, the score would still pick out the functional class in these isolates.** Every site allele read from reads clears 28.06, and everything else stays below about 20. The one exception, CEZ-047's 31.69 locus, turned out to be a misassembled X-L.1 that is used (§3).
- **Limit:** each isolate's Illumina pairs reach 0–13 sites, not all 25.

## 6. Caveats

- `>`, `<` and `.` are unknowns, not absences. Most assemblies carry only the retained side of a canonical end.
- `x` comes from an uncorrected assembly. Reads have refuted 20 assembly alleles so far (21 rows; CEZ-274 X-R.1 has both an asm and a locus row). The 3 `x` cells left are unverified.
- `D` needs a deletion that covers site ±40 bp in every spanning read. Deletions in a repetitive region can be alignment artefacts, as at V-L.3, where the endpoints vary between reads.
- `h` and the refutation rule take the germall consensus, which includes healed reads and MAPQ < 20. They are not applied to FAM03/FAM10, whose copies pool. Own-assembly `h` uses ONT reads (≥ 3 per position, top base ≥ 80%). It is placed by a retained-side match of ≤ 3 mismatches over positions 1–17. A contig-end placement needs only a MAPQ ≥ 20 end alignment within 20 kb of the CEW1 site. I-L.1 retained side equals V-R.1's, so the chromosome check is what separates them.
- The score is circular at the invariant positions: the PWM weights the positions that vary least among CEW1 sites.
- No strain tree is loaded, so the parsimony step of their Fig. 4C (gain/loss per branch) is not done.

## 7. Next

- **CEZ-119 X-R.1 positions 19–33:** the available reads have been used (1 uncut ONT read). Settling them needs new germline-enriched data, such as a long read across the site or PCR of the site.
- **I-L.1 in the 8 unplaced isolates:** their somatic chromosome I end is made at a FAM10 site in the opposite orientation (§4), and I-L.1 is never observed. Settling whether I-L.1 survives elsewhere in these genomes, and which arrangement is ancestral, needs a whole-genome search of each isolate's reads for the I-L.1 33-mer and an outgroup.
- **Reverse-orientation healing at the other non-canonical families:** done for FAM03 and FAM06 (§4), with the FAM03 flank BLAST, the X-L.2 tip characterization and the X-L joint reads. Open: why FAM06's reverse copies (II-R.2, IV-L.2) carry END-seq ends in CEW1 but no healed ONT read in the isolates.
