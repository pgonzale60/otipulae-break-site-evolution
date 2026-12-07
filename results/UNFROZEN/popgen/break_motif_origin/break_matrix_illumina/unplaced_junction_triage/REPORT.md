# Unplaced minor second junctions (#98)

Five second junctions of the 42 x 12 Illumina scan (5-20 healed reads beside canonical use) are not at a CEW1 site.
For each, every 33-mer (both strands) within +-100 bp of the exact junction base was scored with the 1.2 PWM,
in nxOscTipu1.2 and, for CEZ-156, in its germline assembly (`junction_scores.tsv`).

| Junction (1.1 / 1.2) | Healed reads (MAPQ>=20) | Best 33-mer +-100 bp, CEW1 1.2 | Min subs to 28.06 | Nearest site | Context | Verdict |
|---|---|---|---|---|---|---|
| BC4783 I-R I:8,861,602 / 8,861,741 | 34 (13) | -39.8 | 8 | I-R.1, 720 bp | multi-copy subtelomeric repeat | b |
| BC4783 I-R I:8,861,522 / 8,861,661 | 11 (2) | -19.4 | 6 | I-R.1, 640 bp | same repeat copy | b |
| BC4783 X-R X:11,244,376 / 11,244,489 | 6 (6) | -29.9 | 7 | X-R.2, 38,169 bp | unique | c |
| CEZ-156 IV-R IV:11,181,458 / 11,181,666 | 8 (6) | -24.0 (assembly 1.7) | 7 (assembly 3) | IV-R.1, 1,613 bp | germline telomere-like array + repeat element | b |
| JU149 II-L II:19,528 / 19,529 | 8 (7) | -36.7 | 8 | II-L.1, 5,654 bp | paralog family (5-6 copies) | c |
| PS320 II-R II:8,891,404 / 8,891,524 | 16 (16) | -30.0 | 7 | II-R.1, 108,356 bp | unique, telomere-like indel | b |

No window holds a 33-mer at or above 28.06, so none is a copy of an existing motif and none is a new motif.

- **CEZ-156 IV-R** (changed from c to b): the CEZ-156 germline assembly has, at the junction base, the same telomere-like
  array (TTAGGC x8, one G missing) followed by the `GGCTTCATTGCAGCTTTGC` repeat element that the healed reads show as their
  "clip". The reads match a germline allele, not somatic healing. The best assembly 33-mer (1.7, 3 substitutions) lies on
  the array/element boundary; a pure telomere array is itself 5 substitutions from 28.06 (synthetic controls), so this
  closeness reflects telomere-likeness, not a motif.
- **PS320 II-R** (b, now direct): after 14-20 bp of TTAGGC the reads continue with `CTCACATAAGGCG`, which is the CEW1
  reference sequence 6 bp past the junction. A telomere-like insertion in unbroken sequence, not a break.
- **BC4783 I-R** (b): 21/34 reads at the main pile are MAPQ<20 (20 at MAPQ 0); the window places at 8 loci (91-93% id)
  and healed piles occur at the I:8864650 and X:11288622 copies, so placement is ambiguous.
- **BC4783 X-R, JU149 II-L** (c): unique or low-copy, clean telomere tracts (>=42 and up to 72 bp), no motif nearby.
  Only the CEW1 allele is scored (neither isolate has an assembly); the cause of the break is unresolved.

Telomere tracts: only BC4783 I-R (>=111 bp) and JU149 (72 bp) show long pure tracts in reads that reach beyond 40 bp.
