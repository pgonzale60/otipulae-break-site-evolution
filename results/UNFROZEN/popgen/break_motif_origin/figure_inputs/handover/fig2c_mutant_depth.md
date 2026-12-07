# fig2c_mutant_depth: Fig 2C GRS/flank depth ratios (nxOscTipu1.2)
Columns: lane/end = 2C lane (end name from site_ids); genotype; library = sample ID in `per_end_grs_flank_all.tsv` (+SRA run, from supplementary S4d); eliminated_interval = WT-defined GRS interval (`grs_start`-`grs_end`, i.e. telomere junction to WT retention boundary); flank_interval = `flank_start`-`flank_end` (20 kb retained side); mapq = Q0 (all reads, MAPQ>=0) or Q20 (MAPQ>=20) applied to both numerator and denominator; ratio = mean depth over eliminated interval / mean depth over flank (same MAPQ filter; cols `grs_flank_ratio_q0` / `_q20`).
Source: `results/UNFROZEN/popgen/break_motif_origin/figure_inputs/cbs_instability/per_end_grs_flank_all.tsv`. Intervals are the same for all libraries (WT boundary), not mutant-specific. Wild-type reference lane = `CEW1_WT_2017` (the library the v2 script uses; no SRA run is listed for it in S4d: NA).

## Where 0.98x comes from
`scripts/popgen/gbe_figures/fig2_breakage_confined.py` `plot_panel_c` (l.491-496, 531-537): `df61_iil = cbs_cov[("CEW1_pdeDf61","II-L")]["q0"]`, printed `f"{:.2f}x"`. Value 0.9753 -> "0.98x" = **Q0**, flank denominator Q0 (121.809 / 124.897 mean depth), library CEW1_pdeDf61 (SRR21641099), II:15051-25083 vs II:25283-45283.

## Is 0.98 different from 0.84-0.97?
Not an error; a **different MAPQ metric**, same library/interval. The audit §2/§3 and Table S4a/S4c report **Q20** ratios (0.839-0.966, "0.84-0.97x"; Q20 depth 115.339 / 124.222). Same pdeDf61 row at Q20 = **0.9285 (0.93x)**, inside the 0.84-0.97 range. The Q0 values of the other blocking libraries are 0.893-0.999 (hairpin 0.897, CGTG 0.893, TCAT 0.958, fimo1 0.999, fimo2 0.937); the Q0 range of the group would be 0.89-1.00 and so also contains 0.98. Note pdeDf61 is a different library (flank ~125x vs ~55x for Df6/Df106/Dp22); its Q20 depth differs from Q0 by only 7%.
Recommendation: label II-L pdeDf61 as **0.93x (Q20)** to match draft/S4 (or state Q0 0.98x explicitly). Pick one MAPQ for all 2C labels; the v2 figure mixes none (all Q0) but text/S4 use Q20.

## Other lanes and discrepancies
- v2 prints Q0 for all mutants: X-R pdeDf6 0.84x (Dp22 0.84x), X-L pdeDf106 0.33x, II-L 0.98x. Q20: 0.76x, 0.78x, 0.045x, 0.93x. WT Q0 bar (X-R 0.07, X-L 0.07, II-L 0.09) vs Q20 (0.06, 0.008, 0.084). Figure's bars for X-R mutants use mean of Df6 and Dp22 Q0 (0.839).
- X-L pdeDf106: Q0 0.33x vs Q20 0.045x differ ~7x because the retained X-L sequence is MAPQ=0 paralogous repeat (audit §2 pdeDf106 item 1); Q0 is the more appropriate for "retained" at X-L.2/X-L.3 only if the MAPQ=0 caveat is shown; Q20 would suggest near-total loss.
- Draft §2/S4 X-R text quotes a different metric (ProxGRS 0.97-1.03x -> DistGRS 0.19-0.28x Q0); that is NOT the table above (eliminated interval is X:11,175,881-11,309,507, the whole WT GRS).
- Draft/S4 "0.84-0.97" rounds 0.839-0.966 (Q20) and lists pdeDf61 within it; S4c row "Other blocks 0.842-0.966" uses hairpin/fimo1/pdeDf61 only (CGTG 0.839 separate).

## X-L unique-stretch ratio (lane `X-L unique`)
The whole X-L interval is mostly MAPQ-0 repeat, so Fig 2C uses instead the 400 bp of unique sequence X:51,400–51,800. This stretch lies between the end of the tandem unit (X:51,375) and the X-L.1 deletion (X:51,811). It is eliminated in wild type and retained in pdeDf106 whichever copy breaks. Its Q20 depth over the flank is 0.08 in CEW1_WT_2017 and 1.11 in pdeDf106. Q0 gives the same values (no MAPQ-0 reads there). The pre-elimination CEW1_WT_embryo_0min gives 0.63. The raw bedcov outputs are under `$SCRATCH/Oscheius_tipulae/nxOscTipu1.2/xl_unique_depth/` (LSF 46948, queue yesterday). The CEW1_WT_larvae_L1 BAM listed in the registry does not exist on disk.
