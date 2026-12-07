# fig5b_tandem_units.tsv (Figure 5B, tandem duplication membership)
Intervals: site_relations/selfdup.tsv, the within-end duplication rows with sites_covered set (V-L row 21162-26002 / 26053-30904, 4,852 bp block, identity 0.9973, sites V-L.1-4; X-L row 8229-29800 / 29798-51375, 21,587 bp, 0.9988, sites X-L.2, X-L.3). Same intervals in unit_hits.tsv (V_unit 21162-26001 and 26053-30903 identity 1.0 [query itself] and 0.9973; X_unit 8229-29800 and 29798-51374, 1.0 and 0.9988; PAF 0-based starts). Unit 1 = A interval (lower coordinate, nearer the tip), unit 2 = B interval.
Site positions: site_ids/site_ids.tsv pos_nxOscTipu1.2 (nxOscTipu1.2). Columns: end; unit (1/2, or "outside" for a site in neither); unit_start, unit_end, length_bp (= end-start); identity_pct (selfdup identity x100); site_id; site_pos; offset_in_unit = site_pos - unit_start; family; source.
## Result
| unit | V-L | X-L |
|---|---|---|
| 1 | V-L.4 (offset 74), V-L.3 (4,605) | X-L.3 (16,893) |
| 2 | V-L.2 (74), V-L.1 (4,617) | X-L.2 (16,902) |
| outside | none | X-L.1 (51,848, FAM02; 473 bp past the unit end) |
- X-L: matches draft (X-L.3 and X-L.2 one per unit, X-L.1 outside; 21.6 kb, 99.88%); offsets 16,893 vs 16,902 align.
- V-L: DISAGREES with the draft sentence. Coordinates put V-L.4 + V-L.3 in unit 1 and V-L.2 + V-L.1 in unit 2, not "V-L.4 and V-L.2 in one copy, V-L.3 and V-L.1 in the other". Draft pairs the CORRESPONDING sites (offsets 74/74 for the FAM10 pair V-L.4/V-L.2; 4,605/4,617 for the FAM12 pair V-L.3/V-L.1), which are one per unit. Labels not swapped. Draft sentence should read: each 4.8-kb copy carries one FAM10 site and one FAM12 site (V-L.4/V-L.3 in copy 1, V-L.2/V-L.1 in copy 2); V-L.3 duplicates V-L.1 (draft's last claim is correct).
- Identity: V-L 99.73%, X-L 99.88%; lengths 4,840/4,851 (V-L), 21,571/21,577 (X-L); 4.8 kb and 21.6 kb confirmed. unit_hits.tsv also notes the X_unit tandem is ~43 kb as a whole (two 21.6-kb copies).
- Coordinate convention: selfdup/PAF start as in source (not +1 adjusted); the 1-bp ambiguity does not change membership or offsets by more than 1.
Script: scripts/popgen/figure_handover/fig5_copies_units.py.
