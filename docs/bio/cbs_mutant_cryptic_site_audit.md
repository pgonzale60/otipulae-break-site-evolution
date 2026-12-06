# CEW1 CBS-Mutant, WT, and CEW1×JU170 Panel: Genome Instability, Cryptic Break-Site Audit, and II-L Motif-Mutant Efficiency

- **Question:** `#98` (Q2 — How are break-site motifs established and maintained?)
- **Provenance:** report committed in `35a80d2` (merged to `dev`; pinned in the manuscript Data Availability at `76a71fd1`); scripts committed at `9b250ec`; produced on branch `feat/issue-98-register-otip-cew1-panel`
- **Reference:** `nxOscTipu1.2` (`$TOL/Oscheius_tipulae/analysis/nxOscTipu1.2/`)
- **Aggregated outputs:** `$TOL/Oscheius_tipulae/analysis/nxOscTipu1.2/pde/cbs_instability/*.tsv`
- **Scripts:** `scripts/popgen/cbs_instability_aggregate.py`, `scripts/popgen/cbs_instability_test_hypotheses.py`

---

## 1. Genome Instability Screen (H0 vs. H1a vs. H1b; 44 Phase 1A + 21 Phase 1B samples)

- **H1a (TE copy-number expansion) — Refuted.**
  - In CBS mutants, the only repeats with large fold-changes (`log2FC = 3.1–3.9` at max) are GRS-enriched repeats (`RND-1_FAMILY-381`, `RND-1_FAMILY-15`, `RCS5`, `RND-4_FAMILY-516`) tracking uneliminated GRS DNA in `CEW1_PdeSb29_Con_17_19_CCC_2L` and `CEW1_pdeDf106`, matching `CEW1_WT_embryo_0min`.
  - In `CEW1×JU170` pools, elevated families (`RND-1_FAMILY-76`, `RND-1_FAMILY-101`, `RND-1_FAMILY-177`, `RND-1_FAMILY-379`, `pool_med = 1.38–1.73×`) reflect higher parental copy number in `JU170_WT_2017` (`1.90–2.82×` vs. `CEW1_WT_2017` `0.80–1.18×`).
- **H1b (Chromosome-arm CNV / inter-arm exchange) — Refuted.**
  - All 44 samples sit within `[0.82, 1.15]` relative depth for whole chromosomes and 2 Mb subtelomeric arms. Slight `V-L` dips (`0.817–0.849` in 7 pools + `CEZ-138`, with whole-chromosome `V` at `0.96–0.98`) reflect reference-divergence/mappability of non-CEW1 haplotypes.
  - Phase 1B `f_cew1` (`CEW1_WT_2017 = 1.000`, `JU170_WT_2017 = 0.000–0.001`) shows expected `~0.4–0.6` genome-wide background with a single-end BSA selection peak (`0.90–0.998`) per `mf`/`sy` pool.
- **H0 (Targeted cis-acting PDE control at CBS/SFE sites) — Upheld.**

---

## 2. Cryptic / Alternative PDE Break-Site Audit

### Core Principles Tested
1. **Principle 1 — CBMs/SFEs specify break sites:** **100% upheld (zero motif-less cryptic sites).** Every genuine somatic break across all 19 mutant/control BAMs (canonical, backup/alternative, or engineered ectopic) sits on a functional SFE motif (PWM score ≥ 26.08 vs. functional threshold ≥ 23.17, or an engineered 49 bp II-L SFE insertion).
2. **Principle 2 — Break sites are delineated by *de novo* telomere addition (one-sided telomere clips + distal DNA loss):** **Upheld** (with the expected holocentric exception for internal `Con_X_middle`, which produces bidirectional *de novo* telomere addition at `X:5,962,847–5,962,848` with zero DNA loss, splitting chrX into two stable somatic chromosomes).

### Literature Audit (Full-Text PMC XML)
Across all 4 primary *O. tipulae* PDE papers — Gonzalez de la Rosa et al. 2021 (*G3*, PMC8022731), Dockendorff et al. 2022 (*Curr Biol*, PMC9729473), Estrem, Davis & Wang 2024 (*NAR*, PMC11347171), and Srinivasan et al. 2026 (*NAR*, PMC13816612):
- Neither "cryptic break site" nor "CBM" is used; the authors name the 29–30 bp degenerate palindrome **SFE** (*Sequence For Elimination*) and call secondary sites **"alternative SFEs"** (and for `pdeDf106[sfe-XL]`, **"a novel site nearby (473 bp)"**).
- Srinivasan et al. 2026 claims **no** cryptic or alternative break site for any `II-L` or `X-middle` mutant.

### Locus-by-Locus Reconciliation (`nxOscTipu1.2` BAM + PWM + Depth)

| Allele / Locus | Published Claim | Direct `nxOscTipu1.2` BAM + Motif Result |
|---|---|---|
| **`pdeDf6[sfe-XR]` & `pdeDp22[sfe-XR]`** (`X-R`) | Canonical `X-R` SFE disrupted; shifts to an alternative SFE ~106.6 kb distally (already detected in WT embryo END-seq), retaining ~107 kb and eliminating ~27 kb. | **Confirmed bona fide backup SFE (not cryptic).** Canonical `X:11,175,782` disrupted (`D6` / `D3+I25`, 0 clips). Somatic cleavage shifts to **`X:11,282,656`** (`R@11282656` n=15 `TTAGGC`, `L=0` in both mutants; transient bidirectional `R=9/L=13` in `WT_embryo_0min`), with sharp distal loss (ProxGRS Q0 `0.97–1.03×` → DistGRS Q0 `0.19–0.28×`, Q20 `0.06–0.09×`). Driven by a **functional SFE motif** at `X:11,282,644–11,282,676 (-)` (**PWM = 26.08**, 4-copy subtelomeric repeat shared with `V-R` and `X-L`, explaining `MAPQ=0`). |
| **`pdeDf106[sfe-XL]`** (`X-L`, *not* `I-R`) | Dockendorff et al. 2022 claimed a **"novel site nearby (473 bp)"** distal to canonical `X-L` (not matching WT END-seq alternative SFEs). | **473-bp "novel/cryptic" claim REFUTED — mappability + reference-seed artifact.** Homozygous 107 bp deletion at `X:51,811–51,918` (0 clips at canonical `X:51,846`). At `X:51,373` (473 bp distal): **0 telomere clips**, **no SFE motif** (best PWM = `-3.38`), and **100% somatic retention** (`51.2–51.4k` Q20 = 53.9× / Q0 = 71.9× vs. flank 53.7/54.1×; `51.0–51.2k` Q0 = 45.6× = 84% flank). A **20 bp reference `GCCTAA` seed (`X:51,361–51,380`)** sits beside the `X:51,000` unique-mappability cliff (identical Q20 cliff in `WT_embryo_0min`). **Actual somatic PDE + *de novo* telomere addition** fires at the paralogous **backup SFE `X:46,702`** (`L@46702` n=12 `GCCTAA`, `MAPQ=0`; and/or `L@25124` n=11, `MAPQ=0`), dropping Q0 from `33.9×` (`46.6k`) → `12.0×` (`46.0k`, `0.22×` flank) — carrying the **exact same functional backup SFE motif (PWM = 26.08)** as `X-R` `11,282,656`. |
| **`pdeDf106` `I-R` anomaly** | Not targeted in `pdeDf106`. | **Not a break site.** Canonical `I:8,861,019` is WT (`R@8861019` n=39, `MAPQ=60`; `8861–8864k` at `0.31×`). Minor clips at `I:8,881,277(9)` / `I:8,876,559(6)` have no SFE (`-13.4`/`-14.4`) and **no distal DNA loss** — depth rises to 2–3.5× diploid across `I:8864.5–8885.3k` (145× → 159–205× distal to `8,881,277`), a strain-specific amplified/retained fragment inflating `grs_flank_ratio_q20` to `0.853`. |
| **`II-L` mutants & engineered insertions** | No cryptic sites claimed; `Con_1kb_2L`, `Con_10kb_2L`, `Con_X_middle` are engineered ectopic SFE insertions. | **Zero cryptic sites.** `II:15,050` is the germline telomere-to-subtelomere junction (`II:1–15,050` pure `(GCCTAA)n`). Complete loss-of-function `II-L` mutants (`pdeDf61`, `hairpin`, `CGTG`, `TCAT`, `WT-fimo1/2-2L`) retain full GRS (`0.84–0.97×`) with 0 cryptic breaks in `II:1–100 kb`. `Con_1kb_2L` (`L@26,164`, +981 bp) and `Con_10kb_2L` (`L@34,773`, +9,590 bp) cleave strictly at their engineered 49 bp SFE insertions. |
| **All 12 ends × 19 samples sweep** | — | **Zero unannotated cryptic PDE break sites.** Remaining non-SFE clip clusters are constitutive WT germline features (`V-R:10,793,602`), a 100 bp reference ITS (`X-R:11,288,888`), or a germline subtelomeric truncation with normal canonical PDE (`II-L:21,214` in `Con_Swap_2L`). |

### Anatomy of the `pdeDf106[sfe-XL]` Mapping Artifact (Isolates-Paper Framing)
Re-analysis of all published *O. tipulae* SFE-mutant WGS datasets on `nxOscTipu1.2` confirms that **no motif-less ("cryptic") PDE break sites exist**: every genuine somatic break — canonical, backup, or engineered — occurs strictly at a functional SFE/CBM motif (PWM ≥ 26.08) and is delineated by one-sided *de novo* telomere addition paired with distal DNA loss. The single apparent exception in the literature — Dockendorff et al. (2022)'s proposed "novel" break site 473 bp distal to the deleted `X-L` SFE in `pdeDf106[sfe-XL]` — is a **unique-mapping (`MAPQ > 0`) artifact**:
1. **Constitutive repeat-boundary cliff, not elimination:** In `CEW1_pdeDf106`, `Q20` depth drops abruptly at `X:51,000–51,200` (`53.9×` → `13.6×` → `0.0–0.7×`), but all-read (`Q0`) depth remains high across the entire interval (`71.9×` at `51.2–51.4k`, `45.6×` = `84%` of flank at `51.0–51.2k`, `21–60×` down to `46.7k`). Pre-PDE `WT_embryo_0min` exhibits the exact same `Q20` cliff (`70.7×` → `13.2×` → `0.4×` while `Q0` stays `86.0×` / `79.6×`), proving it is a multi-copy subtelomeric repeat boundary (`MAPQ = 0`).
2. **Zero telomere-addition reads at `X:51,373`:** Scanning all soft-clipped reads (`≥ 6 bp`, any MAPQ) across `X:50,500–52,500` yields `0` telomere-clipped reads; the only clips are the homozygous 107 bp deletion junctions (`L@51,918` n=21, `R@51,811` n=11).
3. **No SFE motif, only a pre-existing reference `(GCCTAA)3` seed:** Best SFE PWM score at `X:51,373` is `-3.38` (functional threshold ≥ `23.17`); the reference itself contains a 20 bp interstitial `(GCCTAA)3` seed at `X:51,361–51,380` right beside the `X:51,000` mappability cliff.
4. **Actual somatic break occurs ~5.1 kb distally at the `MAPQ = 0` paralogous backup SFE (`X:46,702`):** All-read (`MAPQ ≥ 0`) inspection reveals one-sided *de novo* `(GCCTAA)n` telomere-addition clusters at `L@46,702` (n=12, `MAPQ = 0`; and/or paralogous `L@25,124`, n=11, `MAPQ = 0`), paired with the real `Q0` depth drop (`33.9×` at `46.6k` → `25.2×` → `18.3×` → `12.0×` at `46.0k`, `0.22×` flank) directly on a bona fide functional backup SFE (`X:46,682–46,714`, PWM = `26.08`, identical to the `X-R` backup SFE at `X:11,282,656`).

---

## 3. Reconciliation of `II-L` SFE Consensus-Mutant Efficiencies (Srinivasan et al. 2026 vs. `nxOscTipu1.2` BAMs)

Single-read junction counts at canonical `II-L` (`II:25,183`) requiring ≥2 telomeric repeats (`tel2`, avoiding 1-repeat/edit soft-clip false positives on the WT reference) compared against `II-L` GRS/flank Q20 depth ratio, the median of the other 11 ends in the same sample, and Srinivasan et al. 2026:

| Consensus Pos | Edit / Sample | Srinivasan 2026 Claim | `II-L` GRS/flank Q20 | Other 11 Ends Q20 (med) | `II-L` `clip_canon_q20` (per 100×) | `II-L` `tel2 / (tel2+span)` | Other 11 Ends `tel` % | Interpretation |
|---|---|---|---:|---:|---:|---:|---:|---|
| WT control | `PdeSb29_WT_Con_2L` | WT PDE | 0.051 | 0.042 | 30 (75.1) | 32/34 (94.1%) | 96.3% | Full WT PDE. |
| **1–4** | `TTTA>TATT` / `TTAT` | No mutant recovered | — | — | — | — | — | Not in panel. |
| **4–7** | `AGGT>GATG` (`Con_4_7_GATG_2L`) | Partial: 19/66 (29%) vs ~95% other → **~30% eff** | **0.854** | 0.027 | **17 (23.8)** | **14/36 (38.9%)** | 97.1% | **Partial activity confirmed by clips (`23.8 / 75.1 = 31.7%` of `WT_Con_2L` clip rate; `38.9%` junction ratio), BUT GRS depth drops only ~14.6% (`0.854` retained).** Likely reflects either reference-mapping bias against uncut 4-bp-edited spanning reads inflating `tel/(tel+span)` relative to true ~15–20% somatic elimination, or incomplete clearance of cleaved GRS DNA. |
| **7–10** | `TTTG>TGTT` (`Con_7_10_TGTT_2L`) | No apparent disruption | **0.091** | 0.072 | 5 (12.6) | **14/16 (87.5%)** | 93.3% | **Full/near-WT PDE (`93.8%` normalized efficiency; `90.9%` GRS eliminated).** Matches authors. |
| **11–14** | `GGCT>CGTG` (`Con_11_14_CGTG_2L`) | No telomere addition (block) | **0.839** | 0.093 | **0 (0.0)** | **0/5 (0.0%)** | 88.9% | **Complete block of detectable PDE.** Matches authors. |
| **13–16** | `CTTA>TCAT` (`Con_13_16_TCAT_2L`) | No telomere addition (block) | **0.916** | 0.043 | **0 (0.0)** | **0/29 (0.0%)** | 96.1% | **Complete block of detectable PDE.** Matches authors. |
| **17–19** | `GCC>CCC` (`Con_17_19_CCC_2L`) | Strong reduction: 4/41 (~10%) vs ~91% other → **~11% eff** | **0.827** | **0.615** | **0 (0.0)** | **0/22 (0.0%)** | **28.6%** | **Prep-stage discrepancy:** This registered SRA library is an **embryo/mixed-stage prep** (other 11 ends retain `61.5%` GRS and are only `28.6%` telomere-healed, vs. `~91%` reported in the paper). At `37.6×` depth with ~70% pre-PDE DNA, a true ~10% efficiency expects ~1 read (0 `tel2` observed), so this BAM cannot independently confirm the authors' ~11% residual activity. |
| **17–19** | `GCC>GGC` (`Con_17_19_GGC_2L`) | Partial: 43/64 (~67%) vs ~90% other → **~75% eff** | **0.178** | 0.032 | **85 (65.1)** | **88/107 (82.2%)** | 92.2% | **High partial activity (`~82%` GRS eliminated; `89.2%` normalized junction efficiency).** Matches authors (was never in the `0.82–0.95×` loss-of-function group). |
| Control / other | `Con-hairpin-2L`, `WT-fimo1/2-2L`, `pdeDf61` | Complete block (0%) | **0.842–0.966** | 0.017–0.100 | **0 (0.0)** | **0** | 86.6–100% | **Complete block of detectable PDE.** |
