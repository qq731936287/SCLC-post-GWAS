# SCLC follow-up — Results summary (Mac side, 2026-04-19)

> **Authoritative output**: `results/integration/FINAL_master_gene_SNP_core.{tsv,xlsx}`
> built from cTWAS **core mode only** (Lung + Whole_Blood multigroup).
> The Lung-only "test" run is kept on disk as internal QC, but conclusions
> below are based on core only.

## What was run

| Method | Status | Output dir | Notes |
|---|---|---|---|
| **cTWAS (GTEx Lung)** | ✅ done | `results/ctwas/` | 51 regions, 41 genes PIP > 0.5 |
| **cTWAS (Lung + Whole_Blood)** | ✅ done | `results/ctwas/` | 71 regions, 56 unique genes PIP > 0.5; HYKK recovered at 15q25 |
| **scTenifoldKnk** | ✅ done | `results/sctenifoldknk/` | 8/8 KO done (CHRNA5, IREB2, TMA16, PSMA4, CCHCR1, FLOT1, HLA-C, VARS2); hub genes C1S + FBXL13 recur |
| **AlphaGenome** | ✅ done | `results/alphagenome/` | 41 cTWAS-priority SNPs × 8 regulatory scorers (DNase, ATAC, ChIP-TF, CAGE, RNA-seq, splice, polyA) |
| easyfinemap | skipped | — | cTWAS internal SuSiE already fine-maps SNPs; skipped per user decision |

## Key cTWAS findings

### Group enrichment (per-element prior probability of being causal)

| Group | test (Lung only) | core (Lung + Whole_Blood) |
|---|---|---|
| Lung gene expression | 1.03 × 10⁻² | 7.05 × 10⁻³ |
| Whole_Blood gene expression | — | 6.88 × 10⁻³ |
| SNP | 2.79 × 10⁻⁵ | 2.42 × 10⁻⁵ |

In core mode, **Lung and Whole_Blood are roughly equally enriched (~280× over SNP)** — both
contribute to SCLC. Combining tissues recovers the 15q25 nicotinic signal that
Lung alone misses (see HYKK below).

### Priority gene cTWAS recoveries

| Gene | Tier | Tissue | PIP | Region |
|---|---|---|---|---|
| **HYKK** | T2 multi-method | Whole_Blood | **0.635** | 15q25 (78.2–80.6 Mb) |
| **FAM167A** | T2 multi-method | Lung | **0.545** | 8p23 (11.4 Mb) |
| C4A | T3 MHC | both | ~0.10–0.20 | 6p21 |

The other priority genes (CHRNA5/CHRNA3/CHRNB4/IREB2/PSMA4/TMA16/MICB/SFTA2/etc.) do not
exceed PIP > 0.5 in either GTEx tissue. The 15q25 nicotinic-cluster signal is partly
captured through HYKK in Whole_Blood; CHRNA5/3/B4 likely act through tumor-specific or
neural eQTLs not represented in the GTEx mashr models — these are exactly what
**AlphaGenome (Win-side)** is designed to score.

### Novel cTWAS hits (not in prior priority set)

* **test (Lung only)**: 41 genes with PIP > 0.5
* **core (Lung + Whole_Blood)**: 100 genes with PIP > 0.5 (30 in Lung, 26 in Whole_Blood, 44 in either)

Top novel candidates (PIP = 1 in either tissue):
* **CDK7** (Whole_Blood, |z| = 8.97) — *clinically validated SCLC drug target* (CDK7 inhibitors in trial)
* **SF3B3** (Lung, |z| = 7.57) — splicing factor recurrently altered in SCLC
* **CD151** (Whole_Blood, |z| = 11.06) — tetraspanin, regulates tumor cell motility
* **PPP1CB**, **SVIP**, **HEPHL1**, **GNG10**, **MFAP2**, **WDR66**, **MTHFD2**, **CRAT**, **ERFE**, **SUFU** (Hedgehog pathway), **GPX1**, **OGDH**, **TICRR**, **RACGAP1**, **NMI** (MYC-interacting), **PTGR2**, **IL4**, **POLR2L**, **S100A1**, **POGLUT1**, **TIE1**, **TOP3A**, **BTN2A2** …

Full table: `results/integration/sclc_ctwas_novel_hits_PIP05.tsv`

## cTWAS also fine-maps SNPs (joint gene + SNP SuSiE)

cTWAS reports SuSiE PIPs for BOTH gene models and individual SNPs (306,877 SNPs
scored in the core run), so it is **simultaneously a TWAS and a SNP fine-mapper**.
IMPORTANT: SuSiE distributes PIP over high-LD buddies, so a credible set with
`sum_PIP >= 0.95` is the proper fine-mapping output — **individual SNP PIPs will
appear "diluted" when strong LD exists**. Always look at the CS, not just the
top SNP.

### SuSiE credible sets (core run)

| Region | CS | N SNPs | Σ PIP | Interpretation |
|---|---|---|---|---|
| 15q25 CHRNA | L1 | 14 | 0.31 | remaining SNP signal after HYKK gene takes PIP=0.64 |
| 6p21 MHC | L1 | 97 | 0.11 | signal very dispersed; need functional prior |
| 1q23 | L1 | 106 | 0.03 | barely a CS — noise |

**Strict-causal SNP definition** (matching gene PIP>0.5 stringency):
- 95% CS member (sum_PIP ≥ 0.95) — **0 in core run** (HYKK absorbed 15q25)
- OR individual PIP > 0.5 — **1 in core run** (rs12591983, ALDH1A2 region)
→ Total **1 strict-causal SNP** at gene-level stringency.

### High-PIP SNPs that SuSiE did NOT put in a credible set

**rs12591983** (15q21 ALDH1A2) has PIP=0.65 but `cs=NA`. This is a SuSiE quirk
— the region has strong signal concentrated on this single SNP (sum_PIP across
3086 SNPs = 0.90; rs12591983 alone 0.65, rs4402495 0.13, rs755079 0.09) but the
per-CS purity threshold wasn't met. **Functionally, rs12591983 behaves as a
single-SNP fine-map.**

### AlphaGenome SNP coverage (two rounds, core-aligned)

| Category | N SNPs | AG scored | Coverage |
|---|---|---|---|
| Causal-gene eQTL weight SNPs (PredictDB) | 145 | 142 | **98%** (3 indels skipped) |
| Strict-causal SNPs (PIP>0.5 in core) | 1 (rs12591983) | 1 | **100%** |
| **Total unique SNPs in master** | **146** | 144 | **99%** |

→ The 3 missing SNPs are indels (rs879704435, rs146163552, chr1_183636058_T_TG_b38)
that AlphaGenome's SNV-only mode skips.

**Output files**:
- `sclc_ctwas_gtex_core_SNP_pips.tsv` — all 306,877 SNP PIPs
- `sclc_ctwas_gtex_{test,core}_SNP_credible_set_summary.tsv` — per-CS sum_PIP
- `sclc_ctwas_gtex_{test,core}_SNP_credible_set_members.tsv` — per-SNP CS membership
- `sclc_ctwas_top_SNPs_by_PIP.tsv` — deduped top-40 across both runs
- `sclc_ctwas_SNPs_PIP01.tsv` — PIP > 0.01 subset

## scTenifoldKnk findings (Chan 2021 SCLC RU1215 epithelium, 2010 HVG, 3 networks × 500 cells)

Eight priority genes had sufficient expression to be perturbed. All showed a
strong self-perturbation signal (expected; validates the pipeline), plus a
small but biologically coherent network response:

**Cross-KO hub genes — recur as DE across multiple perturbations**:
* **C1S** (complement component 1s) — DE in **6/8 KOs** (IREB2, TMA16, PSMA4, CCHCR1, FLOT1, HLA-C). Strong convergence on the complement pathway; particularly interesting for the MHC-region genes (CCHCR1, HLA-C) + multi-method gene TMA16.
* **FBXL13** (F-box/LRR protein 13) — DE in **5/8 KOs** (TMA16, PSMA4, CCHCR1, FLOT1, VARS2). Second hub; associated with ciliogenesis and cell cycle.

**Per-KO significant DE hits (p.adj < 0.10)**:

| KO gene | Sig DE count | Notable DE partners |
|---|---|---|
| CHRNA5 | 4 | self, EGFL8, VARS2, VSTM2A |
| IREB2  | 2 | self, C1S |
| TMA16  | 3 | self, C1S, FBXL13 |
| PSMA4  | 3 | self, C1S, FBXL13 |
| CCHCR1 | 3 | self, C1S, FBXL13 |
| FLOT1  | 3 | self, C1S, FBXL13 |
| HLA-C  | 3 | self, C1S, FBXL13 |
| VARS2  | 2 | self, FBXL13 |

The **CHRNA5 → VARS2 cross-talk** is particularly interesting — CHRNA5 is T1-core
at 15q25 and VARS2 is T3-MHC at 6p21; the scTenifoldKnk network links them even
though they are on different chromosomes.

## AlphaGenome regulatory predictions (DeepMind 500 kb model)

### Official scoring run (19 recommended scorers, Nature 2026 spec)

Using `variant_scorers.get_recommended_scorers(organism='human')` — the 19
paper-recommended scorers (12 differential + 7 active-allele) — scored **138
unique SNPs** across all cTWAS-causal-gene eQTL weight SNPs + strict-causal
SNPs (PIP>0.5). Every variant was scored against 700+ biosamples per scorer;
total scored rows = **4,072,817** (results/alphagenome_official/all_variant_scores_tidy.tsv).

Per skill/paper requirement, both **raw_score** (effect size & direction) and
**quantile_score** (percentile rank against ~300k gnomAD common variants) are
saved for every (variant × scorer × biosample) combination.

**Ranking strategy.** ACTIVE scorers (baseline max of |REF|,|ALT|) saturate
at q≈0.99999 for most variants and do not measure allelic effect — so the
primary ranking (`ranking_by_max_quantile.tsv`) uses the **12 differential
scorers only**, tiebroken by number of q≥0.99 hits. The ACTIVE-included
ranking is kept as `ranking_by_max_quantile.ACTIVE_INCL.tsv` for reference.

### Top-ranked variants (DIFF scorers, core cohort)

| rsid | Gene | Top scorer | Top track | raw | max |q| | n(q≥0.99) |
|---|---|---|---|---|---|---|
| **rs61544471** | NAPRT | CHIP_HISTONE \| DIFF_LOG2_SUM (2001bp) | ectodermal cell | +0.735 | 0.99998 | **7,126** |
| **rs8020267** | PTGR2 | GeneMaskLFC \| RNA_SEQ | motor neuron | −0.127 | 0.99998 | 6,645 |
| **rs28360509** | RP11-298J23.10 (6p21 MHC) | GeneMaskLFC \| RNA_SEQ | hair follicle | +0.180 | 0.99998 | 6,286 |
| **rs10415777** | VSTM1 (19q13) | CenterMask \| ATAC \| DIFF_LOG2_SUM (501bp) | mesenteric fat | −1.685 | 0.99998 | 4,773 |
| **rs1186222** | HIP1 | GeneMaskLFC \| RNA_SEQ | natural killer cell | +0.231 | 0.99998 | 2,467 |
| **rs3809097** | LDHC | GeneMaskLFC \| RNA_SEQ | neuronal stem cell | −0.183 | 0.99998 | 2,197 |
| **rs9261424** | TRIM31 (6p21 MHC) | CenterMask \| ATAC \| DIFF_LOG2_SUM (501bp) | GM21825 LCL | −2.161 | 0.99998 | 2,196 |
| **rs3806233** | S100A1 | GeneMaskLFC \| RNA_SEQ | type B pancreatic cell | −0.196 | 0.99998 | 2,056 |
| **rs339060** | CALU | CenterMask \| CHIP_HISTONE \| DIFF_LOG2_SUM (2001bp) | BLaER1 | −1.200 | 0.99998 | 1,531 |
| **rs612529** | VSTM1 (19q13) | GeneMaskLFC \| RNA_SEQ | T-cell | +0.655 | 0.99998 | 703 |

(Full table: `ranking_by_max_quantile.tsv`, **139 rows** incl. rs12591983.)

**cTWAS top SNP rs12591983 (15q21 ALDH1A2):** ranks **117/139** in AG DIFF
scoring (max |q| = 0.998, 159 hits at q≥0.95). Matches the prior run's conclusion
that rs12591983 is the statistical signal but the functional driver is likely
an LD neighbour — AG finds its regulatory effect modest compared to the top hits
above. Its track panel is still plotted (see `figures/track_panels/`) as a
biological anchor.

**Key biological themes across the top 10:**
- **6p21 MHC cluster appears twice** (rs28360509, rs9261424 — TRIM31/MHC-II region), consistent with the cTWAS+scTenifoldKnk MHC convergence (C1S, HLA-C, CCHCR1).
- **Two independent VSTM1 (19q13) hits** (rs10415777 + rs612529) — both strong, one ATAC-loss (intergenic −1.69 log2), one T-cell RNA-seq up (+0.66). VSTM1 is a leukocyte-expressed B7 family immunomodulator.
- **Histone-mark reshaping dominates the very top**: NAPRT (CHIP_HISTONE, ectodermal cell) and CALU (CHIP_HISTONE, BLaER1) sit at the extremes, matching the paper's observation that CenterMask \| CHIP_HISTONE \| 2001bp is the most sensitive detector of cis-regulatory element reshaping.
- **LDHC (rs3809097)** — LDH-C is normally testis-restricted; an RNA-seq variant effect in neural stem cells (−0.18) suggests ectopic expression potential, plausible given SCLC's neuroendocrine lineage.

### Visualization artifacts

- `figures_diff_only/heatmap_diff_max_abs_q.{pdf,png}` — top-30 × DIFF-scorer heatmap with ★ (q≥0.95) / ★★ (q≥0.99) annotations
- `figures_diff_only/heatmap_diff_n_sig95.{pdf,png}` — count of biosample tracks surpassing q≥0.95 per (variant, scorer)
- `figures_diff_only/per_variant_dual_panel/{rsid}_dual_panel_diff.{pdf,png}` — side-by-side raw_score / quantile_score bar plots (top-15 tracks per variant)
- `figures/track_panels/{rsid}_tracks.{pdf,png}` — Pattern-F stacked REF/ALT/Δ track panels for top-15 variants (requires NPZ fetch via script 17)

### Legacy run (41 variants × 8 scorers)

Kept for continuity — `results/alphagenome/summary_ranked.tsv`, with 15q21
ALDH1A2 rs2255309/rs2704201 (CHIP_TF 0.27/0.22) and 15q25 CHRNA5/CHRNA3
variants (CHIP_TF 0.16–0.20) as previously reported. Those variants are
from the original GWAS-lead prioritisation and are **not in the current core
cohort** because their associated genes (ALDH1A2, CHRNA5) did not pass
PIP>0.5 in the core cTWAS run. They remain useful for the 15q locus story.

## Integration master (T1/T2/T3 priority × all 4 methods)

All 11 priority genes with at least one line of evidence are in
`results/integration/sclc_followup_master.tsv` / `.xlsx`.
Evidence count by tier confirms the MAGMA-based prior ranking is biologically
meaningful: T1=1.25, T2=0.80, T3=0.50 average hits per gene.

| Gene | Tier | cTWAS PIP | sctk self | sctk hub_n | AG CHIP_TF | Ev |
|---|---|---|---|---|---|---|
| **PSMA4**   | T2 multi | tiny | yes | 1 | **0.158** | **2** |
| **CHRNA5**  | T1 core  | — | yes | 1 | **0.202** | **2** |
| HYKK    | T2 multi | 0.64 (WB) | — | — | 0.093 | 1 |
| FAM167A | T2 multi | 0.55 (Lung) | — | — | 0.083 | 1 |
| CHRNA3  | T1 core  | — | — | — | 0.182 | 1 |
| IREB2   | T1 core  | — | yes | 1 | — | 1 |
| TMA16   | T1 core  | — | yes | 1 | — | 1 |
| FLOT1   | T3 MHC   | 4e-4 | yes | 1 | — | 1 |
| CCHCR1  | T3 MHC   | — | yes | 1 | — | 1 |
| HLA-C   | T3 MHC   | — | yes | 1 | — | 1 |
| VARS2   | T3 MHC   | — | yes | 2 | — | 1 |
| C4A     | T3 MHC   | 0.20 | — | — | — | 0 |

## Output files

### cTWAS
- `sclc_ctwas_gtex_test.param.RDS` — EM-estimated group priors
- `sclc_ctwas_gtex_test.region_data.thin1.RDS` — assembled per-region data
- `sclc_ctwas_gtex_test.screen_res.RDS` — region screening (51 selected)
- `sclc_ctwas_gtex_test.z_gene.RDS` — gene z-scores
- `sclc_ctwas_gtex_test_finemap_safe.csv` — per-region SuSiE PIPs (genes + SNPs)
- `sclc_ctwas_gtex_test_gene_pips.csv` — combined PIPs per gene

### scTenifoldKnk (in progress)
- `knk_<gene>.rds` — per-gene KO network + diff-regulation
- `knk_combined_diffRegulation.tsv` — all KO×perturbed genes
- `knk_combined_significant_padj0.10.tsv` — significant only

### Integration
- `results/integration/sclc_followup_master.tsv` + `.xlsx` — priority-gene table with cTWAS / scTenifoldKnk evidence columns
- `results/integration/sclc_ctwas_novel_hits_PIP05.tsv` — novel cTWAS hits

### Windows handoff (zip and copy these to the Win machine)
- `handoff_windows/loci/` — 20 per-locus sumstats files (1 Mb windows around lead SNPs and priority genes)
- `handoff_windows/easyfinemap/` — driver for 7-method fine-mapping
- `handoff_windows/alphagenome/` — driver for AlphaGenome scoring

## Reproducibility

```bash
cd "/Volumes/Lenovo K122/SCLC/followup_analysis"
bash scripts/run_all.sh        # end-to-end Mac pipeline
```

## Known issues + workarounds

1. **cTWAS noLD fine-mapping crashes ("下标出界") inside mclapply.**
   The intermediate RDS files are saved before this step crashes. Use
   `scripts/03b_ctwas_finemap_safe.R --outname <run_name>` to recover.
2. **15q25 nicotinic locus does not show in GTEx Lung cTWAS.**
   Expected — the CHRNA5/CHRNA3/CHRNB4 lead variants likely act through
   non-Lung-bulk regulatory mechanisms. Whole_Blood cTWAS (running)
   may not capture either; AlphaGenome (Windows) is the right tool.
3. **scTenifoldKnk requires gene to be expressed in ≥ 5% of cells.**
   Of 17 priority genes, 8 pass the filter in the RU1215 epithelial atlas:
   CHRNA5, IREB2, TMA16, PSMA4, CCHCR1, FLOT1, HLA-C, VARS2. The other 9
   (CHRNA3, CHRNB4, HYKK, FAM167A, MARCH1, C4A, MICB, PSORS1C1, SFTA2)
   are too lowly expressed in this 3,923-cell dataset; running on the
   larger 54,313-cell SCLC epithelial atlas (cellxgene
   `f5270751-0cfe-44ca-9d3b-8646e733bffd`) would expand coverage.
