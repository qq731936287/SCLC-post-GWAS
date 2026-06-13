# SCLC follow-up Windows handoff package

This folder contains everything needed to run the two compute-heavy methods on
the Windows machine:

* **easyfinemap** — 7-method fine-mapping
* **AlphaGenome** — variant effect prediction with the DeepMind genome model

The Mac side already finished cTWAS and scTenifoldKnk; results are in
`SCLC/followup_analysis/results/{ctwas,sctenifoldknk}` (NOT shipped here, you
do not need them to run the Windows side).

## Folder layout

```
handoff_windows/
├── README_WINDOWS_HANDOFF.md          ← this file
├── loci/
│   ├── loci_definition.tsv            ← 20 loci (3 GWAS-lead + 17 gene-anchored)
│   ├── loci_with_lead.tsv             ← lead SNP per locus
│   └── L_*.sumstats.tsv               ← per-locus sumstats (one file per locus)
├── easyfinemap/                       ← 7-method fine-mapping inputs/scripts
│   ├── easyfinemap_inputs.tsv         ← per-locus input table for easyfinemap
│   ├── run_easyfinemap_windows.bat    ← Windows batch driver
│   └── run_easyfinemap.py             ← per-locus Python runner
└── alphagenome/                       ← AlphaGenome inputs/scripts
    ├── alphagenome_variants.tsv       ← variants to score (lead + LD buddies)
    ├── alphagenome_genes.tsv          ← gene targets (T1/T2 priority)
    └── run_alphagenome_windows.py     ← Windows AlphaGenome runner
```

## Context: what cTWAS already fine-mapped

cTWAS on the Mac side has already performed joint gene+SNP SuSiE fine-mapping.
Highlights from `../results/ctwas/sclc_ctwas_top_SNPs_by_PIP.tsv`:

* **15q21 ALDH1A2 (region 15_58149167_59401917)** — **rs12591983 SNP PIP = 0.67**
  (z=5.57). Single-variant causal fine-mapping already achieved. easyfinemap is
  useful here mainly to confirm with independent methods (PolyFun, CARMA).
* **15q25 CHRNA5/HYKK (region 15_78223711_80568637)** — HYKK gene PIP = 0.635,
  top SNP rs55853698 PIP = 0.24 (LD-diluted). cTWAS prefers the gene-mediated
  explanation; CARMA/PolyFun may further narrow the SNP credible set.
* **6p21 MHC (region 6_31603441_32714887)** — signal highly diluted across
  56 genes + 97 SNPs; PolyFun with LDSC functional prior is the intended tool.

Prioritize easyfinemap runs on 6p21 MHC, 8p23 FAM167A, 4q32 TMA16, and the
novel sub-threshold loci; 15q21 ALDH1A2 is a confirmatory run.

## Locus definitions

20 loci total:
- **3 GWAS-lead loci** (P < 5e-8) at 15q25 (CHRNA5/CHRNB4 region), 15q21 near
  ALDH1A2, and 16p12 near C16orf82.
- **17 gene-anchored loci** centered on T1/T2 priority genes (CHRNA3, CHRNA5,
  IREB2, TMA16, CHRNB4, FAM167A, HYKK, MARCH1, PSMA4, C4A, CCHCR1, FLOT1,
  HLA-C, MICB, PSORS1C1, SFTA2, VARS2). Each window is gene start − 1 Mb to
  gene end + 1 Mb.

All coordinates are **GRCh38**.

## easyfinemap

The 7 methods bundled by easyfinemap are: ABF, FINEMAP, SuSiE, SuSiE-RSS,
PolyFun-FINEMAP, PolyFun-SuSiE, CARMA. Run them with:

```bat
:: from a Windows shell with easyfinemap installed
cd handoff_windows\easyfinemap
run_easyfinemap_windows.bat
```

`run_easyfinemap.py` iterates over `loci/L_*.sumstats.tsv`, calls easyfinemap
for each locus, and writes per-method credible sets to
`results_easyfinemap/<locus_id>/`.

LD reference: 1000G Phase 3 EUR (already on the Win machine — see
`run_easyfinemap.py` for the path placeholder you need to edit).

## AlphaGenome

`run_alphagenome_windows.py` runs the AlphaGenome model on each priority
variant + 1000 bp surrounding context. It produces:

- per-variant track effects (DNase, ChIP, RNA, Splice)
- gene-level expression deltas for T1/T2 genes within ±500 kb of each variant

The variant set in `alphagenome_variants.tsv` includes:
- the lead SNP per GWAS locus
- the 4-way core gene tier-1 lead SNPs
- (optional) all variants with InsightGWAS prob ≥ 0.99 (toggle in the script)

You will need an AlphaGenome API key — set `ALPHAGENOME_API_KEY` in the
Windows environment first. See the script header for details.

## After both methods finish

Copy the result folders back to the Mac:
```
results_easyfinemap/  → /Volumes/Lenovo K122/SCLC/followup_analysis/results/easyfinemap/
results_alphagenome/  → /Volumes/Lenovo K122/SCLC/followup_analysis/results/alphagenome/
```

Then run the integration script `scripts/99_integrate_all_methods.R` (will be
generated separately) to merge cTWAS + scTenifoldKnk + easyfinemap +
AlphaGenome into one master Tier-1/2/3 evidence table.
