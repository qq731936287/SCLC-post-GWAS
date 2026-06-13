# SCLC follow-up: cTWAS · scTenifoldKnk · easyfinemap · AlphaGenome

This folder holds the four post-discovery analyses planned on top of the
SCLC GWAS+InsightGWAS+MAGMA paper. Mac runs cTWAS and scTenifoldKnk; the
Windows machine runs easyfinemap and AlphaGenome.

## Inputs reused from the parent project

* `../results/meta_SCLC_McKay_FinnGen.tsv.gz` — McKay+FinnGen meta GWAS, hg38, 9.27M variants
* `../results/meta_SCLC_significant.tsv` — 272 genome-wide significant variants
* `../figures/Figure_4_gene_key.tsv` — 50 Bonferroni-significant genes (4 frameworks)
* `../figures/Figure_3_locus_key.tsv` — 18 high-confidence loci (Convergent / Function-rich / Prediction-priority)
* `../figures/Figure_5_gene_key.tsv` — pathway-anchor genes

## External data dependencies

* `/Volumes/Lenovo K122/GWAS/data_ref/1kg.v3_hg38/per_chrom/EUR_chr{1..22}.{bed,bim,fam}` — LD reference
* GTEx v8 mashr PredictDB — Zenodo 3518299 `mashr_eqtl.tar` (extract Lung + Whole_Blood into `data/predictdb_gtex_v8/`)
* `/Volumes/Lenovo K122/GWAS/COPD_Project/results/mctwas/LD_cache/` — pre-computed cTWAS LD matrices (symlinked, hg38 EUR LDetect regions, reused across projects)
* GEO GSE164019 — Chan 2021 SCLC scRNA-seq (downloaded into `data/scrna_sclc/`)

## Folder layout

```
followup_analysis/
├── data/
│   ├── gene_lists/           ← consolidated positive-gene table + tier subset
│   ├── gwas/                 ← SCLC meta GWAS reformatted for cTWAS
│   └── scrna_sclc/           ← Chan 2021 scRNA-seq (GSE164019_RAW.tar)
├── scripts/
│   ├── 00_consolidate_gene_list.R       ← build master + priority gene lists
│   ├── 01_prepare_gwas_for_ctwas.R      ← reformat meta to z_snp / per-locus
│   ├── 02_ctwas_build_snpmap.R          ← build hg38 EUR snp_map (one-time)
│   ├── 03_ctwas_run_sclc.R              ← multigroup cTWAS driver (test|lung|all)
│   ├── 03b_ctwas_finemap_safe.R         ← per-region safe fine-mapping
│   ├── 04_download_chan2021_sclc_scrna.sh  ← GEO downloader
│   ├── 04b_prep_chan2021_scrna.py       ← 10x → AnnData → dgCMatrix RDS
│   ├── 05_sctenifoldKnk_run.R           ← KO each priority gene
│   ├── 06_define_loci_for_finemap.R     ← define Win handoff loci + per-locus sumstats
│   └── 99_integrate_methods.R           ← merge 4 methods → master tier table
├── results/
│   ├── ctwas/                ← cTWAS outputs (PIPs, params)
│   ├── sctenifoldknk/        ← per-gene KO networks + diffRegulation
│   └── integration/          ← final master + xlsx
├── handoff_windows/
│   ├── README_WINDOWS_HANDOFF.md
│   ├── loci/                 ← 20 per-locus sumstats files + locus index
│   ├── easyfinemap/          ← driver scripts for 7-method fine-mapping
│   └── alphagenome/          ← driver scripts for AlphaGenome scoring
└── logs/                     ← run logs
```

## Run order (Mac)

```bash
cd "/Volumes/Lenovo K122/SCLC/followup_analysis"

# 1. master gene list + priority subset
Rscript scripts/00_consolidate_gene_list.R

# 2. reformat sumstats
Rscript scripts/01_prepare_gwas_for_ctwas.R

# 3. cTWAS — GTEx v8 mashr PredictDB models (Lung primary + Whole_Blood)
#    (a) one-time: cache snp_map (skip if already cached)
Rscript scripts/02_ctwas_build_snpmap.R
#    (b) one-time: download + extract GTEx mashr models
bash   scripts/02b_download_gtex_predictdb.sh
#    (c) main cTWAS run (modes: test=Lung only, core=Lung+WB, multi=5 tissues)
Rscript scripts/03_ctwas_run_sclc.R --mode core --ncore 4
#    (d) optional safe per-region fine-mapping (recovery if (c)'s fine-mapping crashes)
Rscript scripts/03b_ctwas_finemap_safe.R --outname sclc_ctwas_gtex_core

# 4. scRNA-seq (one-time download)
bash scripts/04_download_chan2021_sclc_scrna.sh
python3 scripts/04b_prep_chan2021_scrna.py --max_cells 60000

# 5. scTenifoldKnk
Rscript scripts/05_sctenifoldKnk_run.R \
    --input data/scrna_sclc/sclc_chan2021_counts.rds \
    --genes data/gene_lists/sclc_positive_genes_priority.txt \
    --out   results/sctenifoldknk \
    --ncore 4

# 6. Win-side: easyfinemap + AlphaGenome (see handoff_windows/README)

# 7. integration
Rscript scripts/99_integrate_methods.R
```

## Notes

* Coordinates are GRCh38 throughout.
* cTWAS R_wgt computation is slow on Mac (~28 min per cell type). For the
  full 8-cell lung run expect ~4 hours; consider running overnight.
* scTenifoldKnk runs ~5-15 min per KO target on Mac M5 with 60k cells.
* If the cTWAS fine-mapping step crashes ("subscript out of bounds"), the
  per-region intermediate files are saved — re-run `03b_ctwas_finemap_safe.R`
  to recover.
