# SCLC post-GWAS analysis code and reproducibility package

This repository contains code, selected source tables, selected derived results,
and documentation for a small-cell lung cancer (SCLC) post-GWAS analysis
project.

The repository is intended as a journal submission companion. Large primary
GWAS summary statistics, model checkpoints, raw AlphaGenome track outputs, raw
single-cell matrices, and high-resolution TIFF figures are intentionally not
stored in GitHub because of file-size and redistribution constraints. See
`DATA_AVAILABILITY.md` for data sources and omitted-file notes.

## Repository layout

| Path | Contents |
|---|---|
| `code/analysis/` | Main GWAS, InsightGWAS, LD score, MAGMA, and model training scripts |
| `code/figures/` | Scripts used to build figures, supplementary tables, legends, abstract, and methods/results text |
| `data/results/` | Selected GWAS meta-analysis result summaries and QC outputs |
| `data/insightgwas/` | Selected InsightGWAS derived tables and model summary files |
| `figures/` | Main figure PDFs, key figure source tables, and supplementary workbook |
| `manuscript/` | Manuscript-adjacent generated files included in the original delivery package |
| `followup_analysis/` | cTWAS, scTenifoldKnk, AlphaGenome, Geneformer, and integration scripts plus selected summary outputs |
| `output/tables/` | Manuscript-matched supplementary table source files |
| `output/scripts/` | Scripts used for manuscript/table/figure post-processing |

## Primary workflows

The original delivery package identifies the following core workflow:

```bash
cd code/analysis
bash run_pipeline.sh
```

Figure and supplement generation scripts are in `code/figures/`. The figure
suite is organized as numbered scripts, with shared packages/theme definitions
in `00_packages_and_theme.R` and master-data preparation in
`01_prepare_master_data.R`.

Follow-up analyses are documented in `followup_analysis/README.md`. The main
Mac-side run order is:

```bash
cd followup_analysis
Rscript scripts/00_consolidate_gene_list.R
Rscript scripts/01_prepare_gwas_for_ctwas.R
Rscript scripts/02_ctwas_build_snpmap.R
Rscript scripts/03_ctwas_run_sclc.R --mode core --ncore 4
Rscript scripts/03b_ctwas_finemap_safe.R --outname sclc_ctwas_gtex_core
python3 scripts/04b_prep_chan2021_scrna.py --max_cells 60000
Rscript scripts/05_sctenifoldKnk_run.R
Rscript scripts/99_integrate_methods.R
```

AlphaGenome scripts read API credentials only from runtime environment
variables such as `ALPHAGENOME_API_KEY`. Do not commit API keys.

## Selected included outputs

Included result files are small enough for GitHub and useful for reviewing the
analysis:

- `data/results/meta_SCLC_significant.tsv`
- `data/results/meta_SCLC_suggestive.tsv`
- `data/results/qc_report.txt`
- `data/insightgwas/clumped_loci_all.tsv`
- `data/insightgwas/novel_loci_clumped.tsv`
- `figures/Supplementary_Tables.xlsx`
- `output/tables/manuscript_matched_supplement_source/*.tsv`
- `followup_analysis/results/integration/FINAL_master_gene_SNP_core.tsv`
- `followup_analysis/results/ctwas/*credible*`
- `followup_analysis/results/alphagenome_official/ranking_by_max_quantile*.tsv`
- `followup_analysis/results/sctenifoldknk/knk_combined_*.tsv`

## Notes for reviewers

The repository is a reproducibility companion, not a full raw-data archive.
Large omitted files are listed in `DATA_AVAILABILITY.md` and can be regenerated
from the public sources and scripts described here, subject to the licenses and
access terms of the original data providers.

