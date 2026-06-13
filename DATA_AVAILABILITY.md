# Data availability and large-file notes

This repository includes code and selected derived outputs needed to inspect the
analysis. It does not include large primary or intermediate files that are not
appropriate for GitHub.

## Public data sources referenced by the project

- FinnGen lung cancer GWAS summary statistics, including SCLC and NSCLC source
  files used in the local project.
- GWAS Catalog / EBI and IEU OpenGWAS summary-statistic resources listed in
  `SCLC_GWAS_Data_Sources.xlsx`.
- GTEx v8 mashr PredictDB models for cTWAS follow-up analyses.
- GEO GSE164019 / Chan 2021 SCLC single-cell RNA-seq reference data used for
  epithelial follow-up analyses.
- AlphaGenome API model outputs generated from submitted variants. API keys are
  not included and must be provided through runtime environment variables.
- Geneformer V2 resources downloaded from the official Geneformer/Hugging Face
  distribution during the Geneformer transfer workflow.

## Omitted local large files

The local project contains large files that were intentionally excluded from
GitHub. Representative omitted categories include:

- Raw or full GWAS summary statistics, for example `*.vcf.gz` and large
  `*.tsv.gz` files.
- Full InsightGWAS inference, prediction, and meta-p-value tables.
- Model checkpoints and scalers, for example `*.pt` and `*.pkl`.
- Raw or processed single-cell matrices, for example `*.h5ad`.
- cTWAS binary objects and caches, for example `*.RDS`.
- AlphaGenome full tidy score tables and track arrays, including large `*.tsv`
  and `*.npz` outputs.
- High-resolution TIFF figure exports.
- Local caches and Python bytecode.

The repository keeps compact summaries, source tables, scripts, figure PDFs,
and manuscript-matched supplementary table sources where practical.

## Recreating omitted data

To recreate the omitted files, obtain the original public resources from the
providers above and run the scripts in:

- `code/analysis/`
- `code/figures/`
- `followup_analysis/scripts/`
- `followup_analysis/handoff_windows/`
- `followup_analysis/geneformer_transfer/scripts/`

For AlphaGenome, set `ALPHAGENOME_API_KEY` in the runtime environment before
running AlphaGenome scripts. Do not place API keys in files, notebooks, logs, or
version control.

