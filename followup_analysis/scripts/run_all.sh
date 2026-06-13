#!/usr/bin/env bash
# Driver — run the full SCLC follow-up Mac pipeline end-to-end.
# Skips steps whose outputs already exist.
set -euo pipefail
cd "$(dirname "$0")/.."

echo "================ SCLC follow-up driver ================"
echo "PWD: $(pwd)"

# 0. Master gene list
[[ -s data/gene_lists/sclc_positive_genes_priority.txt ]] || \
    Rscript scripts/00_consolidate_gene_list.R

# 1. Reformat GWAS
[[ -s data/gwas/sclc_meta_for_ctwas.tsv.gz ]] || \
    Rscript scripts/01_prepare_gwas_for_ctwas.R

# 2. snp_map / LD cache (one-time)
[[ -s results/ctwas/snp_map.RDS ]] || \
    Rscript scripts/02_ctwas_build_snpmap.R

# 2b. GTEx mashr models
if [[ ! -s data/predictdb_gtex_v8/mashr_Lung.db ]]; then
    bash scripts/02b_download_gtex_predictdb.sh
fi

# 3. cTWAS run (Lung + Whole_Blood)
if [[ ! -s results/ctwas/sclc_ctwas_gtex_core_finemap.csv ]]; then
    Rscript scripts/03_ctwas_run_sclc.R --mode core --ncore 4 \
        2>&1 | tee logs/ctwas_core.log
fi

# 4. SCLC scRNA-seq prep
if [[ ! -s data/scrna_sclc/sclc_RU1215_epithelial_counts.rds ]]; then
    python3 scripts/04c_prep_cellxgene_sclc.py
fi

# 5. scTenifoldKnk
if [[ ! -s results/sctenifoldknk/knk_combined_diffRegulation.tsv ]]; then
    Rscript scripts/05_sctenifoldKnk_run.R \
        --input data/scrna_sclc/sclc_RU1215_epithelial_counts.rds \
        --genes data/gene_lists/sclc_positive_genes_priority.txt \
        --out   results/sctenifoldknk \
        --ncore 4 \
        2>&1 | tee logs/sctenifoldKnk.log
fi

# 6. Win-side handoff (already prepared)
[[ -s handoff_windows/loci/loci_definition.tsv ]] || \
    Rscript scripts/06_define_loci_for_finemap.R

# 7. Integration (only meaningful after Win-side methods land back here)
Rscript scripts/99_integrate_methods.R || true

echo "================ Done. ================"
