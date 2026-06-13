#!/usr/bin/env Rscript
# Build the master "causal gene + its eQTL SNPs + AlphaGenome effects" table.
# For every cTWAS PIP>0.5 gene, extract the SNPs that predict its expression
# (from the PredictDB weights table). Annotate with AlphaGenome scores when
# the SNP is in the AG output.
suppressPackageStartupMessages({
    library(data.table); library(RSQLite); library(openxlsx)
})

FU <- "/Volumes/Lenovo K122/SCLC/followup_analysis"

# ── 1. Load cTWAS PIP>0.5 genes (union across both runs) ──
pip_files <- c(
    lung = file.path(FU, "results/ctwas/sclc_ctwas_gtex_test_finemap_safe.csv"),
    core = file.path(FU, "results/ctwas/sclc_ctwas_gtex_core_finemap_safe.csv"))
genes <- rbindlist(lapply(names(pip_files), function(nm) {
    x <- fread(pip_files[nm])
    x <- x[type == "expression" & susie_pip > 0.5]
    x[, run := nm]
    x
}), fill = TRUE)
cat("Gene PIP>0.5 rows across runs:", nrow(genes), "\n")

# Keep best PIP per (gene, context)
genes_best <- genes[, .SD[which.max(susie_pip)],
                    by = .(molecular_id, context)]

# ── 2. For each gene, extract its eQTL weights from the PredictDB DB ──
dbs <- list(
    Lung        = file.path(FU, "data/predictdb_gtex_v8/mashr_Lung.db"),
    Whole_Blood = file.path(FU, "data/predictdb_gtex_v8/mashr_Whole_Blood.db"))

weights_all <- rbindlist(lapply(names(dbs), function(tissue) {
    con <- dbConnect(SQLite(), dbs[[tissue]]); on.exit(dbDisconnect(con))
    g_ids <- unique(genes_best[context == tissue]$molecular_id)
    if (length(g_ids) == 0) return(NULL)
    q <- sprintf("SELECT gene, rsid, varID, ref_allele, eff_allele, weight
                  FROM weights WHERE gene IN (%s)",
                 paste0("'", g_ids, "'", collapse = ","))
    w <- as.data.table(dbGetQuery(con, q))
    w[, tissue_model := tissue]
    w
}), fill = TRUE)
cat("Total eQTL SNPs across causal genes:", nrow(weights_all), "\n")

# ── 3. Annotate each gene with a symbol ──
ext_all <- rbindlist(lapply(dbs, function(d) {
    con <- dbConnect(SQLite(), d); on.exit(dbDisconnect(con))
    as.data.table(dbGetQuery(con, "SELECT gene, genename FROM extra"))
}))
ext_all <- unique(ext_all, by = "gene")
weights_all <- merge(weights_all, ext_all[, .(gene, genename)], by = "gene", all.x = TRUE)

# ── 4. Attach AlphaGenome scores when available ──
ag_file <- file.path(FU, "results/alphagenome/summary.tsv")
if (file.exists(ag_file)) {
    ag <- fread(ag_file)
    eff_cols <- grep("_max_abs$", names(ag), value = TRUE)
    ag[, overall_max_abs := apply(.SD, 1, max, na.rm = TRUE), .SDcols = eff_cols]
    ag_slim <- ag[, .(rsid = id,
                      ag_chip_tf  = CHIP_TF_max_abs,
                      ag_dnase    = DNASE_max_abs,
                      ag_atac     = ATAC_max_abs,
                      ag_overall  = overall_max_abs)]
    weights_all <- merge(weights_all, ag_slim, by = "rsid", all.x = TRUE)
}

# ── 5. Attach GWAS z (from SCLC meta) ──
gwas <- fread(file.path(FU, "data/gwas/sclc_meta_for_ctwas.tsv.gz"),
              select = c("id", "z", "p", "nearest_gene"))
setnames(gwas, "id", "rsid")
weights_all <- merge(weights_all, gwas[, .(rsid, gwas_z = z, gwas_p = p)], by = "rsid", all.x = TRUE)

# ── 6. Attach cTWAS gene PIP ──
genes_best[, ensg_raw := molecular_id]
weights_all <- merge(weights_all,
                     genes_best[, .(ensg_raw, context, gene_pip = susie_pip,
                                    gene_cs = cs, gene_region = region_id)],
                     by.x = c("gene", "tissue_model"),
                     by.y = c("ensg_raw", "context"),
                     all.x = TRUE)

# ── 7. Finalize column order ──
weights_all[, abs_weight := abs(weight)]
setorder(weights_all, -gene_pip, genename, -abs_weight)
out <- weights_all[, .(
    gene_symbol = genename, gene_ensg = gene,
    tissue = tissue_model, gene_pip = round(gene_pip, 3),
    gene_cs, gene_region,
    rsid, varID, ref = ref_allele, alt = eff_allele,
    eqtl_weight = round(weight, 4),
    gwas_z = round(gwas_z, 2), gwas_p,
    ag_chip_tf = round(ag_chip_tf, 3),
    ag_dnase   = round(ag_dnase, 3),
    ag_overall = round(ag_overall, 3))]

fwrite(out, file.path(FU, "results/integration/causal_gene_eqtl_SNP_map.tsv"), sep = "\t")
wb <- createWorkbook(); addWorksheet(wb, "gene_eqtl_snps"); writeData(wb, 1, out)
saveWorkbook(wb, file.path(FU, "results/integration/causal_gene_eqtl_SNP_map.xlsx"), overwrite = TRUE)

cat("\n=== Summary ===\n")
cat("Causal genes (PIP>0.5): ", nrow(genes_best), "\n")
cat("eQTL SNPs across all:   ", nrow(out), "\n")
cat("SNPs with AG scores:    ", sum(!is.na(out$ag_overall)), "\n")

cat("\n=== Top 20 eQTL SNPs (by cTWAS gene PIP × |weight|) ===\n")
top <- out[!is.na(gene_pip)][order(-gene_pip, -abs(eqtl_weight))][1:20]
print(top)

cat("\nWrote:\n ", file.path(FU, "results/integration/causal_gene_eqtl_SNP_map.tsv"),
    "\n ", file.path(FU, "results/integration/causal_gene_eqtl_SNP_map.xlsx"), "\n")
