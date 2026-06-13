#!/usr/bin/env Rscript
# Export gene-level credible sets with member annotation + per-gene PIP + CS
# sum_PIP. One row per (region, cs) tuple — the credible-set–level fine-mapping
# output.
suppressPackageStartupMessages({
    library(data.table); library(RSQLite); library(openxlsx)
})

FU <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
dbs <- c(file.path(FU, "data/predictdb_gtex_v8/mashr_Lung.db"),
         file.path(FU, "data/predictdb_gtex_v8/mashr_Whole_Blood.db"))
map <- rbindlist(lapply(dbs, function(d) {
  con <- dbConnect(SQLite(), d); on.exit(dbDisconnect(con))
  as.data.table(dbGetQuery(con, "SELECT gene, genename FROM extra"))
}), fill = TRUE)
map <- unique(map, by = "gene")
map[, ensg := sub("\\..*", "", gene)]

results <- list()
for (runname in c("sclc_ctwas_gtex_test", "sclc_ctwas_gtex_core")) {
    f <- file.path(FU, "results/ctwas", paste0(runname, "_finemap_safe.csv"))
    if (!file.exists(f)) next
    fp <- fread(f)
    fp[type == "expression", SYMBOL := map$genename[match(sub("\\..*", "", molecular_id), map$ensg)]]
    fp[type == "SNP", SYMBOL := id]

    # ── Per-CS summary (genes only, CS-level) ──
    cs_rows <- fp[!is.na(cs) & cs != ""]
    cs_summary <- cs_rows[, .(run             = runname,
                              sum_pip         = sum(susie_pip, na.rm = TRUE),
                              n_members       = .N,
                              n_genes         = sum(type == "expression"),
                              n_snps          = sum(type == "SNP"),
                              top_member      = SYMBOL[which.max(susie_pip)],
                              top_pip         = max(susie_pip, na.rm = TRUE),
                              gene_members    = paste0(SYMBOL[type == "expression"],
                                                       "(", round(susie_pip[type == "expression"], 3), ")",
                                                       collapse = " | "),
                              snp_members_n   = sum(type == "SNP")),
                          by = .(region_id, cs)]
    setorder(cs_summary, -sum_pip, -top_pip)
    results[[paste0(runname, "_cs_summary")]] <- cs_summary

    # ── Genes with PIP>0.5 (in CS or not) ──
    gene_hi <- fp[type == "expression" & susie_pip > 0.5]
    gene_hi[, run := runname]
    gene_hi[, in_cs := !is.na(cs) & cs != ""]
    setorder(gene_hi, -susie_pip)
    results[[paste0(runname, "_genes_PIP05")]] <- gene_hi[, .(
        SYMBOL, molecular_id, context, z = round(z, 2),
        susie_pip = round(susie_pip, 3), in_cs, cs, region_id, run)]
}

wb <- createWorkbook()
for (nm in names(results)) {
    addWorksheet(wb, substr(nm, 1, 31))
    writeData(wb, substr(nm, 1, 31), results[[nm]])
}
out_xlsx <- file.path(FU, "results/ctwas/sclc_ctwas_gene_credible_sets.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)
for (nm in names(results))
    fwrite(results[[nm]], file.path(FU, "results/ctwas", paste0("gene_cs_", nm, ".tsv")), sep = "\t")

cat("Wrote ", out_xlsx, "\n")
cat("Plus per-sheet TSVs in results/ctwas/\n")
