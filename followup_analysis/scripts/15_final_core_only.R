#!/usr/bin/env Rscript
# Rebuild all integration outputs using ONLY core (Lung + Whole_Blood) run.
# Lung-only test run is kept on disk for QC but excluded from master tables.
suppressPackageStartupMessages({
    library(data.table); library(RSQLite); library(openxlsx)
})

FU <- "/Volumes/Lenovo K122/SCLC/followup_analysis"

# ── Load only core run ──
core <- fread(file.path(FU, "results/ctwas/sclc_ctwas_gtex_core_finemap_safe.csv"))

# Gene symbol map (union across mashr DBs)
dbs <- c(file.path(FU, "data/predictdb_gtex_v8/mashr_Lung.db"),
         file.path(FU, "data/predictdb_gtex_v8/mashr_Whole_Blood.db"))
map <- rbindlist(lapply(dbs, function(d) {
    con <- dbConnect(SQLite(), d); on.exit(dbDisconnect(con))
    as.data.table(dbGetQuery(con, "SELECT gene, genename FROM extra"))
}), fill = TRUE)
map <- unique(map, by = "gene")
map[, ensg := sub("\\..*", "", gene)]
core[type == "expression", SYMBOL := map$genename[match(sub("\\..*", "", molecular_id), map$ensg)]]
core[type == "SNP", SYMBOL := id]

# ── 1. Causal genes (PIP > 0.5 in core) ──
genes_hi <- core[type == "expression" & susie_pip > 0.5]
genes_hi[, in_cs := !is.na(cs) & cs != ""]
setorder(genes_hi, -susie_pip)
cat("Causal genes (PIP>0.5, core):", nrow(genes_hi),
    "  in formal CS:", sum(genes_hi$in_cs),
    "  with PIP>0.8:", sum(genes_hi$susie_pip > 0.8), "\n")

# Best PIP per (symbol, context)
genes_best <- genes_hi[, .SD[which.max(susie_pip)], by = .(molecular_id, context)]

# ── 2. eQTL weight SNPs for these genes (from PredictDB) ──
weights_all <- rbindlist(lapply(c("Lung", "Whole_Blood"), function(tissue) {
    db <- file.path(FU, sprintf("data/predictdb_gtex_v8/mashr_%s.db", tissue))
    con <- dbConnect(SQLite(), db); on.exit(dbDisconnect(con))
    g_ids <- unique(genes_best[context == tissue]$molecular_id)
    if (length(g_ids) == 0) return(NULL)
    q <- sprintf("SELECT gene, rsid, varID, ref_allele, eff_allele, weight
                  FROM weights WHERE gene IN (%s)",
                 paste0("'", g_ids, "'", collapse = ","))
    w <- as.data.table(dbGetQuery(con, q))
    w[, tissue_model := tissue]; w
}), fill = TRUE)
weights_all <- merge(weights_all, map[, .(gene, genename)], by = "gene", all.x = TRUE)
cat("eQTL weight SNPs across causal genes:", nrow(weights_all), "\n")

# ── 3. Strict-causal SNPs from cTWAS SuSiE (core run) ──
# Definition: in formal 95% CS  OR  individual PIP>0.5
core_snp <- core[type == "SNP"]
cs_summary <- core_snp[!is.na(cs) & cs != "",
                        .(n_snp = .N, sum_pip = sum(susie_pip)),
                        by = .(region_id, cs)]
valid_cs <- cs_summary[sum_pip >= 0.95]
cs_member_snps <- merge(core_snp, valid_cs[, .(region_id, cs)], by = c("region_id","cs"))
orphan_snps <- core_snp[(is.na(cs) | cs == "") & susie_pip > 0.5]
strict_causal_snps <- unique(c(cs_member_snps$id, orphan_snps$id))
cat("Strict causal SNPs (95% CS member OR PIP>0.5):", length(strict_causal_snps), "\n")

# ── 4. AlphaGenome scores (rounds 1+2 union) ──
ag1 <- fread(file.path(FU, "results/alphagenome/summary.tsv"))
ag2 <- fread(file.path(FU, "results/alphagenome/eqtl_summary.tsv"))
common <- intersect(names(ag1), names(ag2))
ag <- rbind(ag1[, ..common], ag2[, ..common], fill = TRUE)
eff_cols <- grep("_max_abs$", names(ag), value = TRUE)
ag[, overall_max_abs := apply(.SD, 1, max, na.rm = TRUE), .SDcols = eff_cols]
ag_slim <- unique(ag[, .(rsid = id, ag_chip_tf = CHIP_TF_max_abs,
                          ag_dnase = DNASE_max_abs, ag_atac = ATAC_max_abs,
                          ag_cage = CAGE_max_abs, ag_overall = overall_max_abs)],
                  by = "rsid")

# ── 5. GWAS z attach ──
gwas <- fread(file.path(FU, "data/gwas/sclc_meta_for_ctwas.tsv.gz"),
              select = c("id", "z", "p"))
setnames(gwas, "id", "rsid")

# ── 6. Build the gene-eQTL-SNP map (CORE-only) ──
geq <- weights_all[, .(gene_symbol = genename, gene_ensg = gene,
                        tissue = tissue_model,
                        rsid, varID, ref = ref_allele, alt = eff_allele,
                        eqtl_weight = round(weight, 4))]
geq <- merge(geq, genes_best[, .(molecular_id, context, gene_pip = susie_pip,
                                  gene_cs = cs, gene_region = region_id)],
             by.x = c("gene_ensg","tissue"),
             by.y = c("molecular_id","context"), all.x = TRUE)
geq <- merge(geq, ag_slim, by = "rsid", all.x = TRUE)
geq <- merge(geq, gwas, by = "rsid", all.x = TRUE)
setnames(geq, c("z","p"), c("gwas_z","gwas_p"))
geq[, is_strict_causal_SNP := rsid %in% strict_causal_snps]
geq[, abs_w := abs(eqtl_weight)]
setorder(geq, -gene_pip, gene_symbol, -abs_w)
geq[, abs_w := NULL]

# ── 7. scTenifoldKnk ──
sk_f <- file.path(FU, "results/sctenifoldknk/knk_combined_diffRegulation.tsv")
if (file.exists(sk_f)) {
    sk <- fread(sk_f)
    hub  <- sk[p.adj < 0.10, .(sctk_hub_n = .N), by = gene]
    self <- sk[gene == ko_gene, .(gene = ko_gene, sctk_self_DE = TRUE)]
    ko_g <- unique(sk[, .(gene = ko_gene, sctk_was_KOed = TRUE)])
    geq <- merge(geq, hub,  by.x = "gene_symbol", by.y = "gene", all.x = TRUE)
    geq <- merge(geq, self, by.x = "gene_symbol", by.y = "gene", all.x = TRUE)
    geq <- merge(geq, ko_g, by.x = "gene_symbol", by.y = "gene", all.x = TRUE)
}

# ── 8. Add SCLC priority flag ──
prio <- tryCatch(readLines(file.path(FU, "data/gene_lists/sclc_positive_genes_priority.txt")),
                 error = function(e) character(0))
geq[, is_SCLC_priority := gene_symbol %in% prio]

# ── 9. Add the strict-causal orphan SNP rs12591983 (not in any eQTL model) ──
# So it appears in master with no gene
orphan_row <- data.table(rsid = "rs12591983", gene_symbol = "(no eQTL model)",
                          gene_ensg = NA_character_, tissue = NA_character_,
                          varID = NA_character_,
                          ref = "C", alt = "T", eqtl_weight = NA_real_,
                          gene_pip = NA_real_, gene_cs = NA_character_,
                          gene_region = "15_58149167_59401917",
                          ag_chip_tf = ag_slim[rsid=="rs12591983"]$ag_chip_tf,
                          ag_dnase   = ag_slim[rsid=="rs12591983"]$ag_dnase,
                          ag_atac    = ag_slim[rsid=="rs12591983"]$ag_atac,
                          ag_cage    = ag_slim[rsid=="rs12591983"]$ag_cage,
                          ag_overall = ag_slim[rsid=="rs12591983"]$ag_overall,
                          gwas_z = gwas[rsid=="rs12591983"]$z,
                          gwas_p = gwas[rsid=="rs12591983"]$p,
                          is_strict_causal_SNP = TRUE,
                          sctk_hub_n = NA_integer_,
                          sctk_self_DE = NA, sctk_was_KOed = NA,
                          is_SCLC_priority = FALSE)
final <- rbind(geq, orphan_row, fill = TRUE)

# ── 10. Save ──
out_tsv  <- file.path(FU, "results/integration/FINAL_master_gene_SNP_core.tsv")
out_xlsx <- file.path(FU, "results/integration/FINAL_master_gene_SNP_core.xlsx")
fwrite(final, out_tsv, sep = "\t")

# Per-gene summary
gene_sum <- final[!is.na(gene_pip), .(
    tissues       = paste(unique(tissue), collapse = "/"),
    max_gene_pip  = max(gene_pip, na.rm = TRUE),
    in_cs         = any(!is.na(gene_cs) & gene_cs != ""),
    n_eqtl_snps   = uniqueN(rsid),
    n_strict_SNPs = sum(is_strict_causal_SNP, na.rm = TRUE),
    best_AG_snp   = rsid[which.max(ag_overall)],
    best_AG_score = max(ag_overall, na.rm = TRUE),
    sctk_hub_n    = max(sctk_hub_n, na.rm = TRUE),
    sctk_was_KOed = any(sctk_was_KOed, na.rm = TRUE),
    is_priority   = any(is_SCLC_priority, na.rm = TRUE)
), by = gene_symbol]
gene_sum[is.na(sctk_hub_n) | is.infinite(sctk_hub_n), sctk_hub_n := NA_integer_]
gene_sum[is.infinite(best_AG_score), best_AG_score := NA]
setorder(gene_sum, -max_gene_pip)

wb <- createWorkbook()
addWorksheet(wb, "all_gene_SNP_pairs"); writeData(wb, 1, final)
addWorksheet(wb, "per_gene_summary"); writeData(wb, 2, gene_sum)
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

# ── 11. Report ──
cat("\n━━━ FINAL MASTER (CORE-ONLY) ━━━\n")
cat("Causal genes (PIP>0.5)              :", nrow(gene_sum), "\n")
cat("eQTL-weight SNPs across these genes :", uniqueN(geq$rsid), "\n")
cat("Strict-causal SNPs (95% CS or PIP>0.5):", length(strict_causal_snps), "\n")
cat("AG-scored SNPs in master            :", sum(!is.na(final$ag_overall)), "/", nrow(final), "\n")

cat("\n=== 18 strict-causal SNPs (按 AG 排序) ===\n")
strict <- final[is_strict_causal_SNP == TRUE]
strict_uniq <- unique(strict, by = "rsid")
setorder(strict_uniq, -ag_chip_tf, na.last = TRUE)
print(strict_uniq[, .(rsid, gene_symbol, gene_pip, gwas_z,
                       ag_chip_tf = round(ag_chip_tf,3),
                       ag_overall = round(ag_overall,3))])

cat("\nFiles:\n  ", out_tsv, "\n  ", out_xlsx, "\n")
