#!/usr/bin/env Rscript
# FINAL master table: for every cTWAS causal gene (PIP>0.5) × its eQTL SNP,
# attach AlphaGenome scores (merged from both rounds), scTenifoldKnk status,
# and rank by a composite causal score.
suppressPackageStartupMessages({
    library(data.table); library(openxlsx)
})

FU <- "/Volumes/Lenovo K122/SCLC/followup_analysis"

# ── 1. Gene-eQTL SNP map ──
geq <- fread(file.path(FU, "results/integration/causal_gene_eqtl_SNP_map.tsv"))

# ── 2. Merge AG round 1 + round 2 ──
ag1 <- fread(file.path(FU, "results/alphagenome/summary.tsv"))
ag2 <- fread(file.path(FU, "results/alphagenome/eqtl_summary.tsv"))
ag1[, source := "AG_round1_cTWAS_SNP"]
ag2[, source := "AG_round2_eQTL_SNP"]

# Harmonize columns
common <- intersect(names(ag1), names(ag2))
ag <- rbind(ag1[, ..common], ag2[, ..common], fill = TRUE)

eff_cols <- grep("_max_abs$", names(ag), value = TRUE)
ag[, overall_max_abs := apply(.SD, 1, max, na.rm = TRUE), .SDcols = eff_cols]
ag_slim <- unique(ag[, .(rsid = id,
                          ag_chip_tf = CHIP_TF_max_abs,
                          ag_dnase   = DNASE_max_abs,
                          ag_atac    = ATAC_max_abs,
                          ag_cage    = CAGE_max_abs,
                          ag_overall = overall_max_abs)], by = "rsid")
cat("AG unique SNPs (rounds 1+2):", nrow(ag_slim), "\n")

# ── 3. Merge AG scores into gene-eQTL map ──
# (prior AG scores in geq table are from round 1 only; refresh with union)
geq[, c("ag_chip_tf", "ag_dnase", "ag_overall") := NULL]
final <- merge(geq, ag_slim, by = "rsid", all.x = TRUE)

# ── 4. scTenifoldKnk KO-DE evidence per gene ──
sctk_f <- file.path(FU, "results/sctenifoldknk/knk_combined_diffRegulation.tsv")
if (file.exists(sctk_f)) {
    sk <- fread(sctk_f)
    sk_sig <- sk[p.adj < 0.10]
    hub  <- sk_sig[, .(sctk_hub_n = .N), by = gene]
    self <- sk[gene == ko_gene, .(gene = ko_gene, sctk_self = TRUE)]
    ko_status <- unique(sk[, .(gene = ko_gene, sctk_was_KOed = TRUE)])
    final <- merge(final, hub,        by.x = "gene_symbol", by.y = "gene", all.x = TRUE)
    final <- merge(final, self,       by.x = "gene_symbol", by.y = "gene", all.x = TRUE)
    final <- merge(final, ko_status,  by.x = "gene_symbol", by.y = "gene", all.x = TRUE)
}

# ── 5. Composite causal-score per gene-SNP pair ──
final[, composite_score := 0.5 * pmin(gene_pip, 1, na.rm = TRUE) +
                           0.3 * pmin(ag_overall, 1, na.rm = TRUE) +
                           0.2 * (pmin(abs(gwas_z) / 10, 1, na.rm = TRUE))]

# ── 6. Annotate T1/T2/T3 priority-gene membership ──
prio <- tryCatch(fread(file.path(FU, "data/gene_lists/sclc_positive_genes_priority.txt"),
                        header = FALSE)$V1, error = function(e) character(0))
final[, is_SCLC_priority := gene_symbol %in% prio]

setorder(final, -gene_pip, -ag_overall, na.last = TRUE)

# ── 7. Save ──
fwrite(final, file.path(FU, "results/integration/FINAL_master_gene_SNP.tsv"), sep = "\t")
wb <- createWorkbook()
addWorksheet(wb, "all_gene_SNP_pairs")
writeData(wb, 1, final)
# Summary sheet: one row per gene
gene_sum <- final[, .(
    tissues      = paste(unique(tissue), collapse = "/"),
    max_gene_pip = max(gene_pip, na.rm = TRUE),
    n_eqtl_snps  = uniqueN(rsid),
    best_snp     = rsid[which.max(composite_score)],
    best_snp_z   = gwas_z[which.max(composite_score)],
    best_snp_AG  = ag_overall[which.max(composite_score)],
    sctk_hub_n, sctk_self, sctk_was_KOed,
    is_priority  = is_SCLC_priority[1]
), by = gene_symbol]
setorder(gene_sum, -max_gene_pip)
gene_sum <- unique(gene_sum, by = "gene_symbol")
addWorksheet(wb, "per_gene_summary"); writeData(wb, 2, gene_sum)
saveWorkbook(wb, file.path(FU, "results/integration/FINAL_master_gene_SNP.xlsx"), overwrite = TRUE)

# ── 8. Report ──
cat("\n=== FINAL MASTER TABLE ===\n")
cat("Total gene-SNP pairs: ", nrow(final), "\n")
cat("Unique causal genes : ", length(unique(final$gene_symbol)), "\n")
cat("Unique eQTL SNPs    : ", length(unique(final$rsid)), "\n")
cat("SNPs with AG scored : ", sum(!is.na(final$ag_overall)), "\n")
cat("Genes with scTenifoldKnk KO: ", sum(final$sctk_was_KOed, na.rm = TRUE), " pairs\n")

cat("\n=== Top 20 gene-SNP pairs by composite score ===\n")
top <- final[order(-composite_score)][1:20]
print(top[, .(gene_symbol, tissue, gene_pip, rsid, ref, alt,
              eqtl_weight, gwas_z, ag_chip_tf, ag_overall,
              sctk_hub_n, is_SCLC_priority, composite_score)])

cat("\nFiles:\n",
    " ", file.path(FU, "results/integration/FINAL_master_gene_SNP.tsv"), "\n",
    " ", file.path(FU, "results/integration/FINAL_master_gene_SNP.xlsx"), "\n")
