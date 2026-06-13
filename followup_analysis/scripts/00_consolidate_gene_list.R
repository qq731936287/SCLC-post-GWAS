#!/usr/bin/env Rscript
# Consolidate SCLC positive genes from prior analyses (Figure_4 / Figure_5 / Figure_3 keys)
# Output a single master table used by all downstream methods (cTWAS, scTenifoldKnk,
# easyfinemap, AlphaGenome).
suppressPackageStartupMessages({
    library(data.table)
    library(openxlsx)
})

PROJECT <- "/Volumes/Lenovo K122/SCLC"
FOLLOWUP <- file.path(PROJECT, "followup_analysis")
OUT <- file.path(FOLLOWUP, "data/gene_lists")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# -- Source 1: gene-level integrated table (Figure_4) -------------------------
g4 <- fread(file.path(PROJECT, "figures/Figure_4_gene_key.tsv"))
g4[, source := "Figure_4_gene_key"]

# -- Source 2: pathway-anchor genes (Figure_5) --------------------------------
g5 <- fread(file.path(PROJECT, "figures/Figure_5_gene_key.tsv"))
g5[, source := "Figure_5_pathway_anchors"]

# -- Source 3: high-confidence loci (Figure_3) --------------------------------
g3 <- fread(file.path(PROJECT, "figures/Figure_3_locus_key.tsv"))
g3[, source := "Figure_3_locus_key"]

# Build a unified gene set with priority tier
master <- data.table(
    SYMBOL = unique(c(g4$SYMBOL, g5$SYMBOL, g3$display_label)),
    stringsAsFactors = FALSE
)

# Annotate from Figure 4
master <- merge(master, g4[, .(SYMBOL, CHR, START, STOP, hit_n, category)],
                by = "SYMBOL", all.x = TRUE)

# Pathway flag from Figure 5
master[, in_pathway_set := SYMBOL %in% g5$SYMBOL]

# High-confidence locus flag from Figure 3
master[, in_locus_set := SYMBOL %in% g3$display_label]

# Build priority tier
master[, tier := fifelse(category == "4-way core", "T1_core",
                  fifelse(category == "Multi-method", "T2_multi",
                  fifelse(category == "MHC / eMAGMA", "T3_MHC",
                  fifelse(in_locus_set & is.na(category), "T2_locus_only",
                  fifelse(in_pathway_set & is.na(category), "T4_pathway_only",
                  "T5_other")))))]

# Drop pathway-only rows whose SYMBOL is not a real gene id (display id like L01)
master <- master[!grepl("^L[0-9]+$", SYMBOL)]
setorder(master, tier, -hit_n, na.last = TRUE)

# Save master table
fwrite(master, file.path(OUT, "sclc_positive_genes_master.tsv"), sep = "\t")

# A focused cTWAS / scTenifoldKnk priority list (T1 + T2)
priority <- master[tier %in% c("T1_core", "T2_multi", "T2_locus_only", "T3_MHC")]
fwrite(priority, file.path(OUT, "sclc_positive_genes_priority.tsv"), sep = "\t")

# Plain symbol list for easy reuse
writeLines(master$SYMBOL, file.path(OUT, "sclc_positive_genes_all.txt"))
writeLines(priority$SYMBOL, file.path(OUT, "sclc_positive_genes_priority.txt"))

cat("Master gene set:\n")
print(master[, .N, by = tier])
cat("\nPriority subset:", nrow(priority), "genes\n")
cat("Saved to", OUT, "\n")
