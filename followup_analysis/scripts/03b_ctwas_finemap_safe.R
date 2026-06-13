#!/usr/bin/env Rscript
# Safe per-region fine-mapping driver. Reuses the intermediate RDS files
# written by ctwas_sumstats_noLD (param, region_data, screen_res, z_gene).
#
# Why: the public ctwas v0.6.x has a known "subscript out of bounds" crash
# inside finemap_regions_noLD on Mac for some regions. By looping per region
# in try-catch, we avoid losing the whole run.
#
# Inputs : results/ctwas/<outname>.{param,region_data.thin1,screen_res,z_gene}.RDS
# Outputs: results/ctwas/<outname>_finemap_safe.csv  +  _gene_pips.csv
#          + per-region log of failures
#
# Usage:
#   Rscript 03b_ctwas_finemap_safe.R --outname sclc_ctwas_lung
suppressPackageStartupMessages({
    library(ctwas)
    library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
outname <- ifelse(length(args) > 1 && args[1] == "--outname", args[2], "sclc_ctwas_test")

PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FU       <- file.path(PROJECT, "followup_analysis")
OUT_DIR  <- file.path(FU, "results/ctwas")
SNP_MAP  <- file.path(OUT_DIR, "snp_map.RDS")

cat("=== Safe per-region fine-mapping (", outname, ") ===\n")

snpm <- readRDS(SNP_MAP)
snp_map <- snpm$snp_map; region_info <- snpm$region_info

param        <- readRDS(file.path(OUT_DIR, paste0(outname, ".param.RDS")))
region_data  <- readRDS(file.path(OUT_DIR, paste0(outname, ".region_data.thin1.RDS")))
screen_res   <- readRDS(file.path(OUT_DIR, paste0(outname, ".screen_res.RDS")))
z_gene       <- readRDS(file.path(OUT_DIR, paste0(outname, ".z_gene.RDS")))

# Region-by-region SuSiE fine-mapping (uses cTWAS internal helper that
# handles a single region; this avoids the mclapply "下标出界" crash by
# isolating each region in a try-catch).
finemaps <- list(); failures <- list()
regions <- names(screen_res$screened_region_data)
cat("Regions to fine-map:", length(regions), "\n")

for (i in seq_along(regions)) {
    rid <- regions[i]
    out <- tryCatch(
        ctwas:::finemap_single_region_noLD(
            region_data     = screen_res$screened_region_data,
            region_id       = rid,
            group_prior     = param$group_prior,
            group_prior_var = param$group_prior_var,
            include_cs      = TRUE,
            include_susie_alpha = TRUE
        ),
        error = function(e) { cat("  [skip]", rid, ":", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(out)) finemaps[[rid]] <- out
    else               failures[[rid]] <- rid
    if (i %% 10 == 0) cat("  done", i, "/", length(regions), "\n")
}

if (length(finemaps) == 0) stop("All regions failed.")

finemap_res <- rbindlist(lapply(finemaps, function(f) as.data.table(f$susie_res_df)),
                        fill = TRUE)
susie_alpha <- rbindlist(lapply(finemaps, function(f) as.data.table(f$susie_alpha_df)),
                        fill = TRUE)

finemap_res <- as.data.frame(finemap_res)
finemap_res <- tryCatch(
    anno_finemap_res(finemap_res, snp_map, add_gene_annot = TRUE),
    error = function(e) { cat("annot failed:", conditionMessage(e), "\n"); finemap_res }
)
gene_pips <- tryCatch(
    combine_gene_pips(susie_alpha, by = "group"),
    error = function(e) { cat("combine_gene_pips failed:", conditionMessage(e), "\n"); NULL }
)

write.csv(finemap_res, file.path(OUT_DIR, paste0(outname, "_finemap_safe.csv")), row.names = FALSE)
if (!is.null(gene_pips))
    write.csv(gene_pips, file.path(OUT_DIR, paste0(outname, "_gene_pips.csv")), row.names = FALSE)
if (length(failures) > 0)
    writeLines(unlist(failures), file.path(OUT_DIR, paste0(outname, "_failed_regions.txt")))

cat("\nFine-mapped regions:", length(finemaps),
    " | failed:", length(failures), "\n")
cat("Saved finemap_safe.csv + gene_pips.csv + failed_regions.txt\n")
