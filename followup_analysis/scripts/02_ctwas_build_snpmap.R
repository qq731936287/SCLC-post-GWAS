#!/usr/bin/env Rscript
# Step A of cTWAS: build snp_map / region_metatable from 1KG hg38 EUR per-chrom files.
# Cached so subsequent runs (different cell-type models) reuse it.
suppressPackageStartupMessages({
    library(ctwas)
    library(data.table)
})

PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FOLLOWUP <- file.path(PROJECT, "followup_analysis")
LD_REF   <- "/Volumes/Lenovo K122/GWAS/data_ref/1kg.v3_hg38/per_chrom"
OUT      <- file.path(FOLLOWUP, "results/ctwas")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LD_CACHE <- file.path(OUT, "LD_cache")
dir.create(LD_CACHE, recursive = TRUE, showWarnings = FALSE)

# LDetect EUR b38 regions ship with the package
region_file <- system.file("extdata/ldetect", "EUR.b38.ldetect.regions.RDS", package = "ctwas")
stopifnot(nzchar(region_file))
region_info <- readRDS(region_file)
cat("LDetect regions (EUR b38):", nrow(region_info), "\n")

# 1KG hg38 EUR per-chrom plink files
geno_files <- paste0(LD_REF, "/EUR_chr", 1:22, ".bed")
var_files  <- paste0(LD_REF, "/EUR_chr", 1:22, ".bim")
stopifnot(all(file.exists(geno_files)), all(file.exists(var_files)))

meta_file <- file.path(LD_CACHE, "region_metatable.RDS")
snpm_file <- file.path(OUT,      "snp_map.RDS")

if (file.exists(meta_file) && file.exists(snpm_file)) {
    cat("Cached snp_map / region_metatable already present — skipping.\n")
    quit(status = 0)
}

cat("Creating LD region meta-table from 1KG hg38 EUR ...\n")
res <- create_snp_LD_map(
    region_info = region_info,
    genome_version = "b38",
    LD_format = "plink",
    bim_files = var_files,
    bigSNP_files = geno_files,
    outputdir = LD_CACHE,
    outname  = "EUR_b38",
    ncore    = 4
)
saveRDS(res$region_metatable, meta_file)
saveRDS(list(region_info = res$region_info, snp_map = res$snp_map), snpm_file)

cat("Done.\n  region_metatable:", meta_file,
    "\n  snp_map        :", snpm_file, "\n")
