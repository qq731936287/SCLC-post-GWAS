#!/usr/bin/env Rscript
# Prepare SCLC meta-analysis sumstats for cTWAS:
#   - input  : results/meta_SCLC_McKay_FinnGen.tsv.gz (hg38)
#   - output : Z-score table with SNP id matching 1KG hg38 (rsid), A1, A2, z, N_eff
suppressPackageStartupMessages({
    library(data.table)
})

PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FOLLOWUP <- file.path(PROJECT, "followup_analysis")
GWAS_IN  <- file.path(PROJECT, "results/meta_SCLC_McKay_FinnGen.tsv.gz")
OUT      <- file.path(FOLLOWUP, "data/gwas")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("Loading SCLC meta-analysis sumstats...\n")
g <- fread(GWAS_IN)
cat("  Variants in raw meta:", nrow(g), "\n")

g <- g[!is.na(BETA_meta) & !is.na(SE_meta) & is.finite(SE_meta) & SE_meta > 0]
g[, Z := BETA_meta / SE_meta]
g <- g[!is.na(Z) & is.finite(Z)]

# Use both shared (2-study) and study-specific variants.
# For cTWAS, we need rsid + allele coding + Z + sample size per variant.
keep <- g[, .(
    chrom = paste0("chr", CHR),
    chr   = CHR,
    pos   = POS,
    id    = RSID,
    A1    = ALT,                   # effect allele = ALT (BETA aligned to ALT)
    A2    = REF,
    z     = Z,
    n     = round(Neff),
    p     = P_meta,
    nearest_gene = nearest_gene
)]

# Drop obvious junk
keep <- keep[!is.na(id) & id != "" & !is.na(A1) & !is.na(A2)]
keep <- keep[nchar(A1) == 1 & nchar(A2) == 1]
keep <- keep[!duplicated(id)]
cat("  After QC (biallelic SNVs, dedup):", nrow(keep), "\n")

save_gz <- function(dt, path) {
    tmp <- sub("\\.gz$", "", path)
    fwrite(dt, tmp, sep = "\t")
    system2("gzip", c("-f", shQuote(tmp)))
}
save_gz(keep, file.path(OUT, "sclc_meta_for_ctwas.tsv.gz"))
z_snp <- keep[, .(id, A1, A2, z)]
save_gz(z_snp, file.path(OUT, "sclc_meta_zsnp.tsv.gz"))

cat("\nMin / median / max P:\n")
print(quantile(keep$p, probs = c(0, 0.5, 1), na.rm = TRUE))
cat("\nWritten:\n  ", file.path(OUT, "sclc_meta_for_ctwas.tsv.gz"),
    "\n  ", file.path(OUT, "sclc_meta_zsnp.tsv.gz"), "\n")
