#!/usr/bin/env Rscript
# ─────────────────────────────────────────────────────────────────────────────
# cTWAS for SCLC follow-up — GTEx v8 mashr models (PredictDB) on hg38.
#
#   Input  : SCLC meta GWAS (hg38) + GTEx mashr PredictDB models
#   Tissues: Lung (primary) + Whole_Blood (immune/MHC) by default
#   Output : results/ctwas/sclc_ctwas_*  (param_summary, finemap, gene_pips, RDS)
#
#   Modes  :  --mode test   (Lung only, smoke test)
#             --mode core   (Lung + Whole_Blood, default)
#             --mode multi  (Lung + Whole_Blood + a few other GTEx tissues)
# ─────────────────────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
    library(ctwas)
    library(data.table)
    library(RSQLite)
})

args  <- commandArgs(trailingOnly = TRUE)
mode  <- ifelse(length(args) > 1 && args[1] == "--mode", args[2], "core")
ncore <- ifelse(length(args) > 3 && args[3] == "--ncore", as.integer(args[4]), 4L)

cat("══════════════════════════════════════════════\n")
cat(" cTWAS-SCLC (GTEx mashr)  mode =", mode, " ncore =", ncore, "\n")
cat("══════════════════════════════════════════════\n\n")

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FU       <- file.path(PROJECT, "followup_analysis")
GWAS_FILE<- file.path(FU, "data/gwas/sclc_meta_for_ctwas.tsv.gz")
WEIGHT   <- file.path(FU, "data/predictdb_gtex_v8")  # GTEx mashr_*.db
OUT_DIR  <- file.path(FU, "results/ctwas")
LD_CACHE <- file.path(OUT_DIR, "LD_cache")
SNP_MAP  <- file.path(OUT_DIR, "snp_map.RDS")

GWAS_N <- 13105   # median Neff from SCLC meta sumstats

# Tissues per mode (GTEx mashr database file basenames, .db suffix added later)
TISSUES <- switch(mode,
    test  = c("Lung"),
    core  = c("Lung", "Whole_Blood"),
    multi = c("Lung", "Whole_Blood", "Cells_Cultured_fibroblasts",
              "Adipose_Subcutaneous", "Brain_Cortex"),
    stop("unknown --mode (test|core|multi)")
)

cat("Tissues to load:\n  ", paste(TISSUES, collapse = ", "), "\n\n")

# ── 1. Load cached snp_map ───────────────────────────────────────────────────
cat("Step 1: load snp_map / region table ...\n")
snpm <- readRDS(SNP_MAP)
region_info <- snpm$region_info
snp_map     <- snpm$snp_map
region_metatable <- readRDS(file.path(LD_CACHE, "region_metatable.RDS"))
cat("  Regions:", nrow(region_info), "\n\n")

# ── 2. (skipped) GTEx mashr DBs already store an `rsid` column; no converter ──

# ── 3. Load GWAS sumstats ────────────────────────────────────────────────────
cat("Step 3: load SCLC meta GWAS ...\n")
g <- fread(GWAS_FILE)
z_snp <- data.frame(id = g$id, A1 = g$A1, A2 = g$A2, z = g$z,
                    stringsAsFactors = FALSE)
rm(g); gc(verbose = FALSE)
z_snp <- z_snp[!is.na(z_snp$z) & is.finite(z_snp$z), ]
cat("  before preprocess:", nrow(z_snp), "\n")
z_snp <- preprocess_z_snp(z_snp, snp_map,
                          drop_multiallelic = TRUE,
                          drop_strand_ambig = TRUE)
cat("  after preprocess :", nrow(z_snp), "\n\n")

# ── 4. Preprocess each tissue's PredictDB weights ────────────────────────────
cat("Step 4: load GTEx mashr weights ...\n")
all_weights <- list()
for (tis in TISSUES) {
    dbfile <- file.path(WEIGHT, paste0("mashr_", tis, ".db"))
    if (!file.exists(dbfile)) { cat("  [skip] missing:", dbfile, "\n"); next }
    cat("  loading", tis, "...\n")
    # GTEx mashr DBs already store an `rsid` column alongside `varID`, so the
    # PredictDB loader matches snp_map directly via rsid -- NO converter
    # function is needed here. (Custom HLCA-style models that lack rsid would
    # need varID_converter_fun = convert_model_to_rsid.)
    w <- tryCatch(
        preprocess_weights(
            weight_file              = dbfile,
            region_info              = region_info,
            gwas_snp_ids             = z_snp$id,
            snp_map                  = snp_map,
            type                     = "expression",
            context                  = tis,
            weight_format            = "PredictDB",
            drop_strand_ambig        = TRUE,
            filter_protein_coding_genes = TRUE,
            scale_predictdb_weights  = TRUE,
            load_predictdb_LD        = TRUE,
            include_weight_LD        = TRUE,
            ncore                    = ncore
        ),
        error = function(e) { cat("    ERROR:", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(w)) {
        all_weights <- c(all_weights, w)
        cat("    -> ", length(w), " gene models\n")
    }
}
cat("  total weight groups:", length(all_weights), "\n\n")
stopifnot(length(all_weights) > 0)

# ── 5. Run cTWAS (no-LD mode) ────────────────────────────────────────────────
cat("Step 5: ctwas_sumstats_noLD ...\n")
outname <- paste0("sclc_ctwas_gtex_", mode)
ctwas_res <- ctwas_sumstats_noLD(
    z_snp                    = z_snp,
    weights                  = all_weights,
    region_info              = region_info,
    snp_map                  = snp_map,
    thin                     = 1,
    niter_prefit             = 3,
    niter                    = 30,
    L                        = 5,
    group_prior_var_structure= "shared_type",
    min_group_size           = 50,
    ncore                    = ncore,
    outputdir                = OUT_DIR,
    outname                  = outname
)

# ── 6. Summaries ─────────────────────────────────────────────────────────────
cat("\nStep 6: summarize ...\n")
finemap_res <- ctwas_res$finemap_res
param       <- ctwas_res$param
susie_alpha <- ctwas_res$susie_alpha_res

ps <- summarize_param(param, GWAS_N)
write.csv(ps, file.path(OUT_DIR, paste0(outname, "_param.csv")), row.names = FALSE)
cat("\nGroup enrichment parameters:\n"); print(ps)

finemap_res <- anno_finemap_res(finemap_res, snp_map, add_gene_annot = TRUE)
gene_pips   <- combine_gene_pips(susie_alpha, by = "group")

write.csv(finemap_res, file.path(OUT_DIR, paste0(outname, "_finemap.csv")), row.names = FALSE)
write.csv(gene_pips,   file.path(OUT_DIR, paste0(outname, "_gene_pips.csv")), row.names = FALSE)
saveRDS(ctwas_res,     file.path(OUT_DIR, paste0(outname, "_full.RDS")))

genes <- finemap_res[finemap_res$type != "SNP", ]
cat("\nMolecular traits tested:", nrow(genes),
    "\n  PIP > 0.5:", sum(genes$susie_pip > 0.5, na.rm = TRUE),
    "\n  PIP > 0.8:", sum(genes$susie_pip > 0.8, na.rm = TRUE), "\n")
top <- head(genes[order(-genes$susie_pip), ], 20)
cat("\nTop 20 genes by PIP:\n")
print(top[, c("gene_name", "type", "context", "susie_pip", "z", "cs")])

cat("\nDone. Output dir:", OUT_DIR, "\n")
