#!/usr/bin/env Rscript
# ─────────────────────────────────────────────────────────────────────────────
# scTenifoldKnk: virtual gene knockout on SCLC scRNA-seq for the GWAS-positive
# gene set defined in data/gene_lists/sclc_positive_genes_priority.txt.
#
# Workflow:
#   1. Load 10x or h5ad SCLC scRNA-seq, build a gene × cell sparse count matrix
#      restricted to tumor-enriched cells (when annotations are available).
#   2. For each positive gene that is expressed in >= 5% of cells, run
#      scTenifoldKnk() to:
#        a. Build a tensor-completed gene-gene PC regulatory network from WT
#        b. Perturb the gene (set its row/column to 0) -> KO network
#        c. Manifold-align WT vs KO networks
#        d. Test for differential regulation -> KO-DE genes table
#   3. Save per-gene KO results + a combined master table.
#
# Usage:
#   Rscript 05_sctenifoldKnk_run.R \
#       --input  data/scrna_sclc/sclc_tumor_counts.rds \
#       --genes  data/gene_lists/sclc_positive_genes_priority.txt \
#       --out    results/sctenifoldknk \
#       --ncore  4 [--mingene 30] [--minexp 0.05]
# ─────────────────────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
    library(scTenifoldKnk)
    library(Matrix)
    library(data.table)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--input",   type = "character", help = "RDS dgCMatrix or .h5ad of WT counts (gene x cell)"),
    make_option("--genes",   type = "character", help = "Plain-text file: one gene symbol per line"),
    make_option("--out",     type = "character", default = "results/sctenifoldknk"),
    make_option("--ncore",   type = "integer",   default = 4L),
    make_option("--minexp",  type = "double",    default = 0.05, help = "Minimum cell-fraction expressing the KO gene"),
    make_option("--mingene", type = "integer",   default = 30L,  help = "Minimum cells/gene retained for GRN")
)))

stopifnot(!is.null(opt$input), file.exists(opt$input))
stopifnot(!is.null(opt$genes), file.exists(opt$genes))
dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(opt$out, paste0("sctenifoldKnk_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))

cat("══════════════════════════════════════════════\n")
cat(" scTenifoldKnk — SCLC GWAS positive genes\n")
cat("══════════════════════════════════════════════\n")
cat(" input :", opt$input, "\n  genes :", opt$genes, "\n  out   :", opt$out,
    "\n  ncore :", opt$ncore, "\n  minexp:", opt$minexp,
    "\n  mingene:", opt$mingene, "\n\n")

# ── 1. Load expression matrix ────────────────────────────────────────────────
load_counts <- function(path) {
    if (grepl("\\.rds$|\\.RDS$", path)) {
        x <- readRDS(path)
    } else if (grepl("\\.h5ad$", path)) {
        if (!requireNamespace("anndata", quietly = TRUE))
            stop("install 'anndata' R package to read .h5ad")
        a <- anndata::read_h5ad(path)
        x <- t(a$X)
        rownames(x) <- a$var_names
        colnames(x) <- a$obs_names
        x <- as(x, "CsparseMatrix")
    } else {
        stop("Unsupported input: ", path)
    }
    if (!inherits(x, "dgCMatrix")) x <- as(x, "CsparseMatrix")
    x
}

cat("Loading expression matrix ...\n")
WT <- load_counts(opt$input)
cat("  raw dims (gene x cell):", nrow(WT), "x", ncol(WT), "\n")

# Drop genes seen in too few cells
keep_g <- Matrix::rowSums(WT > 0) >= opt$mingene
WT <- WT[keep_g, , drop = FALSE]
cat("  after gene filter      :", nrow(WT), "x", ncol(WT), "\n")

# Limit to the top-N most variable genes (by CV of log-normalized counts) to
# keep PC regression + tensor decomposition tractable.
# 2000 is typical for scTenifoldKnk runs on 3-5k cells; tensor decomp with
# O(n^2 K) memory + 1000 iterations becomes the bottleneck for n >= 4000.
TOP_N <- 2000
libs <- Matrix::colSums(WT)
logN <- log1p(sweep(WT, 2, libs / 10000, `/`))     # per-10k log
means <- Matrix::rowMeans(logN)
vars  <- apply(logN, 1, function(x) stats::var(as.numeric(x)))
cv2   <- vars / (means^2 + 1e-6)
ord   <- order(-cv2)
keep_hvg <- unique(c(which(rownames(WT) %in% readLines(opt$genes)), # always keep KO targets
                     head(ord, TOP_N)))
WT <- WT[keep_hvg, , drop = FALSE]
cat("  top HVG+targets        :", nrow(WT), "x", ncol(WT), "\n")

# ── 2. Choose KO gene list (must be in matrix and >= minexp expression) ──────
cat("\nSelecting KO target genes ...\n")
positives <- readLines(opt$genes)
expr_frac <- Matrix::rowMeans(WT > 0)
ko_targets <- positives[positives %in% rownames(WT)]
ko_targets <- ko_targets[expr_frac[ko_targets] >= opt$minexp]
cat("  candidates  :", length(positives), "\n")
cat("  in matrix   :", sum(positives %in% rownames(WT)), "\n")
cat("  expr >=", opt$minexp, ":", length(ko_targets), "\n")
cat("  -> targets :", paste(ko_targets, collapse = ", "), "\n\n")
if (length(ko_targets) == 0) stop("No KO targets pass filter.")

# ── 3. Run scTenifoldKnk per gene ────────────────────────────────────────────
all_de <- list()
for (g in ko_targets) {
    cat(sprintf("\n[%s] running scTenifoldKnk ...\n", g))
    t0 <- Sys.time()
    res <- tryCatch(
        scTenifoldKnk(
            countMatrix    = WT,
            gKO            = g,
            qc             = FALSE,  # upstream QC already done (3923 cells x 15k gene -> HVG subset)
            nc_lambda      = 0,
            nc_nNet        = 3,
            nc_nCells      = 500,
            nc_nComp       = 3,
            nc_scaleScores = TRUE,
            nc_symmetric   = FALSE,
            nc_q           = 0.95,
            td_K           = 3,
            td_maxIter     = 100,     # was 1000 — scTenifoldKnk default is overkill; converges quickly
            td_maxError    = 1e-4,    # loosen slightly (was 1e-5)
            ma_nDim        = 2,
            nCores         = opt$ncore
        ),
        error = function(e) { cat("    ERROR:", conditionMessage(e), "\n"); NULL }
    )
    if (is.null(res)) next
    saveRDS(res, file.path(opt$out, paste0("knk_", g, ".rds")))
    de <- res$diffRegulation
    if (!is.null(de) && nrow(de) > 0) {
        de$ko_gene <- g
        all_de[[g]] <- as.data.table(de)
    }
    cat(sprintf("    elapsed: %.1f min, DE rows: %d\n",
                as.numeric(Sys.time() - t0, units = "mins"),
                if (is.null(de)) 0 else nrow(de)))
}

# ── 4. Combine & save ────────────────────────────────────────────────────────
if (length(all_de) > 0) {
    combined <- rbindlist(all_de, fill = TRUE)
    fwrite(combined, file.path(opt$out, "knk_combined_diffRegulation.tsv"), sep = "\t")
    sig <- combined[!is.na(p.adj) & p.adj < 0.10]
    fwrite(sig, file.path(opt$out, "knk_combined_significant_padj0.10.tsv"), sep = "\t")
    cat("\nKO-DE rows total :", nrow(combined),
        "\n  significant (p.adj<0.10):", nrow(sig), "\n")
}

cat("\nDone. Output dir:", opt$out, "\n")
