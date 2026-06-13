#!/usr/bin/env Rscript
# Figure 5B — Circular Manhattan (CMplot multi-ring)
# 11 concentric rings = 11 AG DIFF assays; 22 chromosomes as colored arcs.
# Data: /Volumes/Lenovo K122/SCLC/followup_analysis/results/alphagenome_official/circos_input_139_annotated.tsv

suppressPackageStartupMessages({
  library(CMplot)
})

FU      <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
INPUT   <- file.path(FU, "results/alphagenome_official/circos_input_139_annotated.tsv")
FIG_DIR <- file.path(FU, "figures_final")

d <- read.delim(INPUT, stringsAsFactors = FALSE)

ASSAY_ORDER <- c("ATAC","DNASE","RNA_SEQ","CAGE","PROCAP",
                 "CHIP_HISTONE","CHIP_TF",
                 "SPLICE_SITE_USAGE","SPLICE_JUNCTIONS","SPLICE_SITES",
                 "CONTACT_MAPS")
ASSAY_LABEL <- c(ATAC="ATAC", DNASE="DNase", RNA_SEQ="RNA-seq",
                 CAGE="CAGE", PROCAP="PRO-cap",
                 CHIP_HISTONE="ChIP-H3", CHIP_TF="ChIP-TF",
                 SPLICE_SITE_USAGE="SplUse", SPLICE_JUNCTIONS="SplJnc",
                 SPLICE_SITES="SplSit", CONTACT_MAPS="Hi-C")

# CMplot needs: SNP | Chr | Position | trait1 | trait2 | ...
mp <- data.frame(
  SNP      = d$rsid,
  Chr      = as.integer(sub("chr", "", d$chr)),
  Position = as.numeric(d$pos),
  stringsAsFactors = FALSE
)
for (a in ASSAY_ORDER) {
  # Pass as "p-values" = 1 - quantile, CMplot will -log10 internally
  q <- d[[a]]
  q[!is.finite(q)] <- 0
  q <- pmin(q, 0.9999999)
  mp[[ASSAY_LABEL[a]]] <- 1 - q
}
mp <- mp[order(mp$Chr, mp$Position), ]
present_chrs <- sort(unique(mp$Chr))

cat(sprintf("Rings: %d assays, variants: %d, chromosomes: %d\n",
            length(ASSAY_ORDER), nrow(mp), length(present_chrs)))

# Highlight = per-chromosome top-1 SNP by n_pleio (assays at q>=0.99);
# de-duplicate genes so the label stack is legible.
score_mat <- as.matrix(d[, ASSAY_ORDER])
d$n_pleio <- apply(score_mat, 1, function(x) sum(x >= 0.99, na.rm = TRUE))
d$max_score <- apply(score_mat, 1, max, na.rm = TRUE)

highlight_idx <- c()
picked_genes <- character(0)
for (ch in sort(unique(d$chr))) {
  idx <- which(d$chr == ch)
  idx <- idx[order(-d$n_pleio[idx], -d$max_score[idx])]
  for (ii in idx) {
    g <- d$gene_symbol[ii]
    if (is.na(g) || g == "" || g %in% picked_genes) next
    highlight_idx <- c(highlight_idx, ii); picked_genes <- c(picked_genes, g); break
  }
}
highlight_snp  <- d$rsid[highlight_idx]
highlight_gene <- d$gene_symbol[highlight_idx]
highlight_gene[is.na(highlight_gene)] <- ""
cat(sprintf("Highlighting %d SNPs (one per chromosome, deduplicated genes)\n",
            length(highlight_snp)))

setwd(FIG_DIR)
out_stub <- "fig5B_circular_manhattan"

# Run CMplot in circular mode
CMplot(
  mp,
  type       = "p",
  plot.type  = "c",
  r          = 0.4,
  chr.labels = paste0("chr", present_chrs),
  threshold  = 1 - 0.99,                   # q>0.99 is "significant"
  threshold.lty = 2, threshold.lwd = 0.8, threshold.col = "grey50",
  cir.chr.h  = 1.5,
  chr.den.col = "black",
  cir.band   = 1,
  file       = "pdf", file.name = out_stub,
  dpi        = 360, width = 11, height = 11,
  outward    = TRUE,
  signal.line = 1, signal.col = "red",
  highlight        = highlight_snp,
  highlight.text   = highlight_gene,
  highlight.text.cex = 0.6,
  highlight.cex    = 1.3,
  highlight.col    = "red",
  amplify   = FALSE,
  verbose   = TRUE
)

# Also output PNG
CMplot(
  mp,
  type       = "p",
  plot.type  = "c",
  r          = 0.4,
  chr.labels = paste0("chr", present_chrs),
  threshold  = -log10(1 - 0.99),
  threshold.lty = 2, threshold.lwd = 0.8, threshold.col = "grey50",
  cir.chr.h  = 1.5,
  chr.den.col = "black",
  cir.band   = 1,
  file       = "jpg", file.name = out_stub,
  dpi        = 360, width = 11, height = 11,
  outward    = TRUE,
  signal.line = 1, signal.col = "red",
  highlight        = highlight_snp,
  highlight.text   = highlight_gene,
  highlight.text.cex = 0.6,
  highlight.cex    = 1.3,
  highlight.col    = "red",
  amplify   = FALSE,
  verbose   = TRUE
)

cat("Done. Files in:", FIG_DIR, "\n")
