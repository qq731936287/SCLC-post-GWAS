#!/usr/bin/env Rscript
# Figure 5A — Pleiotropic-dot Circos (Nature-style)
# Adapted from 美图参考/01_图型分类/Circos圈图/Circos_GWAS_GxE_染色体散点_pleiotropic连线
# 139 SCLC AG-scored SNPs; dot size = max AG DIFF quantile; color = dominant assay group

suppressPackageStartupMessages({
  library(circlize); library(ComplexHeatmap); library(grid)
})

FU      <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
INPUT   <- file.path(FU, "results/alphagenome_official/circos_input_139_annotated.tsv")
FIG_DIR <- file.path(FU, "figures_final")

d <- read.delim(INPUT, stringsAsFactors = FALSE)
d$pos <- as.numeric(d$pos); d$end <- d$pos + 1L

ASSAY_ORDER <- c("ATAC","DNASE","RNA_SEQ","CAGE","PROCAP",
                 "CHIP_HISTONE","CHIP_TF",
                 "SPLICE_SITE_USAGE","SPLICE_JUNCTIONS","SPLICE_SITES",
                 "CONTACT_MAPS")
ASSAY_GROUP <- c(ATAC="Chromatin", DNASE="Chromatin",
                 RNA_SEQ="Expression", CAGE="Expression", PROCAP="Expression",
                 CHIP_HISTONE="Epigenetic", CHIP_TF="Epigenetic",
                 SPLICE_SITE_USAGE="Splicing", SPLICE_JUNCTIONS="Splicing",
                 SPLICE_SITES="Splicing", CONTACT_MAPS="3D Genome")
GROUP_COL <- c(Chromatin="#2E7D32", Expression="#00695C",
               Epigenetic="#E67E22", Splicing="#6C4AB5",
               `3D Genome`="#6D5545")

score_mat <- as.matrix(d[, ASSAY_ORDER])
rownames(score_mat) <- d$rsid
score_mat[!is.finite(score_mat)] <- NA

d$max_score <- apply(score_mat, 1, max, na.rm = TRUE)
d$max_score[!is.finite(d$max_score)] <- NA
d$top_assay <- apply(score_mat, 1, function(x) {
  if (all(is.na(x))) return(NA)
  names(x)[which.max(x)]
})
d$top_group <- ASSAY_GROUP[d$top_assay]
d$col       <- GROUP_COL[d$top_group]

# Pleiotropy = number of assays where q >= 0.99 (stricter)
n_pleio <- apply(score_mat, 1, function(x) sum(x >= 0.99, na.rm = TRUE))
d$n_pleio <- n_pleio
d$pleiotropic <- n_pleio >= 8  # hits ≥8 of 11 assays at q≥0.99 — true multi-assay stars

# Y-axis = n_pleio (0..11), this gives real variation (not saturated score)
d$y <- n_pleio / 11
# Dot size ∝ n_pleio, more striking contrast
d$cex <- 0.35 + 2.3 * (d$y^1.2)

# Gene labels: top 20 by n_pleio (breaks ties by gene_pip when available),
# de-duplicate genes, keep highest
d$label <- ""
ord <- order(-d$n_pleio, -d$gene_pip)
picked <- character(0)
for (i in ord) {
  g <- d$gene_symbol[i]
  if (is.na(g) || g == "" || g %in% picked) next
  d$label[i] <- g
  picked <- c(picked, g)
  if (length(picked) >= 20) break
}

# Pleiotropic links: pairs among pleiotropic variants across chromosomes
pl_idx <- which(d$pleiotropic)
link_pairs <- data.frame(i = integer(), j = integer())
for (a in seq_along(pl_idx)) for (b in seq_along(pl_idx)) {
  if (a >= b) next
  if (d$chr[pl_idx[a]] == d$chr[pl_idx[b]]) next
  link_pairs <- rbind(link_pairs, data.frame(i = pl_idx[a], j = pl_idx[b]))
}
# Cap to 12 strongest pairs
if (nrow(link_pairs) > 12) {
  link_pairs$score <- d$max_score[link_pairs$i] + d$max_score[link_pairs$j]
  link_pairs <- link_pairs[order(-link_pairs$score)[1:12], ]
}
cat(sprintf("N = %d variants, pleiotropic = %d, links = %d, labels = %d\n",
            nrow(d), sum(d$pleiotropic), nrow(link_pairs), sum(d$label != "")))

# =============================================================================
# Plot
# =============================================================================
draw_fig <- function(fmt) {
  out <- file.path(FIG_DIR, paste0("fig5A_circos_pleiotropic.", fmt))
  if (fmt == "png") png(out, width = 10, height = 10, units = "in", res = 360, bg = "white")
  else pdf(out, width = 10, height = 10, useDingbats = FALSE)

  par(bg = "white", mar = c(1, 1, 1, 1), family = "sans")

  circos.clear()
  circos.par(start.degree = 90, cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.005, 0.005), gap.after = c(rep(1, 21), 6),
             points.overflow.warning = FALSE)

  circos.initializeWithIdeogram(
    species = "hg38",
    chromosome.index = paste0("chr", 1:22),
    plotType = c("ideogram", "labels"),
    ideogram.height = convert_height(4, "mm"),
    labels.cex = 0.7)

  # Scatter track
  bed <- data.frame(chr = d$chr, start = d$pos, end = d$end, y = d$y)
  circos.genomicTrack(
    bed, ylim = c(0, 1), track.height = 0.30, bg.border = NA,
    panel.fun = function(region, value, ...) {
      for (h in c(0.25, 0.5, 0.75)) {
        circos.lines(CELL_META$cell.xlim, c(h, h),
                     col = adjustcolor("gray70", alpha.f = 0.25), lwd = 0.3)
      }
      cur <- CELL_META$sector.index
      idx <- which(d$chr == cur)
      for (j in idx) {
        x <- d$pos[j]; y <- bed$y[j]
        if (d$pleiotropic[j]) {
          circos.points(x, y, pch = 21, cex = d$cex[j] * 1.25,
                        col = d$col[j], bg = "white")
        } else {
          circos.points(x, y, pch = 16, cex = d$cex[j],
                        col = adjustcolor(d$col[j], alpha.f = 0.88))
        }
        if (d$label[j] != "") {
          circos.text(x, y + 0.11, d$label[j],
                      facing = "clockwise", niceFacing = TRUE,
                      cex = 0.52, col = "#8B2A2A", font = 3,
                      adj = c(0, 0.5))
        }
      }
    })

  # Pleiotropic links (soft blue)
  if (nrow(link_pairs) > 0) {
    for (k in seq_len(nrow(link_pairs))) {
      i <- link_pairs$i[k]; j <- link_pairs$j[k]
      circos.link(d$chr[i], d$pos[i], d$chr[j], d$pos[j],
                  col = adjustcolor("#4878A8", alpha.f = 0.22),
                  border = NA, lwd = 1.1, h.ratio = 0.62)
    }
  }

  # Soft center accent
  pushViewport(viewport(x = 0.5, y = 0.5, width = unit(1, "snpc"), height = unit(1, "snpc")))
  grid.circle(x = 0.5, y = 0.5, r = 0.058,
              gp = gpar(fill = adjustcolor("#4878A8", alpha.f = 0.55), col = NA))
  upViewport()

  circos.clear()

  # Legend: assay groups + pleiotropy status
  lgd1 <- Legend(title = "Dominant assay (max AG DIFF)",
                 at = c("Chromatin","Expression","Epigenetic","Splicing","3D Genome"),
                 type = "points", pch = 16, size = unit(3.8, "mm"),
                 legend_gp = gpar(col = GROUP_COL),
                 title_gp = gpar(fontsize = 9, fontface = "bold"),
                 labels_gp = gpar(fontsize = 8), background = NA)
  lgd2 <- Legend(title = "Variant type",
                 at = c("Limited pleiotropy","Star variant (≥8/11 assays q≥0.99)"),
                 type = "points", pch = c(16, 21), size = unit(c(3.8, 4.6), "mm"),
                 legend_gp = gpar(col = c("#808080","#4878A8"),
                                  fill = c("#808080","white")),
                 title_gp = gpar(fontsize = 9, fontface = "bold"),
                 labels_gp = gpar(fontsize = 8), background = NA)
  pushViewport(viewport(x = 0.86, y = 0.88)); grid.draw(lgd1); upViewport()
  pushViewport(viewport(x = 0.86, y = 0.68)); grid.draw(lgd2); upViewport()

  # Title
  grid.text("SCLC — 139 variants × 11 AlphaGenome DIFF assays",
            x = 0.5, y = 0.965,
            gp = gpar(fontsize = 13, fontface = "bold", col = "#222"))

  dev.off()
  cat(sprintf("Saved: %s\n", out))
}

cat("=== Drawing fig5A (pleiotropic-dot) ===\n")
for (fmt in c("pdf","png")) draw_fig(fmt)
cat("Done.\n")
