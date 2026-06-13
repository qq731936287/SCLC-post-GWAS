#!/usr/bin/env Rscript
# Figure 5 — Circos plot of 139 SCLC variants × 11 AlphaGenome DIFF scorers.
# Adapted from `/Volumes/Lenovo K122/GWAS/美图参考/02_专题案例/AlphaGenome/alphagenome/07d_circos_v6_188.R`
# Differences: single phenotype (SCLC); 139 variants; scores from SCLC AG tidy.

suppressPackageStartupMessages({
  library(circlize); library(grDevices); library(grid)
})

FU      <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
WIDE    <- file.path(FU, "results/alphagenome_official/circos_input_139.tsv")
FIG_DIR <- file.path(FU, "figures_final")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

clamp01 <- function(x) pmin(pmax(x, 0), 1)

# =============================================================================
# Data
# =============================================================================
wide <- read.delim(WIDE, stringsAsFactors = FALSE)
cat(sprintf("Loaded %d variants\n", nrow(wide)))

ASSAY_ORDER <- c("ATAC","DNASE","RNA_SEQ","CAGE","PROCAP",
                 "CHIP_HISTONE","CHIP_TF",
                 "SPLICE_SITE_USAGE","SPLICE_JUNCTIONS","SPLICE_SITES",
                 "CONTACT_MAPS")
ASSAY_LABEL <- c(ATAC="ATAC", DNASE="DNase", RNA_SEQ="RNA-seq",
                 CAGE="CAGE", PROCAP="PROCAP",
                 CHIP_HISTONE="ChIP-H3", CHIP_TF="ChIP-TF",
                 SPLICE_SITE_USAGE="SplUse", SPLICE_JUNCTIONS="SplJnc",
                 SPLICE_SITES="SplSit", CONTACT_MAPS="Hi-C")
ASSAY_GROUP <- c(ATAC="Chromatin", DNASE="Chromatin",
                 RNA_SEQ="Expression", CAGE="Expression", PROCAP="Expression",
                 CHIP_HISTONE="Epigenetic", CHIP_TF="Epigenetic",
                 SPLICE_SITE_USAGE="Splicing", SPLICE_JUNCTIONS="Splicing",
                 SPLICE_SITES="Splicing", CONTACT_MAPS="3D Genome")
GROUP_COL <- c(Chromatin="#2E7D32", Expression="#00695C",
               Epigenetic="#E67E22", Splicing="#6C4AB5",
               `3D Genome`="#6D5545")
SCLC_COL <- "#B2182B"   # single phenotype color

CHR_SIZES <- c(chr1=248956422, chr2=242193529, chr3=198295559, chr4=190214555,
               chr5=181538259, chr6=170805979, chr7=159345973, chr8=145138636,
               chr9=138394717, chr10=133797422, chr11=135086622, chr12=133275309,
               chr13=114364328, chr14=107043718, chr15=101991189, chr16=90338345,
               chr17=83257441, chr18=80373285, chr19=58617616, chr20=64444167,
               chr21=46709983, chr22=50818468)

# Matrix of scores (139 × 11)
score_mat <- as.matrix(wide[, ASSAY_ORDER, drop = FALSE])
rownames(score_mat) <- wide$rsid
score_mat[!is.finite(score_mat)] <- NA

# Variant bed + links
WINDOW_BP <- 150000
variant_bed <- data.frame(
  chr   = wide$chr,
  start = pmax(as.numeric(wide$pos) - WINDOW_BP, 1),
  end   = pmin(as.numeric(wide$pos) + WINDOW_BP, CHR_SIZES[wide$chr]),
  rsid  = wide$rsid, stringsAsFactors = FALSE
)

# Inter-chromosomal links (all pairs)
cat("Building inter-chromosomal links...\n")
all_links <- data.frame()
n <- nrow(variant_bed)
for (i in seq_len(n-1)) for (j in (i+1):n) {
  if (variant_bed$chr[i] == variant_bed$chr[j]) next
  all_links <- rbind(all_links, data.frame(
    chr1=variant_bed$chr[i], s1=variant_bed$start[i], e1=variant_bed$end[i],
    chr2=variant_bed$chr[j], s2=variant_bed$start[j], e2=variant_bed$end[j],
    stringsAsFactors = FALSE))
}
cat(sprintf("  Total links: %d\n", nrow(all_links)))

# Highlight: top-10 variants by max assay score, form pairs across chromosomes
max_score <- apply(score_mat, 1, function(x) if (all(is.na(x))) 0 else max(x, na.rm=TRUE))
wide$max_score <- max_score
top_sub <- variant_bed[variant_bed$rsid %in% wide$rsid[order(-max_score)][1:15], ]
hl_pairs <- data.frame(); made <- 0
for (i in seq_len(nrow(top_sub)-1)) {
  if (made >= 8) break
  for (j in (i+1):nrow(top_sub)) {
    if (made >= 8) break
    if (top_sub$chr[i] != top_sub$chr[j]) {
      hl_pairs <- rbind(hl_pairs, data.frame(
        chr1=top_sub$chr[i], s1=top_sub$start[i], e1=top_sub$end[i],
        chr2=top_sub$chr[j], s2=top_sub$start[j], e2=top_sub$end[j],
        stringsAsFactors = FALSE)); made <- made + 1
    }
  }
}
cat(sprintf("  Highlight pairs: %d\n", nrow(hl_pairs)))

# =============================================================================
# Drawing helpers
# =============================================================================
assay_pal <- function(assay) {
  g <- ASSAY_GROUP[[assay]]
  colorRampPalette(c("#F4F4F4", GROUP_COL[[g]]))(100)
}

draw_assay_track <- function(assay, h = 0.022) {
  vals <- score_mat[, assay]
  bed  <- data.frame(
    chr   = wide$chr,
    start = as.numeric(wide$pos),
    end   = as.numeric(wide$pos) + 1L,
    v     = vals,
    stringsAsFactors = FALSE
  )
  pal <- assay_pal(assay)
  circos.genomicTrack(
    bed, ylim = c(0, 1), track.height = h, bg.border = NA,
    panel.fun = function(region, value, ...) {
      v <- value[[1]]
      circos.lines(CELL_META$cell.xlim, c(0, 0), col = "#EDEDED", lwd = 0.20)
      for (i in seq_len(nrow(region))) {
        if (is.na(v[i])) next
        # Emphasize q>0.85 region (DIFF saturates near 1)
        vv  <- clamp01((v[i] - 0.85) / 0.15)^1.15
        idx <- max(1, min(100, round(vv * 99) + 1))
        lcol<- pal[idx]
        x0  <- region[i, 1]
        circos.segments(x0, 0, x0, vv, col = lcol, lwd = 0.40 + 1.4 * vv)
        if (vv >= 0.6) {
          circos.points(x0, vv, pch = 16, cex = 0.08 + 0.30 * vv, col = lcol)
        }
      }
    }
  )
}

# =============================================================================
# Plot
# =============================================================================
plot_one <- function(fmt) {
  out <- file.path(FIG_DIR, paste0("fig5_circos_139variants.", fmt))
  if (fmt == "png") {
    png(out, width = 12, height = 13.5, units = "in", res = 360, bg = "white")
  } else {
    pdf(out, width = 12, height = 13.5, useDingbats = FALSE)
  }

  circos.clear()
  circos.par(
    start.degree = 90,
    gap.after    = c(rep(1.5, 21), 8),   # small gap between chr, big at "end"
    cell.padding = c(0, 0, 0, 0),
    track.margin = c(0.002, 0.002)
  )
  circos.initializeWithIdeogram(
    species = "hg38",
    chromosome.index = paste0("chr", c(1:22)),
    plotType = c("axis", "labels", "ideogram"),
    axis.labels.cex = 0.55,
    labels.cex = 0.85
  )

  # Spike track: variant ticks per chromosome
  variant_spikes <- data.frame(
    chr   = wide$chr,
    start = as.numeric(wide$pos),
    end   = as.numeric(wide$pos) + 1L,
    stringsAsFactors = FALSE
  )
  circos.genomicTrack(
    variant_spikes, ylim = c(0, 1), track.height = 0.025, bg.border = NA,
    panel.fun = function(region, value, ...) {
      for (i in seq_len(nrow(region))) {
        circos.segments(region[i, 1], 0, region[i, 1], 0.85,
                        col = SCLC_COL, lwd = 0.55)
      }
    }
  )

  # 11 assay rings
  for (a in ASSAY_ORDER) {
    if (a %in% colnames(score_mat)) draw_assay_track(a, h = 0.022)
  }

  # Summary ring: max across assays
  max_by_var <- apply(score_mat, 1, max, na.rm = TRUE)
  max_by_var[!is.finite(max_by_var)] <- NA
  sum_bed <- data.frame(
    chr=wide$chr, start=as.numeric(wide$pos), end=as.numeric(wide$pos)+1L,
    v=max_by_var, stringsAsFactors = FALSE
  )
  circos.genomicTrack(
    sum_bed, ylim = c(0, 1), track.height = 0.03, bg.border = NA,
    panel.fun = function(region, value, ...) {
      v <- value[[1]]
      circos.lines(CELL_META$cell.xlim, c(0,0), col = "#EDEDED", lwd = 0.20)
      for (i in seq_len(nrow(region))) {
        if (is.na(v[i])) next
        vv <- clamp01((v[i] - 0.85) / 0.15)^1.15
        x0 <- region[i, 1]
        # gradient based on GROUP_COL picking which assay contributed the max
        top_assay <- names(which.max(score_mat[i, ]))[1]
        g <- ASSAY_GROUP[[top_assay]]
        circos.segments(x0, 0, x0, vv, col = GROUP_COL[[g]], lwd = 0.55 + 1.4 * vv)
        if (vv >= 0.6) {
          circos.points(x0, vv, pch = 16, cex = 0.12 + 0.28 * vv, col = GROUP_COL[[g]])
        }
      }
    }
  )

  # Faint background links (all pairs)
  if (nrow(all_links) > 0) {
    for (k in seq_len(nrow(all_links))) {
      lk <- all_links[k, ]
      circos.link(lk$chr1, c(lk$s1, lk$e1), lk$chr2, c(lk$s2, lk$e2),
                  col = adjustcolor(SCLC_COL, alpha.f = 0.018),
                  border = NA, h.ratio = 0.58)
    }
  }
  # Highlighted links (top hits)
  if (nrow(hl_pairs) > 0) {
    for (k in seq_len(nrow(hl_pairs))) {
      lk <- hl_pairs[k, ]
      circos.link(lk$chr1, c(lk$s1, lk$e1), lk$chr2, c(lk$s2, lk$e2),
                  col = adjustcolor(SCLC_COL, alpha.f = 0.55),
                  border = adjustcolor(SCLC_COL, alpha.f = 0.3),
                  h.ratio = 0.58, lwd = 1.3)
    }
  }

  # Legend (bottom-left)
  vp_lgd <- viewport(x = 0.055, y = 0.05, width = 0.30, height = 0.11,
                     just = c("left", "center"))
  pushViewport(vp_lgd)

  # Phenotype (single)
  grid.text("Phenotype", x = 0.0, y = 0.90, just = c("left","center"),
            gp = gpar(fontsize=10, fontface="bold", col="#222222"))
  grid.circle(x = 0.04, y = 0.72, r = unit(1.8, "mm"),
              gp = gpar(fill = SCLC_COL, col = NA))
  grid.text("SCLC (n=139)", x = 0.10, y = 0.72,
            just = c("left","center"),
            gp = gpar(fontsize=9, col="#333333"))

  # Assay groups (5 colors)
  grp_labs <- c("Chromatin","Expression","Epigenetic","Splicing","3D Genome")
  grp_cols <- c("#2E7D32","#00695C","#E67E22","#6C4AB5","#6D5545")

  x_off <- 0.38
  grid.text("Assay Rings", x = x_off, y = 0.90,
            just = c("left","center"),
            gp = gpar(fontsize=10, fontface="bold", col="#222222"))
  step <- 0.155
  for (k in seq_along(grp_labs)) {
    yk <- 0.90 - k * step
    grid.rect(x = x_off + 0.04, y = yk,
              width = unit(3, "mm"), height = unit(3, "mm"),
              just = c("center","center"),
              gp = gpar(fill = grp_cols[k], col = NA))
    grid.text(grp_labs[k], x = x_off + 0.095, y = yk,
              just = c("left","center"),
              gp = gpar(fontsize=9, col="#333333"))
  }
  popViewport()

  dev.off()
  cat(sprintf("Saved: %s\n", out))
}

cat("\n=== Drawing Fig 5 Circos (139 variants) ===\n")
for (fmt in c("pdf","png")) plot_one(fmt)
cat("Done.\n")
