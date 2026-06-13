#!/usr/bin/env Rscript
# Figure 5C — Nested-zoom Circos Tracks
# Outer: hg38 ideogram with 139 SNP ticks
# Inner (zoomed): 16 SNPs with AG REF/ALT track signals (ATAC/DNase/RNA-seq/CAGE)
# Adapted from circlize book ch15 nested_zooming

suppressPackageStartupMessages({
  library(circlize); library(ComplexHeatmap); library(grid)
})

FU      <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
ANNOT   <- file.path(FU, "results/alphagenome_official/circos_input_139_annotated.tsv")
LONG    <- file.path(FU, "results/alphagenome_official/fig5C_track_long.tsv")
META    <- file.path(FU, "results/alphagenome_official/fig5C_sector_meta.tsv")
ENR     <- file.path(FU, "results/alphagenome_official/fig5C_sector_enriched.tsv")
FIG_DIR <- file.path(FU, "figures_final")

all139 <- read.delim(ANNOT, stringsAsFactors = FALSE)
all139$pos <- as.numeric(all139$pos)

meta <- read.delim(META, stringsAsFactors = FALSE)
meta <- meta[order(match(meta$chr, paste0("chr", 1:22)), meta$pos), ]

long <- read.delim(LONG, stringsAsFactors = FALSE)
enr  <- read.delim(ENR, stringsAsFactors = FALSE)
enr  <- enr[match(meta$rsid, enr$rsid), ]
enr$gene_pip[is.na(enr$gene_pip)] <- 0

CHORD <- read.delim(file.path(FU,
  "results/alphagenome_official/fig5C_chord_pairs.tsv"),
  stringsAsFactors = FALSE)

ASSAY_ORDER <- c("ATAC","DNASE","RNA_SEQ","CAGE")
ASSAY_LABEL <- c(ATAC="ATAC", DNASE="DNase", RNA_SEQ="RNA", CAGE="CAGE")
ASSAY_GROUP <- c(ATAC="Chromatin", DNASE="Chromatin",
                 RNA_SEQ="Expression", CAGE="Expression")
GROUP_COL <- c(Chromatin = "#2E7D32", Expression = "#00695C")

# Per-SNP, per-assay normalize: scale ref & alt to 0..1 using joint max
# so all tracks are comparable.
norm_track <- function(rsid, assay) {
  s <- long[long$rsid == rsid & long$assay == assay, ]
  if (nrow(s) == 0) return(NULL)
  m <- max(c(s$ref, s$alt), na.rm = TRUE)
  if (!is.finite(m) || m <= 0) m <- 1
  s$ref_n <- s$ref / m
  s$alt_n <- s$alt / m
  s
}

# Pre-normalize everything
long_n <- do.call(rbind, lapply(unique(long$rsid), function(r) {
  do.call(rbind, lapply(ASSAY_ORDER, function(a) {
    x <- norm_track(r, a); if (is.null(x)) return(NULL); x
  }))
}))
long_n$sector <- paste0(long_n$rsid, "|", long_n$assay)

# Sector spec for inner (f2): one sector per (rsid × assay) — 16 SNPs × 4 assays = 64 sectors
# Too many? Yes. Instead: one sector per rsid, draw 4 stacked tracks inside.
zoom_sector <- data.frame(
  name  = meta$rsid,
  start = 0, end = 1, stringsAsFactors = FALSE
)

# Outer (f1) data: chromosome-level, with 139 SNP positions
CHR_SIZES <- c(chr1=248956422, chr2=242193529, chr3=198295559, chr4=190214555,
               chr5=181538259, chr6=170805979, chr7=159345973, chr8=145138636,
               chr9=138394717, chr10=133797422, chr11=135086622, chr12=133275309,
               chr13=114364328, chr14=107043718, chr15=101991189, chr16=90338345,
               chr17=83257441, chr18=80373285, chr19=58617616, chr20=64444167,
               chr21=46709983, chr22=50818468)

# Correspondence: for each zoomed SNP, row = chr, pos-bump_start, pos+bump_end, zoom_name, 0, 1
BUMP <- 400000  # flank on outer circle visually linking to zoom sector
correspondance <- data.frame(
  chr     = meta$chr,
  start   = pmax(meta$pos - BUMP, 1),
  end     = pmin(meta$pos + BUMP, CHR_SIZES[meta$chr]),
  name    = meta$rsid,
  start.1 = 0, end.1 = 1, stringsAsFactors = FALSE
)

# Variant→color: by top assay (from 11-assay DIFF quantile)
score_mat <- as.matrix(all139[, c("ATAC","DNASE","RNA_SEQ","CAGE","PROCAP",
                                  "CHIP_HISTONE","CHIP_TF",
                                  "SPLICE_SITE_USAGE","SPLICE_JUNCTIONS",
                                  "SPLICE_SITES","CONTACT_MAPS")])
all139$top_assay <- apply(score_mat, 1, function(x)
  if (all(is.na(x))) NA else names(x)[which.max(x)])
ASSAY_GROUP_FULL <- c(ATAC="Chromatin", DNASE="Chromatin",
                      RNA_SEQ="Expression", CAGE="Expression", PROCAP="Expression",
                      CHIP_HISTONE="Epigenetic", CHIP_TF="Epigenetic",
                      SPLICE_SITE_USAGE="Splicing", SPLICE_JUNCTIONS="Splicing",
                      SPLICE_SITES="Splicing", CONTACT_MAPS="3D Genome")
GROUP_COL_FULL <- c(Chromatin="#2E7D32", Expression="#00695C",
                    Epigenetic="#E67E22", Splicing="#6C4AB5",
                    `3D Genome`="#6D5545")
all139$top_group <- ASSAY_GROUP_FULL[all139$top_assay]
all139$col <- GROUP_COL_FULL[all139$top_group]

# Sector color keyed by zoom name (link ribbon color)
sector_col <- GROUP_COL_FULL[ASSAY_GROUP_FULL[
  all139$top_assay[match(meta$rsid, all139$rsid)]
]]
names(sector_col) <- meta$rsid

# =============================================================================
# Outer function f1: whole genome ideogram + SNP ticks
# =============================================================================
f1 <- function() {
  circos.par(start.degree = 90, cell.padding = c(0, 0, 0, 0),
             gap.after = c(rep(1, 21), 8))
  circos.initializeWithIdeogram(
    species = "hg38",
    chromosome.index = paste0("chr", 1:22),
    plotType = c("ideogram", "labels"),
    ideogram.height = convert_height(3.5, "mm"),
    labels.cex = 0.75)

  # SNP tick track
  tick_bed <- data.frame(chr = all139$chr, start = all139$pos,
                         end = all139$pos + 1L)
  circos.genomicTrack(
    tick_bed, ylim = c(0, 1), track.height = 0.07, bg.border = NA,
    panel.fun = function(region, value, ...) {
      cur <- CELL_META$sector.index
      idx <- which(all139$chr == cur)
      for (j in idx) {
        circos.segments(all139$pos[j], 0, all139$pos[j], 0.9,
                        col = adjustcolor(all139$col[j], alpha.f = 0.8),
                        lwd = 0.6)
      }
      # Highlight the 16 zoomed SNPs with taller red tick
      idxz <- which(meta$chr == cur)
      for (j in idxz) {
        circos.segments(meta$pos[j], 0, meta$pos[j], 1.15,
                        col = "#B2182B", lwd = 1.3)
      }
    })
}

# =============================================================================
# Inner function f2: per-SNP zoomed sector with 4 stacked REF/ALT tracks
# =============================================================================
f2 <- function() {
  circos.par(cell.padding = c(0, 0, 0, 0),
             gap.degree = 2, track.margin = c(0.002, 0.002))
  circos.initialize(zoom_sector$name, xlim = as.matrix(zoom_sector[, c("start","end")]))

  # Track 0: header with gene name + SNP label
  circos.track(ylim = c(0, 1), track.height = 0.05, bg.border = NA,
    panel.fun = function(x, y) {
      rsid <- CELL_META$sector.index
      gene <- meta$gene[meta$rsid == rsid][1]
      col  <- sector_col[rsid]
      # Sector background band
      circos.rect(0, 0, 1, 1, col = adjustcolor(col, alpha.f = 0.25), border = NA)
      # Gene label (italic)
      circos.text(0.5, 0.5, gene, facing = "bending.inside",
                  niceFacing = TRUE, cex = 0.65, font = 3, col = "#222")
    })

  # Tracks 1..4: one per assay (REF grey area + ALT colored line)
  for (a_i in seq_along(ASSAY_ORDER)) {
    a <- ASSAY_ORDER[a_i]
    grp <- ASSAY_GROUP[[a]]
    alt_col <- GROUP_COL[[grp]]
    circos.track(ylim = c(-0.05, 1.05), track.height = 0.045, bg.border = NA,
      panel.fun = function(x, y) {
        rsid <- CELL_META$sector.index
        s <- long_n[long_n$rsid == rsid & long_n$assay == a, ]
        if (nrow(s) == 0) return(invisible())
        s <- s[order(s$rel_pos), ]
        xs <- c(s$rel_pos, rev(s$rel_pos))
        ys <- c(s$ref_n, rep(0, nrow(s)))
        circos.polygon(xs, ys,
                       col = adjustcolor("#999999", alpha.f = 0.5),
                       border = NA)
        circos.lines(s$rel_pos, s$alt_n,
                     col = alt_col, lwd = 1.1)
        circos.segments(0.5, 0, 0.5, 1.0,
                        col = "#B2182B", lwd = 0.7,
                        lty = if (a_i == 1) 1 else 3)
        if (CELL_META$sector.numeric.index == 1) {
          circos.text(-0.12, 0.5, ASSAY_LABEL[[a]],
                      facing = "clockwise", niceFacing = TRUE,
                      cex = 0.52, col = alt_col, font = 2,
                      adj = c(1, 0.5))
        }
      })
  }

  # ===========================================================================
  # Track 5: thin assay-group summary ring — small colored dots per assay
  # (compact indicator so the chord origin has a visual hook)
  # ===========================================================================
  ASSAY_FULL  <- c("ATAC","DNASE","RNA_SEQ","CAGE","PROCAP",
                   "CHIP_HISTONE","CHIP_TF",
                   "SPLICE_SITE_USAGE","SPLICE_JUNCTIONS","SPLICE_SITES",
                   "CONTACT_MAPS")
  ASSAY_GRP_FULL <- c(ATAC="Chromatin", DNASE="Chromatin",
                      RNA_SEQ="Expression", CAGE="Expression", PROCAP="Expression",
                      CHIP_HISTONE="Epigenetic", CHIP_TF="Epigenetic",
                      SPLICE_SITE_USAGE="Splicing", SPLICE_JUNCTIONS="Splicing",
                      SPLICE_SITES="Splicing", CONTACT_MAPS="3D Genome")
  GROUP_COL_ALL <- c(Chromatin="#2E7D32", Expression="#00695C",
                     Epigenetic="#E67E22", Splicing="#6C4AB5",
                     `3D Genome`="#6D5545")
  heat_col_fun <- circlize::colorRamp2(c(0.85, 0.95, 1.0),
                                        c("#F5F5F5", "#F1A340", "#7F3B08"))

  # One thin track (innermost) = 11 cells heatmap so the chord can "anchor"
  circos.track(ylim = c(0, 1), track.height = 0.035, bg.border = NA,
    panel.fun = function(x, y) {
      rsid <- CELL_META$sector.index
      row <- enr[enr$rsid == rsid, ]
      if (nrow(row) == 0) return(invisible())
      vals <- as.numeric(row[1, ASSAY_FULL])
      nA <- length(ASSAY_FULL)
      for (k in seq_along(vals)) {
        x0 <- (k - 1) / nA; x1 <- k / nA
        v <- vals[k]
        fill <- if (is.na(v)) "#EEEEEE" else heat_col_fun(v)
        circos.rect(x0, 0, x1, 1, col = fill,
                    border = "white", lwd = 0.25)
      }
    })

  # ===========================================================================
  # Chord mesh in the center — each pair of SNPs sharing a top-3 dominant
  # assay is connected by a colored ribbon. Color = assay group.
  # Drawn inside f2 so sector coordinates are valid.
  # ===========================================================================
  nA <- length(ASSAY_FULL)
  assay_x_center <- function(assay) {
    k <- match(assay, ASSAY_FULL); (k - 0.5) / nA
  }
  for (i in seq_len(nrow(CHORD))) {
    s1 <- CHORD$rsid1[i]; s2 <- CHORD$rsid2[i]; a <- CHORD$assay[i]
    grp <- ASSAY_GRP_FULL[[a]]; col <- GROUP_COL_ALL[[grp]]
    xmid <- assay_x_center(a)
    circos.link(s1, xmid, s2, xmid,
                col = adjustcolor(col, alpha.f = 0.28),
                border = NA, lwd = 0.5, h.ratio = 0.72)
  }
}

# =============================================================================
# Plot
# =============================================================================
draw_it <- function(fmt) {
  out <- file.path(FIG_DIR, paste0("fig5C_nested_circos_tracks.", fmt))
  if (fmt == "png") png(out, width = 14, height = 14, units = "in", res = 360, bg = "white")
  else pdf(out, width = 14, height = 14, useDingbats = FALSE)

  par(bg = "white", mar = c(4, 4, 4, 4), family = "sans")
  circos.nested(f1, f2, correspondance,
                connection_col = sector_col[correspondance$name],
                connection_border = NA,
                connection_height = convert_height(12, "mm"))

  # Chord mesh is now drawn inside f2 (see function) — no post-draw needed.

  # Title
  grid.text("SCLC — 16 priority variants with AlphaGenome REF/ALT tracks\n(nested zoom into genome-wide context)",
            x = 0.5, y = 0.975,
            gp = gpar(fontsize = 13, fontface = "bold", col = "#222"))

  # Legend
  lgd1 <- Legend(title = "AG DIFF dominant assay (139 SNPs)",
                 at = c("Chromatin","Expression","Epigenetic","Splicing","3D Genome"),
                 type = "points", pch = 15, size = unit(3.5, "mm"),
                 legend_gp = gpar(col = GROUP_COL_FULL),
                 title_gp = gpar(fontsize = 9, fontface = "bold"),
                 labels_gp = gpar(fontsize = 8), background = NA)
  lgd2 <- Legend(title = "Track signals (inner sectors)",
                 at = c("REF (grey fill)", "ALT (colored line)", "Variant position"),
                 type = "lines", size = unit(3.5, "mm"),
                 legend_gp = gpar(col = c("#999999", "#2E7D32", "#B2182B"),
                                  lwd = c(3, 1.2, 0.8),
                                  lty = c(1, 1, 3)),
                 title_gp = gpar(fontsize = 9, fontface = "bold"),
                 labels_gp = gpar(fontsize = 8), background = NA)
  # Place legends in outer corners using fixed-size viewports so they
  # don't inflate to the middle of the page
  draw(lgd1, x = unit(0.03, "npc"), y = unit(0.97, "npc"),
       just = c("left", "top"))
  draw(lgd2, x = unit(0.97, "npc"), y = unit(0.97, "npc"),
       just = c("right", "top"))

  dev.off()
  cat(sprintf("Saved: %s\n", out))
}

cat("=== Drawing fig5C (nested circos tracks) ===\n")
cat(sprintf("  16 SNPs × 4 assays REF/ALT, ideogram outer, %d variants inner ticks\n",
            nrow(all139)))
for (fmt in c("pdf","png")) draw_it(fmt)
cat("Done.\n")
