source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

message("Building Figure 4 circular gene-level convergence atlas...")
obj <- readRDS(file.path(cache_dir, "master_data.rds"))

gene_long <- copy(obj$gene_long)[!is.na(SYMBOL) & SYMBOL != "" & CHR %in% 1:22]

method_order <- c("StdMAGMA", "eMAGMA", "MAGMA_IG", "eMAGMA_IG")
method_labels <- c(
  StdMAGMA = "Standard MAGMA",
  eMAGMA = "Lung eMAGMA",
  MAGMA_IG = "MAGMA + InsightGWAS",
  eMAGMA_IG = "eMAGMA + InsightGWAS"
)
method_colors <- c(
  StdMAGMA = "#2F4858",
  eMAGMA = "#5C677D",
  MAGMA_IG = "#9F2B2B",
  eMAGMA_IG = "#C56E52"
)
method_cut <- c(
  StdMAGMA = 0.05 / 18763,
  eMAGMA = 0.05 / 8666,
  MAGMA_IG = 0.05 / 18763,
  eMAGMA_IG = 0.05 / 8666
)
max_logp <- 12

coord_dt <- gene_long[order(P), .SD[1], by = SYMBOL]
coord_dt[, mid := (START + STOP) / 2]
coord_dt <- coord_dt[, .(SYMBOL, CHR, START, STOP, mid)]

global_sig_counts <- gene_long[, .(sig_n = sum(P < method_cut[[unique(method)]], na.rm = TRUE)), by = method]
global_sig_counts <- setNames(global_sig_counts$sig_n, global_sig_counts$method)

method_tracks <- lapply(method_order, function(method_name) {
  dt <- gene_long[method == method_name][order(P), .SD[1], by = SYMBOL]
  dt[, mid := (START + STOP) / 2]
  dt[, logp := pmin(-log10(pmax(P, 1e-300)), max_logp)]
  dt[, sig := P < method_cut[[method_name]]]
  dt[, method := method_name]
  dt[]
})
names(method_tracks) <- method_order

plot_dt <- copy(coord_dt)
for (method_name in method_order) {
  dt <- method_tracks[[method_name]][, .(SYMBOL, P, logp, sig)]
  setnames(dt, c("P", "logp", "sig"), paste0(method_name, c("_p", "_logp", "_sig")))
  plot_dt <- merge(plot_dt, dt, by = "SYMBOL", all.x = TRUE)
}

sig_cols <- paste0(method_order, "_sig")
p_cols <- paste0(method_order, "_p")

for (col in sig_cols) {
  plot_dt[is.na(get(col)), (col) := FALSE]
}

plot_dt[, hit_n := rowSums(.SD), .SDcols = sig_cols]
plot_dt[, best_p_overall := do.call(pmin, c(.SD, list(na.rm = TRUE))), .SDcols = p_cols]
plot_dt[!is.finite(best_p_overall), best_p_overall := 1]

plot_dt[, category := fifelse(
  hit_n == 4, "4-way core",
  fifelse(
    CHR == 6 & (eMAGMA_sig + eMAGMA_IG_sig) >= 2, "MHC / eMAGMA",
    fifelse(
      MAGMA_IG_sig & !StdMAGMA_sig & !eMAGMA_sig & !eMAGMA_IG_sig, "MAGMA+IG-only",
      fifelse(
        eMAGMA_IG_sig & !eMAGMA_sig & !StdMAGMA_sig & !MAGMA_IG_sig, "eMAGMA+IG-only",
        fifelse(hit_n >= 2, "Multi-method", fifelse(hit_n == 1, "Single-method", "Background"))
      )
    )
  )
)]

category_colors <- c(
  "4-way core" = "#2F4858",
  "MHC / eMAGMA" = "#5C677D",
  "MAGMA+IG-only" = "#9F2B2B",
  "eMAGMA+IG-only" = "#C56E52",
  "Multi-method" = "#B07D46",
  "Single-method" = "#D7DDE5",
  "Background" = "#F4F6F8"
)

plot_dt[, bar_height := hit_n]
plot_dt[, label_priority := 0]
plot_dt[category == "4-way core", label_priority := 5]
plot_dt[category == "MHC / eMAGMA", label_priority := 4]
plot_dt[category == "MAGMA+IG-only", label_priority := 3]
plot_dt[category == "eMAGMA+IG-only", label_priority := 2]
plot_dt[hit_n >= 2 & label_priority < 2, label_priority := 2]

sig_key <- plot_dt[hit_n > 0][order(-hit_n, best_p_overall)]
sig_symbols <- unique(sig_key$SYMBOL)

box_dt <- rbindlist(lapply(method_order, function(method_name) {
  dt <- method_tracks[[method_name]][SYMBOL %in% sig_symbols, .(SYMBOL, logp)]
  dt[, method := method_name]
  dt[]
}))

fwrite(
  sig_key[, .(
    SYMBOL, CHR, START, STOP, hit_n, category,
    StdMAGMA_p, eMAGMA_p, MAGMA_IG_p, eMAGMA_IG_p,
    StdMAGMA_sig, eMAGMA_sig, MAGMA_IG_sig, eMAGMA_IG_sig
  )],
  file.path(fig_dir, "Figure_4_gene_key.tsv"),
  sep = "\t"
)

chr_dt <- gene_long[, .(chr_len = max(STOP, na.rm = TRUE)), by = CHR]
setorder(chr_dt, CHR)
chr_dt[, CHR := as.character(CHR)]
chr_levels <- chr_dt$CHR
gap_after <- c(rep(0.85, length(chr_levels) - 1), 62)

chr_fill <- setNames(rep(c("#EEF2F5", "#D8E0E8"), length.out = length(chr_levels)), chr_levels)

get_point_alpha <- function(x, min_alpha = 0.08, max_alpha = 0.8) {
  frac <- pmin(pmax(x / max_logp, 0), 1)
  min_alpha + (max_alpha - min_alpha) * frac
}

draw_circle_panel <- function() {
  circos.clear()
  circos.par(
    start.degree = 90,
    gap.after = gap_after,
    cell.padding = c(0, 0, 0, 0),
    track.margin = c(0.002, 0.002),
    canvas.xlim = c(-1.55, 1.08),
    canvas.ylim = c(-1.18, 1.20),
    points.overflow.warning = FALSE
  )

  circos.initialize(factors = chr_levels, xlim = cbind(rep(0, nrow(chr_dt)), chr_dt$chr_len))

  circos.track(
    factors = chr_levels, ylim = c(0, 1), track.height = 0.052, bg.border = NA,
    panel.fun = function(x, y) {
      chr <- CELL_META$sector.index
      circos.rect(CELL_META$cell.xlim[1], 0, CELL_META$cell.xlim[2], 1,
                  col = chr_fill[[chr]], border = "#B7C2CC", lwd = 0.40)
      circos.text(
        CELL_META$xcenter, 0.5, paste0("chr", chr),
        facing = "bending.inside", niceFacing = TRUE,
        cex = 0.43, font = 2, col = "#1F2A33"
      )
    }
  )

  for (method_name in method_order) {
    dt_method <- method_tracks[[method_name]]
    thresh_y <- pmin(-log10(method_cut[[method_name]]), max_logp)
    base_col <- method_colors[[method_name]]

    circos.track(
      factors = chr_levels, ylim = c(0, max_logp), track.height = 0.115, bg.border = NA,
      panel.fun = function(x, y) {
        chr <- CELL_META$sector.index
        dt <- dt_method[as.character(CHR) == chr]

        for (grid_y in c(5, 10)) {
          circos.lines(CELL_META$cell.xlim, c(grid_y, grid_y), col = "#E3E8EC", lwd = 0.25, lty = 3)
        }
        circos.lines(CELL_META$cell.xlim, c(thresh_y, thresh_y), col = adjustcolor(base_col, alpha.f = 0.55), lwd = 0.5, lty = 2)

        if (nrow(dt) > 0) {
          bg_cols <- vapply(
            get_point_alpha(dt$logp, min_alpha = 0.12, max_alpha = 0.38),
            function(a) adjustcolor(base_col, alpha.f = a),
            character(1)
          )
          circos.points(dt$mid, dt$logp, pch = 16, cex = 0.22, col = bg_cols)

          dt_sig <- dt[sig == TRUE]
          if (nrow(dt_sig) > 0) {
            circos.points(dt_sig$mid, dt_sig$logp, pch = 16, cex = 0.56, col = base_col)
          }
        }
      }
    )
  }

  circos.track(
    factors = chr_levels, ylim = c(0, 1), track.height = 0.045, bg.border = NA,
    panel.fun = function(x, y) {
      chr <- CELL_META$sector.index
      dt <- plot_dt[as.character(CHR) == chr & hit_n > 0]
      if (nrow(dt) > 0) {
        w <- pmax((dt$STOP - dt$START) * 0.25, 5e4)
        for (i in seq_len(nrow(dt))) {
          circos.rect(
            dt$mid[i] - w[i], 0,
            dt$mid[i] + w[i], 1,
            col = category_colors[[dt$category[i]]],
            border = NA
          )
        }
      }
    }
  )

  label_x <- -0.42
  ref_sector <- chr_levels[1]
  track_center <- function(track_index) {
    top_r <- get.cell.meta.data("cell.top.radius", sector.index = ref_sector, track.index = track_index)
    bot_r <- get.cell.meta.data("cell.bottom.radius", sector.index = ref_sector, track.index = track_index)
    (top_r + bot_r) / 2
  }

  text(label_x, track_center(1), "Chromosome", adj = c(1, 0.5),
       cex = 0.80, font = 3, col = "#4A5562", xpd = NA)
  for (i in seq_along(method_order)) {
    text(label_x, track_center(i + 1), sprintf("%s (n=%d)", method_labels[[method_order[i]]], global_sig_counts[[method_order[i]]]),
         adj = c(1, 0.5), cex = 0.80, font = 2,
         col = method_colors[[method_order[i]]], xpd = NA)
  }
  text(label_x, track_center(6), "Convergence", adj = c(1, 0.5),
       cex = 0.84, font = 2, col = "#4A5562", xpd = NA)

  text(-1.44, -0.18, "Convergence", adj = c(0, 0.5), cex = 0.84, font = 2, col = "#111111", xpd = NA)
  legend_items <- c("4-way core", "MHC / eMAGMA", "MAGMA+IG-only", "eMAGMA+IG-only", "Multi-method", "Single-method")
  legend_x <- rep(-1.44, length(legend_items))
  legend_y <- c(-0.26, -0.33, -0.40, -0.47, -0.54, -0.61)
  rect_w <- 0.045
  rect_h <- 0.024
  for (i in seq_along(legend_items)) {
    rect(
      legend_x[i], legend_y[i] - rect_h,
      legend_x[i] + rect_w, legend_y[i] + rect_h,
      col = category_colors[[legend_items[i]]], border = NA, xpd = NA
    )
    text(legend_x[i] + rect_w + 0.02, legend_y[i], legend_items[i],
         adj = c(0, 0.5), cex = 0.68, col = "#2A3138", xpd = NA)
  }

  draw_center_boxplot()

  circos.clear()
}

draw_center_boxplot <- function() {
  compare_order <- c("StdMAGMA", "MAGMA_IG", "eMAGMA", "eMAGMA_IG")
  short_labels <- c("MAGMA", "MAGMA+IG", "eMAGMA", "eMAGMA+IG")
  xmin <- -0.335
  xmax <- 0.335
  ymin <- -0.255
  ymax <- 0.295
  x_pos <- c(-0.215, -0.075, 0.105, 0.245)
  box_w <- 0.045
  scale_y <- function(v) ymin + (v / max_logp) * (ymax - ymin)

  rect(xmin, ymin, xmax, ymax,
       col = adjustcolor("white", alpha.f = 0.95),
       border = "#D7DEE5", lwd = 0.65, xpd = NA)

  rect(-0.27, ymin, -0.01, ymax, col = adjustcolor("#EFF3F6", alpha.f = 0.80), border = NA, xpd = NA)
  rect(0.03, ymin, 0.29, ymax, col = adjustcolor("#F8EFEC", alpha.f = 0.75), border = NA, xpd = NA)

  for (tick in c(0, 4, 8, 12)) {
    yy <- scale_y(tick)
    segments(xmin, yy, xmax, yy, col = "#E8EDF2", lwd = 0.35, lty = 3, xpd = NA)
    text(xmin - 0.024, yy, tick, adj = c(1, 0.5), cex = 0.52, col = "#7A8793", xpd = NA)
  }
  text(xmin - 0.065, (ymin + ymax) / 2, expression(-log[10](P)), srt = 90,
       cex = 0.60, font = 2, col = "#56616C", xpd = NA)
  text(-0.14, ymax + 0.024, "Gene-based", cex = 0.62, font = 2, col = "#56616C", xpd = NA)
  text(0.16, ymax + 0.024, "Lung eQTL-informed", cex = 0.62, font = 2, col = "#56616C", xpd = NA)
  text(0, ymax + 0.075, sprintf("Union significant genes (n=%d)", length(sig_symbols)),
       cex = 0.66, font = 2, col = "#2A3138", xpd = NA)

  for (i in seq_along(compare_order)) {
    method_name <- compare_order[i]
    vals <- box_dt[method == method_name]$logp
    vals <- vals[is.finite(vals)]
    if (!length(vals)) next
    stats <- boxplot.stats(vals)$stats
    qs <- quantile(vals, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    set.seed(42 + i)
    jit <- runif(length(vals), -box_w * 0.65, box_w * 0.65)
    points(
      x_pos[i] + jit, scale_y(vals),
      pch = 16, cex = 0.34,
      col = adjustcolor(method_colors[[method_name]], alpha.f = 0.45),
      xpd = NA
    )
    segments(x_pos[i], scale_y(stats[1]), x_pos[i], scale_y(qs[1]), col = method_colors[[method_name]], lwd = 0.85, xpd = NA)
    segments(x_pos[i], scale_y(qs[3]), x_pos[i], scale_y(stats[5]), col = method_colors[[method_name]], lwd = 0.85, xpd = NA)
    segments(x_pos[i] - box_w * 0.45, scale_y(stats[1]), x_pos[i] + box_w * 0.45, scale_y(stats[1]), col = method_colors[[method_name]], lwd = 0.85, xpd = NA)
    segments(x_pos[i] - box_w * 0.45, scale_y(stats[5]), x_pos[i] + box_w * 0.45, scale_y(stats[5]), col = method_colors[[method_name]], lwd = 0.85, xpd = NA)
    rect(
      x_pos[i] - box_w, scale_y(qs[1]),
      x_pos[i] + box_w, scale_y(qs[3]),
      col = adjustcolor("white", alpha.f = 0.92),
      border = method_colors[[method_name]], lwd = 1.15, xpd = NA
    )
    segments(x_pos[i] - box_w, scale_y(qs[2]), x_pos[i] + box_w, scale_y(qs[2]),
             col = method_colors[[method_name]], lwd = 1.15, xpd = NA)
    text(x_pos[i], ymax - 0.015, sprintf("n=%d", global_sig_counts[[method_name]]),
         cex = 0.54, font = 2, col = method_colors[[method_name]], xpd = NA)
  }

  for (i in seq_along(x_pos)) {
    text(x_pos[i], ymin - 0.035, short_labels[i], srt = 30,
         adj = c(1, 0.5), cex = 0.60, font = 2,
         col = method_colors[[compare_order[i]]], xpd = NA)
  }

  segments(x_pos[1], ymax - 0.055, x_pos[2], ymax - 0.055, col = "#55616D", lwd = 0.8, xpd = NA)
  segments(x_pos[1], ymax - 0.055, x_pos[1], ymax - 0.070, col = "#55616D", lwd = 0.8, xpd = NA)
  segments(x_pos[2], ymax - 0.055, x_pos[2], ymax - 0.070, col = "#55616D", lwd = 0.8, xpd = NA)
  text(mean(x_pos[1:2]), ymax - 0.040, "+33 significant genes", cex = 0.54, font = 2, col = "#2A3138", xpd = NA)

  segments(x_pos[3], ymax - 0.055, x_pos[4], ymax - 0.055, col = "#55616D", lwd = 0.8, xpd = NA)
  segments(x_pos[3], ymax - 0.055, x_pos[3], ymax - 0.070, col = "#55616D", lwd = 0.8, xpd = NA)
  segments(x_pos[4], ymax - 0.055, x_pos[4], ymax - 0.070, col = "#55616D", lwd = 0.8, xpd = NA)
  text(mean(x_pos[3:4]), ymax - 0.040, "+3 significant genes", cex = 0.54, font = 2, col = "#2A3138", xpd = NA)
}

render_figure4 <- function(type = c("pdf", "png")) {
  type <- match.arg(type)
  out_path <- file.path(fig_dir, paste0("Figure_4.", ifelse(type == "pdf", "pdf", "png")))
  open_graphics_device(out_path, width = 11.2, height = 10.2, type = type)
  par(mar = c(0.2, 0.2, 0.2, 0.2))
  draw_circle_panel()
  dev.off()
}

render_figure4("pdf")
render_figure4("png")
convert_png_to_tiff(file.path(fig_dir, "Figure_4.png"), file.path(fig_dir, "Figure_4.tif"))
unlink(file.path(fig_dir, "Figure_4.png"))

message("Figure 4 circular gene-level convergence atlas exported.")
