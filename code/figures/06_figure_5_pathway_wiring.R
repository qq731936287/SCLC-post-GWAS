source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

if (!requireNamespace("ggdendro", quietly = TRUE)) {
  install.packages("ggdendro", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(ggdendro)
})

message("Building Figure 5 enrichment variant bar chart...")

method_files <- c(
  StdMAGMA = file.path(magma_dir, "s11a_rsid_pathway.gsa.out"),
  eMAGMA = file.path(magma_dir, "s11b_rsid_pathway.gsa.out"),
  MAGMA_IG = file.path(magma_dir, "s11c_extended_fix_pathway.gsa.out"),
  eMAGMA_IG = file.path(magma_dir, "s11d_extended_fix_pathway.gsa.out")
)

method_labels <- c(
  StdMAGMA = "MAGMA",
  eMAGMA = "eMAGMA",
  MAGMA_IG = "MAGMA+IG",
  eMAGMA_IG = "eMAGMA+IG"
)

db_cols <- c(
  "GO:BP" = "#A8CEC1",
  "GO:CC" = "#D58A3A",
  "GO:MF" = "#C5A13E",
  "Reactome" = "#9B93CF",
  "WikiPathways" = "#73B7A6",
  "Other" = "#8A8A8A"
)

clean_pathway_label <- function(x) {
  x <- sub("^WP_", "", x)
  x <- sub("^GOBP_", "", x)
  x <- sub("^GOCC_", "", x)
  x <- sub("^GOMF_", "", x)
  x <- sub("^REACTOME_", "", x)
  x <- gsub("_", " ", tolower(x))
  x <- tools::toTitleCase(x)
  x <- gsub("\\bCd8\\b", "CD8", x)
  x <- gsub("\\bT Cell\\b", "T Cell", x)
  x <- gsub("\\b15Q133\\b", "15q13.3", x)
  x <- short_wrap(x, width = 27)
  x
}

path_list <- lapply(method_files, parse_pathway_results)

top_n <- 10L
top_dt <- copy(path_list$MAGMA_IG)[order(P)][1:min(.N, top_n)]
top_dt <- top_dt[, .(
  FULL_NAME, Database, NGENES,
  P_MAGMA_IG = P,
  FDR_MAGMA_IG = FDR,
  BETA_STD_MAGMA_IG = BETA_STD
)]

for (method_name in names(path_list)) {
  if (method_name == "MAGMA_IG") next
  dt <- copy(path_list[[method_name]][, .(FULL_NAME, P, FDR, BETA_STD)])
  setnames(
    dt,
    c("P", "FDR", "BETA_STD"),
    paste0(c("P_", "FDR_", "BETA_"), method_name)
  )
  top_dt <- merge(top_dt, dt, by = "FULL_NAME", all.x = TRUE)
}

for (method_name in names(method_files)) {
  p_col <- paste0("P_", method_name)
  s_col <- paste0("score_", method_name)
  top_dt[, (s_col) := pmin(-log10(pmax(get(p_col), 1e-300)), 8)]
}

top_dt[, stars := fifelse(
  P_MAGMA_IG < 1e-6, "****",
  fifelse(
    P_MAGMA_IG < 1e-5, "***",
    fifelse(P_MAGMA_IG < 1e-4, "**", fifelse(P_MAGMA_IG < 1e-3, "*", ""))
  )
)]

cluster_mat <- as.matrix(top_dt[, .(
  score_StdMAGMA,
  score_eMAGMA,
  score_MAGMA_IG,
  score_eMAGMA_IG
)])
cluster_mat <- scale(cluster_mat)
cluster_mat[is.na(cluster_mat)] <- 0
hc <- hclust(dist(cluster_mat), method = "complete")

top_dt <- top_dt[hc$order]
top_dt[, y := seq_len(.N)]
top_dt[, label := clean_pathway_label(FULL_NAME)]

fwrite(
  top_dt[, .(
    FULL_NAME, Database, NGENES,
    P_StdMAGMA, P_eMAGMA, P_MAGMA_IG, P_eMAGMA_IG,
    FDR_StdMAGMA, FDR_eMAGMA, FDR_MAGMA_IG, FDR_eMAGMA_IG,
    score_StdMAGMA, score_eMAGMA, score_MAGMA_IG, score_eMAGMA_IG
  )],
  file.path(fig_dir, "Figure_5_pathway_key.tsv"),
  sep = "\t"
)

ddata <- dendro_data(as.dendrogram(hc), type = "rectangle")
seg_dt <- as.data.table(segment(ddata))

method_order <- names(method_files)
method_dt <- melt(
  top_dt[, .(
    FULL_NAME, y,
    score_StdMAGMA, score_eMAGMA, score_MAGMA_IG, score_eMAGMA_IG
  )],
  id.vars = c("FULL_NAME", "y"),
  variable.name = "method",
  value.name = "score"
)
method_dt[, method := gsub("^score_", "", method)]
method_dt[, method := factor(method, levels = method_order, labels = method_labels[method_order])]
method_dt[, star := fifelse(
  score >= 6, "****",
  fifelse(score >= 5, "***", fifelse(score >= 4, "**", fifelse(score >= 3, "*", "")))
)]

main_max <- max(top_dt$score_MAGMA_IG, na.rm = TRUE)
bonf_x <- -log10(0.05 / 16809)
morandi_heat <- c("#FBF4F1", "#E7C9C0", "#D1A096", "#B2766F", "#8A5A55")

dend_plot <- ggplot(seg_dt) +
  geom_segment(
    aes(x = y, y = x, xend = yend, yend = xend),
    linewidth = 0.40, lineend = "square", color = "#3D3D3D"
  ) +
  scale_x_reverse(expand = c(0.01, 0.01)) +
  scale_y_reverse(limits = c(nrow(top_dt) + 0.5, 0.5), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(10, 0, 16, 6))

bar_plot <- ggplot(top_dt, aes(y = y)) +
  geom_col(
    aes(x = score_MAGMA_IG, fill = Database),
    width = 0.78, color = "#262626", linewidth = 0.58, orientation = "y"
  ) +
  geom_vline(
    xintercept = bonf_x, linetype = 2, linewidth = 0.42, color = "#7A7A7A"
  ) +
  geom_text(
    aes(x = score_MAGMA_IG + 0.12, label = stars),
    hjust = 0, size = 4.2, family = "Arial", fontface = "bold", color = "#111111"
  ) +
  scale_fill_manual(values = db_cols, drop = FALSE) +
  scale_y_reverse(
    limits = c(nrow(top_dt) + 0.5, 0.5),
    breaks = top_dt$y,
    labels = top_dt$label,
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    limits = c(0, main_max + 0.95),
    breaks = pretty(c(0, main_max), n = 4),
    expand = c(0, 0)
  ) +
  labs(x = expression(-log[10](P)~"in MAGMA + InsightGWAS"), y = NULL, fill = NULL) +
  theme_pub(base_size = 10.2) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#E8E8E8", linewidth = 0.28),
    panel.border = element_blank(),
    axis.line.x = element_line(color = "#2A2A2A", linewidth = 0.45),
    axis.line.y = element_blank(),
    axis.text.y = element_text(size = 9.4, lineheight = 0.94, hjust = 1),
    axis.text.x = element_text(size = 9.0),
    axis.title.x = element_text(size = 11.5, margin = margin(t = 8)),
    axis.ticks.y = element_blank(),
    legend.position = "none",
    plot.margin = margin(10, 0, 16, 0)
  )

method_plot <- ggplot(method_dt, aes(x = method, y = y)) +
  theme_void()

build_method_grob <- function(dt, n_rows, method_labs, palette, cutoff) {
  fill_fun <- scales::col_numeric(palette = palette, domain = c(0, max(dt$score)))
  children <- gList()
  n_cols <- length(method_labs)
  cell_w <- 0.17
  cell_h <- 0.056
  gap_x <- 0.040
  gap_y <- 0.028
  x_start <- 0.10
  y_top <- 0.90

  x_centers <- x_start + (seq_len(n_cols) - 1) * (cell_w + gap_x)
  y_centers <- y_top - (seq_len(n_rows) - 1) * (cell_h + gap_y)

  for (k in seq_len(nrow(dt))) {
    one <- dt[k]
    xx <- match(as.character(one$method), method_labs)
    border_col <- if (one$score >= cutoff) "#2E201E" else "#E9DDD8"
    border_lwd <- if (one$score >= cutoff) 1.05 else 0.60
    children <- gList(
      children,
      roundrectGrob(
        x = unit(x_centers[xx], "npc"),
        y = unit(y_centers[one$y], "npc"),
        width = unit(cell_w, "npc"),
        height = unit(cell_h, "npc"),
        r = unit(1.6, "mm"),
        gp = gpar(fill = fill_fun(one$score), col = border_col, lwd = border_lwd)
      )
    )
    if (one$star != "") {
      children <- gList(
        children,
        textGrob(
          label = one$star,
          x = unit(x_centers[xx], "npc"),
          y = unit(y_centers[one$y], "npc"),
          just = "center",
          gp = gpar(
            fontsize = 7.0,
            fontfamily = "Arial",
            fontface = "bold",
            col = if (one$score >= 4) "white" else "#6E413C"
          )
        )
      )
    }
  }

  for (i in seq_along(method_labs)) {
    children <- gList(
      children,
      textGrob(
        label = method_labs[i],
        x = unit(x_centers[i], "npc"),
        y = unit(0.985, "npc"),
        just = c("left", "bottom"),
        rot = 35,
        gp = gpar(fontsize = 7.9, fontfamily = "Arial", fontface = "bold", col = "#3A3A3A")
      )
    )
  }

  grobTree(children = children)
}

method_grob <- build_method_grob(
  dt = method_dt,
  n_rows = nrow(top_dt),
  method_labs = unname(method_labels[method_order]),
  palette = morandi_heat,
  cutoff = bonf_x
)

method_plot <- cowplot::ggdraw() +
  cowplot::draw_grob(method_grob, x = 0, y = 0, width = 1, height = 1) +
  theme(plot.margin = margin(24, 2, 16, 2))

db_legend <- data.table(
  x = 0.10,
  y = c(0.88, 0.76, 0.64, 0.52, 0.40),
  lab = c("GO:BP", "GO:CC", "GO:MF", "Reactome", "WikiPathways"),
  col = unname(db_cols[c("GO:BP", "GO:CC", "GO:MF", "Reactome", "WikiPathways")])
)

star_legend <- data.table(
  x = 0.56,
  y = c(0.84, 0.74, 0.64, 0.54),
  lab = c("****  P < 1e-6", "***   P < 1e-5", "**    P < 1e-4", "*      P < 1e-3")
)

heat_legend <- data.table(
  x = c(0.58, 0.68, 0.78, 0.88),
  y = 0.28,
  lab = c("0", "2", "4", "6"),
  fill = morandi_heat[c(1, 2, 4, 5)]
)

info_plot <- ggplot() +
  geom_point(
    data = db_legend,
    aes(x = x, y = y),
    shape = 22, size = 5.5, stroke = 0.35, fill = db_legend$col, color = "#2A2A2A"
  ) +
  geom_text(
    data = db_legend,
    aes(x = x + 0.07, y = y, label = lab),
    hjust = 0, size = 3.3, family = "Arial", color = "#222222"
  ) +
  geom_text(
    data = star_legend,
    aes(x = x, y = y, label = lab),
    hjust = 0, size = 3.15, family = "Arial", color = "#222222"
  ) +
  geom_label(
    data = heat_legend,
    aes(x = x, y = y, fill = fill),
    label = "   ",
    linewidth = 0.35, label.r = unit(0.18, "lines"),
    label.padding = unit(0.22, "lines"),
    size = 2.1, color = "#D7DEE6", show.legend = FALSE
  ) +
  geom_text(
    x = 0.73, y = 0.125, label = "(-log10(P))", hjust = 0.5,
    size = 2.85, family = "Arial", fontface = "bold", color = "#3A3A3A"
  ) +
  geom_text(
    data = heat_legend,
    aes(x = x, y = y - 0.085, label = lab),
    size = 2.75, family = "Arial", color = "#4C4C4C"
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  scale_fill_identity() +
  theme_void() +
  theme(plot.margin = margin(20, 10, 10, 2))

final_plot <- dend_plot + bar_plot + method_plot + info_plot +
  plot_layout(widths = c(0.15, 0.54, 0.20, 0.11))

export_gg(final_plot, "Figure_5", width = 12.2, height = 7.8)

message("Figure 5 enrichment variant bar chart exported.")
