source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

message("Building Figure 2 ideogram atlas...")
obj <- readRDS(file.path(cache_dir, "master_data.rds"))

karyotype <- fread(
  "/Volumes/Lenovo K122/GWAS/美图参考/R或python/20241004_在模仿中精进数据可视化_基因在染色体定位图/karyotype.txt"
)
karyotype <- karyotype[Chr %in% as.character(1:22)]
karyotype[, Chr := as.character(Chr)]
karyotype[, chr_num := as.integer(Chr)]
setorder(karyotype, chr_num)
karyotype[, chr_num := NULL]

pred_unique <- copy(obj$pred_unique[chr %in% 1:22])
pred_unique[, reported_flag := as.character(reported_gwas) %in% c("1", "TRUE", "True")]
pred_unique[, high95_novel := insightgwas_prob >= 0.95 & P_meta >= 5e-8]
pred_unique[, high99_novel := insightgwas_prob >= 0.99 & P_meta >= 5e-8]

gene_loc <- copy(obj$gene_loc)
region_loci <- copy(obj$region_loci)

build_gene_track <- function(chr, start, end, center, max_genes = 6) {
  g <- gene_loc[CHR == chr & END >= start & START <= end]
  if (nrow(g) == 0) {
    return(data.table(SYMBOL = "No gene", xstart = start, xend = end, y = 1))
  }
  g[, dist_to_center := pmin(abs(START - center), abs(END - center))]
  g[, gene_width := END - START]
  setorder(g, dist_to_center, -gene_width)
  g <- unique(g, by = "SYMBOL")[1:min(.N, max_genes)]
  g[, y := rep(c(1.05, 1.65), length.out = .N)]
  g[, `:=`(xstart = pmax(START, start), xend = pmin(END, end))]
  g[, .(SYMBOL, xstart, xend, y)]
}

bin_width <- 5e6
density_scaffold <- rbindlist(lapply(seq_len(nrow(karyotype)), function(i) {
  chr_id <- karyotype$Chr[i]
  chr_end <- as.numeric(karyotype$End[i])
  starts <- seq(1, chr_end, by = bin_width)
  data.table(
    Chr = chr_id,
    Start = starts,
    End = pmin(starts + bin_width - 1, chr_end)
  )
}))

density_raw <- pred_unique[, .(
  n_high95_novel = sum(high95_novel, na.rm = TRUE),
  n_high99_novel = sum(high99_novel, na.rm = TRUE),
  max_prob = max(insightgwas_prob, na.rm = TRUE)
), by = .(
  Chr = as.character(chr),
  Start = floor((bpos - 1) / bin_width) * bin_width + 1
)]
density_raw[, End := pmin(Start + bin_width - 1, karyotype$End[match(Chr, karyotype$Chr)])]

density_dt <- merge(density_scaffold, density_raw, by = c("Chr", "Start", "End"), all.x = TRUE, sort = FALSE)
density_dt[is.na(n_high95_novel), n_high95_novel := 0]
density_dt[is.na(n_high99_novel), n_high99_novel := 0]
density_dt[is.na(max_prob), max_prob := 0]
density_dt[, Value := n_high95_novel + 2 * n_high99_novel]
if (max(density_dt$Value, na.rm = TRUE) <= 0) {
  density_dt[, Value := max_prob]
}

known_leads <- unique(
  obj$meta_leads[P_meta < 5e-8, .(
    Type = "Known SCLC lead",
    Shape = "circle",
    Chr = as.character(CHR),
    Start = as.integer(POS),
    End = as.integer(POS),
    color = "6a3d9a",
    score = -log10(pmax(P_meta, 1e-300))
  )],
  by = c("Chr", "Start", "Type")
)
setorder(known_leads, -score)
known_leads <- known_leads[1:min(.N, 4)]

novel_pool <- copy(obj$novel_leads)
novel_pool[, reported_flag := as.character(reported_gwas) %in% c("1", "TRUE", "True")]

reported_leads <- unique(
  novel_pool[
    reported_flag == TRUE,
    .(
      Type = "Reported high-confidence",
      Shape = "box",
      Chr = as.character(chr),
      Start = as.integer(bpos),
      End = as.integer(bpos),
      color = "33a02c",
      score = insightgwas_prob + pmax(-log10(pmax(P_meta, 1e-300)), 0) / 20
    )
  ],
  by = c("Chr", "Start", "Type")
)
setorder(reported_leads, -score)
reported_leads <- reported_leads[1:min(.N, 12)]

novel_leads <- unique(
  novel_pool[
    reported_flag == FALSE,
    .(
      Type = "Novel high-confidence",
      Shape = "triangle",
      Chr = as.character(chr),
      Start = as.integer(bpos),
      End = as.integer(bpos),
      color = "ff7f00",
      score = insightgwas_prob + pmax(-log10(pmax(P_meta, 1e-300)), 0) / 20
    )
  ],
  by = c("Chr", "Start", "Type")
)
setorder(novel_leads, -score)
novel_leads <- novel_leads[1:min(.N, 24)]

marker_dt <- rbindlist(list(known_leads, reported_leads, novel_leads), fill = TRUE)
marker_dt <- marker_dt[Chr %in% karyotype$Chr]
marker_dt <- marker_dt[order(factor(Type, levels = c("Known SCLC lead", "Reported high-confidence", "Novel high-confidence")), score)]
marker_dt <- marker_dt[, .(Type, Shape, Chr, Start, End, color)]
message("Density bins: ", nrow(density_dt), "; markers: ", nrow(marker_dt))

svg_path <- file.path(cache_dir, "Figure_2_ideogram.svg")

message("Rendering SVG ideogram...")
RIdeogram::ideogram(
  karyotype = karyotype,
  overlaid = density_dt[, .(Chr, Start, End, Value)],
  label = marker_dt,
  label_type = "marker",
  colorset1 = c("#5ab4ac", "#ffffbf", "#f1a340"),
  width = 160,
  Lx = 128,
  Ly = 22,
  output = svg_path
)

crop_svg_canvas(svg_path, xmin = 50, ymin = 70, width = 585, height = 575)

atlas_png <- file.path(cache_dir, "Figure_2_atlas_base.png")
rsvg_convert <- Sys.which("rsvg-convert")
if (!nzchar(rsvg_convert) && file.exists("/opt/homebrew/bin/rsvg-convert")) {
  rsvg_convert <- "/opt/homebrew/bin/rsvg-convert"
}
if (!nzchar(rsvg_convert)) {
  stop("rsvg-convert is required to render the ideogram base.")
}
atlas_cmd <- paste(
  shQuote(rsvg_convert), "-f", "png", "-b", "white",
  "-w", 4500, "-h", 4700,
  "-o", shQuote(atlas_png), shQuote(svg_path)
)
atlas_status <- system(atlas_cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
if (atlas_status != 0 || !file.exists(atlas_png)) {
  stop("Failed to render atlas base PNG.")
}

atlas_img <- png::readPNG(atlas_png)
anchor_locus <- region_loci[tag == "a"][1]
zoom_reg <- pred_unique[
  chr == anchor_locus$chr &
    bpos >= anchor_locus$window_start &
    bpos <= anchor_locus$window_end
]
zoom_reg[, point_class := fifelse(
  P_meta < 5e-8, "Known signal",
  fifelse(high99_novel, "Novel high-confidence", "Background")
)]
zoom_reg[, label_gene := clean_gene_label(nearest_gene)]

zoom_labels <- unique(
  zoom_reg[label_gene %in% c("CHRNA5", "CHRNA3", "IREB2", "HYKK"), .(
    bpos, logp_meta, label_gene
  )],
  by = "label_gene"
)
if (nrow(zoom_labels) == 0) {
  zoom_labels <- unique(zoom_reg[order(P_meta)][1:min(.N, 4), .(bpos, logp_meta, label_gene)], by = "label_gene")
}

zoom_genes <- build_gene_track(anchor_locus$chr, anchor_locus$window_start, anchor_locus$window_end, anchor_locus$center)
highlight_left <- anchor_locus$center - 8e4
highlight_right <- anchor_locus$center + 8e4

zoom_signal <- ggplot(zoom_reg, aes(bpos, logp_meta)) +
  annotate("rect", xmin = highlight_left, xmax = highlight_right, ymin = -Inf, ymax = Inf, fill = "#F59E0B", alpha = 0.08) +
  geom_point(aes(color = insightgwas_prob, shape = point_class), size = 1.05, alpha = 0.95, stroke = 0.15) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", linewidth = 0.25, color = "#8B1E3F") +
  geom_vline(xintercept = anchor_locus$center, linewidth = 0.25, color = "#4B5563") +
  geom_text_repel(
    data = zoom_labels,
    aes(label = label_gene),
    family = "sans",
    fontface = "italic",
    size = 2.0,
    box.padding = 0.12,
    point.padding = 0.05,
    segment.size = 0.2,
    min.segment.length = 0,
    max.overlaps = Inf
  ) +
  scale_color_gradientn(colors = c("#E8F1F2", "#7FB3D5", "#2874A6", "#6A040F"), limits = c(0, 1)) +
  scale_shape_manual(values = c("Background" = 16, "Known signal" = 18, "Novel high-confidence" = 17)) +
  scale_x_continuous(labels = scales::label_number(scale = 1e-6, suffix = " Mb"), expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = NULL, y = expression(-log[10](italic(P)[meta]))) +
  theme_pub(7.1) +
  theme(
    text = element_text(family = "sans"),
    legend.position = "none",
    plot.margin = margin(4, 4, 1, 4),
    axis.title.x = element_blank(),
    panel.grid.major.x = element_blank()
  )

zoom_gene_panel <- ggplot(zoom_genes) +
  annotate("rect", xmin = highlight_left, xmax = highlight_right, ymin = -Inf, ymax = Inf, fill = "#F59E0B", alpha = 0.08) +
  geom_rect(aes(xmin = xstart, xmax = xend, ymin = y - 0.1, ymax = y + 0.1), fill = "#4A4E69", color = NA) +
  geom_text(aes(x = (xstart + xend) / 2, y = y + 0.18, label = SYMBOL), family = "sans", fontface = "italic", size = 2.05, color = "#111111") +
  geom_vline(xintercept = anchor_locus$center, linewidth = 0.25, color = "#4B5563") +
  scale_x_continuous(labels = scales::label_number(scale = 1e-6, suffix = " Mb"), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(0.75, 1.95), expand = c(0, 0)) +
  labs(x = paste0("chr", anchor_locus$chr, " position"), y = NULL) +
  theme_pub(6.9) +
  theme(
    text = element_text(family = "sans"),
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(1, 4, 4, 4)
  )

zoom_panel <- zoom_signal / zoom_gene_panel + plot_layout(heights = c(3.2, 1.1))

message("Exporting PDF/TIFF...")
plot_figure2 <- cowplot::ggdraw() +
  cowplot::draw_grob(rasterGrob(atlas_img, interpolate = TRUE), x = 0, y = 0, width = 1, height = 1) +
  cowplot::draw_grob(
    circleGrob(gp = gpar(fill = scales::alpha("#FFF3D6", 0.55), col = "#D97706", lwd = 2.2)),
    x = 0.615, y = 0.115, width = 0.11, height = 0.11
  ) +
  cowplot::draw_line(x = c(0.67, 0.63), y = c(0.20, 0.59), color = "#9A3412", size = 0.45) +
  cowplot::draw_line(x = c(0.62, 0.50), y = c(0.11, 0.56), color = "#9A3412", size = 0.45) +
  cowplot::draw_grob(
    roundrectGrob(r = unit(0.02, "snpc"), gp = gpar(fill = "white", col = "#374151", lwd = 1.2)),
    x = 0.47, y = 0.53, width = 0.45, height = 0.30
  ) +
  cowplot::draw_plot(zoom_panel, x = 0.485, y = 0.545, width = 0.42, height = 0.265)

export_gg(plot_figure2, "Figure_2", width = 10.8, height = 9.4)
message("Figure 2 complete.")
