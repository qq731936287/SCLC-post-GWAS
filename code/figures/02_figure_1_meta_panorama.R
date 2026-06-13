source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

obj <- readRDS(file.path(cache_dir, "master_data.rds"))

meta_bg <- copy(obj$meta_bg)
meta_dense <- copy(obj$meta_dense)
chr_info <- copy(obj$chr_info)
meta_leads <- copy(obj$meta_leads)

chr_palette <- setNames(rep(c("#2F4858", "#8FA8BF"), length.out = nrow(chr_info)), chr_info$CHR)

lead_labels <- copy(meta_leads[1:min(.N, 16)])
lead_labels[, label_y := pmin(logp + 0.8, max(meta_bg$logp, na.rm = TRUE) + 1.5)]

top_panel <- ggplot(meta_bg, aes(cum_pos, logp, color = factor(CHR))) +
  geom_point(shape = 16, size = 0.22, alpha = 0.72, stroke = 0) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", linewidth = 0.35, color = "#9F2B2B") +
  geom_hline(yintercept = -log10(1e-5), linetype = "dotted", linewidth = 0.35, color = "#5C677D") +
  geom_text_repel(
    data = lead_labels,
    aes(label = nearest_gene_clean),
    size = 2.4,
    family = "Arial",
    fontface = "italic",
    color = "#111111",
    box.padding = 0.18,
    point.padding = 0.06,
    min.segment.length = 0,
    segment.color = "#4B5563",
    segment.size = 0.22,
    max.overlaps = Inf,
    force = 4
  ) +
  scale_color_manual(values = chr_palette, guide = "none") +
  scale_x_continuous(
    breaks = chr_info$chr_mid,
    labels = chr_info$CHR,
    expand = expansion(mult = c(0.001, 0.001))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = expression(-log[10](italic(P)[meta]))) +
  coord_cartesian(clip = "off", ylim = c(0, max(lead_labels$label_y, na.rm = TRUE) + 0.6)) +
  theme_pub(8.6) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(6, 4, 1, 4)
  )

density_scale <- max(meta_dense$n_variants, na.rm = TRUE)
meta_dense[, density_norm := n_variants / density_scale]
meta_dense[, sig_score := pmin(n_suggestive, 20)]

bottom_panel <- ggplot(meta_dense, aes(x = x_mid)) +
  geom_col(aes(y = density_norm), width = 4.4e6, fill = "#D9E2EC", color = NA) +
  geom_point(aes(y = 0.06 + sig_score / 24, fill = pmin(max_logp, 12), size = pmin(n_gws + 1, 8)), shape = 21, color = "#1F2933", stroke = 0.18) +
  geom_text(
    data = chr_info,
    aes(x = chr_mid, y = -0.08, label = CHR),
    inherit.aes = FALSE,
    size = 2.4,
    family = "Arial",
    color = "#111111"
  ) +
  scale_fill_gradientn(
    colours = c("#D8E2DC", "#84A98C", "#52796F", "#2F3E46"),
    limits = c(0, 12),
    guide = guide_colorbar(title = expression(max(-log[10](italic(P)))), barheight = unit(18, "mm"))
  ) +
  scale_size_continuous(range = c(0.9, 2.8), guide = guide_legend(title = "GWS/bin")) +
  scale_x_continuous(expand = expansion(mult = c(0.001, 0.001))) +
  scale_y_continuous(limits = c(-0.11, 1.02), expand = c(0, 0)) +
  labs(x = "Chromosome", y = "Density") +
  theme_pub(8.2) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_text(size = 7.8),
    legend.position = "right",
    plot.margin = margin(1, 4, 4, 4)
  )

plot_figure1 <- top_panel / bottom_panel + plot_layout(heights = c(4.7, 1.15), guides = "collect")

export_gg(plot_figure1, "Figure_1", width = 13.4, height = 6.8)
