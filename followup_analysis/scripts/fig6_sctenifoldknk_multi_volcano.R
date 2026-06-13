#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(RColorBrewer)
  library(grid); library(scales); library(ggrepel)
})

FU   <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
FULL <- read.delim(file.path(FU, "results/sctenifoldknk/knk_combined_diffRegulation.tsv"),
                   stringsAsFactors = FALSE)
FIG_DIR <- file.path(FU, "figures_final"); dir.create(FIG_DIR, showWarnings = FALSE)

KO_ORDER <- c("CCHCR1","CHRNA5","FLOT1","HLA-C","IREB2","PSMA4","TMA16","VARS2")

df <- FULL
df$group <- factor(df$ko_gene, levels = KO_ORDER)

df$direction <- ifelse(df$p.adj < 0.10 & df$Z > 0, "up",
                ifelse(df$p.adj < 0.10 & df$Z < 0, "down", "NS"))
df$direction <- factor(df$direction, levels = c("up","down","NS"))

df$label <- ifelse(df$p.adj < 0.10, df$gene, NA_character_)

df_bg <- df %>% group_by(group) %>%
  summarize(max_Z = max(Z), min_Z = min(Z), .groups = "drop")

KO_COL <- c("CCHCR1"="#D95F02","CHRNA5"="#1B9E77","FLOT1"="#7570B3",
            "HLA-C"="#E6AB02","IREB2"="#A6761D","PSMA4"="#E7298A",
            "TMA16"="#66A61E","VARS2"="#E41A1C")

PT_COL <- c("up"="#C8262D","down"="#1F5C99","NS"="#B8B8B8")

y_max <- ceiling(max(df$Z) * 1.05 * 10) / 10
y_min <- floor(min(df$Z) * 1.10 * 10) / 10

p <- ggplot() +
  geom_col(data = df_bg, aes(group, max_Z),
           fill = "grey88", width = 0.80, alpha = 0.55) +
  geom_col(data = df_bg, aes(group, min_Z),
           fill = "grey88", width = 0.80, alpha = 0.55) +

  geom_jitter(data = subset(df, direction == "NS"),
              aes(group, Z), color = PT_COL["NS"],
              size = 1.1, width = 0.34, alpha = 0.45,
              shape = 16, show.legend = TRUE) +
  geom_jitter(data = subset(df, direction != "NS"),
              aes(group, Z, color = direction),
              size = 2.3, width = 0.34, alpha = 0.92,
              shape = 16, show.legend = TRUE) +

  geom_col(data = df_bg, aes(group, y = 0.32, fill = group),
           width = 0.80, show.legend = FALSE) +
  geom_col(data = df_bg, aes(group, y = -0.32, fill = group),
           width = 0.80, show.legend = FALSE) +
  geom_text(data = df_bg,
            aes(group, 0, label = paste0(group, " KO")),
            size = 3.2, fontface = "bold", color = "white",
            family = "Helvetica") +

  geom_text_repel(data = subset(df, !is.na(label)),
                  aes(group, Z, label = label),
                  size = 3.1, fontface = "italic", family = "Helvetica",
                  box.padding = 0.55, point.padding = 0.3,
                  min.segment.length = 0, segment.color = "grey25",
                  segment.size = 0.35, force = 2.2, force_pull = 0.6,
                  max.overlaps = Inf, seed = 42,
                  direction = "both") +

  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.25, linetype = 2) +

  scale_color_manual(values = PT_COL, name = NULL,
                     labels = c("up (Z>0, p_adj<0.10)",
                                "down (Z<0, p_adj<0.10)",
                                "NS")) +
  scale_fill_manual(values = KO_COL, guide = "none") +
  scale_y_continuous(limits = c(y_min, y_max), expand = c(0, 0),
                     breaks = pretty(c(y_min, y_max), 6)) +

  labs(x = NULL, y = "Perturbation Z-score") +
  theme_classic(base_family = "Helvetica", base_size = 11) +
  theme(
    axis.line.x     = element_blank(),
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    axis.line.y     = element_line(linewidth = 0.6, color = "grey20"),
    axis.ticks.y    = element_line(linewidth = 0.5, color = "grey20"),
    axis.text.y     = element_text(size = 10, color = "grey15"),
    axis.title.y    = element_text(size = 12, face = "bold", color = "grey10",
                                   margin = margin(r = 8)),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.0), color = NA),
    legend.text     = element_text(size = 9),
    legend.key.size = unit(4, "mm"),
    legend.margin   = margin(4, 0, 0, 0),
    plot.margin     = margin(10, 22, 8, 12)
  ) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))

out_pdf <- file.path(FIG_DIR, "Figure_scTenifoldKnk_PerturbationLandscape.pdf")
cairo_pdf(out_pdf, width = 12.0, height = 7.8, onefile = TRUE)
bg_cols <- RColorBrewer::brewer.pal(11, "BrBG")
bg_ramp <- colorRampPalette(bg_cols)(60)
grid.newpage()
grid.raster(alpha(bg_ramp, 0.14),
            width = unit(1, "npc"), height = unit(1, "npc"),
            interpolate = TRUE)
print(p, newpage = FALSE)
dev.off()

cat("Skeleton saved.\n")
