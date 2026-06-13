#!/usr/bin/env Rscript
# Figure 1 — Variant DIFF ranking with multi-annotation sidebar
#
# Main: top-30 rsid, horizontal ranked bar of max|quantile_score_diff|
# Sidebars (right):
#   - gene_symbol (text)
#   - biosample_type (categorical tile)
#   - top_diff_output (categorical tile)
#   - scorer_class (categorical tile)
#   - n_sig99_diff (barplot)
#
# Output: figures_final/fig1_variant_diff_ranking.pdf
# Grammar: R ComplexHeatmap (Heatmap + rowAnnotation)

suppressPackageStartupMessages({
  need <- c("ComplexHeatmap", "circlize", "grid", "data.table", "RColorBrewer")
  for (pkg in need) {
    if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
})
set.seed(42)

FU   <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
RANK <- file.path(FU, "results/alphagenome_official/ranking_by_max_quantile.tsv")
META <- file.path(FU, "results/integration/FINAL_master_gene_SNP_core.tsv")
OUT  <- file.path(FU, "figures_final/fig1_variant_diff_ranking.pdf")

# ---------- data ----------
r <- fread(RANK)
m <- fread(META)[, .(rsid, gene_symbol, gene_pip, gwas_z)]
m <- unique(m, by = "rsid")
r <- merge(r, m, by = "rsid", all.x = TRUE)
r[is.na(gene_symbol), gene_symbol := "—"]

# rs12591983 has no gene in master; patch with ALDH1A2
r[rsid == "rs12591983", gene_symbol := "ALDH1A2"]

# ---------- derive short scorer class from top_diff_scorer string ----------
r[, scorer_class := fifelse(
  grepl("GeneMaskLFC", top_diff_scorer), "GeneMask LFC",
  fifelse(grepl("GeneMaskSplicing", top_diff_scorer), "GeneMask splice",
  fifelse(grepl("SpliceJunction", top_diff_scorer), "Splice junction",
  fifelse(grepl("Polyadenylation", top_diff_scorer), "Polyadenylation",
  fifelse(grepl("ContactMap", top_diff_scorer), "Contact map",
  fifelse(grepl("CenterMask", top_diff_scorer), "CenterMask", "Other"))))))
]

# Extract biosample_type from per-variant scoring file (first row of top biosample)
# Fallback: infer from biosample name
infer_bio_type <- function(bio) {
  if (is.na(bio)) return("unknown")
  tissue_kw  <- c("tissue","lung","liver","kidney","brain","heart","muscle","lobe","mucosa","aorta","fat","pad","cortex")
  cline_kw   <- c("HUES","H1-","MG63","WTC11","Jurkat","GM","K562","HepG2","A549","NCI-","BLaER","HeLa","IMR","MCF","HEK","SK-N")
  primary_kw <- c("T-cell","NK","natural killer","CD4","CD8","neutroph","monocyte","macroph","fibroblast","melanocyte","endothel","neuronal","motor","myoblast","stem cell","hair")
  bio_l <- tolower(bio)
  if (any(grepl(paste(tolower(tissue_kw),  collapse="|"), bio_l))) return("tissue")
  if (any(grepl(paste(cline_kw,  collapse="|"), bio,   ignore.case=FALSE))) return("cell line")
  if (any(grepl(paste(tolower(primary_kw), collapse="|"), bio_l))) return("primary cell")
  "unknown"
}
r[, biosample_type_s := sapply(top_diff_biosample, infer_bio_type)]

# keep top 30
r <- r[order(-max_abs_quantile_diff)][1:30]
r[, rsid_gene_label := paste0(rsid, "  ", gene_symbol)]

# ---------- palettes ----------
col_bio <- c(
  "tissue"       = "#4C9F70",
  "cell line"    = "#6A5ACD",
  "primary cell" = "#E76F51",
  "unknown"      = "#B0B0B0"
)
col_output <- c(
  "RNA_SEQ"          = "#B2182B",
  "ATAC"             = "#2166AC",
  "DNASE"            = "#5AAE61",
  "CAGE"             = "#F4A261",
  "CHIP_TF"          = "#9B59B6",
  "CHIP_HISTONE"     = "#E76F51",
  "SPLICE_SITES"     = "#00897B",
  "SPLICE_SITE_USAGE"= "#00796B",
  "SPLICE_JUNCTIONS" = "#80CBC4",
  "POLYADENYLATION"  = "#8D6E63",
  "CONTACT_MAPS"     = "#616161",
  "PROCAP"           = "#546E7A"
)
col_scorer_class <- c(
  "CenterMask"       = "#C0392B",
  "GeneMask LFC"     = "#2874A6",
  "GeneMask splice"  = "#148F77",
  "Splice junction"  = "#1ABC9C",
  "Polyadenylation"  = "#B9770E",
  "Contact map"      = "#616161",
  "Other"            = "#808080"
)

# Main bar values: |raw effect| clipped to 5 for display (outliers labeled)
r[, bar_val := pmin(abs(max_abs_raw_diff), 5)]
# Sort by bar_val DESC (aligns visual order with bar length)
r <- r[order(-bar_val, -max_abs_quantile_diff)]

# ---------- annotations ----------
ha_left <- rowAnnotation(
  `Top scorer class` = r$scorer_class,
  `Top output`       = r$top_diff_output,
  `Top biosample`    = r$biosample_type_s,
  col = list(
    `Top scorer class` = col_scorer_class,
    `Top output`       = col_output,
    `Top biosample`    = col_bio
  ),
  annotation_name_gp = gpar(fontsize = 8.5, fontface = "plain"),
  annotation_name_side = "top",
  annotation_name_rot = 45,
  simple_anno_size = unit(4, "mm"),
  gap = unit(1, "mm"),
  annotation_legend_param = list(
    `Top scorer class` = list(nrow = 2, title_gp = gpar(fontsize=9, fontface="bold"),
                              labels_gp = gpar(fontsize=8.5)),
    `Top output`       = list(nrow = 3, title_gp = gpar(fontsize=9, fontface="bold"),
                              labels_gp = gpar(fontsize=8.5)),
    `Top biosample`    = list(nrow = 1, title_gp = gpar(fontsize=9, fontface="bold"),
                              labels_gp = gpar(fontsize=8.5))
  )
)

# Right: n_sig99 barplot (widespread-effect proxy)
ha_right <- rowAnnotation(
  `N tracks q≥0.99` = anno_barplot(
    r$n_sig99_diff,
    gp = gpar(fill = "#C46E2F", col = NA),
    bar_width = 0.78,
    axis_param = list(gp = gpar(fontsize = 8.5)),
    width = unit(3.2, "cm")
  ),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  annotation_name_side = "top",
  annotation_name_rot = 0
)

# Bar color by scorer class
bar_col <- col_scorer_class[r$scorer_class]

# Combine all row-level annotations into a single rowAnnotation
# Recompute bar colors after resort
bar_col <- col_scorer_class[r$scorer_class]

ha_right <- rowAnnotation(
  `|raw effect|`  = anno_barplot(
    r$bar_val,
    gp = gpar(fill = bar_col, col = NA),
    bar_width = 0.82,
    axis_param = list(gp = gpar(fontsize = 8.5), side = "top"),
    width = unit(6.5, "cm"),
    extend = 0.03
  ),
  `Top scorer`  = r$scorer_class,
  `Top output`  = r$top_diff_output,
  `Biosample`   = r$biosample_type_s,
  `N tracks q>=0.99` = anno_barplot(
    r$n_sig99_diff,
    gp = gpar(fill = "#4B6A94", col = NA),
    bar_width = 0.78,
    axis_param = list(gp = gpar(fontsize = 8.5), side = "top"),
    width = unit(2.8, "cm")
  ),
  col = list(
    `Top scorer` = col_scorer_class,
    `Top output` = col_output,
    `Biosample`  = col_bio
  ),
  annotation_name_gp   = gpar(fontsize = 9),
  annotation_name_side = "top",
  annotation_name_rot  = 90,
  simple_anno_size     = unit(5, "mm"),
  gap                  = unit(1.8, "mm"),
  annotation_legend_param = list(
    `Top scorer` = list(nrow = 2, title_gp = gpar(fontsize=9, fontface="bold"),
                        labels_gp = gpar(fontsize=8.5)),
    `Top output` = list(nrow = 3, title_gp = gpar(fontsize=9, fontface="bold"),
                        labels_gp = gpar(fontsize=8.5)),
    `Biosample`  = list(nrow = 1, title_gp = gpar(fontsize=9, fontface="bold"),
                        labels_gp = gpar(fontsize=8.5))
  )
)

# Spine Heatmap: empty matrix 0-width, rownames = rsid+gene
mat_spine <- matrix(NA_real_, nrow = nrow(r), ncol = 1)
rownames(mat_spine) <- r$rsid_gene_label

ht <- Heatmap(
  mat_spine,
  name = "_",
  show_heatmap_legend = FALSE,
  show_column_names   = FALSE,
  show_row_names      = TRUE,
  row_names_gp        = gpar(fontsize = 9),
  row_names_side      = "left",
  row_names_max_width = unit(4.5, "cm"),
  cluster_rows        = FALSE,
  cluster_columns     = FALSE,
  width               = unit(0, "mm"),
  height              = unit(nrow(r) * 6.5, "mm"),
  row_labels          = r$rsid_gene_label,
  right_annotation    = ha_right
)

cat(sprintf("Saving: %s\n", OUT))
pdf(OUT, width = 11.5, height = 9.8, useDingbats = FALSE)
draw(ht,
     heatmap_legend_side = "right",
     annotation_legend_side = "right",
     legend_gap = unit(6, "mm"),
     padding = unit(c(4, 4, 14, 4), "mm"))
dev.off()
cat("Done.\n")
