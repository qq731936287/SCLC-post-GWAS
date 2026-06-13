#!/usr/bin/env Rscript
# Figure 2 — top-30 variant × 11 scorer evidence matrix
#
# Values: max |quantile_score| per (rsid, scorer)
# Row clustering; column ordered by scorer family (DIFF then ACTIVE)
# Row annotations: gene_symbol (text), top biosample type, n_sig99_total
# Column annotations: scorer family (DIFF/ACTIVE), bandwidth (CenterMask width or GeneMask-wide)
#
# Output: figures_final/fig2_variant_scorer_matrix.pdf

suppressPackageStartupMessages({
  need <- c("ComplexHeatmap", "circlize", "grid", "data.table", "RColorBrewer")
  for (pkg in need) {
    if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
})
set.seed(42)

FU   <- "/Volumes/Lenovo K122/SCLC/followup_analysis"
TIDY <- file.path(FU, "results/alphagenome_official/all_variant_scores_tidy.tsv")
RANK <- file.path(FU, "results/alphagenome_official/ranking_by_max_quantile.tsv")
META <- file.path(FU, "results/integration/FINAL_master_gene_SNP_core.tsv")
OUT  <- file.path(FU, "figures_final/fig2_variant_scorer_matrix.pdf")

# ---------- load & prep ----------
cat("loading tidy (this takes ~30s)...\n")
d <- fread(TIDY, sep = "\t")
r <- fread(RANK)
m <- fread(META)[, .(rsid, gene_symbol)]
m <- unique(m, by = "rsid")
r <- merge(r, m, by = "rsid", all.x = TRUE)
r[rsid == "rs12591983", gene_symbol := "ALDH1A2"]
r[is.na(gene_symbol), gene_symbol := "—"]
r <- r[order(-max_abs_quantile_diff)][1:30]
top_rsids <- r$rsid

# Parse scorer class + output from variant_scorer string
d[, scorer_class := fcase(
  grepl("GeneMaskLFC", variant_scorer),       "GeneMask LFC",
  grepl("GeneMaskActive", variant_scorer),    "GeneMask Active",
  grepl("GeneMaskSplicing", variant_scorer),  "GeneMask Splice",
  grepl("SpliceJunction", variant_scorer),    "Splice junction",
  grepl("Polyadenylation", variant_scorer),   "PolyA",
  grepl("ContactMap", variant_scorer),        "Contact map",
  grepl("CenterMask", variant_scorer) & grepl("DIFF_", variant_scorer),   "CenterMask DIFF",
  grepl("CenterMask", variant_scorer) & grepl("ACTIVE_", variant_scorer), "CenterMask Active",
  default = "Other")]

# DIFF vs ACTIVE family
d[, family := fifelse(grepl("Active", scorer_class), "ACTIVE", "DIFF")]

# Output type from variant_scorer (some scorers lack requested_output param)
d[, out_type := sub(".*requested_output=([^, )]+).*", "\\1", variant_scorer)]
# Fallback for scorers without requested_output
d[out_type == "ContactMapScorer()",     out_type := "CONTACT_MAPS"]
d[out_type == "PolyadenylationScorer()", out_type := "POLYADENYLATION"]
d[out_type == "SpliceJunctionScorer()",  out_type := "SPLICE_JUNCTIONS"]

# Compact scorer label: short class name
d[, scorer_short := fcase(
  scorer_class == "GeneMask LFC",      "Gene LFC",
  scorer_class == "GeneMask Splice",   "Gene splice",
  scorer_class == "Splice junction",   "Splice junct.",
  scorer_class == "PolyA",             "PolyA",
  scorer_class == "Contact map",       "Contact map",
  scorer_class == "CenterMask DIFF",   "Center DIFF",
  scorer_class == "CenterMask Active", "Center Act.",
  scorer_class == "GeneMask Active",   "Gene Active",
  default = "Other")]
d[, scorer_label := paste0(scorer_short, " | ", out_type)]

# Filter to top 30 rsids + DIFF family only (ACTIVE saturates at 0.99999 for all; no info)
dsub <- d[rsid %in% top_rsids & family == "DIFF"]

# Aggregate: max |quantile_score| per (rsid, scorer_label)
dsub[, abs_q := abs(quantile_score)]
agg <- dsub[, .(v = max(abs_q, na.rm = TRUE)), by = .(rsid, scorer_label, family)]

# Pivot
mat_long <- dcast(agg, rsid ~ scorer_label, value.var = "v", fill = 0)
mat <- as.matrix(mat_long[, -1, with = FALSE])
rownames(mat) <- mat_long$rsid

# Order rows by ranking order, cols by family then name
rsid_order <- top_rsids
mat <- mat[rsid_order, , drop = FALSE]

# Column order: DIFF first, then ACTIVE; within each family group by output_type
col_fam <- agg[, .(scorer_label, family, out_type = sub("^[^|]+\\| ", "", scorer_label))]
col_fam <- unique(col_fam, by = "scorer_label")
col_fam <- col_fam[order(family, out_type, scorer_label)]
col_fam <- col_fam[scorer_label %in% colnames(mat)]
mat <- mat[, col_fam$scorer_label, drop = FALSE]

# Replace rsid with rsid+gene for row labels
rsid2label <- setNames(paste0(r$rsid, "  ", r$gene_symbol), r$rsid)
rownames(mat) <- rsid2label[rownames(mat)]

# ---------- annotations ----------
# Row: gene biosample type (inferred), n_sig99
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

col_bio <- c(
  "tissue" = "#4C9F70", "cell line" = "#6A5ACD",
  "primary cell" = "#E76F51", "unknown" = "#B0B0B0"
)
col_family <- c("DIFF" = "#C0392B", "ACTIVE" = "#F4A261")

# Right row annotation
ha_right <- rowAnnotation(
  `Top biosample` = r$biosample_type_s,
  `N tracks q>=0.99` = anno_barplot(
    r$n_sig99_diff,
    gp = gpar(fill = "#4B6A94", col = NA),
    bar_width = 0.78,
    axis_param = list(gp = gpar(fontsize = 8)),
    width = unit(2.4, "cm")
  ),
  col = list(`Top biosample` = col_bio),
  annotation_name_gp = gpar(fontsize = 9),
  annotation_name_side = "top",
  annotation_name_rot = 90,
  simple_anno_size = unit(5, "mm"),
  gap = unit(1.8, "mm"),
  annotation_legend_param = list(
    `Top biosample` = list(nrow = 1, title_gp = gpar(fontsize=9, fontface="bold"),
                           labels_gp = gpar(fontsize=8.5))
  )
)

# Top column annotation: output type family grouping (for color strip)
col_output <- c(
  "RNA_SEQ"="#B2182B","ATAC"="#2166AC","DNASE"="#5AAE61","CAGE"="#F4A261",
  "CHIP_TF"="#9B59B6","CHIP_HISTONE"="#E76F51",
  "SPLICE_SITES"="#00897B","SPLICE_SITE_USAGE"="#00796B","SPLICE_JUNCTIONS"="#80CBC4",
  "POLYADENYLATION"="#8D6E63","CONTACT_MAPS"="#616161","PROCAP"="#546E7A"
)

ha_top <- HeatmapAnnotation(
  `Output` = col_fam$out_type,
  col = list(Output = col_output),
  annotation_name_gp = gpar(fontsize = 9),
  annotation_name_side = "left",
  simple_anno_size = unit(4.5, "mm"),
  gap = unit(1, "mm"),
  annotation_legend_param = list(
    Output = list(nrow = 3, title_gp = gpar(fontsize=9, fontface="bold"),
                  labels_gp = gpar(fontsize=8.5))
  )
)

# Color: values in [0, 1]; most saturate near 1. Use non-linear mapping (sqrt) for contrast
col_fun <- colorRamp2(c(0, 0.5, 0.8, 0.95, 1.0),
                      c("#FFFFFF", "#FEE090", "#FDAE61", "#D73027", "#800026"))

# ---------- heatmap ----------
ht <- Heatmap(
  mat,
  name = "max |q|",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9),
  row_names_max_width = unit(5.5, "cm"),
  show_column_names = TRUE,
  column_names_side = "bottom",
  column_names_gp = gpar(fontsize = 8.5),
  column_names_rot = 45,
  width = unit(ncol(mat) * 10, "mm"),
  height = unit(nrow(mat) * 6, "mm"),
  top_annotation = ha_top,
  right_annotation = ha_right,
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.4),
  heatmap_legend_param = list(
    title = "max |q|",
    title_gp = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 8.5),
    at = c(0, 0.5, 0.8, 0.95, 1.0),
    legend_height = unit(3.5, "cm")
  )
)

cat(sprintf("Saving: %s\n", OUT))
pdf(OUT, width = 14.5, height = 10.5, useDingbats = FALSE)
draw(ht,
     heatmap_legend_side = "right",
     annotation_legend_side = "right",
     legend_gap = unit(6, "mm"),
     padding = unit(c(12, 50, 12, 12), "mm"))  # bottom, left, top, right
dev.off()
cat("Done.\n")
