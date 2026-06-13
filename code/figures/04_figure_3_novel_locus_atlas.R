source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

message("Building Figure 3 prioritized locus evidence atlas...")
obj <- readRDS(file.path(cache_dir, "master_data.rds"))

novel_dt <- copy(obj$novel_leads)
candidate_tbl <- copy(obj$candidate_tbl)

support_cols <- c("StdMAGMA_sig", "eMAGMA_sig", "MAGMA_IG_sig", "eMAGMA_IG_sig", "top_pathway")
func_cols <- c("lung_eQTL", "mQTL", "OCRs_lung", "footprints", "encode", "tfbsConsSites")
func_col_labels <- c(
  lung_eQTL = "Lung eQTL",
  mQTL = "mQTL",
  OCRs_lung = "OCR lung",
  footprints = "Footprint",
  encode = "ENCODE",
  tfbsConsSites = "TFBS"
)

candidate_support <- unique(candidate_tbl[, c("SYMBOL", support_cols), with = FALSE])
setnames(candidate_support, "SYMBOL", "label_gene")

locus_dt <- merge(novel_dt, candidate_support, by = "label_gene", all.x = TRUE)
for (col in support_cols) {
  locus_dt[is.na(get(col)), (col) := FALSE]
}

locus_dt <- locus_dt[!is.na(label_gene) & label_gene != "" & label_gene != "Unannotated"]
locus_dt[, reported_flag := as.character(reported_gwas) %in% c("1", "TRUE", "True")]
locus_dt[, meta_logp := -log10(pmax(P_meta, 1e-300))]
locus_dt[, support_count := rowSums(.SD), .SDcols = support_cols]
locus_dt[, func_score := rowSums(.SD > 0, na.rm = TRUE), .SDcols = func_cols]
locus_dt[, clump_support := log10(S0.001 + 1)]
locus_dt[, clump_log := log10(clump_total + 1)]
locus_dt[, lead_label := clean_gene_label(label_gene)]
locus_dt[, locus_mb := sprintf("chr%s:%.2f", chr, bpos / 1e6)]
locus_dt[, rsid_short := RSID]
locus_dt <- unique(locus_dt, by = c("label_gene", "chr"))

select_top_unique <- function(dt, n) {
  if (nrow(dt) == 0) {
    return(copy(dt[0]))
  }
  out <- unique(copy(dt), by = "label_gene")
  out <- head(out, n)
  if (nrow(out) > n) {
    stop(sprintf("Figure 3 selection failed: requested <= %d rows but got %d.", n, nrow(out)))
  }
  copy(out)
}

n_supported <- 6L
n_function <- 6L
n_priority <- 6L

supported_dt <- select_top_unique(
  locus_dt[support_count > 0][order(-support_count, -insightgwas_prob, P_meta)],
  n_supported
)
supported_dt[, row_group := "Convergent loci"]

remaining_dt <- locus_dt[!label_gene %in% supported_dt$label_gene]

function_rich_dt <- select_top_unique(
  remaining_dt[order(-func_score, -insightgwas_prob, P_meta)],
  n_function
)
function_rich_dt[, row_group := "Function-rich loci"]

remaining_dt <- remaining_dt[!label_gene %in% function_rich_dt$label_gene]

priority_dt <- select_top_unique(
  remaining_dt[order(-insightgwas_prob, -clump_total, P_meta)],
  n_priority
)
priority_dt[, row_group := "Prediction-priority loci"]

locus_dt <- rbindlist(list(supported_dt, function_rich_dt, priority_dt), fill = TRUE)
locus_dt <- unique(locus_dt, by = "label_gene")
if (nrow(locus_dt) > (n_supported + n_function + n_priority)) {
  stop(sprintf("Figure 3 assembled %d rows, exceeding the intended cap.", nrow(locus_dt)))
}
locus_dt[, row_group := factor(row_group, levels = c("Convergent loci", "Function-rich loci", "Prediction-priority loci"))]
setorder(locus_dt, row_group, -support_count, -func_score, -insightgwas_prob, P_meta)
locus_dt[, display_label := lead_label]
locus_dt[grepl("^ENS", display_label) | grepl("^LOC", display_label) | nchar(display_label) > 16, display_label := rsid_short]
locus_dt[nchar(display_label) > 18, display_label := paste0(substr(display_label, 1, 16), "...")]
locus_dt[, display_id := sprintf("L%02d", seq_len(.N))]
locus_dt[, pos_label := sprintf("%.2f Mb", bpos / 1e6)]
locus_dt[, prob_label := sprintf("%.5f", insightgwas_prob)]
locus_dt[, p_label := formatC(P_meta, format = "e", digits = 2)]
locus_dt[, clump_label := prettyNum(clump_total, big.mark = ",", scientific = FALSE)]
locus_dt[, downstream_label := as.character(support_count)]

func_presence <- vapply(func_cols, function(col) sum(locus_dt[[col]] > 0, na.rm = TRUE), numeric(1))
keep_func_cols <- names(func_presence[func_presence >= 2])
if (length(keep_func_cols) == 0) {
  keep_func_cols <- names(sort(func_presence, decreasing = TRUE))[seq_len(min(2, length(func_presence)))]
}
func_cols <- keep_func_cols

fwrite(
  locus_dt[, .(
    display_id, row_group, lead_label, display_label, RSID, chr, bpos,
    insightgwas_prob, P_meta, clump_total, support_count
  )],
  file.path(fig_dir, "Figure_3_locus_key.tsv"),
  sep = "\t"
)

scale_feature <- function(x, lower_q = 0.05, upper_q = 0.95) {
  x <- as.numeric(x)
  if (all(is.na(x))) {
    return(rep(NA_real_, length(x)))
  }
  ux <- sort(unique(x[is.finite(x)]))
  if (length(ux) <= 2) {
    return(as.numeric(x > 0))
  }
  bounds <- quantile(x[is.finite(x)], probs = c(lower_q, upper_q), na.rm = TRUE, names = FALSE)
  if (!is.finite(bounds[1]) || !is.finite(bounds[2]) || bounds[2] <= bounds[1]) {
    return(scales::rescale(x, to = c(0, 1)))
  }
  scales::squish((x - bounds[1]) / (bounds[2] - bounds[1]), range = c(0, 1))
}

assoc_vis <- data.table(
  Meta_P = scale_feature(locus_dt$meta_logp),
  Clump = scale_feature(locus_dt$clump_log),
  Clump_support = scale_feature(locus_dt$clump_support)
)

pred_vis <- data.table(
  IG_Prob = scales::squish((locus_dt$insightgwas_prob - 0.99) / 0.01, range = c(0, 1))^0.85,
  Reported = as.numeric(locus_dt$reported_flag)
)

func_vis <- as.data.table(lapply(func_cols, function(col) scale_feature(locus_dt[[col]])))
setnames(func_vis, func_cols)

conv_vis <- data.table(
  Std_MAGMA = as.numeric(locus_dt$StdMAGMA_sig),
  eMAGMA = as.numeric(locus_dt$eMAGMA_sig),
  MAGMA_IG = as.numeric(locus_dt$MAGMA_IG_sig),
  eMAGMA_IG = as.numeric(locus_dt$eMAGMA_IG_sig),
  Pathway = as.numeric(locus_dt$top_pathway)
)

assoc_mat <- as.matrix(assoc_vis)
pred_mat <- as.matrix(pred_vis)
func_mat <- as.matrix(func_vis)
conv_mat <- as.matrix(conv_vis)
stats_mat <- matrix(0, nrow = nrow(locus_dt), ncol = 4)
colnames(stats_mat) <- c("IG prob", "Meta P", "Clump N", "Downstream hits")

row_ids <- paste0("row_", seq_len(nrow(locus_dt)))
rownames(assoc_mat) <- row_ids
rownames(pred_mat) <- row_ids
rownames(func_mat) <- row_ids
rownames(conv_mat) <- row_ids
rownames(stats_mat) <- row_ids

row_labels <- locus_dt$display_label
row_split <- locus_dt$row_group

cool_fun <- circlize::colorRamp2(c(0, 0.45, 1), c("#F2F6FA", "#8FA8BF", "#2F4858"))
cool_fun_mid <- circlize::colorRamp2(c(0, 0.45, 1), c("#F4F7FA", "#A9BFD1", "#5C677D"))
warm_fun <- circlize::colorRamp2(c(0, 0.45, 1), c("#FBF1EE", "#D9A8A0", "#9F2B2B"))

group_accents <- c(
  Association = "#2F4858",
  Prediction = "#9F2B2B",
  Functional = "#5C677D",
  Convergence = "#5C677D"
)

make_top_ann <- function(label, accent) {
  HeatmapAnnotation(
    block = anno_block(
      gp = gpar(fill = accent, col = NA),
      labels = label,
      labels_gp = gpar(fontsize = 7.6, fontface = "bold", col = "white", fontfamily = "sans"),
      height = unit(6.2, "mm")
    ),
    show_annotation_name = FALSE
  )
}

make_bottom_ann <- function(labels, accent) {
  HeatmapAnnotation(
    names = anno_text(
      labels,
      rot = 45,
      just = "right",
      location = unit(1, "npc"),
      gp = gpar(fontsize = 6.9, fontfamily = "sans", fontface = "bold", col = accent),
      height = unit(16.5, "mm")
    ),
    which = "column",
    show_annotation_name = FALSE,
    show_legend = FALSE
  )
}

make_round_cell_fun <- function(raw_mat, col_fun, accent, binary_cols = rep(FALSE, ncol(raw_mat)), star_cols = rep(FALSE, ncol(raw_mat))) {
  force(raw_mat)
  force(col_fun)
  force(accent)
  force(binary_cols)
  force(star_cols)

  function(j, i, x, y, w, h, fill) {
    raw_val <- raw_mat[i, j]
    if (is.na(raw_val)) {
      fc <- "#ECECEC"
    } else if (binary_cols[j]) {
      fc <- if (raw_val > 0) accent else "#F6F7F8"
    } else {
      fc <- col_fun(raw_val)
    }

    grid.roundrect(
      x, y,
      width = w * 0.84,
      height = h * 0.68,
      r = unit(0.18, "snpc"),
      gp = gpar(fill = fc, col = "#7A8793", lwd = 0.34)
    )

    if (star_cols[j] && !is.na(raw_val) && raw_val >= 0.995) {
      grid.text("*", x, y, gp = gpar(col = "white", fontsize = 10, fontface = "bold"))
    }
  }
}

chr_levels <- sort(unique(locus_dt$chr))
chr_palette <- setNames(rep(c("#2F4858", "#8FA8BF"), length.out = length(chr_levels)), chr_levels)

left_ann <- rowAnnotation(
  Chr = anno_simple(
    factor(locus_dt$chr),
    col = chr_palette,
    simple_anno_size = unit(3.6, "mm"),
    gp = gpar(col = "white", lwd = 0.35)
  ),
  Locus = anno_text(
    locus_dt$display_label,
    just = "left",
    location = unit(0, "npc"),
    gp = gpar(fontsize = 7.1, fontfamily = "sans", fontface = "bold", col = "#111111"),
    width = unit(28, "mm")
  ),
  Position = anno_text(
    locus_dt$pos_label,
    just = "left",
    location = unit(0, "npc"),
    gp = gpar(fontsize = 6.5, fontfamily = "sans", fontface = "plain", col = "#4A5562"),
    width = unit(18, "mm")
  ),
  show_annotation_name = TRUE,
  annotation_name_gp = gpar(fontsize = 6.6, fontface = "bold", fontfamily = "sans"),
  annotation_name_side = "top",
  show_legend = FALSE,
  gap = unit(1.0, "mm")
)

assoc_ht <- Heatmap(
  assoc_mat,
  name = "Association scale",
  col = cool_fun,
  rect_gp = gpar(col = NA),
  cell_fun = make_round_cell_fun(assoc_mat, cool_fun, group_accents["Association"]),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split,
  row_gap = unit(2.2, "mm"),
  row_title_gp = gpar(fontsize = 8.0, fontface = "bold", fontfamily = "sans"),
  row_title_rot = 0,
  show_row_names = FALSE,
  left_annotation = left_ann,
  show_column_names = FALSE,
  top_annotation = make_top_ann("Association", group_accents["Association"]),
  bottom_annotation = make_bottom_ann(c("Meta P", "Clump size", "P<1e-3 hits"), group_accents["Association"]),
  width = unit(ncol(assoc_mat) * 13.4, "mm"),
  heatmap_legend_param = list(
    title = "Association / regulatory scale",
    title_gp = gpar(fontsize = 7.0, fontface = "bold"),
    labels_gp = gpar(fontsize = 6.4)
  )
)

pred_ht <- Heatmap(
  pred_mat,
  name = "Prediction scale",
  col = warm_fun,
  rect_gp = gpar(col = NA),
  cell_fun = make_round_cell_fun(pred_mat, warm_fun, group_accents["Prediction"], binary_cols = c(FALSE, TRUE), star_cols = c(TRUE, FALSE)),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = make_top_ann("Prediction", group_accents["Prediction"]),
  bottom_annotation = make_bottom_ann(c("IG prob", "Reported"), group_accents["Prediction"]),
  width = unit(ncol(pred_mat) * 13.2, "mm"),
  heatmap_legend_param = list(
    title = "Prediction scale",
    title_gp = gpar(fontsize = 7.0, fontface = "bold"),
    labels_gp = gpar(fontsize = 6.4)
  )
)

func_ht <- Heatmap(
  func_mat,
  name = "Functional scale",
  col = cool_fun_mid,
  rect_gp = gpar(col = NA),
  cell_fun = make_round_cell_fun(func_mat, cool_fun_mid, group_accents["Functional"], binary_cols = rep(TRUE, ncol(func_mat))),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = make_top_ann("Functional", group_accents["Functional"]),
  bottom_annotation = make_bottom_ann(unname(func_col_labels[colnames(func_mat)]), group_accents["Functional"]),
  width = unit(max(ncol(func_mat) * 9.4, 28), "mm"),
  show_heatmap_legend = FALSE
)

conv_ht <- Heatmap(
  conv_mat,
  name = "Downstream evidence",
  col = warm_fun,
  rect_gp = gpar(col = NA),
  cell_fun = make_round_cell_fun(conv_mat, warm_fun, group_accents["Convergence"], binary_cols = rep(TRUE, ncol(conv_mat))),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = make_top_ann("Downstream evidence", group_accents["Convergence"]),
  bottom_annotation = make_bottom_ann(c("Std MAGMA", "eMAGMA", "MAGMA+IG", "eMAGMA+IG", "Pathway"), group_accents["Convergence"]),
  width = unit(ncol(conv_mat) * 12.8, "mm"),
  show_heatmap_legend = FALSE
)

stats_text <- cbind(
  locus_dt$prob_label,
  locus_dt$p_label,
  locus_dt$clump_label,
  locus_dt$downstream_label
)

stats_text_col <- c("#9F2B2B", "#2F4858", "#2F4858", "#2F4858")

stats_ht <- Heatmap(
  stats_mat,
  name = "Quantitative table",
  col = circlize::colorRamp2(c(0, 1), c("#FBFBFC", "#FBFBFC")),
  rect_gp = gpar(col = NA),
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid.roundrect(
      x, y,
      width = w * 0.88,
      height = h * 0.68,
      r = unit(0.16, "snpc"),
      gp = gpar(fill = "#FBFBFC", col = "#D7DDE5", lwd = 0.34)
    )
    grid.text(
      stats_text[i, j],
      x, y,
      gp = gpar(
        fontsize = 6.5,
        fontfamily = if (j == 2) "mono" else "sans",
        fontface = if (j %in% c(1, 4)) "bold" else "plain",
        col = stats_text_col[j]
      )
    )
  },
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = TRUE,
  column_names_side = "bottom",
  column_names_rot = 0,
  column_names_centered = TRUE,
  column_names_gp = gpar(fontsize = 6.6, fontfamily = "sans", fontface = "bold", col = "#5C677D"),
  top_annotation = make_top_ann("Quantitative table", "#5C677D"),
  width = unit(ncol(stats_mat) * 15.6, "mm"),
  show_heatmap_legend = FALSE
)

draw_figure3 <- function() {
  ht <- assoc_ht + pred_ht + func_ht + conv_ht + stats_ht
  draw(
    ht,
    newpage = FALSE,
    merge_legends = TRUE,
    ht_gap = unit(2.2, "mm"),
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    padding = unit(c(4, 4, 4, 4), "mm")
  )
}

export_grid_plot(draw_figure3, "Figure_3", width = 15.8, height = 8.8)

message("Figure 3 prioritized locus atlas exported.")
