source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")
message("Figure 6: loading lightweight source tables")

meta <- fread(file.path(results_dir, "meta_SCLC_McKay_FinnGen.tsv.gz"))
meta <- meta[CHR %in% 1:22]
meta[, nearest_gene_clean := clean_gene_label(nearest_gene)]

pred_cols <- c(
  "RSID", "varid", "chr", "bpos", "reported_gwas", "insightgwas_prob",
  "BETA_meta", "P_meta", "nearest_gene"
)
pred <- fread(file.path(insight_data_dir, "sclc_insightgwas_predictions.tsv.gz"), select = pred_cols)
pred[, dedup_key := fifelse(!is.na(varid) & varid != "", varid, paste(chr, bpos, sep = ":"))]
pred[, nearest_gene_clean := clean_gene_label(nearest_gene)]
pred[, abs_beta_meta := abs(BETA_meta)]
setorder(pred, dedup_key, -insightgwas_prob, P_meta, -abs_beta_meta)
pred_unique <- pred[, .SD[1], by = dedup_key]
pred_unique[, novel_high_conf := insightgwas_prob >= 0.99 & P_meta >= 5e-8]

novel_clumps <- fread(file.path(insight_data_dir, "novel_loci_clumped.tsv"))
setnames(novel_clumps, c("#CHROM", "POS", "ID", "P", "TOTAL"), c("CHR", "POS", "RSID", "clump_p", "clump_total"))
novel_leads <- novel_clumps[, .(CHR, POS, RSID, clump_p, clump_total)]
novel_leads <- pred_unique[novel_leads, on = .(RSID, chr = CHR, bpos = POS)]
novel_leads <- novel_leads[novel_high_conf == TRUE]
novel_leads[, label_gene := clean_gene_label(nearest_gene)]
novel_leads <- unique(novel_leads, by = c("RSID", "chr", "bpos"))

gene_loc <- fread(
  file.path(magma_dir, "NCBI38.gene.loc"),
  header = FALSE,
  col.names = c("GENE", "CHR", "START", "END", "STRAND", "SYMBOL")
)
gene_map <- setNames(gene_loc$SYMBOL, as.character(gene_loc$GENE))

gene_method_files <- list(
  StdMAGMA = "s11a_rsid.genes.out",
  eMAGMA = "s11b_rsid.genes.out",
  MAGMA_IG = "s11c_extended_fix.genes.out",
  eMAGMA_IG = "s11d_extended_fix.genes.out"
)
gene_cutoffs <- c(
  StdMAGMA = 0.05 / 18763,
  eMAGMA = 0.05 / 8666,
  MAGMA_IG = 0.05 / 18763,
  eMAGMA_IG = 0.05 / 8666
)

gene_long <- rbindlist(lapply(names(gene_method_files), function(method_name) {
  dt <- fread(file.path(magma_dir, gene_method_files[[method_name]]))
  dt[, SYMBOL := gene_map[as.character(GENE)]]
  dt[, method := method_name]
  dt[, sig := P < gene_cutoffs[[method_name]]]
  dt[]
}), fill = TRUE)
gene_long <- gene_long[!is.na(SYMBOL) & SYMBOL != ""]

gene_display <- unique(gene_long[P < 1e-4, .(SYMBOL, CHR)])
gene_counts <- gene_long[, .(
  best_p = min(P, na.rm = TRUE),
  n_sig = sum(sig, na.rm = TRUE)
), by = .(SYMBOL, CHR)]
gene_display <- merge(gene_display, gene_counts, by = c("SYMBOL", "CHR"), all.x = TRUE)

top_pathways <- parse_pathway_results(file.path(magma_dir, "s11c_extended_fix_pathway.gsa.out"))
top_pathways <- top_pathways[order(P)]
display_pathways <- unique(rbindlist(list(
  top_pathways[FDR < 0.05],
  top_pathways[1:min(.N, 8)]
), fill = TRUE))
setorder(display_pathways, P)
display_pathways <- unique(display_pathways, by = "VARIABLE")
display_pathways <- display_pathways[1:min(.N, 10)]

pathway_members <- parse_pathway_gene_members(
  file.path(magma_dir, "s11c_extended_fix_pathway.gsa.sets.genes.out"),
  gene_map = gene_map
)
pathway_members <- pathway_members[pathway %in% display_pathways$FULL_NAME | pathway %in% display_pathways$VARIABLE]
gene_best <- gene_long[, .(
  best_method = method[which.min(P)],
  best_p = min(P, na.rm = TRUE),
  n_sig = sum(sig, na.rm = TRUE)
), by = SYMBOL]
pathway_members <- merge(pathway_members, gene_best, by = "SYMBOL", all.x = TRUE)
setorder(pathway_members, pathway, P, best_p)
pathway_members_top <- pathway_members[, head(.SD, 5), by = pathway]

meta_gene_links <- meta[P_meta < 1e-5, .(
  meta_gws = any(P_meta < 5e-8),
  meta_suggestive = TRUE,
  best_meta_p = min(P_meta, na.rm = TRUE)
), by = nearest_gene_clean]
setnames(meta_gene_links, "nearest_gene_clean", "SYMBOL")

pred_gene_links <- pred_unique[, .(
  high_conf_ig = any(insightgwas_prob >= 0.99),
  novel_clump = any(novel_high_conf),
  reported_gwas = any(as.character(reported_gwas) %in% c("1", "TRUE", "True"), na.rm = TRUE),
  max_prob = max(insightgwas_prob, na.rm = TRUE)
), by = nearest_gene_clean]
setnames(pred_gene_links, "nearest_gene_clean", "SYMBOL")

candidate_genes <- unique(c(
  gene_display$SYMBOL,
  novel_leads$label_gene[1:30],
  pathway_members_top$SYMBOL
))
candidate_genes <- candidate_genes[!is.na(candidate_genes) & candidate_genes != "Unannotated"]

candidate_tbl <- data.table(SYMBOL = unique(candidate_genes))
candidate_tbl <- merge(candidate_tbl, meta_gene_links, by = "SYMBOL", all.x = TRUE)
candidate_tbl <- merge(candidate_tbl, pred_gene_links, by = "SYMBOL", all.x = TRUE)

for (method_name in names(gene_method_files)) {
  sig_dt <- gene_long[method == method_name, .(
    sig = any(sig),
    best_p = min(P, na.rm = TRUE)
  ), by = SYMBOL]
  setnames(sig_dt, c("sig", "best_p"), c(paste0(method_name, "_sig"), paste0(method_name, "_p")))
  candidate_tbl <- merge(candidate_tbl, sig_dt, by = "SYMBOL", all.x = TRUE)
}

top_pathway_gene_hits <- unique(pathway_members_top[, .(SYMBOL, top_pathway = TRUE)])
candidate_tbl <- merge(candidate_tbl, top_pathway_gene_hits, by = "SYMBOL", all.x = TRUE)
candidate_tbl <- merge(candidate_tbl, gene_counts[, .(SYMBOL, CHR, n_sig_gene = n_sig)], by = "SYMBOL", all.x = TRUE)
message("Figure 6: candidate table assembled")

group_map <- data.table(
  evidence = c(
    "meta_gws", "meta_suggestive",
    "high_conf_ig", "novel_clump", "reported_gwas",
    "StdMAGMA_sig", "eMAGMA_sig", "MAGMA_IG_sig", "eMAGMA_IG_sig",
    "top_pathway"
  ),
  evidence_label = c(
    "GWS", "Suggestive",
    "High-conf IG", "Novel clump", "Reported GWAS",
    "Std MAGMA", "eMAGMA", "MAGMA+IG", "eMAGMA+IG",
    "Top pathway"
  ),
  group = c(
    "Association", "Association",
    "Prediction", "Prediction", "Prediction",
    "Gene-level", "Gene-level", "Gene-level", "Gene-level",
    "Biology"
  )
)

group_levels <- c("Association", "Prediction", "Gene-level", "Biology")
group_cols <- c(
  "Association" = "#BE6A7A",
  "Prediction" = "#4F908C",
  "Gene-level" = "#786487",
  "Biology" = "#5B6C87"
)
group_block_labels <- c("Assoc.", "Pred.", "Gene", "Biol.")
candidate_group_fills <- c(
  "Core convergent genes" = "#E8DDE3",
  "Multi-layer supported genes" = "#E2E8F1",
  "IG-priority candidates" = "#EAE4D8"
)

tile_cols <- c(
  meta_gws = "#9D1C31",
  meta_suggestive = "#D58A3A",
  high_conf_ig = "#2A9D8F",
  novel_clump = "#E3A77E",
  reported_gwas = "#7F8A96",
  StdMAGMA_sig = "#5E8C61",
  eMAGMA_sig = "#6AA6A1",
  MAGMA_IG_sig = "#C67C5A",
  eMAGMA_IG_sig = "#8E6EA8",
  top_pathway = "#4C667E"
)

logical_cols <- group_map$evidence
for (col in logical_cols) {
  candidate_tbl[is.na(get(col)), (col) := FALSE]
}
candidate_tbl[is.na(max_prob), max_prob := 0]
candidate_tbl[is.na(best_meta_p), best_meta_p := 1]
candidate_tbl[is.na(CHR), CHR := 99L]
candidate_tbl[, evidence_count := rowSums(.SD), .SDcols = logical_cols]
candidate_tbl[, score := evidence_count + pmin(max_prob, 0.999) + pmax(-log10(best_meta_p), 0) / 20]

chr_vals <- sort(unique(candidate_tbl$CHR))
chr_palette <- setNames(
  rep(c("#335C67", "#B56576", "#6D597A", "#2A9D8F", "#C77D00", "#3A86FF"), length.out = length(chr_vals)),
  chr_vals
)
if ("99" %in% names(chr_palette)) {
  chr_palette["99"] <- "#A0A0A0"
}

candidate_tbl[, candidate_group := fifelse(
  evidence_count >= 7, "Core convergent genes",
  fifelse(evidence_count >= 5, "Multi-layer supported genes", "IG-priority candidates")
)]
candidate_tbl[, candidate_group := factor(
  candidate_group,
  levels = c("Core convergent genes", "Multi-layer supported genes", "IG-priority candidates")
)]

setorder(candidate_tbl, candidate_group, -score, best_meta_p)
candidate_tbl <- candidate_tbl[, head(.SD, 8), by = candidate_group]
candidate_tbl[, label := SYMBOL]
mat <- as.matrix(candidate_tbl[, ..logical_cols]) * 1
rownames(mat) <- candidate_tbl$label
colnames(mat) <- group_map$evidence_label
message("Figure 6: matrix ready")

col_groups <- factor(group_map$group, levels = group_levels)
count_vec <- colSums(mat)

top_ha <- HeatmapAnnotation(
  `Candidate count` = anno_barplot(
    count_vec,
    gp = gpar(fill = group_cols[as.character(col_groups)], col = NA),
    border = FALSE,
    bar_width = 0.72,
    axis_param = list(
      at = c(0, 10, 20, 30),
      labels = c("0", "10", "20", "30"),
      side = "left",
      gp = gpar(fontsize = 7, fontfamily = "Helvetica")
    ),
    height = unit(18, "mm")
  ),
  `Evidence class` = anno_block(
    gp = gpar(fill = group_cols[group_levels], col = "white"),
    labels = group_block_labels,
    labels_gp = gpar(fontsize = 7.0, fontfamily = "Helvetica", fontface = "bold", col = "white")
  ),
  annotation_name_gp = gpar(fontsize = 8, fontfamily = "Helvetica", fontface = "bold"),
  annotation_name_side = "left",
  gap = unit(c(1.5), "mm")
)

left_ra <- rowAnnotation(
  Chr = anno_simple(
    as.character(candidate_tbl$CHR),
    col = chr_palette,
    border = TRUE,
    width = unit(4.5, "mm"),
    pt_gp = gpar(col = NA)
  ),
  annotation_name_gp = gpar(fontsize = 8, fontfamily = "Helvetica", fontface = "bold"),
  annotation_name_rot = 90
)

score_col_fun <- circlize::colorRamp2(
  c(min(candidate_tbl$score), median(candidate_tbl$score), max(candidate_tbl$score)),
  c("#F7F0EA", "#E3B59E", "#C67C5A")
)
prob_col_fun <- circlize::colorRamp2(
  c(min(candidate_tbl$max_prob), median(candidate_tbl$max_prob), max(candidate_tbl$max_prob)),
  c("#FDF3EE", "#E6B8A2", "#A25D49")
)

right_ra <- rowAnnotation(
  Layers = anno_text(
    candidate_tbl$evidence_count,
    gp = gpar(fontsize = 7.4, fontfamily = "Helvetica", fontface = "bold", col = "#2B2B2B"),
    just = "center",
    width = unit(7, "mm")
  ),
  `Max IG` = anno_simple(
    candidate_tbl$max_prob,
    col = prob_col_fun,
    border = TRUE,
    width = unit(7.5, "mm")
  ),
  Score = anno_barplot(
    candidate_tbl$score,
    gp = gpar(fill = "#D9A38A", col = NA),
    border = FALSE,
    bar_width = 0.72,
    axis_param = list(
      at = c(0, 4, 8, 12),
      labels = c("0", "4", "8", "12"),
      gp = gpar(fontsize = 7, fontfamily = "Helvetica")
    ),
    width = unit(28, "mm")
  ),
  annotation_name_gp = gpar(fontsize = 8, fontfamily = "Helvetica", fontface = "bold"),
  annotation_name_rot = 90,
  gap = unit(c(1.2, 1.8), "mm")
)

cell_fun <- function(j, i, x, y, w, h, fill) {
  present <- mat[i, j] == 1
  rect_fill <- if (present) tile_cols[group_map$evidence[j]] else "#F5F2EE"
  rect_col <- if (present) "#FFFFFF" else "#DDD8D2"

  grid.roundrect(
    x = x, y = y,
    width = w * 0.86,
    height = h * 0.72,
    r = unit(1.35, "mm"),
    gp = gpar(fill = rect_fill, col = rect_col, lwd = if (present) 0.7 else 0.5)
  )

  if (present) {
    grid.text(
      "\u2022",
      x = x, y = y,
      gp = gpar(fontsize = 7.4, fontfamily = "Helvetica", col = "white")
    )
  }
}

ht <- Heatmap(
  mat,
  name = "Evidence",
  col = c("0" = "#F5F2EE", "1" = "#B56576"),
  rect_gp = gpar(type = "none"),
  cell_fun = cell_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_heatmap_legend = FALSE,
  top_annotation = top_ha,
  left_annotation = left_ra,
  right_annotation = right_ra,
  row_split = candidate_tbl$candidate_group,
  row_gap = unit(3.0, "mm"),
  column_split = col_groups,
  column_gap = unit(c(3.8, 3.8, 3.8), "mm"),
  row_names_gp = gpar(fontsize = 8.1, fontfamily = "Helvetica", fontface = "italic"),
  column_names_gp = gpar(fontsize = 8.4, fontfamily = "Helvetica", fontface = "bold"),
  row_names_side = "left",
  column_names_rot = 42,
  column_title = NULL,
  row_title_gp = gpar(
    fontsize = 8.8,
    fontfamily = "Helvetica",
    fontface = "bold",
    fill = candidate_group_fills[levels(candidate_tbl$candidate_group)],
    col = "#3A3A3A"
  ),
  border = FALSE,
  heatmap_width = unit(160, "mm"),
  heatmap_height = unit(186, "mm")
)
message("Figure 6: heatmap object built")

lgd_present <- Legend(
  labels = c("Present", "Absent"),
  title = "Evidence status",
  type = "points",
  pch = 15,
  legend_gp = gpar(col = c("#C67C5A", "#DDD8D2")),
  labels_gp = gpar(fontsize = 7.5, fontfamily = "Helvetica"),
  title_gp = gpar(fontsize = 8, fontfamily = "Helvetica", fontface = "bold")
)

lgd_prob <- Legend(
  col_fun = prob_col_fun,
  title = "Max IG prob",
  at = c(round(min(candidate_tbl$max_prob), 3), round(median(candidate_tbl$max_prob), 3), round(max(candidate_tbl$max_prob), 3)),
  labels_gp = gpar(fontsize = 7.2, fontfamily = "Helvetica"),
  title_gp = gpar(fontsize = 8, fontfamily = "Helvetica", fontface = "bold")
)

render_ht <- function() {
  draw(
    ht,
    newpage = FALSE,
    merge_legends = FALSE,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    padding = unit(c(2, 2, 2, 2), "mm"),
    annotation_legend_list = list(lgd_present, lgd_prob)
  )
}

save_ht <- function(name, width, height) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  tif_path <- file.path(fig_dir, paste0(name, ".tif"))

  open_graphics_device(pdf_path, width = width, height = height, type = "pdf")
  render_ht()
  dev.off()

  open_graphics_device(png_path, width = width, height = height, type = "png")
  render_ht()
  dev.off()

  convert_png_to_tiff(png_path, tif_path)
  unlink(png_path)
}

message("Figure 6: rendering to devices")
save_ht("Figure_6", width = 11.9, height = 8.7)
message("Figure 6: exported")
