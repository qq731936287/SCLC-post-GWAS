source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

message("Building Figure 3 selection workbook...")
obj <- readRDS(file.path(cache_dir, "master_data.rds"))

novel_dt <- copy(obj$novel_leads)
candidate_tbl <- copy(obj$candidate_tbl)

support_cols <- c("StdMAGMA_sig", "eMAGMA_sig", "MAGMA_IG_sig", "eMAGMA_IG_sig", "top_pathway")
func_cols <- c("lung_eQTL", "mQTL", "OCRs_lung", "footprints", "encode", "tfbsConsSites")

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
  copy(out)
}

n_supported <- 6L
n_function <- 6L
n_priority <- 6L

convergent_ranked <- unique(
  copy(locus_dt[support_count > 0][order(-support_count, -insightgwas_prob, P_meta)]),
  by = "label_gene"
)
convergent_ranked[, rank_in_group := seq_len(.N)]
convergent_ranked[, selected_in_figure3 := rank_in_group <= n_supported]
convergent_ranked[, selection_stage := "Convergent loci"]

supported_dt <- select_top_unique(convergent_ranked, n_supported)
supported_dt[, row_group := "Convergent loci"]

remaining_dt <- locus_dt[!label_gene %in% supported_dt$label_gene]

function_ranked <- unique(
  copy(remaining_dt[order(-func_score, -insightgwas_prob, P_meta)]),
  by = "label_gene"
)
function_ranked[, rank_in_group := seq_len(.N)]
function_ranked[, selected_in_figure3 := rank_in_group <= n_function]
function_ranked[, selection_stage := "Function-rich loci"]

function_rich_dt <- select_top_unique(function_ranked, n_function)
function_rich_dt[, row_group := "Function-rich loci"]

remaining_dt <- remaining_dt[!label_gene %in% function_rich_dt$label_gene]

priority_ranked <- unique(
  copy(remaining_dt[order(-insightgwas_prob, -clump_total, P_meta)]),
  by = "label_gene"
)
priority_ranked[, rank_in_group := seq_len(.N)]
priority_ranked[, selected_in_figure3 := rank_in_group <= n_priority]
priority_ranked[, selection_stage := "Prediction-priority loci"]

priority_dt <- select_top_unique(priority_ranked, n_priority)
priority_dt[, row_group := "Prediction-priority loci"]

displayed_dt <- rbindlist(list(supported_dt, function_rich_dt, priority_dt), fill = TRUE)
displayed_dt <- unique(displayed_dt, by = "label_gene")
displayed_dt[, row_group := factor(row_group, levels = c("Convergent loci", "Function-rich loci", "Prediction-priority loci"))]
setorder(displayed_dt, row_group, -support_count, -func_score, -insightgwas_prob, P_meta)
displayed_dt[, display_label := lead_label]
displayed_dt[grepl("^ENS", display_label) | grepl("^LOC", display_label) | nchar(display_label) > 16, display_label := rsid_short]
displayed_dt[nchar(display_label) > 18, display_label := paste0(substr(display_label, 1, 16), "...")]
displayed_dt[, display_id := sprintf("L%02d", seq_len(.N))]
displayed_dt[, pos_label := sprintf("%.2f Mb", bpos / 1e6)]
displayed_dt[, selection_reason := fifelse(
  row_group == "Convergent loci",
  "Selected from loci with support_count > 0, ranked by support_count desc, InsightGWAS_prob desc, and P_meta asc",
  fifelse(
    row_group == "Function-rich loci",
    "Selected from remaining loci, ranked by func_score desc, InsightGWAS_prob desc, and P_meta asc",
    "Selected from remaining loci, ranked by InsightGWAS_prob desc, clump_total desc, and P_meta asc"
  )
)]

candidate_pool <- copy(locus_dt)
candidate_pool[, selected_in_figure3 := label_gene %in% displayed_dt$label_gene]
candidate_pool[, selected_group := fifelse(
  label_gene %in% supported_dt$label_gene, "Convergent loci",
  fifelse(
    label_gene %in% function_rich_dt$label_gene, "Function-rich loci",
    fifelse(label_gene %in% priority_dt$label_gene, "Prediction-priority loci", "")
  )
)]

overview_dt <- data.table(
  Item = c(
    "Initial candidate pool",
    "Rows after removing missing / unannotated genes",
    "Convergent loci shown",
    "Function-rich loci shown",
    "Prediction-priority loci shown",
    "Total loci shown in Figure 3",
    "Convergent ranking rule",
    "Function-rich ranking rule",
    "Prediction-priority ranking rule"
  ),
  Value = c(
    nrow(novel_dt),
    nrow(locus_dt),
    n_supported,
    n_function,
    n_priority,
    nrow(displayed_dt),
    "support_count desc -> insightgwas_prob desc -> P_meta asc",
    "func_score desc -> insightgwas_prob desc -> P_meta asc",
    "insightgwas_prob desc -> clump_total desc -> P_meta asc"
  )
)

display_export <- displayed_dt[, .(
  display_id,
  row_group,
  label_gene,
  display_label,
  RSID,
  chr,
  bpos,
  pos_label,
  insightgwas_prob,
  P_meta,
  meta_logp,
  clump_total,
  S0.001,
  support_count,
  func_score,
  reported_flag,
  StdMAGMA_sig,
  eMAGMA_sig,
  MAGMA_IG_sig,
  eMAGMA_IG_sig,
  top_pathway,
  lung_eQTL,
  mQTL,
  OCRs_lung,
  footprints,
  encode,
  tfbsConsSites,
  selection_reason
)]

pool_export <- candidate_pool[, .(
  label_gene,
  lead_label,
  RSID,
  chr,
  bpos,
  locus_mb,
  insightgwas_prob,
  P_meta,
  meta_logp,
  clump_total,
  S0.001,
  support_count,
  func_score,
  reported_flag,
  StdMAGMA_sig,
  eMAGMA_sig,
  MAGMA_IG_sig,
  eMAGMA_IG_sig,
  top_pathway,
  lung_eQTL,
  mQTL,
  OCRs_lung,
  footprints,
  encode,
  tfbsConsSites,
  selected_in_figure3,
  selected_group
)]

rank_export <- function(dt) {
  dt[, .(
    rank_in_group,
    selected_in_figure3,
    selection_stage,
    label_gene,
    lead_label,
    RSID,
    chr,
    bpos,
    insightgwas_prob,
    P_meta,
    clump_total,
    S0.001,
    support_count,
    func_score,
    reported_flag,
    StdMAGMA_sig,
    eMAGMA_sig,
    MAGMA_IG_sig,
    eMAGMA_IG_sig,
    top_pathway,
    lung_eQTL,
    mQTL,
    OCRs_lung,
    footprints,
    encode,
    tfbsConsSites
  )]
}

export_dir <- file.path(fig_dir, "Figure_3_selection_exports")
dir.create(export_dir, showWarnings = FALSE, recursive = TRUE)

fwrite(overview_dt, file.path(export_dir, "Overview.tsv"), sep = "\t")
fwrite(display_export, file.path(export_dir, "Displayed_loci.tsv"), sep = "\t")
fwrite(pool_export, file.path(export_dir, "Candidate_pool.tsv"), sep = "\t")
fwrite(rank_export(convergent_ranked), file.path(export_dir, "Convergent_ranked.tsv"), sep = "\t")
fwrite(rank_export(function_ranked), file.path(export_dir, "Function_ranked.tsv"), sep = "\t")
fwrite(rank_export(priority_ranked), file.path(export_dir, "Priority_ranked.tsv"), sep = "\t")

message("Figure 3 selection TSV exports written to: ", export_dir)
