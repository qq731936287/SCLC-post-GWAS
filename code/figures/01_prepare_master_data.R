source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

message("Preparing v2 figure data objects...")

meta <- fread(file.path(results_dir, "meta_SCLC_McKay_FinnGen.tsv.gz"))
meta <- meta[CHR %in% 1:22]
meta[, nearest_gene_clean := clean_gene_label(nearest_gene)]
meta[, logp := -log10(pmax(P_meta, 1e-300))]

meta_cum <- add_cumulative_position(meta)
meta <- meta_cum$data
chr_info <- meta_cum$chr_info
chr_info[, chr_mid := offset + chr_len / 2]

meta_dense <- meta[, .(
  n_variants = .N,
  max_logp = max(logp, na.rm = TRUE),
  n_suggestive = sum(P_meta < 1e-5, na.rm = TRUE),
  n_gws = sum(P_meta < 5e-8, na.rm = TRUE)
), by = .(CHR, bin = floor(POS / 5e6))]
meta_dense[, x_start := chr_info$offset[match(CHR, chr_info$CHR)] + bin * 5e6]
meta_dense[, x_mid := x_start + 2.5e6]

meta_leads <- cluster_leads(meta, threshold = 1e-5, window_bp = 5e5)
meta_leads <- meta_leads[order(P_meta)]
meta_leads[, locus_class := fifelse(
  CHR == 15, "15q25 core",
  fifelse(P_meta < 5e-8, "Genome-wide", "Suggestive")
)]
meta_leads <- meta_leads[1:min(.N, 24)]

set.seed(42)
meta_bg <- rbindlist(list(
  meta[P_meta < 1e-4],
  meta[P_meta >= 1e-4][sample(.N, min(.N, 180000))]
), fill = TRUE)
setkey(meta_bg, CHR, POS, RSID)

pred_cols <- c(
  "RSID", "varid", "chr", "bpos", "beta", "se", "pval", "n", "sqtl",
  "sc_eqtl", "lung_eQTL", "all_eQTL", "mQTL", "OCRs_lung", "OCRs_adult",
  "footprints", "encode", "targetScanS", "tfbsConsSites", "genomicSuperDups",
  "reported_gwas", "ldscore", "freq", "insightgwas_prob", "CHR", "POS",
  "BETA_meta", "SE_meta", "P_meta", "Z_meta", "AF", "Neff", "nearest_gene"
)
pred <- fread(file.path(insight_data_dir, "sclc_insightgwas_predictions.tsv.gz"), select = pred_cols)
pred[, dedup_key := fifelse(!is.na(varid) & varid != "", varid, paste(chr, bpos, sep = ":"))]
pred[, nearest_gene_clean := clean_gene_label(nearest_gene)]
pred[, abs_beta_meta := abs(BETA_meta)]
setorder(pred, dedup_key, -insightgwas_prob, P_meta, -abs_beta_meta)
pred_unique <- pred[, .SD[1], by = dedup_key]
pred_unique[, logp_meta := -log10(pmax(P_meta, 1e-300))]
pred_unique[, novel_high_conf := insightgwas_prob >= 0.99 & P_meta >= 5e-8]

pred_bins <- pred_unique[, .(
  max_prob = max(insightgwas_prob, na.rm = TRUE),
  q95_prob = quantile(insightgwas_prob, 0.95, na.rm = TRUE),
  max_logp = max(logp_meta, na.rm = TRUE),
  prop_high_conf = mean(insightgwas_prob >= 0.99, na.rm = TRUE),
  n = .N
), by = .(chr, bin = floor(bpos / 1e6))]
setnames(pred_bins, "chr", "CHR")
pred_bins[, x_start := chr_info$offset[match(CHR, chr_info$CHR)] + bin * 1e6]
pred_bins[, x_end := x_start + 1e6]

novel_clumps <- fread(file.path(insight_data_dir, "novel_loci_clumped.tsv"))
setnames(novel_clumps, c("#CHROM", "POS", "ID", "P", "TOTAL"), c("CHR", "POS", "RSID", "clump_p", "clump_total"))
novel_leads <- novel_clumps[, .(CHR, POS, RSID, clump_p, clump_total, NONSIG, S0.05, S0.01, S0.001, S0.0001)]

setkey(pred_unique, RSID, chr, bpos)
setkey(novel_leads, RSID, CHR, POS)
novel_leads <- pred_unique[novel_leads, on = .(RSID, chr = CHR, bpos = POS)]
novel_leads <- novel_leads[novel_high_conf == TRUE]
novel_leads <- novel_leads[order(-insightgwas_prob, -clump_total, P_meta)]
novel_leads[, label_gene := clean_gene_label(nearest_gene)]
novel_leads <- unique(novel_leads, by = c("RSID", "chr", "bpos"))

novel_top_display <- novel_leads[1:min(.N, 24)]

lead_chr15 <- meta[CHR == 15][which.min(P_meta)]
novel_exemplars <- novel_leads[chr != 15 & clump_p < 1e-3]
setorder(novel_exemplars, -insightgwas_prob, -clump_total, P_meta)
novel_exemplars <- novel_exemplars[!duplicated(chr)][1:2]
region_loci <- rbindlist(list(
  data.table(
    tag = "a",
    locus_type = "Known anchor",
    label = "15q25 core",
    chr = 15L,
    center = as.numeric(lead_chr15$POS),
    anchor_rsid = lead_chr15$RSID,
    anchor_gene = clean_gene_label(lead_chr15$nearest_gene)
  ),
  novel_exemplars[, .(
    tag = c("b", "c")[seq_len(.N)],
    locus_type = "Novel high-confidence",
    label = label_gene,
    chr = as.integer(chr),
    center = as.numeric(bpos),
    anchor_rsid = RSID,
    anchor_gene = label_gene
  )]
), fill = TRUE)
region_loci[, window_start := pmax(center - 5e5, 1)]
region_loci[, window_end := center + 5e5]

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
  n_sig = sum(sig, na.rm = TRUE),
  max_nsnps = max(NSNPS, na.rm = TRUE)
), by = .(SYMBOL, CHR)]
gene_display <- merge(gene_display, gene_counts, by = c("SYMBOL", "CHR"), all.x = TRUE)
setorder(gene_display, CHR, best_p)

top_pathways <- parse_pathway_results(file.path(magma_dir, "s11c_extended_fix_pathway.gsa.out"))
top_pathways <- top_pathways[order(P)]
top_pathways[, display_flag := FDR < 0.05]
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
pathway_members[, pathway_key := fifelse(pathway %in% display_pathways$FULL_NAME, pathway, pathway)]

gene_best <- gene_long[, .(
  best_method = method[which.min(P)],
  best_p = min(P, na.rm = TRUE),
  n_sig = sum(sig, na.rm = TRUE)
), by = SYMBOL]
pathway_members <- merge(pathway_members, gene_best, by = "SYMBOL", all.x = TRUE)
setorder(pathway_members, pathway, P, best_p)
pathway_members_top <- pathway_members[, head(.SD, 5), by = pathway]

gene_pathway_hits <- pathway_members_top[, .(n_pathways = uniqueN(pathway)), by = SYMBOL]
gene_display <- merge(gene_display, gene_pathway_hits, by = "SYMBOL", all.x = TRUE)
gene_display[is.na(n_pathways), n_pathways := 0L]
gene_display[, locus_group := fifelse(
  CHR == 15, "15q25 core",
  fifelse(n_sig >= 2, "Multi-method non-15", "Emergent"
))]

meta_gene_links <- meta[P_meta < 1e-5, .(
  meta_gws = any(P_meta < 5e-8),
  meta_suggestive = TRUE,
  best_meta_p = min(P_meta, na.rm = TRUE)
), by = clean_gene_label(nearest_gene)]
setnames(meta_gene_links, "clean_gene_label", "SYMBOL")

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

logical_cols <- c(
  "meta_gws", "meta_suggestive", "high_conf_ig", "novel_clump", "reported_gwas",
  "StdMAGMA_sig", "eMAGMA_sig", "MAGMA_IG_sig", "eMAGMA_IG_sig", "top_pathway"
)
for (col in logical_cols) {
  candidate_tbl[is.na(get(col)), (col) := FALSE]
}
candidate_tbl[is.na(max_prob), max_prob := 0]
candidate_tbl[is.na(best_meta_p), best_meta_p := 1]
candidate_tbl[is.na(CHR), CHR := 99L]
candidate_tbl[, evidence_count := rowSums(.SD), .SDcols = logical_cols]
candidate_tbl[, score := evidence_count + pmin(max_prob, 0.999) + pmax(-log10(best_meta_p), 0) / 20]
setorder(candidate_tbl, -score, best_meta_p)
candidate_tbl <- candidate_tbl[1:min(.N, 36)]

benchmark <- jsonlite::fromJSON(file.path(insight_data_dir, "benchmark_results.json"))
ablation <- jsonlite::fromJSON(file.path(insight_data_dir, "ablation_results.json"))
training_histories <- jsonlite::fromJSON(file.path(insight_data_dir, "training_histories.json"))

saveRDS(
  list(
    meta = meta,
    meta_bg = meta_bg,
    meta_dense = meta_dense,
    meta_leads = meta_leads,
    chr_info = chr_info,
    pred_unique = pred_unique,
    pred_bins = pred_bins,
    novel_leads = novel_leads,
    novel_top_display = novel_top_display,
    region_loci = region_loci,
    gene_loc = gene_loc,
    gene_long = gene_long,
    gene_display = gene_display,
    display_pathways = display_pathways,
    pathway_members_top = pathway_members_top,
    candidate_tbl = candidate_tbl,
    benchmark = benchmark,
    ablation = ablation,
    training_histories = training_histories
  ),
  file = file.path(cache_dir, "master_data.rds")
)

summary_lines <- c(
  sprintf("Meta variants: %s", format(nrow(meta), big.mark = ",")),
  sprintf("Unique prediction rows: %s", format(nrow(pred_unique), big.mark = ",")),
  sprintf("High-confidence novel clumps: %s", format(nrow(novel_leads), big.mark = ",")),
  sprintf("Gene display rows: %s", format(nrow(gene_display), big.mark = ",")),
  sprintf("Displayed pathways: %s", format(nrow(display_pathways), big.mark = ","))
)
writeLines(summary_lines, con = file.path(cache_dir, "data_summary.txt"))
message("Data objects saved to cache/master_data.rds")
