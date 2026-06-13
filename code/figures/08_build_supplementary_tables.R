source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

obj <- readRDS(file.path(cache_dir, "master_data.rds"))

meta_leads <- copy(obj$meta_leads)[order(P_meta)]
novel_leads <- copy(obj$novel_leads)[order(-insightgwas_prob, -clump_total, P_meta)]
gene_long <- copy(obj$gene_long)[order(method, P)]
candidate_tbl <- copy(obj$candidate_tbl)[order(-score, best_meta_p)]
candidate_tbl[, candidate_group := fifelse(
  evidence_count >= 7, "Core convergent genes",
  fifelse(evidence_count >= 5, "Multi-layer supported genes", "IG-priority candidates")
)]

pathway_results <- parse_pathway_results(file.path(magma_dir, "s11c_extended_fix_pathway.gsa.out"))[order(P)]
pathway_members_top <- copy(obj$pathway_members_top)[order(pathway, P)]

gene_loc <- fread(file.path(magma_dir, "NCBI38.gene.loc"), header = FALSE)
setnames(gene_loc, c("GENE", "CHR", "START", "STOP", "STRAND", "SYMBOL"))
gene_map <- setNames(gene_loc$SYMBOL, gene_loc$GENE)
literature_tbl <- fread(file.path(fig_dir, "literature_gene_curation.tsv"), sep = "\t", na.strings = c("", "NA"))
literature_summary_tbl <- fread(file.path(fig_dir, "literature_gene_curation_summary.tsv"), sep = "\t", na.strings = c("", "NA"))

table_titles <- c(
  "Table S1. Lead loci from the fixed-effects SCLC meta-analysis after 500-kb clustering",
  "Table S2. High-confidence novel loci prioritized by InsightGWAS after deduplication and clumping",
  "Table S3. Gene-level results across four MAGMA frameworks",
  "Table S4. Pathway enrichment results from the MAGMA plus InsightGWAS gene-set analysis",
  "Table S5. Gene members for the top pathways displayed in Figure 5",
  "Table S6. Integrated evidence matrix for prioritized SCLC candidate genes",
  "Table S7. GWAS quality-control and sample-overlap summary",
  "Table S8. Benchmark model performance comparison",
  "Table S9. Training-history summary across pretraining, fine-tuning, and baseline runs",
  "Table S10. Feature-ablation summary for the InsightGWAS model",
  "Table S11. LDSC heritability and genetic-correlation summary",
  "Table S12. Sensitivity of eMAGMA plus InsightGWAS results to alternative weighting transforms",
  "Table S13. Gene-level literature curation for Bonferroni-significant genes across four MAGMA frameworks",
  "Table S14. Summary of prior SCLC paper support across gene-level methods"
)

rename_by_map <- function(dt, mapping) {
  out <- copy(dt)
  present <- intersect(names(mapping), names(out))
  if (length(present) > 0) {
    setnames(out, present, unname(mapping[present]))
  }
  out
}

standardize_method <- function(x) {
  fcase(
    x %in% c("Standard MAGMA", "Std MAGMA", "Magma"), "Standard MAGMA",
    x %in% c("eMAGMA", "Lung eMAGMA"), "Lung eMAGMA",
    x %in% c("MAGMA+InsightGWAS", "MAGMA + InsightGWAS"), "MAGMA + InsightGWAS",
    x %in% c("eMAGMA+InsightGWAS", "eMAGMA + InsightGWAS"), "eMAGMA + InsightGWAS",
    default = x
  )
}

parse_count_line <- function(line) {
  as.numeric(gsub(",", "", regmatches(line, gregexpr("[0-9,]+", line))[[1]][1]))
}

extract_numeric <- function(lines, pattern) {
  hit <- grep(pattern, lines, value = TRUE)
  if (length(hit) == 0) {
    return(NA_real_)
  }
  as.numeric(gsub(",", "", regmatches(hit[1], gregexpr("[-+]?[0-9]*\\.?[0-9]+(?:e[-+]?[0-9]+)?", hit[1], perl = TRUE))[[1]][1]))
}

extract_pair <- function(line) {
  vals <- regmatches(line, gregexpr("[-+]?[0-9]*\\.?[0-9]+(?:e[-+]?[0-9]+)?", line, perl = TRUE))[[1]]
  if (length(vals) < 2) {
    return(c(NA_real_, NA_real_))
  }
  c(as.numeric(vals[1]), as.numeric(vals[2]))
}

parse_qc_table <- function(path) {
  lines <- readLines(path, warn = FALSE)
  mckay_line <- grep("^\\s*McKay 2017", lines, value = TRUE)
  finngen_line <- grep("^\\s*FinnGen R12", lines, value = TRUE)
  tricl_line <- grep("^\\s*TRICL", lines, value = TRUE)

  parse_cases_controls <- function(line) {
    nums <- as.numeric(gsub(",", "", regmatches(line, gregexpr("[0-9,]+", line))[[1]]))
    nums[(length(nums) - 1):length(nums)]
  }

  mckay_cc <- parse_cases_controls(mckay_line)
  finngen_cc <- parse_cases_controls(finngen_line)

  data.table(
    Category = c(
      "Sample size", "Sample size", "Sample overlap", "Sample overlap",
      "QC summary", "QC summary", "QC summary", "QC summary",
      "Meta-analysis", "Meta-analysis", "Meta-analysis"
    ),
    Metric = c(
      "McKay 2017 cases", "FinnGen R12 cases",
      "TRICL status", "Pearson r(Z_TRICL, Z_McKay)",
      "McKay variants after QC", "FinnGen variants after QC", "Shared variants in 2-study meta", "Total meta variants",
      "Lambda_GC", "Genome-wide significant variants", "Suggestive variants"
    ),
    Value = c(
      mckay_cc[1], finngen_cc[1],
      NA_real_, extract_numeric(lines, "Pearson r\\(Z_TRICL, Z_McKay\\)"),
      extract_numeric(lines, "McKay after QC"),
      extract_numeric(lines, "FinnGen after QC"),
      extract_numeric(lines, "Shared \\(2-study meta\\)"),
      extract_numeric(lines, "Total meta variants"),
      extract_numeric(lines, "Lambda_GC"),
      extract_numeric(lines, "Genome-wide significant"),
      extract_numeric(lines, "Suggestive")
    ),
    Note = c(
      sprintf("%s controls", format(mckay_cc[2], big.mark = ",")),
      sprintf("%s controls", format(finngen_cc[2], big.mark = ",")),
      trimws(sub("^\\s*TRICL \\(ieu-a-988\\):\\s*", "", tricl_line)),
      sprintf("%s shared variants tested", format(extract_numeric(lines, "Shared variants tested"), big.mark = ",")),
      NA_character_, NA_character_, NA_character_, NA_character_,
      NA_character_, paste0("P < 5 x 10^-8"), paste0("P < 1 x 10^-5")
    )
  )
}

parse_training_history <- function(path) {
  x <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  out <- rbindlist(lapply(names(x), function(phase) {
    hist <- x[[phase]]
    epochs <- seq_along(hist$train_loss)
    data.table(
      Phase = phase,
      Epoch = epochs,
      train_loss = unlist(hist$train_loss),
      val_loss = unlist(hist$val_loss),
      train_acc = unlist(hist$train_acc),
      val_acc = unlist(hist$val_acc),
      val_auc = unlist(hist$val_auc),
      best_val_auc_so_far = cummax(unlist(hist$val_auc))
    )
  }), fill = TRUE)
  out[, Phase := factor(Phase, levels = c("pretrain", "finetune", "baseline"))]
  setorder(out, Phase, Epoch)
  out[]
}

parse_benchmark_table <- function(path) {
  bench <- rbindlist(lapply(names(jsonlite::fromJSON(path)), function(model) {
    list_obj <- jsonlite::fromJSON(path)[[model]]
    data.table(Model = model, AUC = as.numeric(list_obj$auc))
  }))
  transfer_auc <- bench[Model == "InsightGWAS (transfer)", AUC][1]
  setorder(bench, -AUC)
  bench[, Rank := .I]
  bench[, Delta_vs_transfer := transfer_auc - AUC]
  setcolorder(bench, c("Rank", "Model", "AUC", "Delta_vs_transfer"))
  bench[]
}

parse_ablation_table <- function(path) {
  abl <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  full_model_auc <- as.numeric(abl$full_model)
  features <- setdiff(names(abl), "full_model")
  tbl <- rbindlist(lapply(features, function(feature) {
    value <- abl[[feature]]
    data.table(
      Feature = feature,
      auc_without = as.numeric(value$auc_without),
      delta_auc = as.numeric(value$delta_auc)
    )
  }))
  setorder(tbl, -delta_auc, Feature)
  tbl[, Rank := .I]
  tbl[, Effect := fifelse(delta_auc > 0, "Performance decreased when removed",
    fifelse(delta_auc < 0, "Performance improved when removed", "No material change")
  )]
  ref <- data.table(Rank = 0L, Feature = "full_model", auc_without = full_model_auc, delta_auc = 0, Effect = "Reference model")
  rbindlist(list(ref, tbl), fill = TRUE)[]
}

parse_ldsc_tables <- function() {
  parse_h2 <- function(path, label) {
    lines <- readLines(path, warn = FALSE)
    h2 <- extract_pair(grep("Total Observed scale h2", lines, value = TRUE)[1])
    intercept <- extract_pair(grep("^Intercept:", lines, value = TRUE)[1])
    data.table(
      Analysis = label,
      Trait_1 = label,
      Trait_2 = NA_character_,
      Estimate = h2[1],
      SE = h2[2],
      P = NA_real_,
      Lambda_GC_1 = extract_numeric(lines, "^Lambda GC"),
      Mean_Chi2_1 = extract_numeric(lines, "^Mean Chi\\^2"),
      Intercept_1 = intercept[1],
      Intercept_SE_1 = intercept[2],
      Lambda_GC_2 = NA_real_,
      Mean_Chi2_2 = NA_real_,
      Intercept_2 = NA_real_,
      Intercept_SE_2 = NA_real_,
      Cross_trait_intercept = NA_real_,
      Cross_trait_intercept_SE = NA_real_
    )
  }

  parse_rg <- function(path) {
    lines <- readLines(path, warn = FALSE)
    h2_lines <- grep("Total Observed scale h2", lines, value = TRUE)
    lambda_lines <- grep("^Lambda GC", lines, value = TRUE)
    meanchi_lines <- grep("^Mean Chi\\^2", lines, value = TRUE)
    intercept_lines <- grep("^Intercept:", lines, value = TRUE)
    rg <- extract_pair(grep("^Genetic Correlation:", lines, value = TRUE)[1])
    data.table(
      Analysis = "SCLC-NSCLC rg",
      Trait_1 = "SCLC",
      Trait_2 = "NSCLC",
      Estimate = rg[1],
      SE = rg[2],
      P = extract_numeric(lines, "^P:"),
      Lambda_GC_1 = extract_numeric(lambda_lines[1], "."),
      Mean_Chi2_1 = extract_numeric(meanchi_lines[1], "."),
      Intercept_1 = extract_pair(intercept_lines[1])[1],
      Intercept_SE_1 = extract_pair(intercept_lines[1])[2],
      Lambda_GC_2 = extract_numeric(lambda_lines[2], "."),
      Mean_Chi2_2 = extract_numeric(meanchi_lines[2], "."),
      Intercept_2 = extract_pair(intercept_lines[2])[1],
      Intercept_SE_2 = extract_pair(intercept_lines[2])[2],
      Cross_trait_intercept = extract_pair(intercept_lines[3])[1],
      Cross_trait_intercept_SE = extract_pair(intercept_lines[3])[2]
    )
  }

  rbindlist(list(
    parse_h2(file.path(ldsc_dir, "sclc_h2.log"), "SCLC h2"),
    parse_h2(file.path(ldsc_dir, "nsclc_h2.log"), "NSCLC h2"),
    parse_rg(file.path(ldsc_dir, "sclc_nsclc_rg.log"))
  ), fill = TRUE)
}

parse_magma_sensitivity <- function() {
  schemes <- list(
    list(label = "Extended fix", file = file.path(magma_dir, "s11d_extended_fix.genes.out")),
    list(label = "Normalized weights", file = file.path(magma_dir, "s11d_normalized.genes.out")),
    list(label = "Rank weights", file = file.path(magma_dir, "s11d_rank.genes.out")),
    list(label = "Logit weights", file = file.path(magma_dir, "s11d_logit.genes.out"))
  )
  tbl <- rbindlist(lapply(schemes, function(scheme) {
    dt <- fread(scheme$file)
    dt[, SYMBOL := gene_map[as.character(GENE)]]
    dt[is.na(SYMBOL), SYMBOL := as.character(GENE)]
    top_idx <- which.min(dt$P)
    thr <- 0.05 / nrow(dt)
    data.table(
      Scheme = scheme$label,
      Genes_tested = nrow(dt),
      Bonferroni_threshold = thr,
      Bonferroni_significant_genes = sum(dt$P < thr, na.rm = TRUE),
      Top_gene = dt$SYMBOL[top_idx],
      Top_chr = dt$CHR[top_idx],
      Top_P = dt$P[top_idx],
      Top_ZSTAT = dt$ZSTAT[top_idx]
    )
  }))
  ref_n <- tbl[Scheme == "Extended fix", Bonferroni_significant_genes][1]
  ref_p <- tbl[Scheme == "Extended fix", Top_P][1]
  tbl[, Delta_sig_vs_reference := Bonferroni_significant_genes - ref_n]
  tbl[, Delta_topP_vs_reference := Top_P - ref_p]
  tbl[]
}

qc_tbl <- parse_qc_table(file.path(results_dir, "qc_report.txt"))
bench_tbl <- parse_benchmark_table(file.path(insight_data_dir, "benchmark_results.json"))
training_tbl <- parse_training_history(file.path(insight_data_dir, "training_histories.json"))
abl_tbl <- parse_ablation_table(file.path(insight_data_dir, "ablation_results.json"))
ldsc_tbl <- parse_ldsc_tables()
sensitivity_tbl <- parse_magma_sensitivity()

gene_long[, method := standardize_method(method)]
setorder(gene_long, method, P)

pathway_results[, pathway_id := VARIABLE]
pathway_results[, pathway_name := FULL_NAME]
pathway_members_top[, pathway_name := pathway]

wb <- createWorkbook()

styles <- list(
  title = createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold", halign = "center", valign = "center", fgFill = "#F2F2F2"),
  header = createStyle(fontName = "Times New Roman", fontSize = 10, textDecoration = "bold", halign = "center", valign = "center", fgFill = "#D9E2F3", border = "bottom", borderStyle = "thin"),
  text = createStyle(fontName = "Times New Roman", fontSize = 10, halign = "left", valign = "center"),
  alt = createStyle(fgFill = "#F7F9FC"),
  num = createStyle(fontName = "Times New Roman", fontSize = 10, halign = "right", valign = "center"),
  num3 = createStyle(fontName = "Times New Roman", fontSize = 10, halign = "right", valign = "center", numFmt = "0.000"),
  sci = createStyle(fontName = "Times New Roman", fontSize = 10, halign = "right", valign = "center", numFmt = "0.00E+00"),
  integer = createStyle(fontName = "Times New Roman", fontSize = 10, halign = "right", valign = "center", numFmt = "0"),
  gene = createStyle(fontName = "Consolas", fontSize = 10, textDecoration = "italic", halign = "left", valign = "center"),
  gold = createStyle(fgFill = "#FFF8DC"),
  wrap = createStyle(wrapText = TRUE)
)

set_sheet_widths <- function(sheet, dt) {
  widths <- vapply(names(dt), function(col) {
    vals <- c(col, as.character(dt[[col]]))
    vals[is.na(vals)] <- ""
    max(10, min(35, max(nchar(vals, type = "width"), na.rm = TRUE) + 2))
  }, numeric(1))
  setColWidths(wb, sheet, cols = seq_along(widths), widths = widths)
}

write_sheet <- function(sheet, title, dt, gene_cols = NULL, p_cols = NULL, num_cols = NULL, int_cols = NULL, highlight_rows = integer()) {
  dt <- copy(dt)
  logical_idx <- which(vapply(dt, is.logical, logical(1)))
  if (length(logical_idx) > 0) {
    for (j in logical_idx) {
      dt[[j]] <- fifelse(is.na(dt[[j]]), "", fifelse(dt[[j]], "Yes", "No"))
    }
  }

  addWorksheet(wb, sheet, gridLines = FALSE)

  writeData(wb, sheet, title, startCol = 1, startRow = 1, colNames = FALSE)
  mergeCells(wb, sheet, cols = 1:ncol(dt), rows = 1)
  addStyle(wb, sheet, styles$title, rows = 1, cols = 1:ncol(dt), gridExpand = TRUE)

  writeData(wb, sheet, dt, startRow = 3, startCol = 1, headerStyle = styles$header, withFilter = FALSE)
  addFilter(wb, sheet, row = 3, cols = 1:ncol(dt))

  if (nrow(dt) > 0) {
    data_rows <- 4:(3 + nrow(dt))
    addStyle(wb, sheet, styles$text, rows = data_rows, cols = 1:ncol(dt), gridExpand = TRUE, stack = TRUE)
    even_rows <- seq(5, 3 + nrow(dt), by = 2)
    if (length(even_rows) > 0) {
      addStyle(wb, sheet, styles$alt, rows = even_rows, cols = 1:ncol(dt), gridExpand = TRUE, stack = TRUE)
    }
  }

  if (!is.null(gene_cols) && nrow(dt) > 0) {
    cols <- match(gene_cols, names(dt), nomatch = 0)
    cols <- cols[cols > 0]
    if (length(cols) > 0) {
      addStyle(wb, sheet, styles$gene, rows = 4:(3 + nrow(dt)), cols = cols, gridExpand = TRUE, stack = TRUE)
    }
  }

  if (!is.null(int_cols) && nrow(dt) > 0) {
    cols <- match(int_cols, names(dt), nomatch = 0)
    cols <- cols[cols > 0]
    if (length(cols) > 0) {
      addStyle(wb, sheet, styles$integer, rows = 4:(3 + nrow(dt)), cols = cols, gridExpand = TRUE, stack = TRUE)
    }
  }

  if (!is.null(num_cols) && nrow(dt) > 0) {
    cols <- match(num_cols, names(dt), nomatch = 0)
    cols <- cols[cols > 0]
    if (length(cols) > 0) {
      addStyle(wb, sheet, styles$num3, rows = 4:(3 + nrow(dt)), cols = cols, gridExpand = TRUE, stack = TRUE)
    }
  }

  if (!is.null(p_cols) && nrow(dt) > 0) {
    cols <- match(p_cols, names(dt), nomatch = 0)
    cols <- cols[cols > 0]
    if (length(cols) > 0) {
      addStyle(wb, sheet, styles$sci, rows = 4:(3 + nrow(dt)), cols = cols, gridExpand = TRUE, stack = TRUE)
    }
  }

  numeric_cols <- which(vapply(dt, is.numeric, logical(1)))
  numeric_cols <- setdiff(numeric_cols, c(match(gene_cols, names(dt), nomatch = 0), match(p_cols, names(dt), nomatch = 0), match(num_cols, names(dt), nomatch = 0), match(int_cols, names(dt), nomatch = 0)))
  if (length(numeric_cols) > 0 && nrow(dt) > 0) {
    addStyle(wb, sheet, styles$num, rows = 4:(3 + nrow(dt)), cols = numeric_cols, gridExpand = TRUE, stack = TRUE)
  }

  if (length(highlight_rows) > 0) {
    rows <- highlight_rows[highlight_rows >= 1 & highlight_rows <= nrow(dt)] + 3
    if (length(rows) > 0) {
      addStyle(wb, sheet, styles$gold, rows = rows, cols = 1:ncol(dt), gridExpand = TRUE, stack = TRUE)
    }
  }

  addStyle(wb, sheet, styles$wrap, rows = 1:(3 + nrow(dt)), cols = 1:ncol(dt), gridExpand = TRUE, stack = TRUE)
  freezePane(wb, sheet, firstActiveRow = 4)
  set_sheet_widths(sheet, dt)
}

sanitize_xlsx_relationships <- function(path) {
  tmp_dir <- tempfile("xlsx_sanitize_")
  tmp_zip <- tempfile(fileext = ".xlsx")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(path, exdir = tmp_dir)

  rel_dir <- file.path(tmp_dir, "xl", "worksheets", "_rels")
  if (dir.exists(rel_dir)) {
    rel_files <- list.files(rel_dir, pattern = "\\.rels$", full.names = TRUE)
    for (f in rel_files) {
      xml <- paste(readLines(f, warn = FALSE), collapse = "")
      xml <- gsub('<Relationship[^>]+relationships/(drawing|vmlDrawing)[^>]*/>', "", xml)
      if (!grepl("<Relationships", xml, fixed = TRUE)) {
        xml <- '<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"/>'
      }
      xml <- gsub("//>", "/>", xml, fixed = TRUE)
      if (!grepl("</Relationships>", xml, fixed = TRUE) && !grepl("/>$", xml)) {
        xml <- paste0(xml, "</Relationships>")
      }
      writeLines(xml, f, useBytes = TRUE)
    }
  }

  sheet_dir <- file.path(tmp_dir, "xl", "worksheets")
  if (dir.exists(sheet_dir)) {
    sheet_files <- list.files(sheet_dir, pattern = "^sheet[0-9]+\\.xml$", full.names = TRUE)
    for (f in sheet_files) {
      xml <- paste(readLines(f, warn = FALSE), collapse = "")
      xml <- gsub("<drawing[^>]*/>", "", xml)
      xml <- gsub("<legacyDrawing[^>]*/>", "", xml)
      xml <- gsub("<legacyDrawingHF[^>]*/>", "", xml)
      writeLines(xml, f, useBytes = TRUE)
    }
  }

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(tmp_dir)
  files <- list.files(".", recursive = TRUE, all.files = TRUE, include.dirs = FALSE, no.. = TRUE)
  utils::zip(zipfile = tmp_zip, files = files, flags = "-qrX")
  file.copy(tmp_zip, path, overwrite = TRUE)
}

write_sheet(
  "Table S1",
  table_titles[1],
  rename_by_map(
    meta_leads[, .(CHR, POS, RSID, nearest_gene = nearest_gene_clean, P_meta, BETA_meta, SE_meta, locus_class)],
    c(
      CHR = "Chromosome",
      POS = "Position",
      RSID = "Lead Variant",
      nearest_gene = "Nearest Gene",
      P_meta = "Meta-analysis P Value",
      BETA_meta = "Meta-analysis Beta",
      SE_meta = "Meta-analysis SE",
      locus_class = "Locus Class"
    )
  ),
  gene_cols = "Nearest Gene",
  p_cols = "Meta-analysis P Value",
  num_cols = c("Meta-analysis Beta", "Meta-analysis SE"),
  int_cols = c("Chromosome", "Position"),
  highlight_rows = which(meta_leads$P_meta < 5e-8)
)

write_sheet(
  "Table S2",
  table_titles[2],
  rename_by_map(
    novel_leads[1:min(.N, 500), .(CHR = chr, POS = bpos, RSID, nearest_gene = label_gene, insightgwas_prob, P_meta, clump_p, clump_total)],
    c(
      CHR = "Chromosome",
      POS = "Position",
      RSID = "Lead Variant",
      nearest_gene = "Nearest Gene",
      insightgwas_prob = "InsightGWAS Probability",
      P_meta = "Meta-analysis P Value",
      clump_p = "Clump Lead P Value",
      clump_total = "Clump Size"
    )
  ),
  gene_cols = "Nearest Gene",
  p_cols = c("Meta-analysis P Value", "Clump Lead P Value"),
  num_cols = "InsightGWAS Probability",
  int_cols = c("Chromosome", "Position", "Clump Size"),
  highlight_rows = which(novel_leads$insightgwas_prob[1:min(.N, 500)] >= 0.999)
)

write_sheet(
  "Table S3",
  table_titles[3],
  rename_by_map(
    gene_long[, .(SYMBOL, CHR, method, NSNPS, ZSTAT, P, sig)],
    c(
      SYMBOL = "Gene Symbol",
      CHR = "Chromosome",
      method = "Method",
      NSNPS = "SNPs per Gene",
      ZSTAT = "Z Statistic",
      P = "P Value",
      sig = "Bonferroni Significant"
    )
  ),
  gene_cols = "Gene Symbol",
  p_cols = "P Value",
  num_cols = "Z Statistic",
  int_cols = c("Chromosome", "SNPs per Gene")
)

write_sheet(
  "Table S4",
  table_titles[4],
  rename_by_map(
    pathway_results[, .(pathway_id, pathway_name, Database, NGENES, BETA_STD, P, FDR)],
    c(
      pathway_id = "Pathway ID",
      pathway_name = "Pathway Name",
      Database = "Database",
      NGENES = "Genes in Set",
      BETA_STD = "Standardized Beta",
      P = "P Value",
      FDR = "FDR"
    )
  ),
  p_cols = c("P Value", "FDR"),
  num_cols = "Standardized Beta",
  int_cols = "Genes in Set",
  highlight_rows = which(pathway_results$FDR < 0.05)
)

write_sheet(
  "Table S5",
  table_titles[5],
  rename_by_map(
    pathway_members_top[, .(pathway_name, SYMBOL, CHR, NSNPS, ZSTAT, P)],
    c(
      pathway_name = "Pathway ID",
      SYMBOL = "Gene Symbol",
      CHR = "Chromosome",
      NSNPS = "SNPs per Gene",
      ZSTAT = "Z Statistic",
      P = "P Value"
    )
  ),
  gene_cols = "Gene Symbol",
  p_cols = "P Value",
  num_cols = "Z Statistic",
  int_cols = c("Chromosome", "SNPs per Gene")
)

write_sheet(
  "Table S6",
  table_titles[6],
  rename_by_map(
    candidate_tbl[, .(
      SYMBOL, CHR, candidate_group,
      meta_gws, meta_suggestive, best_meta_p,
      high_conf_ig, novel_clump, reported_gwas, max_prob,
      StdMAGMA_sig, StdMAGMA_p, eMAGMA_sig, eMAGMA_p,
      MAGMA_IG_sig, MAGMA_IG_p, eMAGMA_IG_sig, eMAGMA_IG_p,
      top_pathway, n_sig_gene, evidence_count, score
    )],
    c(
      SYMBOL = "Gene Symbol",
      CHR = "Chromosome",
      meta_gws = "Genome-wide Significant",
      meta_suggestive = "Suggestive Association",
      best_meta_p = "Best Meta-analysis P Value",
      high_conf_ig = "High-confidence InsightGWAS",
      novel_clump = "Novel Clump",
      reported_gwas = "Reported GWAS Support",
      max_prob = "Maximum InsightGWAS Probability",
      StdMAGMA_sig = "Standard MAGMA Significant",
      StdMAGMA_p = "Standard MAGMA P Value",
      eMAGMA_sig = "Lung eMAGMA Significant",
      eMAGMA_p = "Lung eMAGMA P Value",
      MAGMA_IG_sig = "MAGMA plus InsightGWAS Significant",
      MAGMA_IG_p = "MAGMA plus InsightGWAS P Value",
      eMAGMA_IG_sig = "eMAGMA plus InsightGWAS Significant",
      eMAGMA_IG_p = "eMAGMA plus InsightGWAS P Value",
      top_pathway = "Top Pathway Membership",
      n_sig_gene = "Significant Gene-level Methods",
      evidence_count = "Evidence Layer Count",
      score = "Integrated Score",
      candidate_group = "Candidate Group"
    )
  ),
  gene_cols = "Gene Symbol",
  p_cols = c(
    "Best Meta-analysis P Value",
    "Standard MAGMA P Value",
    "Lung eMAGMA P Value",
    "MAGMA plus InsightGWAS P Value",
    "eMAGMA plus InsightGWAS P Value"
  ),
  num_cols = c("Integrated Score", "Maximum InsightGWAS Probability"),
  int_cols = c("Chromosome", "Evidence Layer Count", "Significant Gene-level Methods"),
  highlight_rows = which(candidate_tbl$evidence_count >= 6)
)

write_sheet(
  "Table S7",
  table_titles[7],
  rename_by_map(
    qc_tbl,
    c(
      Category = "Section",
      Metric = "Metric",
      Value = "Value",
      Note = "Notes"
    )
  ),
  num_cols = "Value"
)

write_sheet(
  "Table S8",
  table_titles[8],
  rename_by_map(
    bench_tbl,
    c(
      Rank = "Rank",
      Model = "Model",
      AUC = "Validation AUC",
      Delta_vs_transfer = "Delta vs Transfer AUC"
    )
  ),
  num_cols = c("Validation AUC", "Delta vs Transfer AUC"),
  int_cols = "Rank",
  highlight_rows = 1
)

training_best_rows <- training_tbl[, .I[which.max(val_auc)], by = Phase]$V1
write_sheet(
  "Table S9",
  table_titles[9],
  rename_by_map(
    training_tbl,
    c(
      Phase = "Phase",
      Epoch = "Epoch",
      train_loss = "Train Loss",
      val_loss = "Validation Loss",
      train_acc = "Train Accuracy",
      val_acc = "Validation Accuracy",
      val_auc = "Validation AUC",
      best_val_auc_so_far = "Best Validation AUC So Far"
    )
  ),
  num_cols = c("Train Loss", "Validation Loss", "Train Accuracy", "Validation Accuracy", "Validation AUC", "Best Validation AUC So Far"),
  int_cols = "Epoch",
  highlight_rows = training_best_rows
)

write_sheet(
  "Table S10",
  table_titles[10],
  rename_by_map(
    abl_tbl,
    c(
      Rank = "Rank",
      Feature = "Feature",
      auc_without = "AUC Without Feature",
      delta_auc = "Delta AUC",
      Effect = "Interpretation"
    )
  ),
  num_cols = c("AUC Without Feature", "Delta AUC"),
  int_cols = "Rank",
  highlight_rows = which(abl_tbl$delta_auc > 0.001)
)

write_sheet(
  "Table S11",
  table_titles[11],
  rename_by_map(
    ldsc_tbl,
    c(
      Analysis = "Analysis",
      Trait_1 = "Trait 1",
      Trait_2 = "Trait 2",
      Estimate = "Estimate",
      SE = "SE",
      P = "P Value",
      Lambda_GC_1 = "Trait 1 Lambda GC",
      Mean_Chi2_1 = "Trait 1 Mean Chi^2",
      Intercept_1 = "Trait 1 Intercept",
      Intercept_SE_1 = "Trait 1 Intercept SE",
      Lambda_GC_2 = "Trait 2 Lambda GC",
      Mean_Chi2_2 = "Trait 2 Mean Chi^2",
      Intercept_2 = "Trait 2 Intercept",
      Intercept_SE_2 = "Trait 2 Intercept SE",
      Cross_trait_intercept = "Cross-trait Intercept",
      Cross_trait_intercept_SE = "Cross-trait Intercept SE"
    )
  ),
  p_cols = "P Value",
  num_cols = c("Estimate", "SE", "Trait 1 Lambda GC", "Trait 1 Mean Chi^2", "Trait 1 Intercept", "Trait 1 Intercept SE", "Trait 2 Lambda GC", "Trait 2 Mean Chi^2", "Trait 2 Intercept", "Trait 2 Intercept SE", "Cross-trait Intercept", "Cross-trait Intercept SE"),
  highlight_rows = which(ldsc_tbl$Analysis == "SCLC-NSCLC rg")
)

write_sheet(
  "Table S12",
  table_titles[12],
  rename_by_map(
    sensitivity_tbl,
    c(
      Scheme = "Weighting Scheme",
      Genes_tested = "Genes Tested",
      Bonferroni_threshold = "Bonferroni Threshold",
      Bonferroni_significant_genes = "Bonferroni-significant Genes",
      Top_gene = "Top Gene",
      Top_chr = "Top Gene Chromosome",
      Top_P = "Top Gene P Value",
      Top_ZSTAT = "Top Gene Z Statistic",
      Delta_sig_vs_reference = "Delta Significant Genes vs Reference",
      Delta_topP_vs_reference = "Delta Top P Value vs Reference"
    )
  ),
  gene_cols = "Top Gene",
  p_cols = c("Bonferroni Threshold", "Top Gene P Value"),
  num_cols = c("Top Gene Z Statistic", "Delta Top P Value vs Reference"),
  int_cols = c("Genes Tested", "Bonferroni-significant Genes", "Top Gene Chromosome", "Delta Significant Genes vs Reference"),
  highlight_rows = which(sensitivity_tbl$Scheme == "Extended fix")
)

write_sheet(
  "Table S13",
  table_titles[13],
  literature_tbl,
  gene_cols = "Gene Symbol",
  p_cols = "Best Gene-level P Value",
  int_cols = c("Chromosome", "Strict SCLC PubMed Hit Count", "Broad SCLC/abbrev Hit Count"),
  highlight_rows = which(literature_tbl$`Prior SCLC Paper Support` == "Yes")
)

write_sheet(
  "Table S14",
  table_titles[14],
  literature_summary_tbl,
  int_cols = c(
    "Bonferroni-significant Genes",
    "Genes with Prior SCLC Paper Support",
    "Genes without Prior SCLC Paper Support",
    "Added Genes versus Baseline",
    "Added Genes with Prior SCLC Paper Support",
    "Added Genes without Prior SCLC Paper Support"
  ),
  highlight_rows = which(literature_summary_tbl$Method %in% c("MAGMA + InsightGWAS", "eMAGMA + InsightGWAS"))
)

xlsx_path <- file.path(fig_dir, "Supplementary_Tables.xlsx")
saveWorkbook(wb, xlsx_path, overwrite = TRUE)
sanitize_xlsx_relationships(xlsx_path)

jsonlite::write_json(
  lapply(seq_along(table_titles), function(i) list(table = paste0("Table S", i), title = table_titles[i])),
  file.path(fig_dir, "Supplementary_Table_Titles.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
