#!/usr/bin/env Rscript
# Integrate the four follow-up methods into a single tier table:
#   * cTWAS (gene_pips, susie_pip per cell-type)
#   * scTenifoldKnk (KO-DE rank per perturbation, hub centrality)
#   * easyfinemap (cross-method credible-set support per locus)
#   * AlphaGenome (max regulatory delta per variant -> assigned to nearest gene)
#
# Output: results/integration/sclc_followup_master.tsv  +  .xlsx
suppressPackageStartupMessages({
    library(data.table)
    library(openxlsx)
    library(RSQLite)
})

PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FU       <- file.path(PROJECT, "followup_analysis")
OUT      <- file.path(FU, "results/integration")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

genes <- fread(file.path(FU, "data/gene_lists/sclc_positive_genes_master.tsv"))

# ── A. cTWAS results ─────────────────────────────────────────────────────────
ctwas_pip <- function(outname) {
    f <- file.path(FU, "results/ctwas", paste0(outname, "_gene_pips.csv"))
    if (!file.exists(f)) return(NULL)
    pip <- fread(f)
    # Map ENSG to gene symbol via UNION of all available mashr DBs
    db_files <- list.files(file.path(FU, "data/predictdb_gtex_v8"),
                           pattern = "^mashr_.*\\.db$", full.names = TRUE)
    map <- rbindlist(lapply(db_files, function(db) {
        con <- dbConnect(SQLite(), db); on.exit(dbDisconnect(con))
        as.data.table(dbGetQuery(con, "SELECT gene, genename FROM extra"))
    }), fill = TRUE)
    map <- unique(map, by = "gene")
    map[, ensg := sub("\\..*", "", gene)]
    pip[, ensg := sub("\\..*", "", molecular_id)]
    pip[, SYMBOL := map$genename[match(ensg, map$ensg)]]
    pip[, .(SYMBOL, ctwas_pip = combined_pip,
            ctwas_cs = combined_cs_id, ctwas_run = outname)]
}

# Try test then core
ct1 <- ctwas_pip("sclc_ctwas_gtex_test")
ct2 <- ctwas_pip("sclc_ctwas_gtex_core")
ctwas_all <- if (is.null(ct1) && is.null(ct2)) {
    NULL
} else if (is.null(ct2)) {
    ct1
} else if (is.null(ct1)) {
    ct2
} else {
    rbindlist(list(ct1, ct2), fill = TRUE)
}
if (!is.null(ctwas_all)) {
    ctwas_best <- ctwas_all[, .(ctwas_pip = max(ctwas_pip, na.rm = TRUE),
                                ctwas_cs  = paste(unique(ctwas_cs), collapse = "|"),
                                ctwas_run = paste(unique(ctwas_run), collapse = "|")),
                            by = SYMBOL]
}

# ── B. scTenifoldKnk ─────────────────────────────────────────────────────────
sctk <- function() {
    f <- file.path(FU, "results/sctenifoldknk/knk_combined_diffRegulation.tsv")
    if (!file.exists(f)) return(NULL)
    x <- fread(f)
    sig <- x[!is.na(p.adj) & p.adj < 0.10]
    hub <- sig[, .(sctk_hub_n = .N), by = gene]
    setnames(hub, "gene", "SYMBOL")
    self <- x[gene == ko_gene, .(SYMBOL = ko_gene,
                                 sctk_self_p = pmin(p.adj, na.rm = TRUE))]
    merge(hub, self, by = "SYMBOL", all = TRUE)
}

# ── C. easyfinemap (Win-side, may be empty initially) ────────────────────────
finemap <- function() {
    base <- file.path(FU, "results/easyfinemap")
    if (!dir.exists(base)) return(NULL)
    files <- list.files(base, recursive = TRUE,
                        pattern = "credible.*\\.tsv$", full.names = TRUE)
    if (length(files) == 0) return(NULL)
    rl <- lapply(files, function(f) {
        d <- tryCatch(fread(f), error = function(e) NULL)
        if (is.null(d)) return(NULL)
        m <- regmatches(f, regexpr("L_[A-Z_0-9]+", f))
        d[, locus := m]; d
    })
    rbindlist(rl, fill = TRUE)
}

# ── D. AlphaGenome (SNP-level regulatory predictions) ────────────────────────
ag <- function() {
    s <- file.path(FU, "results/alphagenome/summary.tsv")
    if (!file.exists(s)) return(NULL)
    x <- fread(s)
    eff_cols <- grep("_max_abs$", names(x), value = TRUE)
    x[, overall_max_abs := apply(.SD, 1, max, na.rm = TRUE), .SDcols = eff_cols]
    # Per nearest_gene: take max
    x[, nearest_gene := sub(",.*", "", nearest_gene)]  # first gene only
    x_gene <- x[, .(ag_max_snp = id[which.max(overall_max_abs)],
                    ag_max_chip_tf = max(CHIP_TF_max_abs, na.rm = TRUE),
                    ag_max_dnase   = max(DNASE_max_abs,   na.rm = TRUE),
                    ag_max_atac    = max(ATAC_max_abs,    na.rm = TRUE),
                    ag_max_cage    = max(CAGE_max_abs,    na.rm = TRUE),
                    ag_max_overall = max(overall_max_abs, na.rm = TRUE)),
                by = .(SYMBOL = nearest_gene)]
    x_gene
}

cat("Aggregating ...\n")
tab <- copy(genes)
if (exists("ctwas_best") && !is.null(ctwas_best)) {
    tab <- merge(tab, ctwas_best, by = "SYMBOL", all.x = TRUE)
}
sctk_dt <- sctk()
if (!is.null(sctk_dt)) {
    tab <- merge(tab, sctk_dt, by = "SYMBOL", all.x = TRUE)
}

ag_dt <- ag()
if (!is.null(ag_dt)) {
    tab <- merge(tab, ag_dt, by = "SYMBOL", all.x = TRUE)
}

# Tier counter
tab[, evidence_n := 0L]
if ("ctwas_pip" %in% names(tab))
    tab[!is.na(ctwas_pip)   & ctwas_pip > 0.5, evidence_n := evidence_n + 1L]
if ("sctk_hub_n" %in% names(tab))
    tab[!is.na(sctk_hub_n)  & sctk_hub_n  >= 3, evidence_n := evidence_n + 1L]
if ("sctk_self_p" %in% names(tab))
    tab[!is.na(sctk_self_p) & sctk_self_p < 0.10, evidence_n := evidence_n + 1L]
if ("ag_max_chip_tf" %in% names(tab))
    tab[!is.na(ag_max_chip_tf) & ag_max_chip_tf > 0.15, evidence_n := evidence_n + 1L]

setorder(tab, -evidence_n, tier, -hit_n, na.last = TRUE)
fwrite(tab, file.path(OUT, "sclc_followup_master.tsv"), sep = "\t")

# Add cTWAS-only top 50 (genes not in priority list but with PIP>0.8)
if (!is.null(ctwas_all)) {
    new_hits <- ctwas_all[ctwas_pip > 0.5 & !is.na(SYMBOL) & !(SYMBOL %in% tab$SYMBOL)]
    setorder(new_hits, -ctwas_pip)
    fwrite(new_hits, file.path(OUT, "sclc_ctwas_novel_hits_PIP05.tsv"), sep = "\t")
    cat("Novel cTWAS hits (PIP>0.5, not in priority gene set):", nrow(new_hits), "\n")
}

# xlsx export
wb <- createWorkbook()
addWorksheet(wb, "priority_genes")
writeData(wb, "priority_genes", tab)
if (exists("new_hits")) {
    addWorksheet(wb, "ctwas_novel_PIP05")
    writeData(wb, "ctwas_novel_PIP05", new_hits)
}
saveWorkbook(wb, file.path(OUT, "sclc_followup_master.xlsx"), overwrite = TRUE)

cat("Wrote:\n  ", file.path(OUT, "sclc_followup_master.tsv"),
    "\n  ", file.path(OUT, "sclc_followup_master.xlsx"), "\n")
print(tab[, .N, by = evidence_n])
