#!/usr/bin/env Rscript
# Define candidate loci for fine-mapping (easyfinemap) and AlphaGenome scoring.
# A "locus" = ±1 Mb window around the lead SNP of each independent signal.
#
# Two loci sources:
#   (A) GWAS lead SNPs from genome-wide significant table (LD-clumped at 1 Mb)
#   (B) Gene-anchored windows for T1/T2 priority genes (using TSS ± 1 Mb)
suppressPackageStartupMessages({
    library(data.table)
})

PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FOLLOWUP <- file.path(PROJECT, "followup_analysis")
GWAS     <- file.path(FOLLOWUP, "data/gwas/sclc_meta_for_ctwas.tsv.gz")
SIG_GWAS <- file.path(PROJECT, "results/meta_SCLC_significant.tsv")
GENES    <- fread(file.path(FOLLOWUP, "data/gene_lists/sclc_positive_genes_master.tsv"))
OUT      <- file.path(FOLLOWUP, "handoff_windows/loci")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

WIN <- 1e6  # ±1 Mb

# (A) GWAS-led loci ---------------------------------------------------------
sig <- fread(SIG_GWAS)
sig <- sig[order(P_meta)]

clump_1mb <- function(dt) {
    out <- dt[0]
    for (i in seq_len(nrow(dt))) {
        if (nrow(out) == 0) { out <- rbind(out, dt[i]); next }
        same_chr <- out[CHR == dt$CHR[i]]
        if (nrow(same_chr) == 0 || all(abs(same_chr$POS - dt$POS[i]) > WIN))
            out <- rbind(out, dt[i])
    }
    out
}
A <- clump_1mb(sig)
A[, source := "GWAS_lead"]
A[, locus_id := paste0("L_GWAS_", sprintf("%02d", seq_len(.N)))]
A[, start := pmax(1, POS - WIN)]
A[, end   := POS + WIN]
A_out <- A[, .(locus_id, source, CHR, lead_pos = POS, lead_rsid = RSID,
               lead_p = P_meta, nearest_gene, start, end)]

# (B) Gene-anchored loci for T1/T2 genes (need start coords) ----------------
prio <- GENES[tier %in% c("T1_core", "T2_multi", "T2_locus_only", "T3_MHC")]
prio <- prio[!is.na(CHR) & !is.na(START) & !is.na(STOP)]
prio[, locus_id := paste0("L_GENE_", sprintf("%02d_", seq_len(.N)), SYMBOL)]
prio[, lead_pos := round((START + STOP) / 2)]
prio[, start := pmax(1, START - WIN)]
prio[, end   := STOP  + WIN]
B_out <- prio[, .(locus_id, source = "Gene_window", CHR, lead_pos,
                  lead_rsid = NA_character_, lead_p = NA_real_,
                  nearest_gene = SYMBOL, start, end)]

loci <- unique(rbind(A_out, B_out, fill = TRUE))
setorder(loci, CHR, lead_pos)
fwrite(loci, file.path(OUT, "loci_definition.tsv"), sep = "\t")

cat("Defined ", nrow(loci), " loci (",
    nrow(A_out), " GWAS, ", nrow(B_out), " gene-anchored).\n", sep = "")

# Per-locus extracted sumstats ------------------------------------------------
cat("\nExtracting per-locus sumstats from ", GWAS, " ...\n", sep = "")
g <- fread(GWAS)
setkey(g, chr, pos)
written <- 0
for (i in seq_len(nrow(loci))) {
    l <- loci[i]
    sub <- g[.(l$CHR), nomatch = 0L][pos >= l$start & pos <= l$end]
    if (nrow(sub) == 0) next
    out_path <- file.path(OUT, paste0(l$locus_id, ".sumstats.tsv"))
    fwrite(sub[, .(chrom = paste0("chr", chr), chr, pos, snp = id,
                   ref = A2, alt = A1, beta = z * 0,    # beta unknown; downstream uses z
                   se = 0, z, p, n, nearest_gene)],
           out_path, sep = "\t")
    written <- written + 1
}
cat("Wrote ", written, "/", nrow(loci), " per-locus sumstats files.\n", sep = "")

# Build a combined sample-size + z table (for AlphaGenome) -------------------
all_lead <- loci[, .(locus_id, CHR, lead_pos, lead_rsid, lead_p,
                     start, end, nearest_gene)]
fwrite(all_lead, file.path(OUT, "loci_with_lead.tsv"), sep = "\t")

cat("\nDone. Files in:", OUT, "\n")
