#!/usr/bin/env Rscript
# Export cTWAS credible sets at the SNP level — the proper fine-mapping output
# (SuSiE CS shares PIP among LD-buddies, so a CS with sum_PIP>0.95 is a
# legitimate 95% credible set even when no single SNP has PIP>0.5).
suppressPackageStartupMessages({ library(data.table) })

FU <- "/Volumes/Lenovo K122/SCLC/followup_analysis"

for (runname in c("sclc_ctwas_gtex_test", "sclc_ctwas_gtex_core")) {
    f <- file.path(FU, "results/ctwas", paste0(runname, "_finemap_safe.csv"))
    if (!file.exists(f)) next
    cat("\n======", runname, "======\n")
    fp <- fread(f)

    # SuSiE credible-set summary (SNP-level)
    cs_snp <- fp[type == "SNP" & !is.na(cs) & cs != ""]
    summary_cs <- cs_snp[, .(n_snps  = .N,
                             sum_pip = sum(susie_pip, na.rm = TRUE),
                             max_pip = max(susie_pip, na.rm = TRUE),
                             top_snp = id[which.max(susie_pip)]),
                         by = .(region_id, cs)]
    setorder(summary_cs, -sum_pip)
    cat("\n-- SNP credible-set summary --\n")
    print(summary_cs)

    # Include the "effectively fine-mapped" SNPs even without CS (PIP >= 0.5)
    orphan_hi <- fp[type == "SNP" & is.na(cs) & susie_pip >= 0.2]
    cat("\n-- High-PIP SNPs NOT in any CS (SuSiE quirk) --\n")
    setorder(orphan_hi, -susie_pip)
    print(orphan_hi[, .(id, z, susie_pip, region_id, cs)])

    # Save all CS members (proper fine-mapping credible set SNPs)
    members <- cs_snp[, .(id, z, susie_pip, region_id, cs)]
    setorder(members, region_id, cs, -susie_pip)
    out1 <- file.path(FU, "results/ctwas",
                      paste0(runname, "_SNP_credible_set_members.tsv"))
    fwrite(members, out1, sep = "\t")

    out2 <- file.path(FU, "results/ctwas",
                      paste0(runname, "_SNP_credible_set_summary.tsv"))
    fwrite(summary_cs, out2, sep = "\t")
    cat("Wrote:\n ", out1, "\n ", out2, "\n")
}
