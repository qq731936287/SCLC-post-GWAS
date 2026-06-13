#!/usr/bin/env Rscript
# Build the variant table for AlphaGenome from cTWAS high-PIP SNPs +
# GWAS-significant lead SNPs. Attach REF/ALT/chr/pos from the SCLC meta GWAS.
suppressPackageStartupMessages({ library(data.table) })

PROJECT  <- "/Volumes/Lenovo K122/SCLC"
FU       <- file.path(PROJECT, "followup_analysis")
CTWAS_TOP <- file.path(FU, "results/ctwas/sclc_ctwas_top_SNPs_by_PIP.tsv")
CTWAS_01  <- file.path(FU, "results/ctwas/sclc_ctwas_SNPs_PIP01.tsv")
GWAS     <- file.path(FU, "data/gwas/sclc_meta_for_ctwas.tsv.gz")
GWAS_SIG <- file.path(PROJECT, "results/meta_SCLC_significant.tsv")
OUT      <- file.path(FU, "handoff_windows/alphagenome/alphagenome_variants.tsv")

top <- fread(CTWAS_TOP)
cat("cTWAS top SNPs:", nrow(top), "\n")

# Also include any PIP>0.05 SNPs (may have novel signals)
p01 <- fread(CTWAS_01)
p01 <- unique(p01[susie_pip > 0.05], by = "id")

# Union of top-40 and >0.05 (dedupe by rsid, keeping max PIP)
uni <- rbindlist(list(top[, .(id, susie_pip, z, region_id, cs, run = "cTWAS_top40")],
                      p01[, .(id, susie_pip, z, region_id, cs, run = "cTWAS_PIP05")]),
                 fill = TRUE)
uni <- uni[, .SD[which.max(susie_pip)], by = id]

# Add GWAS-significant lead SNPs not already captured
sig <- fread(GWAS_SIG)
setorder(sig, P_meta)
sig_leads <- sig[, .SD[1], by = .(CHR, floor(POS/1e6))]  # crude 1Mb clump
extra_leads <- sig_leads[!RSID %in% uni$id][1:10]
if (nrow(extra_leads) > 0) {
    uni <- rbind(uni,
                 extra_leads[, .(id = RSID, susie_pip = NA_real_, z = NA_real_,
                                 region_id = NA_character_, cs = NA_character_,
                                 run = "GWAS_lead")],
                 fill = TRUE)
}

# Attach REF/ALT/chr/pos from meta GWAS
g <- fread(GWAS, select = c("id", "chr", "pos", "A1", "A2", "z", "p", "nearest_gene"))
u <- merge(uni[, .(id, ctwas_pip = susie_pip, ctwas_z = z,
                   ctwas_region = region_id, ctwas_cs = cs, source = run)],
           g, by = "id", all.x = TRUE)
# A1 = effect (ALT), A2 = other (REF)
u[, chrom := paste0("chr", chr)]
setnames(u, c("A1","A2"), c("alt","ref"))
setorder(u, -ctwas_pip, na.last = TRUE)

fwrite(u[, .(id, chrom, chr, pos, ref, alt,
             gwas_z = z, gwas_p = p, nearest_gene,
             ctwas_pip, ctwas_z, ctwas_region, ctwas_cs, source)],
       OUT, sep = "\t")

cat("Wrote", nrow(u), "variants to", OUT, "\n")
cat("Top 5:\n")
print(u[1:5, .(id, chrom, pos, ref, alt, ctwas_pip, nearest_gene, source)])
