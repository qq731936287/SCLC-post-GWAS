source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

legend_spec <- list(
  list(
    figure = 1,
    blocks = list(
      list(text = "Genome-wide association landscape from the fixed-effects SCLC meta-analysis. "),
      list(text = "The main track plots cumulative autosomal position against "),
      list(text = "-log10("),
      list(text = "P", italic = TRUE),
      list(text = ")"),
      list(text = " from the McKay 2017 plus FinnGen R12 analysis, with dashed lines marking the genome-wide and suggestive thresholds. "),
      list(text = "Lead loci were labeled after 500-kb clustering and were dominated by "),
      list(text = "CHRNA5", italic = TRUE),
      list(text = "/"),
      list(text = "CHRNA3", italic = TRUE),
      list(text = "/"),
      list(text = "IREB2", italic = TRUE),
      list(text = " at 15q25. "),
      list(text = "The lower track summarizes per-bin variant density and signal burden across chromosomes. "),
      list(text = "Genome-wide significance was defined as "),
      list(text = "P", italic = TRUE),
      list(text = " < 5 x 10^-8 and suggestive significance as "),
      list(text = "P", italic = TRUE),
      list(text = " < 1 x 10^-5. "),
      list(text = "n = 9,266,091 variants.")
    )
  ),
  list(
    figure = 2,
    blocks = list(
      list(text = "Chromosome-scale InsightGWAS prioritization atlas across SCLC loci. "),
      list(text = "Chromosome bodies encode the 5-Mb density of non-genome-wide variants with InsightGWAS probability >= 0.95, with warmer fills indicating bins enriched for model-prioritized loci. "),
      list(text = "Markers distinguish established SCLC lead loci, reported high-confidence loci, and novel high-confidence loci after variant-level deduplication and RSID-aware clump-lead matching. "),
      list(text = "The embedded magnified window highlights the 15q25 core locus and shows local meta-analysis significance, InsightGWAS-prioritized variants, and nearby gene models. "),
      list(text = "High-confidence prioritization was defined as InsightGWAS probability >= 0.99.")
    )
  ),
  list(
    figure = 3,
    blocks = list(
      list(text = "Integrated evidence atlas for prioritized non-genome-wide SCLC loci. "),
      list(text = "Rows are grouped into convergent loci, function-rich loci, and prediction-priority loci selected from clumped high-confidence InsightGWAS signals. "),
      list(text = "The association block summarizes meta-analysis significance, clump size, and local sub-threshold support, and the prediction block summarizes InsightGWAS probability and overlap with previously reported GWAS evidence. "),
      list(text = "The functional block summarizes lung "),
      list(text = "eQTL", italic = TRUE),
      list(text = ", "),
      list(text = "mQTL", italic = TRUE),
      list(text = ", open chromatin, footprint, ENCODE, and TFBS support, whereas the downstream support block marks gene-level or pathway support from standard MAGMA, lung "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = ", MAGMA plus InsightGWAS, and "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = " plus InsightGWAS. "),
      list(text = "High-confidence prioritization was defined as InsightGWAS probability >= 0.99.")
    )
  ),
  list(
    figure = 4,
    blocks = list(
      list(text = "Circular gene-level convergence atlas across four MAGMA frameworks. "),
      list(text = "Circular tracks display gene-level evidence from standard MAGMA, lung "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = ", MAGMA plus InsightGWAS, and "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = " plus InsightGWAS across the autosomes. "),
      list(text = "Radial fill encodes "),
      list(text = "-log10(P)", italic = TRUE),
      list(text = ", white stars indicate method-specific Bonferroni significance, and the center panel summarizes the distributional shift between each baseline method and its InsightGWAS-augmented counterpart. "),
      list(text = "Bonferroni-significant gene counts were 7 for standard MAGMA, 13 for lung "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = ", 40 for MAGMA plus InsightGWAS, and 16 for "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = " plus InsightGWAS.")
    )
  ),
  list(
    figure = 5,
    blocks = list(
      list(text = "Clustered pathway enrichment atlas for the MAGMA plus InsightGWAS gene-set analysis. "),
      list(text = "Horizontal bars show "),
      list(text = "-log10(P)", italic = TRUE),
      list(text = " for the highest-ranked pathways, with bar color indicating pathway database family and a dashed vertical line marking the Bonferroni threshold. "),
      list(text = "A left dendrogram groups pathways by their four-method significance profiles, and the right rounded-rectangle heatmap summarizes method-specific "),
      list(text = "-log10(P)", italic = TRUE),
      list(text = " across standard MAGMA, lung "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = ", MAGMA plus InsightGWAS, and "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = " plus InsightGWAS. "),
      list(text = "Stars denote pathway-level significance tiers (* "),
      list(text = "P", italic = TRUE),
      list(text = " < 1 x 10^-3, ** "),
      list(text = "P", italic = TRUE),
      list(text = " < 1 x 10^-4, *** "),
      list(text = "P", italic = TRUE),
      list(text = " < 1 x 10^-5, **** "),
      list(text = "P", italic = TRUE),
      list(text = " < 1 x 10^-6).")
    )
  ),
  list(
    figure = 6,
    blocks = list(
      list(text = "Integrated evidence atlas for the highest-priority SCLC candidate genes. "),
      list(text = "Rows are grouped into core convergent genes, multi-layer supported genes, and InsightGWAS-priority candidates. "),
      list(text = "Columns encode association evidence, InsightGWAS prioritization, gene-level significance from standard MAGMA, lung "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = ", MAGMA plus InsightGWAS, and "),
      list(text = "eMAGMA", italic = TRUE),
      list(text = " plus InsightGWAS, and pathway membership. "),
      list(text = "Rounded-rectangle tiles indicate whether a candidate gene is supported by each evidence layer, while side annotations summarize chromosome, evidence-layer count, maximum InsightGWAS probability, and integrated ranking score. "),
      list(text = "Candidates were ranked from a composite score derived from evidence-layer count, maximum InsightGWAS probability, and meta-analysis significance.")
    )
  )
)

jsonlite::write_json(legend_spec, file.path(fig_dir, "Figure_Legends_spec.json"), pretty = TRUE, auto_unbox = TRUE)
system2("python3", shQuote(file.path(base_dir, "scripts", "publication_figures_v2", "build_figure_legends.py")))

methods_lines <- c(
  "Publication-grade figures were regenerated from raw SCLC meta-analysis, InsightGWAS, MAGMA, pathway, and LDSC result files without re-running association tests or model training.",
  "Variant-level figures used per-position deduplication keyed by varid, with ties resolved by higher InsightGWAS probability, lower meta-analysis P value, and larger absolute meta-analysis beta.",
  "Figure 1 used a long-format Manhattan panorama with a secondary density and signal-burden track, and Figure 2 used an ideogram atlas modeled on the local chromosome reference with 5-Mb prioritization-density overlays and marker-coded lead loci.",
  "Figure 3 used a rounded-rectangle locus evidence atlas summarizing association, prediction, functional annotation, and downstream MAGMA/eMAGMA support for prioritized non-genome-wide loci; Figure 4 used a circular gene-level convergence atlas; Figure 5 used a clustered enrichment bar chart with a four-method rounded-rectangle pathway profile panel; and Figure 6 used an annotation-rich rounded-rectangle candidate-gene evidence atlas.",
  "All figures were exported as vector PDF and 600 dpi TIFF with white backgrounds and Arial-family typography; legends were written to DOCX, and supplementary tables were formatted in a unified XLSX workbook."
)
writeLines(methods_lines, file.path(fig_dir, "Methods_Graphics.txt"))
