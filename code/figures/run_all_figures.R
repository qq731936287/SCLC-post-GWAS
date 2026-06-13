source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/00_packages_and_theme.R")

targets <- c(
  "Figure_1.pdf", "Figure_1.tif",
  "Figure_2.pdf", "Figure_2.tif",
  "Figure_3.pdf", "Figure_3.tif",
  "Figure_4.pdf", "Figure_4.tif",
  "Figure_5.pdf", "Figure_5.tif",
  "Figure_6.pdf", "Figure_6.tif",
  "Figure_Legends.docx",
  "Figure_Legends_spec.json",
  "Supplementary_Tables.xlsx",
  "Methods_Graphics.txt"
)
unlink(file.path(fig_dir, targets), force = TRUE)

source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/01_prepare_master_data.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/02_figure_1_meta_panorama.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/03_figure_2_insight_atlas.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/04_figure_3_novel_locus_atlas.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/05_figure_4_magma_heatmap.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/06_figure_5_pathway_wiring.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/07_figure_6_evidence_map.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/08_build_supplementary_tables.R")
source("/Volumes/Lenovo K122/SCLC/scripts/publication_figures_v2/09_build_figure_legends.R")
