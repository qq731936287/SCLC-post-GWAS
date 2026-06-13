options(stringsAsFactors = FALSE)

ensure_packages <- function() {
  cran_pkgs <- c(
    "data.table", "ggplot2", "ggrepel", "patchwork", "openxlsx", "jsonlite",
    "RIdeogram", "rsvg", "png", "cowplot"
  )
  bioc_pkgs <- c("ComplexHeatmap", "circlize")

  for (pkg in cran_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }

  missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_bioc) > 0) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager", repos = "https://cloud.r-project.org")
    }
    BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
  }

  invisible(TRUE)
}

ensure_packages()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(openxlsx)
  library(RIdeogram)
  library(rsvg)
  library(png)
  library(cowplot)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

set.seed(42)

base_dir <- "/Volumes/Lenovo K122/SCLC"
data_dir <- file.path(base_dir, "Data")
results_dir <- file.path(base_dir, "results")
insight_dir <- file.path(base_dir, "insightgwas")
insight_data_dir <- file.path(insight_dir, "data")
magma_dir <- file.path(insight_dir, "magma")
ldsc_dir <- file.path(insight_dir, "ldsc")
fig_dir <- file.path(base_dir, "figures")
cache_dir <- file.path(base_dir, "scripts", "publication_figures_v2", "cache")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

theme_pub <- function(base_size = 8.5) {
  theme_bw(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E7E7E7", linewidth = 0.22),
      panel.border = element_rect(color = "#222222", linewidth = 0.5),
      axis.title = element_text(size = base_size + 0.4, color = "#111111"),
      axis.text = element_text(size = base_size - 0.4, color = "#111111"),
      axis.ticks = element_line(color = "#222222", linewidth = 0.3),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, face = "bold"),
      legend.title = element_text(size = base_size - 0.1, face = "bold"),
      legend.text = element_text(size = base_size - 0.5),
      plot.margin = margin(4, 4, 4, 4)
    )
}

short_wrap <- function(x, width = 28) {
  vapply(
    x,
    function(one) paste(strwrap(one, width = width), collapse = "\n"),
    character(1)
  )
}

clean_gene_label <- function(x) {
  x <- fifelse(is.na(x) | x == "", "Unannotated", x)
  x <- sub(",.*$", "", x)
  x <- sub(";.*$", "", x)
  x
}

db_from_pathway <- function(x) {
  fifelse(
    grepl("^WP_", x), "WikiPathways",
    fifelse(
      grepl("^REACTOME_", x), "Reactome",
      fifelse(
        grepl("^GOBP_", x), "GO:BP",
        fifelse(
          grepl("^GOCC_", x), "GO:CC",
          fifelse(grepl("^GOMF_", x), "GO:MF", "Other")
        )
      )
    )
  )
}

add_cumulative_position <- function(dt, chr_col = "CHR", pos_col = "POS") {
  chr_info <- unique(dt[, .(CHR = get(chr_col))])
  setorder(chr_info, CHR)
  chr_lengths <- dt[, .(chr_len = max(get(pos_col), na.rm = TRUE)), by = chr_col]
  setnames(chr_lengths, chr_col, "CHR")
  setorder(chr_lengths, CHR)
  chr_lengths[, offset := c(0, cumsum(as.numeric(chr_len))[-.N])]
  out <- merge(copy(dt), chr_lengths, by = "CHR", all.x = TRUE, sort = FALSE)
  out[, cum_pos := get(pos_col) + offset]
  list(data = out, chr_info = chr_lengths)
}

cluster_leads <- function(dt, p_col = "P_meta", chr_col = "CHR", pos_col = "POS", threshold = 1e-5, window_bp = 5e5) {
  x <- copy(dt[get(p_col) < threshold])
  if (nrow(x) == 0) {
    return(x)
  }
  setorderv(x, cols = c(chr_col, pos_col))
  x[, locus_gap := c(TRUE, diff(get(pos_col)) > window_bp), by = chr_col]
  x[, locus_id := cumsum(as.numeric(locus_gap)), by = chr_col]
  leads <- x[, .SD[which.min(get(p_col))], by = c(chr_col, "locus_id")]
  leads[, nearest_gene_clean := clean_gene_label(nearest_gene)]
  if (chr_col != "CHR") {
    setnames(leads, chr_col, "CHR")
  }
  leads
}

parse_pathway_results <- function(path) {
  rows <- list()
  con <- file(path, "r")
  on.exit(close(con), add = TRUE)
  while (length(line <- readLines(con, n = 1, warn = FALSE)) > 0) {
    if (startsWith(line, "#") || startsWith(line, "VARIABLE") || trimws(line) == "") {
      next
    }
    parts <- strsplit(trimws(line), "\\s+")[[1]]
    if (length(parts) < 8) {
      next
    }
    rows[[length(rows) + 1L]] <- list(
      VARIABLE = parts[1],
      TYPE = parts[2],
      NGENES = as.integer(parts[3]),
      BETA = as.numeric(parts[4]),
      BETA_STD = as.numeric(parts[5]),
      SE = as.numeric(parts[6]),
      P = as.numeric(parts[7]),
      FULL_NAME = paste(parts[8:length(parts)], collapse = " ")
    )
  }
  out <- rbindlist(rows, fill = TRUE)
  out <- out[TYPE == "SET"]
  out[, FDR := p.adjust(P, method = "BH")]
  out[, Database := db_from_pathway(VARIABLE)]
  out[, Label := short_wrap(gsub("_", " ", FULL_NAME), width = 34)]
  out[]
}

parse_pathway_gene_members <- function(path, gene_map) {
  rows <- list()
  set_name <- NA_character_
  con <- file(path, "r")
  on.exit(close(con), add = TRUE)

  while (length(line <- readLines(con, n = 1, warn = FALSE)) > 0) {
    line <- trimws(line)
    if (grepl("^# _SET[0-9]+_ +VARIABLE =", line)) {
      set_name <- sub("^# (_SET[0-9]+_) +VARIABLE = (.+) \\(set\\)$", "\\2", line)
      next
    }
    if (grepl("^_SET[0-9]+_\\s+GENE\\s+", line) || line == "") {
      next
    }
    if (!grepl("^_SET[0-9]+_", line)) {
      next
    }
    parts <- strsplit(line, "\\s+")[[1]]
    if (length(parts) < 10 || is.na(set_name)) {
      next
    }
    gene_id <- suppressWarnings(as.numeric(parts[2]))
    if (is.na(gene_id)) {
      next
    }
    rows[[length(rows) + 1L]] <- list(
      pathway = set_name,
      GENE = gene_id,
      CHR = as.integer(parts[3]),
      START = as.numeric(parts[4]),
      STOP = as.numeric(parts[5]),
      NSNPS = as.integer(parts[6]),
      NPARAM = as.integer(parts[7]),
      N = as.numeric(parts[8]),
      ZSTAT = as.numeric(parts[9]),
      P = as.numeric(parts[10]),
      SYMBOL = gene_map[as.character(gene_id)]
    )
  }

  out <- rbindlist(rows, fill = TRUE)
  out[, SYMBOL := fifelse(is.na(SYMBOL), as.character(GENE), SYMBOL)]
  out[]
}

open_graphics_device <- function(file, width, height, type = c("pdf", "png")) {
  type <- match.arg(type)
  if (type == "pdf") {
    grDevices::cairo_pdf(file = file, width = width, height = height, bg = "white", family = "Arial")
  } else {
    grDevices::png(
      filename = file,
      width = width,
      height = height,
      units = "in",
      res = 600,
      bg = "white",
      type = "cairo-png",
      pointsize = 8
    )
  }
}

convert_png_to_tiff <- function(png_path, tif_path) {
  if (nzchar(Sys.which("sips"))) {
    system2(
      "sips",
      args = c(
        "-s", "format", "tiff",
        "-s", "dpiWidth", "600",
        "-s", "dpiHeight", "600",
        shQuote(png_path),
        "--out", shQuote(tif_path)
      ),
      stdout = FALSE,
      stderr = FALSE
    )
  } else {
    stop("Cannot convert PNG to TIFF because `sips` is unavailable.")
  }
}

export_gg <- function(plot, name, width, height) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  tif_path <- file.path(fig_dir, paste0(name, ".tif"))

  ggsave(pdf_path, plot = plot, width = width, height = height, units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggsave(png_path, plot = plot, width = width, height = height, units = "in", dpi = 600, bg = "white")
  convert_png_to_tiff(png_path, tif_path)
  unlink(png_path)
}

export_grid_plot <- function(draw_fun, name, width, height) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  tif_path <- file.path(fig_dir, paste0(name, ".tif"))

  open_graphics_device(pdf_path, width, height, "pdf")
  grid::grid.newpage()
  draw_fun()
  dev.off()

  open_graphics_device(png_path, width, height, "png")
  grid::grid.newpage()
  draw_fun()
  dev.off()

  convert_png_to_tiff(png_path, tif_path)
  unlink(png_path)
}

add_white_background_to_svg <- function(svg_path) {
  txt <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
  if (!grepl("codex_white_bg", txt, fixed = TRUE)) {
    txt <- sub(
      "(<svg[^>]*>)",
      "\\1<rect id=\"codex_white_bg\" x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"white\"/>",
      txt
    )
    writeLines(txt, svg_path)
  }
  invisible(svg_path)
}

crop_svg_canvas <- function(svg_path, xmin, ymin, width, height) {
  txt <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
  txt <- sub(
    "<svg id=\"svg\" width=\"[^\"]+\" height=\"[^\"]+\">",
    sprintf(
      "<svg id=\"svg\" width=\"%s\" height=\"%s\" viewBox=\"%s %s %s %s\">",
      width, height, xmin, ymin, width, height
    ),
    txt
  )
  writeLines(txt, svg_path)
  invisible(svg_path)
}

export_svg_plot <- function(svg_path, name, png_width = 5100, png_height = 7200) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  tif_path <- file.path(fig_dir, paste0(name, ".tif"))
  rsvg_convert <- Sys.which("rsvg-convert")
  if (!nzchar(rsvg_convert) && file.exists("/opt/homebrew/bin/rsvg-convert")) {
    rsvg_convert <- "/opt/homebrew/bin/rsvg-convert"
  }

  add_white_background_to_svg(svg_path)
  unlink(c(pdf_path, png_path, tif_path), force = TRUE)
  if (nzchar(rsvg_convert)) {
    pdf_cmd <- paste(
      shQuote(rsvg_convert), "-f", "pdf", "-b", "white",
      "-o", shQuote(pdf_path), shQuote(svg_path)
    )
    png_cmd <- paste(
      shQuote(rsvg_convert), "-f", "png", "-b", "white",
      "-w", png_width, "-h", png_height,
      "-o", shQuote(png_path), shQuote(svg_path)
    )
    pdf_status <- system(pdf_cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
    png_status <- system(png_cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
    if (pdf_status != 0 || png_status != 0 || !file.exists(pdf_path) || !file.exists(png_path)) {
      stop("SVG export via rsvg-convert failed.")
    }
  } else {
    rsvg::rsvg_pdf(svg_path, file = pdf_path)
    rsvg::rsvg_png(svg_path, file = png_path, width = png_width, height = png_height)
  }
  convert_png_to_tiff(png_path, tif_path)
  unlink(png_path)
}

axis_breaks_mb <- function(start, end, step = 2e5) {
  seq(start, end, by = step)
}

italicize_docx_gene <- function(text, genes) {
  runs <- list()
  remaining <- text
  while (nchar(remaining) > 0) {
    hit <- NULL
    hit_start <- Inf
    hit_gene <- NULL
    for (gene in genes) {
      loc <- regexpr(gene, remaining, fixed = TRUE)[1]
      if (loc > 0 && loc < hit_start) {
        hit <- loc
        hit_start <- loc
        hit_gene <- gene
      }
    }
    if (is.null(hit_gene)) {
      runs[[length(runs) + 1L]] <- list(text = remaining, italic = FALSE)
      break
    }
    if (hit_start > 1) {
      runs[[length(runs) + 1L]] <- list(text = substr(remaining, 1, hit_start - 1), italic = FALSE)
    }
    runs[[length(runs) + 1L]] <- list(text = hit_gene, italic = TRUE)
    remaining <- substr(remaining, hit_start + nchar(hit_gene), nchar(remaining))
  }
  runs
}
