################################################################################
# CSN Subunits Phosphoprotein Abundance Cross-Dataset PTM-SEA Bubble Plots
#
# Description:
#   Generate publication-quality cross-cohort PTM-SEA bubble plots for selected
#   PTMsigDB signature combinations, predictors, and TP53 strata, consuming
#   per-cohort outputs from CSN_subunits_phosphoprotein_abundance_GSEA.R.
#
# Visual Encoding:
#   - Bubble fill color : Normalized Enrichment Score (NES), symmetric diverging
#                         scale (Blue-White-Red for main/subgroup strata;
#                         Green-White-Orange for TP53_interaction).
#   - Bubble area       : -log10(BH FDR) (floored at minimum positive double).
#   - Outline thickness : Thick black outline indicates BH FDR < 0.05.
#
# Outputs per (combo, stratum, predictor):
#   - High-resolution TIFF (600 DPI, LZW compression), vector PDF, and
#     underlying source CSV.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "ggplot2", "scales")
missing_cran  <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0L) {
  stop(
    "Missing required CRAN package(s). Install via: install.packages(c(",
    paste(sprintf('"%s"', missing_cran), collapse = ", "), "))",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_phosphoprotein_abundance_GSEA")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj")) ||
      file.exists(file.path(dir_path, "data_PTMsigDB_all_sites_v2.0.0.xlsx"))
  }

  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
    if (is_project_root(script_dir)) {
      return(normalizePath(script_dir, winslash = "/"))
    }
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                         error = function(e) "")
    if (nzchar(ctx_path)) {
      script_dir <- dirname(ctx_path)
      if (is_project_root(script_dir)) {
        return(normalizePath(script_dir, winslash = "/"))
      }
    }
  }

  stop(
    "Could not locate project root relative to current working directory (",
    getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj or setwd() ",
    "to the project root before running this script.",
    call. = FALSE
  )
}

BASE_DIR    <- resolve_base_path()
GSEA_PREFIX <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_GSEA")
OUTPUT_DIR  <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_GSEA_cross_dataset_bubble_plot")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

DEFAULT_DATASETS <- c(
  "BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
  "LSCC", "LUAD", "OV", "PDAC", "UCEC"
)
# Cohorts excluded from TP53-stratified analyses (< 10 MUT or WT samples)
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# User-configurable PTMsigDB signature combinations
PATHWAY_COMBOS <- list(
  combo1 = c(
    "KINASE-PSP_PKACA/PRKACA",
    "PATH-NP_EGFR1_PATHWAY",
    "KINASE-PSP_CDK2"
  ),
  combo2 = c(
    "KINASE-PSP_Akt1/AKT1",
    "KINASE-PSP_PKACA/PRKACA",
    "PATH-NP_EGFR1_PATHWAY",
    "KINASE-PSP_AurB/AURKB",
    "KINASE-PSP_CAMK2A",
    "PATH-BI_ISCHEMIA",
    "KINASE-iKiP_AKT2",
    "KINASE-PSP_CDK2",
    "KINASE-PSP_CDK1",
    "KINASE-PSP_CDC7"
  )
)

COMBOS_TO_RUN      <- c("combo1", "combo2")
STRATA_TO_RUN      <- c("TP53_all", "TP53_WT", "TP53_MUT", "TP53_interaction")
PREDICTORS_TO_RUN  <- c("CSN_SCORE", "COPS7A", "COPS7B")
DEFAULT_COLLECTION <- "PTMsigDB"

# Set to TRUE to strip PTMsigDB category prefixes from x-axis labels
STRIP_PREFIX <- FALSE

# ==============================================================================
# Section 2: Bubble Plot Generator Function
# ==============================================================================

generate_gsea_bubble_plot <- function(
  gsea_prefix   = GSEA_PREFIX,
  output_dir    = OUTPUT_DIR,
  stratum,
  predictor,
  collection    = DEFAULT_COLLECTION,
  strip_prefix  = STRIP_PREFIX,
  genesets,
  datasets      = DEFAULT_DATASETS,
  color_low     = NULL,
  color_mid     = "#FFFFFF",
  color_high    = NULL,
  output_prefix = "GSEA_bubble_plot",
  width         = 8,
  height        = 6,
  dpi           = 600
) {
  message("===== Generating Phosphoprotein PTM-SEA Bubble Plot =====")
  message(sprintf("  Stratum: %s | Predictor: %s | Collection: %s", stratum, predictor, collection))
  message(sprintf("  Signatures: %s", paste(genesets, collapse = ", ")))

  # Restrict cohorts automatically for TP53-stratified strata
  active_datasets <- if (stratum == "TP53_all") {
    datasets
  } else {
    setdiff(datasets, DS_SKIP_TP53_STRATIFICATION)
  }

  # Select diverging palette consistent with pipeline heatmaps
  if (is.null(color_low) || is.null(color_high)) {
    if (grepl("interaction", tolower(stratum))) {
      color_low  <- "#2E7D32"
      color_high <- "#FB8C00"
    } else {
      color_low  <- "#2166AC"
      color_high <- "#B2182B"
    }
  }

  plot_chunks <- list()
  for (ds in active_datasets) {
    filename <- sprintf("%s_%s_GSEA_%s_predictor_%s.csv", ds, stratum, collection, predictor)
    csv_path <- file.path(gsea_prefix, stratum, ds, filename)

    if (!file.exists(csv_path)) {
      message(sprintf("  [Warning] File not found: %s", csv_path))
      next
    }

    dt <- tryCatch(
      data.table::fread(csv_path, na.strings = c("NA", "NaN", "")),
      error = function(e) NULL
    )
    if (is.null(dt) || nrow(dt) == 0L || !all(c("pathway", "NES", "padj") %in% names(dt))) {
      next
    }

    dt_sub <- dt[pathway %in% genesets]
    if (nrow(dt_sub) > 0L) {
      plot_chunks[[ds]] <- data.frame(
        dataset = ds,
        pathway = as.character(dt_sub$pathway),
        NES     = as.numeric(dt_sub$NES),
        padj    = as.numeric(dt_sub$padj),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(plot_chunks) == 0L) {
    message("  [Skip] No matching PTM-SEA records found for this combination.")
    return(invisible(NULL))
  }

  plot_data <- as.data.frame(data.table::rbindlist(plot_chunks, use.names = TRUE))
  plot_data <- plot_data[is.finite(plot_data$NES) & is.finite(plot_data$padj), , drop = FALSE]
  if (nrow(plot_data) == 0L) {
    message("  [Skip] No finite NES/padj records remaining.")
    return(invisible(NULL))
  }

  padj_clamped <- pmax(plot_data$padj, .Machine$double.xmin)
  plot_data$neg_log10_padj   <- -log10(padj_clamped)
  plot_data$is_sig_fdr05     <- plot_data$padj < 0.05
  plot_data$border_thickness <- ifelse(plot_data$is_sig_fdr05, 1.5, 0.45)

  plot_data$dataset <- factor(plot_data$dataset, levels = rev(active_datasets))
  plot_data$pathway <- factor(plot_data$pathway, levels = genesets)

  # Named label map prevents mislabeling if any signature is absent in a stratum
  if (strip_prefix) {
    clean_lbl <- gsub("^(KINASE-PSP_|KINASE-iKiP_|PATH-NP_|PATH-BI_|PATH-WP_|PERT-PSP_|PERT-P100_|DISEASE-PSP_)",
                      "", genesets)
    short_labels <- setNames(clean_lbl, genesets)
  } else {
    short_labels <- setNames(genesets, genesets)
  }

  nes_max <- max(abs(plot_data$NES), na.rm = TRUE)
  if (!is.finite(nes_max) || nes_max == 0) nes_max <- 1

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = pathway, y = dataset)) +
    ggplot2::geom_point(
      ggplot2::aes(size = neg_log10_padj, fill = NES, stroke = border_thickness),
      shape = 21, color = "black"
    ) +
    ggplot2::scale_fill_gradient2(
      low = color_low, mid = color_mid, high = color_high,
      midpoint = 0, limits = c(-nes_max, nes_max), oob = scales::squish,
      name = "NES"
    ) +
    ggplot2::scale_size_continuous(
      range = c(3, 12),
      name  = expression(-log[10](FDR))
    ) +
    ggplot2::scale_continuous_identity(aesthetics = "stroke") +
    ggplot2::guides(stroke = "none") +
    ggplot2::scale_x_discrete(labels = short_labels, drop = FALSE) +
    ggplot2::labs(
      x       = paste(collection, "Signatures"),
      y       = "CPTAC Cohort",
      title   = sprintf("Phosphoprotein PTM-SEA Across CPTAC Cohorts: %s | %s", stratum, predictor),
      caption = "Thick black outline: BH FDR < 0.05"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
      axis.text.y      = ggplot2::element_text(size = 10),
      axis.title       = ggplot2::element_text(size = 11.5, face = "bold"),
      plot.title       = ggplot2::element_text(size = 13, face = "bold", hjust = 0.5),
      plot.caption     = ggplot2::element_text(size = 9, hjust = 1, color = "grey30"),
      legend.position  = "right",
      legend.title     = ggplot2::element_text(size = 10),
      legend.text      = ggplot2::element_text(size = 9),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(10, 12, 10, 10)
    )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  out_base <- file.path(output_dir, sprintf("%s_%s_%s", output_prefix, stratum, predictor))

  csv_file  <- paste0(out_base, ".csv")
  tiff_file <- paste0(out_base, ".tiff")
  pdf_file  <- paste0(out_base, ".pdf")

  data.table::fwrite(plot_data, csv_file)
  ggplot2::ggsave(
    filename = tiff_file, plot = p,
    width = width, height = height, units = "in",
    dpi = dpi, bg = "white", compression = "lzw"
  )
  ggplot2::ggsave(
    filename = pdf_file, plot = p,
    width = width, height = height, units = "in",
    bg = "white"
  )

  message(sprintf("  Saved: %s (.csv, .tiff, .pdf)\n", basename(out_base)))
  invisible(list(plot = p, tiff = tiff_file, pdf = pdf_file, csv = csv_file))
}

# ==============================================================================
# Section 3: Execute Bubble Plot Generation
# ==============================================================================

for (stratum_name in STRATA_TO_RUN) {
  for (predictor_name in PREDICTORS_TO_RUN) {
    for (combo_name in COMBOS_TO_RUN) {
      if (!(combo_name %in% names(PATHWAY_COMBOS))) {
        warning(sprintf("Combination '%s' not found in PATHWAY_COMBOS.", combo_name))
        next
      }
      genesets   <- PATHWAY_COMBOS[[combo_name]]
      plot_width <- max(6.5, length(genesets) * 0.85 + 3.2)

      generate_gsea_bubble_plot(
        stratum       = stratum_name,
        predictor     = predictor_name,
        genesets      = genesets,
        output_prefix = paste0("GSEA_bubble_plot_", combo_name),
        width         = plot_width,
        height        = 6
      )
    }
  }
}

# ==============================================================================
# Section 4: Reproducibility Record
# ==============================================================================

writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("GSEA input directory:", GSEA_PREFIX),
    paste("Output directory:", OUTPUT_DIR),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)

message("All cross-dataset phosphoprotein PTM-SEA bubble plots generated successfully in: ", OUTPUT_DIR)
