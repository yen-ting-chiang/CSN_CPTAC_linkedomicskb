################################################################################
# CSN Subunits Phosphoprotein Cross-Dataset PTM-SEA Bubble Plots
#
# Input : Per-cohort PTM-SEA outputs from CSN_subunits_phosphoprotein_abundance_GSEA.R.
# Method: Plot cross-cohort NES (capped +/-3) and -log10(BH FDR) (capped 15) bubbles with shared scales in standard and transposed layouts.
# Output: 600 DPI TIFF, vector PDF, and source CSV files.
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
    "PATH-NP_EGFR1_PATHWAY",
    "KINASE-PSP_PKACA/PRKACA",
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

# Visual layout and PTMsigDB signature label formatting configuration
STRIP_PREFIX                 <- FALSE  # strip PTMsigDB prefixes
STROKE_SIG                   <- 1.35   # bold outline thickness for BH FDR < 0.05
STROKE_NONSIG                <- 0.45   # thin outline thickness for BH FDR >= 0.05
MAX_LABEL_CHARS              <- 24L    # max signature label length
PANEL_EXPAND_X               <- 0.70   # x-axis padding
PANEL_EXPAND_Y               <- 0.70   # y-axis padding
GENERATE_TRANSPOSED          <- TRUE   # also export transposed plots
MIN_COLOR_LIMIT_NES          <- 2.0    # minimum symmetric +/-NES color scale limit
MAX_COLOR_LIMIT_NES          <- 3.0    # +/-NES color saturation cap
MIN_SIZE_LIMIT_NEG_LOG10_FDR <- 2.0    # min -log10(FDR) size limit
MAX_SIZE_LIMIT_NEG_LOG10_FDR <- 15.0   # max -log10(FDR) size cap

# Optional custom short display names for long signatures
SIGNATURE_LABEL_OVERRIDES <- character(0)

# ==============================================================================
# Section 2: Helper Functions and Bubble Plot Generator
# ==============================================================================

#' Format, optionally strip prefix, abbreviate, and truncate PTMsigDB labels
format_signature_labels <- function(genesets,
                                    strip_prefix = STRIP_PREFIX,
                                    max_chars = MAX_LABEL_CHARS,
                                    label_overrides = SIGNATURE_LABEL_OVERRIDES) {
  prefix_pattern <- paste0(
    "^(KINASE-PSP_|KINASE-iKiP_|PATH-NP_|PATH-BI_|PATH-WP_|",
    "PERT-PSP_|PERT-P100_|DISEASE-PSP_)"
  )
  abbr_rules <- c(
    "(?<![A-Za-z0-9])PATHWAY(?![A-Za-z0-9])"         = "PATH.",
    "(?<![A-Za-z0-9])SIGNALING(?![A-Za-z0-9])"       = "SIG.",
    "(?<![A-Za-z0-9])REGULATION(?![A-Za-z0-9])"      = "REG.",
    "(?<![A-Za-z0-9])RESPONSE(?![A-Za-z0-9])"        = "RESP.",
    "(?<![A-Za-z0-9])METABOLISM(?![A-Za-z0-9])"      = "METAB.",
    "(?<![A-Za-z0-9])PHOSPHORYLATION(?![A-Za-z0-9])" = "PHOSPH.",
    "(?<![A-Za-z0-9])ACTIVATION(?![A-Za-z0-9])"      = "ACT.",
    "(?<![A-Za-z0-9])RECEPTOR(?![A-Za-z0-9])"        = "REC.",
    "(?<![A-Za-z0-9])TRANSITION(?![A-Za-z0-9])"      = "TRANS.",
    "(?<![A-Za-z0-9])DEVELOPMENT(?![A-Za-z0-9])"     = "DEV.",
    "(?<![A-Za-z0-9])INFLAMMATORY(?![A-Za-z0-9])"    = "INFLAMM."
  )

  formatted <- vapply(genesets, function(gs) {
    if (!is.null(label_overrides) && gs %in% names(label_overrides)) {
      lbl <- unname(label_overrides[[gs]])
    } else {
      lbl <- if (isTRUE(strip_prefix)) {
        sub(prefix_pattern, "", gs)
      } else {
        gs
      }
      if (is.finite(max_chars) && nchar(lbl) > max_chars) {
        for (pat in names(abbr_rules)) {
          lbl <- gsub(pat, abbr_rules[[pat]], lbl, perl = TRUE)
          if (nchar(lbl) <= max_chars) break
        }
      }
    }

    if (is.finite(max_chars) && nchar(lbl) > max_chars && max_chars >= 4L) {
      lbl <- paste0(trimws(substr(lbl, 1L, max_chars - 3L)), "...")
    }
    lbl
  }, character(1))

  stats::setNames(formatted, genesets)
}

generate_gsea_bubble_plot <- function(
  gsea_prefix         = GSEA_PREFIX,
  output_dir          = OUTPUT_DIR,
  stratum,
  predictor,
  collection          = DEFAULT_COLLECTION,
  strip_prefix        = STRIP_PREFIX,
  genesets,
  datasets            = DEFAULT_DATASETS,
  color_low           = NULL,
  color_mid           = "#FFFFFF",
  color_high          = NULL,
  nes_limit_override  = NULL,
  size_limit_override = NULL,
  max_nes_cap         = MAX_COLOR_LIMIT_NES,
  max_size_cap        = MAX_SIZE_LIMIT_NEG_LOG10_FDR,
  output_prefix       = "GSEA_bubble_plot",
  swap_axes           = FALSE,
  file_suffix         = NULL,
  save_csv            = TRUE,
  width               = NULL,
  height              = NULL,
  max_label_chars     = MAX_LABEL_CHARS,
  label_overrides     = SIGNATURE_LABEL_OVERRIDES,
  dpi                 = 600
) {
  genesets  <- unique(genesets)
  swap_axes <- isTRUE(swap_axes)
  if (is.null(file_suffix)) {
    file_suffix <- if (swap_axes) "_transposed" else ""
  }

  orientation_label <- if (swap_axes) {
    "transposed (x = cohorts, y = signatures)"
  } else {
    "standard (x = signatures, y = cohorts)"
  }

  message("===== Generating Phosphoprotein PTM-SEA Bubble Plot =====")
  message(sprintf(
    "  Stratum: %s | Predictor: %s | Collection: %s | Layout: %s",
    stratum, predictor, collection, orientation_label
  ))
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

  # Floor padj at smallest positive double before -log10 transform
  padj_clamped <- pmax(plot_data$padj, .Machine$double.xmin)
  plot_data$neg_log10_padj   <- -log10(padj_clamped)
  plot_data$is_sig_fdr05     <- plot_data$padj < 0.05
  plot_data$border_thickness <- ifelse(plot_data$is_sig_fdr05, STROKE_SIG, STROKE_NONSIG)

  # Lock y-axis (top-to-bottom) and x-axis (left-to-right) factor order
  if (swap_axes) {
    plot_data$dataset <- factor(plot_data$dataset, levels = active_datasets)
    plot_data$pathway <- factor(plot_data$pathway, levels = rev(genesets))
  } else {
    plot_data$dataset <- factor(plot_data$dataset, levels = rev(active_datasets))
    plot_data$pathway <- factor(plot_data$pathway, levels = genesets)
  }

  # Named shortened label map prevents mislabeling and overcrowded axis text
  short_labels <- format_signature_labels(
    genesets        = genesets,
    strip_prefix    = strip_prefix,
    max_chars       = max_label_chars,
    label_overrides = label_overrides
  )

  n_sigs <- length(genesets)
  n_ds   <- length(active_datasets)

  if (swap_axes) {
    n_cols      <- n_ds
    n_rows      <- n_sigs
    x_disp_lbls <- active_datasets
    y_disp_lbls <- unname(short_labels)
    x_text_size <- if (n_cols <= 12L) 9.5 else 8.5
    y_text_size <- if (n_rows <= 8L) 9.5 else if (n_rows <= 14L) 9.0 else 8.0
  } else {
    n_cols      <- n_sigs
    n_rows      <- n_ds
    x_disp_lbls <- unname(short_labels)
    y_disp_lbls <- active_datasets
    x_text_size <- if (n_cols <= 6L) 9.5 else if (n_cols <= 12L) 9.0 else 8.0
    y_text_size <- 9.5
  }

  max_x_chars   <- max(nchar(x_disp_lbls), 1L, na.rm = TRUE)
  max_y_chars   <- max(nchar(y_disp_lbls), 1L, na.rm = TRUE)
  first_x_chars <- nchar(x_disp_lbls[1])

  is_interaction <- grepl("interaction", tolower(stratum))
  auto_height    <- is.null(height)

  # Estimate non-panel margins by orientation and legend placement
  if (swap_axes) {
    est_left_in  <- 0.55 + max_y_chars * (y_text_size * 0.62 / 72.27)
    est_right_in <- 0.22
    est_top_in   <- 0.72
    est_bot_in   <- 1.55 + max_x_chars * (x_text_size * 0.62 / 72.27) * sin(pi / 4)

    if (is.null(width)) {
      width <- max(6.2, est_left_in + est_right_in + ((n_cols - 1L) + 2 * PANEL_EXPAND_X) * 0.54)
    }
    if (auto_height) {
      height <- max(4.5, est_top_in + est_bot_in + ((n_rows - 1L) + 2 * PANEL_EXPAND_Y) * 0.54)
    }
  } else {
    est_left_in  <- 1.05
    est_right_in <- 1.35
    est_top_in   <- 0.72
    est_bot_in   <- 0.90 + max_x_chars * (x_text_size * 0.62 / 72.27) * sin(pi / 4)

    # Compact portrait figure dimensions (narrower width, taller height)
    if (is.null(width)) {
      width <- max(4.6, n_cols * 0.50 + 3.0)
    }
    if (auto_height) {
      height <- max(7.0, est_top_in + est_bot_in + ((n_rows - 1L) + 2 * PANEL_EXPAND_Y) * 0.52)
    }
  }

  # Build wrapped caption and reserve vertical margin
  cap_parts <- c(
    "Thick black outline: BH FDR < 0.05",
    sprintf("Color capped at |NES| = %g", max_nes_cap),
    sprintf("Bubble size capped at -log10(FDR) = %g", max_size_cap)
  )
  if (is_interaction) {
    cap_parts <- c(cap_parts, "Positive NES: TP53_MUT > TP53_WT (MUT - WT)")
  }
  caption_txt <- paste(
    strwrap(paste(cap_parts, collapse = " | "), width = max(44L, floor(width * 9.5))),
    collapse = "\n"
  )
  n_cap_lines  <- length(strsplit(caption_txt, "\n", fixed = TRUE)[[1]])
  extra_cap_in <- max(0L, n_cap_lines - 1L) * 0.17
  est_bot_in   <- est_bot_in + extra_cap_in
  if (auto_height) {
    height <- height + extra_cap_in
  }

  # Estimate drawable panel size (mm) for bubble sizing
  est_panel_w_mm <- max(25, (width  - est_left_in - est_right_in) * 25.4)
  est_panel_h_mm <- max(30, (height - est_top_in  - est_bot_in)   * 25.4)

  col_pitch_mm   <- est_panel_w_mm / ((n_cols - 1L) + 2 * PANEL_EXPAND_X)
  row_pitch_mm   <- est_panel_h_mm / ((n_rows - 1L) + 2 * PANEL_EXPAND_Y)

  # Add left margin if first rotated x-axis label overhangs
  est_left_overhang_in <- first_x_chars * (x_text_size * 0.62 / 72.27) * cos(pi / 4)
  avail_left_in        <- max(0.95, est_left_in - 0.10) + (PANEL_EXPAND_X * col_pitch_mm / 25.4)
  extra_left_pt        <- max(0, (est_left_overhang_in - avail_left_in + 0.12) * 72.27)
  left_margin_pt       <- 12 + extra_left_pt

  if (extra_left_pt > 0) {
    est_panel_w_mm <- max(25, est_panel_w_mm - (extra_left_pt / 72.27) * 25.4)
    col_pitch_mm   <- est_panel_w_mm / ((n_cols - 1L) + 2 * PANEL_EXPAND_X)
  }

  min_pitch_mm <- min(col_pitch_mm, row_pitch_mm)

  # Cap bubble outer diameter at 72% of minimum cell pitch
  target_outer_mm <- 0.72 * min_pitch_mm
  max_bubble_size <- (target_outer_mm - 1.15 * STROKE_SIG) / 0.80
  max_bubble_size <- max(4.5, min(9.5, max_bubble_size))
  min_bubble_size <- max(1.8, min(2.6, max_bubble_size * 0.28))

  # Symmetric NES color scale (capped/squished) and capped -log10(FDR) size scale
  obs_nes_max <- max(abs(plot_data$NES), na.rm = TRUE)
  if (!is.finite(obs_nes_max) || obs_nes_max <= 0) obs_nes_max <- MIN_COLOR_LIMIT_NES
  nes_max <- if (!is.null(nes_limit_override) && is.finite(nes_limit_override) && nes_limit_override > 0) {
    min(max_nes_cap, max(nes_limit_override, MIN_COLOR_LIMIT_NES))
  } else {
    min(max_nes_cap, max(obs_nes_max, MIN_COLOR_LIMIT_NES))
  }

  obs_size_max <- max(plot_data$neg_log10_padj, na.rm = TRUE)
  if (!is.finite(obs_size_max) || obs_size_max <= 0) obs_size_max <- MIN_SIZE_LIMIT_NEG_LOG10_FDR
  size_upper <- if (!is.null(size_limit_override) && is.finite(size_limit_override) && size_limit_override > 0) {
    min(max_size_cap, max(size_limit_override, MIN_SIZE_LIMIT_NEG_LOG10_FDR))
  } else {
    min(max_size_cap, max(obs_size_max, MIN_SIZE_LIMIT_NEG_LOG10_FDR))
  }
  size_limits <- c(0, size_upper)
  # Pre-squish bubble sizes; exact values stay in neg_log10_padj
  plot_data$neg_log10_padj_plot <- pmin(pmax(plot_data$neg_log10_padj, 0), size_upper)

  size_breaks_fn <- function(lims) {
    b <- scales::breaks_pretty(n = 4L)(lims)
    b <- b[b > 0 & b <= lims[2]]
    if (length(b) > 4L) {
      b <- scales::breaks_pretty(n = 3L)(lims)
      b <- b[b > 0 & b <= lims[2]]
    }
    if (length(b) == 0L) scales::breaks_pretty(n = 3L)(lims) else b
  }

  is_ggplot_35 <- utils::packageVersion("ggplot2") >= "3.5.0"

  if (swap_axes) {
    bar_width_cm <- max(3.2, min(4.2, (est_panel_w_mm / 10) * 0.35))

    colorbar_guide <- if (is_ggplot_35) {
      ggplot2::guide_colorbar(
        order = 2,
        theme = ggplot2::theme(
          legend.key.width  = grid::unit(bar_width_cm, "cm"),
          legend.key.height = grid::unit(0.38, "cm")
        )
      )
    } else {
      ggplot2::guide_colorbar(
        order          = 2,
        title.position = "top",
        title.hjust    = 0.5,
        barwidth       = grid::unit(bar_width_cm, "cm"),
        barheight      = grid::unit(0.38, "cm")
      )
    }

    size_guide <- if (is_ggplot_35) {
      ggplot2::guide_legend(
        order        = 1,
        nrow         = 1,
        override.aes = list(fill = "white", color = "black", stroke = 0.6)
      )
    } else {
      ggplot2::guide_legend(
        order          = 1,
        nrow           = 1,
        title.position = "top",
        title.hjust    = 0.5,
        override.aes   = list(fill = "white", color = "black", stroke = 0.6)
      )
    }
  } else {
    # Scale colorbar height relative to panel height
    bar_height_cm <- max(1.8, min(2.8, (est_panel_h_mm / 10) * 0.25))

    colorbar_guide <- if (is_ggplot_35) {
      ggplot2::guide_colorbar(
        order = 2,
        theme = ggplot2::theme(
          legend.key.width  = grid::unit(0.42, "cm"),
          legend.key.height = grid::unit(bar_height_cm, "cm")
        )
      )
    } else {
      ggplot2::guide_colorbar(
        order     = 2,
        barwidth  = grid::unit(0.42, "cm"),
        barheight = grid::unit(bar_height_cm, "cm")
      )
    }

    size_guide <- ggplot2::guide_legend(
      order        = 1,
      override.aes = list(fill = "white", color = "black", stroke = 0.6)
    )
  }

  base_aes <- if (swap_axes) {
    ggplot2::aes(x = dataset, y = pathway)
  } else {
    ggplot2::aes(x = pathway, y = dataset)
  }

  x_scale <- if (swap_axes) {
    ggplot2::scale_x_discrete(
      expand = ggplot2::expansion(add = PANEL_EXPAND_X),
      drop   = FALSE
    )
  } else {
    ggplot2::scale_x_discrete(
      labels = short_labels,
      expand = ggplot2::expansion(add = PANEL_EXPAND_X),
      drop   = FALSE
    )
  }

  y_scale <- if (swap_axes) {
    ggplot2::scale_y_discrete(
      labels = short_labels,
      expand = ggplot2::expansion(add = PANEL_EXPAND_Y),
      drop   = FALSE
    )
  } else {
    ggplot2::scale_y_discrete(
      expand = ggplot2::expansion(add = PANEL_EXPAND_Y),
      drop   = FALSE
    )
  }

  x_lab <- if (swap_axes) "CPTAC Cohort" else paste(collection, "Signatures")
  y_lab <- if (swap_axes) paste(collection, "Signatures") else "CPTAC Cohort"

  p <- ggplot2::ggplot(plot_data, base_aes) +
    ggplot2::geom_point(
      ggplot2::aes(size = neg_log10_padj_plot, fill = NES, stroke = border_thickness),
      shape = 21, color = "black"
    ) +
    ggplot2::scale_fill_gradient2(
      low = color_low, mid = color_mid, high = color_high,
      midpoint = 0, limits = c(-nes_max, nes_max), oob = scales::squish,
      breaks = scales::breaks_pretty(n = if (swap_axes) 4L else 5L),
      name = "NES"
    ) +
    ggplot2::scale_size_continuous(
      range  = c(min_bubble_size, max_bubble_size),
      limits = size_limits,
      breaks = size_breaks_fn,
      name   = expression(-log[10](FDR))
    ) +
    ggplot2::scale_continuous_identity(aesthetics = "stroke") +
    ggplot2::guides(
      stroke = "none",
      size   = size_guide,
      fill   = colorbar_guide
    ) +
    x_scale +
    y_scale +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      x        = x_lab,
      y        = y_lab,
      title    = "Phosphoprotein PTM-SEA Across CPTAC Cohorts",
      subtitle = sprintf("%s | %s", stratum, predictor),
      caption  = caption_txt
    ) +
    ggplot2::theme_classic(base_size = 11.5) +
    ggplot2::theme(
      axis.text.x           = ggplot2::element_text(
        angle  = 45,
        hjust  = 1,
        vjust  = 1,
        size   = x_text_size,
        color  = "black",
        margin = ggplot2::margin(t = 4, b = 4)
      ),
      axis.text.y           = ggplot2::element_text(size = y_text_size, color = "black"),
      axis.title.x          = ggplot2::element_text(
        size   = 10.5,
        face   = "bold",
        margin = ggplot2::margin(t = if (swap_axes) 8 else 10)
      ),
      axis.title.y          = ggplot2::element_text(
        size   = 10.5,
        face   = "bold",
        margin = ggplot2::margin(r = 8)
      ),
      plot.title            = ggplot2::element_text(
        size   = 11,
        face   = "bold",
        hjust  = 0.5,
        margin = ggplot2::margin(b = 3)
      ),
      plot.subtitle         = ggplot2::element_text(
        size   = 10,
        hjust  = 0.5,
        color  = "grey20",
        margin = ggplot2::margin(b = 10)
      ),
      plot.title.position   = "plot",
      plot.caption          = ggplot2::element_text(
        size   = 8.5,
        hjust  = 1,
        color  = "grey30",
        margin = ggplot2::margin(t = 8)
      ),
      plot.caption.position = "plot",
      legend.position       = if (swap_axes) "bottom" else "right",
      legend.direction      = if (swap_axes) "horizontal" else "vertical",
      legend.box            = if (swap_axes) "horizontal" else "vertical",
      legend.box.just       = if (swap_axes) "top" else "left",
      legend.justification  = "center",
      legend.box.spacing    = grid::unit(0.25, "cm"),
      legend.spacing.x      = grid::unit(if (swap_axes) 0.65 else 0.28, "cm"),
      legend.spacing.y      = grid::unit(0.28, "cm"),
      legend.title          = ggplot2::element_text(
        size  = 9.5,
        hjust = if (swap_axes) 0.5 else 0
      ),
      legend.text           = ggplot2::element_text(size = 8.5),
      panel.grid.major      = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      plot.background       = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background      = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin           = ggplot2::margin(
        t = 10,
        r = if (swap_axes) 14 else 12,
        b = 10,
        l = left_margin_pt
      )
    )

  if (is_ggplot_35) {
    if (swap_axes) {
      p <- p + ggplot2::theme(
        legend.title.position = "top",
        legend.key.spacing.x  = grid::unit(0.30, "cm")
      )
    } else {
      p <- p + ggplot2::theme(
        legend.key.spacing.y = grid::unit(0.10, "cm")
      )
    }
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  out_base <- file.path(
    output_dir,
    sprintf("%s_%s_%s%s", output_prefix, stratum, predictor, file_suffix)
  )

  csv_file  <- if (isTRUE(save_csv)) paste0(out_base, ".csv") else NULL
  tiff_file <- paste0(out_base, ".tiff")
  pdf_file  <- paste0(out_base, ".pdf")

  if (isTRUE(save_csv)) {
    export_df <- plot_data[, setdiff(names(plot_data), "neg_log10_padj_plot"), drop = FALSE]
    data.table::fwrite(export_df, csv_file)
  }
  ggplot2::ggsave(
    filename = tiff_file, plot = p,
    width = width, height = height, units = "in",
    dpi = dpi, bg = "white", compression = "lzw", limitsize = FALSE
  )
  ggplot2::ggsave(
    filename = pdf_file, plot = p,
    width = width, height = height, units = "in",
    bg = "white", limitsize = FALSE
  )

  saved_exts <- if (isTRUE(save_csv)) ".csv, .tiff, .pdf" else ".tiff, .pdf"
  message(sprintf(
    "  Saved: %s (%s) [%.2f x %.2f in]\n",
    basename(out_base), saved_exts, width, height
  ))
  invisible(list(plot = p, tiff = tiff_file, pdf = pdf_file, csv = csv_file))
}

#' Compute shared NES color and -log10(FDR) size limits
compute_shared_gsea_bubble_limits <- function(
  gsea_prefix  = GSEA_PREFIX,
  strata,
  predictors,
  collection   = DEFAULT_COLLECTION,
  genesets,
  datasets     = DEFAULT_DATASETS,
  max_nes_cap  = MAX_COLOR_LIMIT_NES,
  max_size_cap = MAX_SIZE_LIMIT_NEG_LOG10_FDR
) {
  genesets  <- unique(genesets)
  nes_vals  <- numeric(0)
  fdr_vals  <- numeric(0)

  for (st in strata) {
    active_ds <- if (st == "TP53_all") datasets else setdiff(datasets, DS_SKIP_TP53_STRATIFICATION)
    for (pr in predictors) {
      for (ds in active_ds) {
        fname <- sprintf("%s_%s_GSEA_%s_predictor_%s.csv", ds, st, collection, pr)
        fpath <- file.path(gsea_prefix, st, ds, fname)
        if (!file.exists(fpath)) next
        dt <- tryCatch(data.table::fread(fpath, na.strings = c("NA", "NaN", "")), error = function(e) NULL)
        if (is.null(dt) || nrow(dt) == 0L || !all(c("pathway", "NES", "padj") %in% names(dt))) next
        dt_sub <- dt[pathway %in% genesets]
        if (nrow(dt_sub) == 0L) next
        v_nes <- as.numeric(dt_sub$NES)
        v_pad <- as.numeric(dt_sub$padj)
        ok    <- is.finite(v_nes) & is.finite(v_pad)
        if (any(ok)) {
          nes_vals <- c(nes_vals, abs(v_nes[ok]))
          fdr_vals <- c(fdr_vals, -log10(pmax(v_pad[ok], .Machine$double.xmin)))
        }
      }
    }
  }

  nes_lim <- if (length(nes_vals) > 0L) max(nes_vals, na.rm = TRUE) else MIN_COLOR_LIMIT_NES
  if (!is.finite(nes_lim) || nes_lim <= 0) nes_lim <- MIN_COLOR_LIMIT_NES
  nes_lim <- min(max_nes_cap, max(nes_lim, MIN_COLOR_LIMIT_NES))

  size_lim <- if (length(fdr_vals) > 0L) max(fdr_vals, na.rm = TRUE) else MIN_SIZE_LIMIT_NEG_LOG10_FDR
  if (!is.finite(size_lim) || size_lim <= 0) size_lim <- MIN_SIZE_LIMIT_NEG_LOG10_FDR
  size_lim <- min(max_size_cap, max(size_lim, MIN_SIZE_LIMIT_NEG_LOG10_FDR))

  list(nes_limit = nes_lim, size_limit = size_lim)
}

# ==============================================================================
# Section 3: Execute Bubble Plot Generation
# ==============================================================================

# Pre-compute shared NES and -log10(FDR) limits per combo and scale group
main_strata  <- STRATA_TO_RUN[!grepl("interaction", tolower(STRATA_TO_RUN))]
inter_strata <- STRATA_TO_RUN[ grepl("interaction", tolower(STRATA_TO_RUN))]

shared_combo_limits <- list()
for (combo_name in COMBOS_TO_RUN) {
  if (!(combo_name %in% names(PATHWAY_COMBOS))) next
  gs_vec <- PATHWAY_COMBOS[[combo_name]]
  shared_combo_limits[[combo_name]] <- list(
    main = if (length(main_strata) > 0L) {
      compute_shared_gsea_bubble_limits(
        strata     = main_strata,
        predictors = PREDICTORS_TO_RUN,
        genesets   = gs_vec
      )
    } else NULL,
    interaction = if (length(inter_strata) > 0L) {
      compute_shared_gsea_bubble_limits(
        strata     = inter_strata,
        predictors = PREDICTORS_TO_RUN,
        genesets   = gs_vec
      )
    } else NULL
  )
}

for (stratum_name in STRATA_TO_RUN) {
  scale_grp <- if (grepl("interaction", tolower(stratum_name))) "interaction" else "main"
  for (predictor_name in PREDICTORS_TO_RUN) {
    for (combo_name in COMBOS_TO_RUN) {
      if (!(combo_name %in% names(PATHWAY_COMBOS))) {
        warning(sprintf("Combination '%s' not found in PATHWAY_COMBOS.", combo_name))
        next
      }
      genesets <- PATHWAY_COMBOS[[combo_name]]
      lim_info <- shared_combo_limits[[combo_name]][[scale_grp]]

      # Standard orientation: x = PTMsigDB signatures, y = CPTAC cohorts
      generate_gsea_bubble_plot(
        stratum             = stratum_name,
        predictor           = predictor_name,
        genesets            = genesets,
        nes_limit_override  = if (!is.null(lim_info)) lim_info$nes_limit else NULL,
        size_limit_override = if (!is.null(lim_info)) lim_info$size_limit else NULL,
        output_prefix       = paste0("GSEA_bubble_plot_", combo_name),
        swap_axes           = FALSE,
        save_csv            = TRUE
      )

      # Transposed orientation: x = CPTAC cohorts, y = PTMsigDB signatures
      if (isTRUE(GENERATE_TRANSPOSED)) {
        generate_gsea_bubble_plot(
          stratum             = stratum_name,
          predictor           = predictor_name,
          genesets            = genesets,
          nes_limit_override  = if (!is.null(lim_info)) lim_info$nes_limit else NULL,
          size_limit_override = if (!is.null(lim_info)) lim_info$size_limit else NULL,
          output_prefix       = paste0("GSEA_bubble_plot_", combo_name),
          swap_axes           = TRUE,
          save_csv            = FALSE
        )
      }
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
