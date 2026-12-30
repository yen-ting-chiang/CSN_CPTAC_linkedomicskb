################################################################################
# CSN Subunits vs Cell-Type Cross-Dataset Bubble Plots
#
# Input : Per-cohort partial correlation outputs from CSN_subunits_protein_abundance_cell_type_correlation.R (PurityAdj and NoPurity).
# Method: Plot cross-cohort partial Pearson r and -log10(BH FDR) bubbles with shared scales in standard and transposed layouts.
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
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_cell_type_correlation")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj")) ||
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
      ))
  }

  # 1. Current working directory (e.g., opened via .Rproj or setwd())
  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript <script>.R`
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
    if (is_project_root(script_dir)) {
      return(normalizePath(script_dir, winslash = "/"))
    }
  }

  # 3. Active source editor directory when sourced interactively in RStudio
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

BASE_DIR   <- resolve_base_path()
INPUT_DIR  <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation")
META_DIR   <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation_meta")
OUTPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation_cross_dataset_bubble_plot")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

DEFAULT_DATASETS <- c(
  "BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
  "LSCC", "LUAD", "OV", "PDAC", "UCEC"
)

# Cohorts excluded from TP53-stratified analyses (< 10 MUT or WT samples)
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# Target strata, deconvolution prefixes, and CSN predictors
STRATA_TO_RUN     <- c("TP53_all", "TP53_WT", "TP53_MUT")
PREFIXES_TO_RUN   <- c("CIBERSORT", "ESTIMATE", "xCell")
PREDICTORS_TO_RUN <- c("CSN_SCORE", "COPS7A", "COPS7B")

# Visual encoding parameters
COLOR_LOW       <- "#2166AC"   # deep blue (negative correlation)
COLOR_MID       <- "#FFFFFF"   # white (r = 0)
COLOR_HIGH      <- "#B2182B"   # deep red (positive correlation)
FDR_SIG_CUTOFF  <- 0.05        # BH FDR threshold for thick black border
STROKE_SIG      <- 1.35        # bold outline thickness for BH FDR < 0.05
STROKE_NONSIG   <- 0.40        # thin outline thickness for BH FDR >= 0.05
PANEL_EXPAND_X  <- 0.70        # x-axis padding
PANEL_EXPAND_Y  <- 0.70        # y-axis padding
MAX_LABEL_CHARS <- 32L         # max cell-type label length
OUT_DPI         <- 600L

# Optional custom short display names for cell types
CELL_TYPE_LABEL_OVERRIDES <- character(0)

# Covariate adjustment modes mirrored from upstream cell_type_correlation.R
COVARIATE_MODES  <- c("PurityAdj", "NoPurity")
NO_PURITY_SUBDIR <- "NoPurity_SexAge_only"

# Shared color and bubble-size scaling limits
MIN_COLOR_LIMIT_R            <- 0.40  # minimum symmetric |r| color ceiling
MIN_SIZE_LIMIT_NEG_LOG10_FDR <- 2.0   # min -log10(FDR) size limit
MAX_SIZE_LIMIT_NEG_LOG10_FDR <- 15.0  # max -log10(FDR) size cap

# Plot generation toggles
RUN_FULL_PREFIX_PLOTS <- TRUE  # plot all prefixes
RUN_CUSTOM_COMBOS     <- TRUE  # Set FALSE to skip CELL_TYPE_COMBOS
GENERATE_TRANSPOSED   <- TRUE  # also export transposed plots

# Curated cell-type subsets (exact order; horizontal or vertical orientation)
CELL_TYPE_COMBOS <- list(
  xCell_selected_10 = list(
    prefix      = "xCell",
    orientation = "horizontal",
    cell_types  = c(
      "stroma_score",
      "Common_myeloid_progenitor",
      "Endothelial_cell",
      "Cancer_associated_fibroblast",
      "Hematopoietic_stem_cell",
      "Neutrophil",
      "Plasmacytoid_dendritic_cell",
      "Macrophage_M1",
      "B_cell_plasma",
      "T_cell_CD4+_Th2"
    )
  )
)

# ==============================================================================
# Section 2: Helper Functions
# ==============================================================================

#' Read per-cohort correlation records for one (stratum, prefix, predictor)
load_per_cohort_records <- function(stratum,
                                    prefix,
                                    predictor,
                                    active_datasets,
                                    input_dir = INPUT_DIR) {
  chunks <- list()
  for (ds in active_datasets) {
    filename <- sprintf("%s_%s_%s_correlation_predictor_%s.csv",
                        ds, stratum, prefix, predictor)
    csv_path <- file.path(input_dir, stratum, prefix, ds, filename)

    if (!file.exists(csv_path)) {
      message(sprintf("  [Warning] File not found: %s", csv_path))
      next
    }

    dt <- tryCatch(
      data.table::fread(csv_path, na.strings = c("NA", "NaN", "")),
      error = function(e) NULL
    )
    req_cols <- c("cell_type", "pearson_r", "BH_FDR")
    if (is.null(dt) || nrow(dt) == 0L || !all(req_cols %in% names(dt))) {
      next
    }

    df_chunk <- data.frame(
      dataset          = ds,
      stratum          = stratum,
      prefix           = prefix,
      predictor        = predictor,
      cell_type        = as.character(dt$cell_type),
      pearson_r        = as.numeric(dt$pearson_r),
      p_value          = if ("p_value" %in% names(dt)) as.numeric(dt$p_value) else NA_real_,
      BH_FDR           = as.numeric(dt$BH_FDR),
      n_samples        = if ("n_samples" %in% names(dt)) as.integer(dt$n_samples) else NA_integer_,
      spearman_rho     = if ("spearman_rho" %in% names(dt)) as.numeric(dt$spearman_rho) else NA_real_,
      spearman_p_value = if ("spearman_p_value" %in% names(dt)) as.numeric(dt$spearman_p_value) else NA_real_,
      stringsAsFactors = FALSE
    )
    chunks[[ds]] <- df_chunk
  }

  if (length(chunks) == 0L) return(NULL)
  as.data.frame(data.table::rbindlist(chunks, use.names = TRUE))
}

#' Order cell types by pan-cancer meta-r (fallback: mean partial r)
resolve_cell_type_order <- function(plot_data,
                                    stratum,
                                    prefix,
                                    predictor,
                                    meta_dir = META_DIR) {
  present_cts <- unique(plot_data$cell_type)
  if (length(present_cts) == 0L) return(character(0))

  # Fallback ordering: cross-cohort mean partial Pearson r (descending)
  mean_r_vec <- tapply(plot_data$pearson_r, plot_data$cell_type, function(v) {
    fin <- v[is.finite(v)]
    if (length(fin) > 0L) mean(fin) else NA_real_
  })
  mean_order <- names(mean_r_vec)[order(-as.numeric(mean_r_vec), names(mean_r_vec), na.last = TRUE)]

  # Preferred ordering: pan-cancer meta-analysis effect size (descending)
  meta_file <- file.path(
    meta_dir, stratum, prefix,
    sprintf("%s_meta_%s_correlation_predictor_%s.csv", stratum, prefix, predictor)
  )
  if (file.exists(meta_file)) {
    meta_dt <- tryCatch(data.table::fread(meta_file), error = function(e) NULL)
    if (!is.null(meta_dt) && "cell_type" %in% names(meta_dt)) {
      rank_col <- if ("fisher_RE_meta_r" %in% names(meta_dt)) {
        "fisher_RE_meta_r"
      } else if ("fisher_meta_r" %in% names(meta_dt)) {
        "fisher_meta_r"
      } else if ("stouffer_Z_score" %in% names(meta_dt)) {
        "stouffer_Z_score"
      } else {
        NULL
      }

      if (!is.null(rank_col)) {
        meta_vals <- as.numeric(meta_dt[[rank_col]])
        meta_cts  <- as.character(meta_dt$cell_type)
        ok_m      <- is.finite(meta_vals) & (meta_cts %in% present_cts)
        if (any(ok_m)) {
          m_ord  <- meta_cts[ok_m][order(-meta_vals[ok_m], meta_cts[ok_m])]
          m_ord  <- unique(m_ord)
          extras <- setdiff(mean_order, m_ord)
          return(unique(c(m_ord, extras)))
        }
      }
    }
  }

  unique(c(mean_order, setdiff(present_cts, mean_order)))
}

#' Format, abbreviate, and truncate cell-type labels for clean axis rendering
format_cell_type_labels <- function(cell_types,
                                    max_chars = MAX_LABEL_CHARS,
                                    label_overrides = CELL_TYPE_LABEL_OVERRIDES) {
  abbr_rules <- c(
    "\\bCancer associated fibroblast\\b" = "CAF",
    "\\bHematopoietic stem cell\\b"      = "HSC",
    "\\bPlasmacytoid dendritic cell\\b"  = "pDC",
    "\\bMyeloid dendritic cell\\b"       = "mDC",
    "\\bCommon myeloid progenitor\\b"    = "CMP",
    "\\bCommon lymphoid progenitor\\b"   = "CLP",
    "\\bGranulocyte-monocyte progenitor\\b" = "GMP",
    "\\bactivated\\b"                    = "act.",
    "\\bresting\\b"                      = "rest.",
    "\\bmemory\\b"                       = "mem.",
    "\\bregulatory\\b"                   = "reg.",
    "\\beffector\\b"                     = "eff.",
    "\\bcentral\\b"                      = "cent."
  )

  formatted <- vapply(cell_types, function(ct) {
    if (!is.null(label_overrides) && ct %in% names(label_overrides)) {
      lbl <- unname(label_overrides[[ct]])
    } else {
      lbl <- gsub("_", " ", ct, fixed = TRUE)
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

  stats::setNames(formatted, cell_types)
}

# ==============================================================================
# Section 3: Cross-Dataset Correlation Bubble Plot Generator
# ==============================================================================

generate_correlation_bubble_plot <- function(
    stratum,
    prefix,
    predictor,
    cell_types_subset   = NULL,
    x_order_override    = NULL,
    r_limit_override    = NULL,
    size_limit_override = NULL,
    covariate_label     = "Covariates: Sex, Age, WES_purity",
    datasets            = DEFAULT_DATASETS,
    input_dir           = INPUT_DIR,
    meta_dir            = META_DIR,
    output_dir          = OUTPUT_DIR,
    output_prefix       = NULL,
    file_suffix         = "",
    orientation         = c("horizontal", "vertical"),
    save_csv            = TRUE,
    width               = NULL,
    height              = NULL,
    max_label_chars     = MAX_LABEL_CHARS,
    label_overrides     = CELL_TYPE_LABEL_OVERRIDES,
    color_low           = COLOR_LOW,
    color_mid           = COLOR_MID,
    color_high          = COLOR_HIGH,
    fdr_cutoff          = FDR_SIG_CUTOFF,
    dpi                 = OUT_DPI
) {
  orientation <- match.arg(orientation)
  swap_axes   <- (orientation == "vertical")
  layout_desc <- if (swap_axes) {
    "vertical / transposed (x = cohorts, y = cell types)"
  } else {
    "horizontal / standard (x = cell types, y = cohorts)"
  }

  message("===== Generating Cell-Type Correlation Bubble Plot =====")
  message(sprintf(
    "  Stratum: %s | Prefix: %s | Predictor: %s%s | Layout: %s",
    stratum, prefix, predictor, file_suffix, layout_desc
  ))

  # Restrict cohorts automatically for TP53-stratified strata
  active_datasets <- if (stratum == "TP53_all") {
    datasets
  } else {
    setdiff(datasets, DS_SKIP_TP53_STRATIFICATION)
  }

  raw_data <- load_per_cohort_records(
    stratum         = stratum,
    prefix          = prefix,
    predictor       = predictor,
    active_datasets = active_datasets,
    input_dir       = input_dir
  )

  if (is.null(raw_data) || nrow(raw_data) == 0L) {
    message("  [Skip] No matching correlation records found.")
    return(invisible(NULL))
  }

  # Optional subsetting to a curated cell-type combo
  if (!is.null(cell_types_subset)) {
    target_cts <- unique(as.character(cell_types_subset))
    missing_ct <- setdiff(target_cts, unique(raw_data$cell_type))
    if (length(missing_ct) > 0L) {
      warning(sprintf(
        "[%s|%s|%s] Requested cell type(s) not found in input data: %s",
        stratum, prefix, predictor, paste(missing_ct, collapse = ", ")
      ))
    }
    raw_data <- raw_data[raw_data$cell_type %in% target_cts, , drop = FALSE]
  }

  # Keep finite partial Pearson correlations and BH FDR values
  plot_data <- raw_data[is.finite(raw_data$pearson_r) & is.finite(raw_data$BH_FDR), , drop = FALSE]
  if (nrow(plot_data) == 0L) {
    message("  [Skip] No finite pearson_r / BH_FDR records remaining.")
    return(invisible(NULL))
  }

  # Deduplicate any accidental duplicate (dataset, cell_type) rows
  dup_key <- paste(plot_data$dataset, plot_data$cell_type, sep = "::")
  plot_data <- plot_data[!duplicated(dup_key), , drop = FALSE]

  # Determine cell-type ordering
  if (!is.null(cell_types_subset)) {
    ct_levels <- unique(cell_types_subset)
  } else if (!is.null(x_order_override)) {
    ct_levels <- unique(x_order_override)
    plot_data <- plot_data[plot_data$cell_type %in% ct_levels, , drop = FALSE]
    if (nrow(plot_data) == 0L) {
      message("  [Skip] No overlapping cell types for ordered panel.")
      return(invisible(NULL))
    }
  } else {
    ct_levels <- resolve_cell_type_order(
      plot_data = plot_data,
      stratum   = stratum,
      prefix    = prefix,
      predictor = predictor,
      meta_dir  = meta_dir
    )
  }

  n_ct <- length(ct_levels)
  n_ds <- length(active_datasets)

  # Scale bold border slightly down on very dense grids (e.g., 39-cell xCell)
  stroke_sig_eff <- if (n_ct > 24L) min(STROKE_SIG, 1.20) else STROKE_SIG

  # Clamp BH FDR to [.Machine$double.xmin, 1] prior to -log10 transform
  fdr_clamped <- pmin(pmax(plot_data$BH_FDR, .Machine$double.xmin), 1)
  plot_data$neg_log10_fdr    <- -log10(fdr_clamped)
  plot_data$is_sig_fdr05     <- plot_data$BH_FDR < fdr_cutoff
  plot_data$border_thickness <- ifelse(plot_data$is_sig_fdr05, stroke_sig_eff, STROKE_NONSIG)

  # Lock y-axis (top-to-bottom) and x-axis (left-to-right) factor order
  if (swap_axes) {
    plot_data$dataset   <- factor(plot_data$dataset,   levels = active_datasets)
    plot_data$cell_type <- factor(plot_data$cell_type, levels = rev(ct_levels))
  } else {
    plot_data$dataset   <- factor(plot_data$dataset,   levels = rev(active_datasets))
    plot_data$cell_type <- factor(plot_data$cell_type, levels = ct_levels)
  }

  # Format cell-type display labels
  short_labels <- format_cell_type_labels(
    cell_types      = ct_levels,
    max_chars       = max_label_chars,
    label_overrides = label_overrides
  )

  if (swap_axes) {
    n_cols      <- n_ds
    n_rows      <- n_ct
    x_disp_lbls <- active_datasets
    y_disp_lbls <- unname(short_labels)
    x_text_size <- if (n_cols <= 12L) 9.5 else 8.5
    y_text_size <- if (n_rows <= 12L) 9.5 else if (n_rows <= 24L) 9.0 else 8.5
  } else {
    n_cols      <- n_ct
    n_rows      <- n_ds
    x_disp_lbls <- unname(short_labels)
    y_disp_lbls <- active_datasets
    x_text_size <- if (n_cols <= 10L) 9.5 else if (n_cols <= 24L) 9.0 else 8.5
    y_text_size <- 9.5
  }

  max_x_chars   <- max(nchar(x_disp_lbls), 1L, na.rm = TRUE)
  max_y_chars   <- max(nchar(y_disp_lbls), 1L, na.rm = TRUE)
  first_x_chars <- nchar(x_disp_lbls[1])

  # Estimate non-panel margins and default size by orientation
  if (swap_axes) {
    est_left_in  <- 0.58 + max_y_chars * (y_text_size * 0.54 / 72.27)
    est_right_in <- 0.24
    est_top_in   <- 0.74
    est_bot_in   <- 1.70 + max_x_chars * (x_text_size * 0.62 / 72.27) * sin(pi / 4)

    row_step_in <- if (n_rows <= 12L) 0.52 else if (n_rows <= 24L) 0.42 else 0.36
    col_step_in <- if (n_rows <= 12L) 0.52 else if (n_rows <= 24L) 0.46 else 0.42

    plot_w <- if (is.null(width)) {
      max(6.2, est_left_in + est_right_in + ((n_cols - 1L) + 2 * PANEL_EXPAND_X) * col_step_in)
    } else {
      width
    }
    plot_h <- if (is.null(height)) {
      max(4.6, est_top_in + est_bot_in + ((n_rows - 1L) + 2 * PANEL_EXPAND_Y) * row_step_in)
    } else {
      height
    }
  } else {
    est_left_in  <- 1.05
    est_right_in <- 1.45
    est_top_in   <- 0.74
    est_bot_in   <- 1.05 + max_x_chars * (x_text_size * 0.54 / 72.27) * sin(pi / 4)

    col_step_in <- if (n_cols <= 6L) {
      0.54
    } else if (n_cols <= 12L) {
      0.48
    } else if (n_cols <= 24L) {
      0.40
    } else {
      0.36
    }
    row_step_in <- if (n_cols <= 12L) 0.52 else if (n_cols <= 24L) 0.44 else 0.40

    plot_w <- if (is.null(width)) {
      max(4.8, est_left_in + est_right_in + ((n_cols - 1L) + 2 * PANEL_EXPAND_X) * col_step_in)
    } else {
      width
    }
    plot_h <- if (is.null(height)) {
      max(6.8, est_top_in + est_bot_in + ((n_rows - 1L) + 2 * PANEL_EXPAND_Y) * row_step_in)
    } else {
      height
    }
  }

  # Estimate drawable panel size (mm) for bubble sizing
  est_panel_w_mm <- max(25, (plot_w - est_left_in - est_right_in) * 25.4)
  est_panel_h_mm <- max(30, (plot_h - est_top_in  - est_bot_in)   * 25.4)

  col_pitch_mm <- est_panel_w_mm / ((n_cols - 1L) + 2 * PANEL_EXPAND_X)
  row_pitch_mm <- est_panel_h_mm / ((n_rows - 1L) + 2 * PANEL_EXPAND_Y)

  # Add left margin if first rotated x-axis label overhangs
  first_char_w_factor  <- if (swap_axes) 0.62 else 0.54
  est_left_overhang_in <- first_x_chars * (x_text_size * first_char_w_factor / 72.27) * cos(pi / 4)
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
  max_bubble_size <- (target_outer_mm - 1.15 * stroke_sig_eff) / 0.80
  max_bubble_size <- max(3.8, min(9.5, max_bubble_size))
  min_bubble_size <- max(1.6, min(2.6, max_bubble_size * 0.28))

  # Shared symmetric diverging color scale centered at r = 0
  obs_r_max <- max(abs(plot_data$pearson_r), na.rm = TRUE)
  if (!is.finite(obs_r_max) || obs_r_max <= 0) obs_r_max <- MIN_COLOR_LIMIT_R
  r_max <- if (!is.null(r_limit_override) && is.finite(r_limit_override) && r_limit_override > 0) {
    max(r_limit_override, MIN_COLOR_LIMIT_R)
  } else {
    max(obs_r_max, MIN_COLOR_LIMIT_R)
  }

  obs_size_max <- max(plot_data$neg_log10_fdr, na.rm = TRUE)
  if (!is.finite(obs_size_max) || obs_size_max <= 0) obs_size_max <- MIN_SIZE_LIMIT_NEG_LOG10_FDR
  size_upper <- if (!is.null(size_limit_override) && is.finite(size_limit_override) && size_limit_override > 0) {
    min(MAX_SIZE_LIMIT_NEG_LOG10_FDR, max(size_limit_override, MIN_SIZE_LIMIT_NEG_LOG10_FDR))
  } else {
    min(MAX_SIZE_LIMIT_NEG_LOG10_FDR, max(obs_size_max, MIN_SIZE_LIMIT_NEG_LOG10_FDR))
  }
  size_limits <- c(0, size_upper)
  # Pre-squish bubble sizes; exact values stay in neg_log10_fdr
  plot_data$neg_log10_fdr_plot <- pmin(pmax(plot_data$neg_log10_fdr, 0), size_upper)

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
    bar_width_cm <- max(3.6, min(4.6, (est_panel_w_mm / 10) * 0.38))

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

  is_ordered   <- !is.null(x_order_override)
  title_txt    <- sprintf("CSN Protein vs %s Across CPTAC Cohorts", prefix)
  subtitle_txt <- if (is_ordered) {
    sprintf("%s | %s (ordered by TP53_all) | %s", stratum, predictor, covariate_label)
  } else {
    sprintf("%s | %s | %s", stratum, predictor, covariate_label)
  }
  caption_txt <- if (plot_w < 7.2) {
    sprintf(
      "Fill: partial Pearson r (%s; red: positive, blue: negative)\nThick black outline: BH FDR < %.2g",
      covariate_label, fdr_cutoff
    )
  } else {
    sprintf(
      "Fill: partial Pearson r (%s; red: positive, blue: negative) | Thick black outline: BH FDR < %.2g",
      covariate_label, fdr_cutoff
    )
  }

  base_aes <- if (swap_axes) {
    ggplot2::aes(x = dataset, y = cell_type)
  } else {
    ggplot2::aes(x = cell_type, y = dataset)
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

  feature_axis_lab <- if (prefix == "ESTIMATE") {
    "ESTIMATE Microenvironment Scores"
  } else {
    paste(prefix, "Cell Types")
  }
  x_lab     <- if (swap_axes) "CPTAC Cohort" else feature_axis_lab
  y_lab     <- if (swap_axes) feature_axis_lab else "CPTAC Cohort"
  fill_name <- if (swap_axes) "Partial Pearson r" else "Partial\nPearson r"

  p <- ggplot2::ggplot(plot_data, base_aes) +
    ggplot2::geom_point(
      ggplot2::aes(size = neg_log10_fdr_plot, fill = pearson_r, stroke = border_thickness),
      shape = 21,
      color = "black"
    ) +
    ggplot2::scale_fill_gradient2(
      low      = color_low,
      mid      = color_mid,
      high     = color_high,
      midpoint = 0,
      limits   = c(-r_max, r_max),
      oob      = scales::squish,
      breaks   = scales::breaks_pretty(n = if (swap_axes) 4L else 5L),
      name     = fill_name
    ) +
    ggplot2::scale_size_continuous(
      range  = c(min_bubble_size, max_bubble_size),
      limits = size_limits,
      breaks = size_breaks_fn,
      name   = expression(-log[10](BH~FDR))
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
      title    = title_txt,
      subtitle = subtitle_txt,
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
        size   = 9.8,
        hjust  = 0.5,
        color  = "grey20",
        margin = ggplot2::margin(b = 10)
      ),
      plot.title.position   = "plot",
      plot.caption          = ggplot2::element_text(
        size   = 8.2,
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
  if (is.null(output_prefix)) {
    output_prefix <- sprintf("correlation_bubble_plot_%s", prefix)
  }
  out_base  <- file.path(output_dir, sprintf("%s_%s_%s%s", output_prefix, stratum, predictor, file_suffix))
  csv_file  <- if (isTRUE(save_csv)) paste0(out_base, ".csv") else NULL
  tiff_file <- paste0(out_base, ".tiff")
  pdf_file  <- paste0(out_base, ".pdf")

  # Export deterministic source data table
  if (isTRUE(save_csv)) {
    export_df <- plot_data[, setdiff(names(plot_data), "neg_log10_fdr_plot"), drop = FALSE]
    export_df$dataset   <- as.character(export_df$dataset)
    export_df$cell_type <- as.character(export_df$cell_type)
    ord_idx <- order(
      match(export_df$dataset, active_datasets),
      match(export_df$cell_type, ct_levels)
    )
    export_df <- export_df[ord_idx, , drop = FALSE]
    data.table::fwrite(export_df, csv_file)
  }

  ggplot2::ggsave(
    filename = tiff_file, plot = p,
    width = plot_w, height = plot_h, units = "in",
    dpi = dpi, bg = "white", compression = "lzw", limitsize = FALSE
  )
  ggplot2::ggsave(
    filename = pdf_file, plot = p,
    width = plot_w, height = plot_h, units = "in",
    bg = "white", limitsize = FALSE
  )

  saved_exts <- if (isTRUE(save_csv)) ".csv, .tiff, .pdf" else ".tiff, .pdf"
  message(sprintf(
    "  Saved: %s (%s) [%.2f x %.2f in]\n",
    basename(out_base), saved_exts, plot_w, plot_h
  ))
  invisible(list(
    plot      = p,
    tiff      = tiff_file,
    pdf       = pdf_file,
    csv       = csv_file,
    ct_levels = ct_levels
  ))
}

# ==============================================================================
# Section 4: Mode-Aware Cross-Dataset Bubble Plot Runner
# ==============================================================================

#' Compute shared r and -log10(FDR) limits per prefix/combo
compute_shared_bubble_limits <- function(prefix,
                                         strata,
                                         predictors,
                                         input_dir,
                                         cell_types_subset = NULL,
                                         datasets = DEFAULT_DATASETS) {
  max_abs_r  <- MIN_COLOR_LIMIT_R
  max_neglog <- MIN_SIZE_LIMIT_NEG_LOG10_FDR

  for (st in strata) {
    active_ds <- if (st == "TP53_all") datasets else setdiff(datasets, DS_SKIP_TP53_STRATIFICATION)
    for (pred in predictors) {
      rec <- suppressMessages(load_per_cohort_records(
        stratum         = st,
        prefix          = prefix,
        predictor       = pred,
        active_datasets = active_ds,
        input_dir       = input_dir
      ))
      if (is.null(rec) || nrow(rec) == 0L) next
      if (!is.null(cell_types_subset)) {
        rec <- rec[rec$cell_type %in% cell_types_subset, , drop = FALSE]
      }
      ok <- is.finite(rec$pearson_r) & is.finite(rec$BH_FDR)
      if (!any(ok)) next
      r_cand <- max(abs(rec$pearson_r[ok]), na.rm = TRUE)
      f_cand <- max(-log10(pmin(pmax(rec$BH_FDR[ok], .Machine$double.xmin), 1)), na.rm = TRUE)
      if (is.finite(r_cand) && r_cand > max_abs_r)   max_abs_r  <- r_cand
      if (is.finite(f_cand) && f_cand > max_neglog)  max_neglog <- f_cand
    }
  }

  list(
    r_limit    = max(max_abs_r, MIN_COLOR_LIMIT_R),
    size_limit = min(MAX_SIZE_LIMIT_NEG_LOG10_FDR, max(max_neglog, MIN_SIZE_LIMIT_NEG_LOG10_FDR))
  )
}

run_bubble_plots_for_mode <- function(cov_mode, base_input_dir, base_meta_dir, base_output_dir) {
  is_purity_adj <- identical(cov_mode, "PurityAdj")
  mode_in_dir   <- if (is_purity_adj) base_input_dir  else file.path(base_input_dir,  NO_PURITY_SUBDIR)
  mode_meta_dir <- if (is_purity_adj) base_meta_dir   else file.path(base_meta_dir,   NO_PURITY_SUBDIR)
  mode_out_dir  <- if (is_purity_adj) base_output_dir else file.path(base_output_dir, NO_PURITY_SUBDIR)
  cov_label     <- if (is_purity_adj) {
    "Covariates: Sex, Age, WES_purity"
  } else {
    "Covariates: Sex, Age (no purity)"
  }

  if (!dir.exists(mode_in_dir)) {
    message(sprintf("[%s] Correlation input directory not found (%s); skipping mode.", cov_mode, mode_in_dir))
    return(invisible(NULL))
  }
  dir.create(mode_out_dir, recursive = TRUE, showWarnings = FALSE)

  message("\n############################################################")
  message(sprintf("  Covariate Mode : %s (%s)", cov_mode, cov_label))
  message(sprintf("  Input dir      : %s", mode_in_dir))
  message(sprintf("  Meta dir       : %s", mode_meta_dir))
  message(sprintf("  Output dir     : %s", mode_out_dir))
  message("############################################################\n")

  tp53_all_x_orders <- list()
  ordered_strata <- c(
    intersect("TP53_all", STRATA_TO_RUN),
    setdiff(STRATA_TO_RUN, "TP53_all")
  )

  # --- 4a. Full per-prefix panels (shared color & size scales per prefix) ---
  if (RUN_FULL_PREFIX_PLOTS) {
    prefix_limits <- list()
    for (prefix_name in PREFIXES_TO_RUN) {
      prefix_limits[[prefix_name]] <- compute_shared_bubble_limits(
        prefix     = prefix_name,
        strata     = ordered_strata,
        predictors = PREDICTORS_TO_RUN,
        input_dir  = mode_in_dir
      )
      message(sprintf(
        "[%s] Shared scale for %s: r in [%.2f, %.2f] | -log10(FDR) in [0, %.2f]",
        cov_mode, prefix_name,
        -prefix_limits[[prefix_name]]$r_limit,
        prefix_limits[[prefix_name]]$r_limit,
        prefix_limits[[prefix_name]]$size_limit
      ))
    }

    for (stratum_name in ordered_strata) {
      for (prefix_name in PREFIXES_TO_RUN) {
        sub_out_dir <- file.path(mode_out_dir, stratum_name, prefix_name)
        lims <- prefix_limits[[prefix_name]]

        for (predictor_name in PREDICTORS_TO_RUN) {
          res <- tryCatch(
            generate_correlation_bubble_plot(
              stratum             = stratum_name,
              prefix              = prefix_name,
              predictor           = predictor_name,
              r_limit_override    = lims$r_limit,
              size_limit_override = lims$size_limit,
              covariate_label     = cov_label,
              input_dir           = mode_in_dir,
              meta_dir            = mode_meta_dir,
              orientation         = "horizontal",
              output_dir          = sub_out_dir,
              save_csv            = TRUE
            ),
            error = function(e) {
              message(sprintf("  [ERROR] %s | %s | %s | %s: %s",
                              cov_mode, stratum_name, prefix_name, predictor_name, conditionMessage(e)))
              NULL
            }
          )

          if (isTRUE(GENERATE_TRANSPOSED) && !is.null(res)) {
            tryCatch(
              generate_correlation_bubble_plot(
                stratum             = stratum_name,
                prefix              = prefix_name,
                predictor           = predictor_name,
                r_limit_override    = lims$r_limit,
                size_limit_override = lims$size_limit,
                covariate_label     = cov_label,
                input_dir           = mode_in_dir,
                meta_dir            = mode_meta_dir,
                orientation         = "vertical",
                output_dir          = sub_out_dir,
                file_suffix         = "_transposed",
                save_csv            = FALSE
              ),
              error = function(e) {
                message(sprintf("  [ERROR] %s | %s | %s | %s_transposed: %s",
                                cov_mode, stratum_name, prefix_name, predictor_name, conditionMessage(e)))
              }
            )
          }

          ord_key <- paste(prefix_name, predictor_name, sep = "|")
          if (stratum_name == "TP53_all" && !is.null(res) && length(res$ct_levels) > 0L) {
            tp53_all_x_orders[[ord_key]] <- res$ct_levels
          }

          if (stratum_name %in% c("TP53_WT", "TP53_MUT")) {
            ref_x <- tp53_all_x_orders[[ord_key]]
            if (!is.null(ref_x) && length(ref_x) > 0L) {
              ord_res <- tryCatch(
                generate_correlation_bubble_plot(
                  stratum             = stratum_name,
                  prefix              = prefix_name,
                  predictor           = predictor_name,
                  x_order_override    = ref_x,
                  r_limit_override    = lims$r_limit,
                  size_limit_override = lims$size_limit,
                  covariate_label     = cov_label,
                  input_dir           = mode_in_dir,
                  meta_dir            = mode_meta_dir,
                  orientation         = "horizontal",
                  output_dir          = sub_out_dir,
                  file_suffix         = "_ordered",
                  save_csv            = TRUE
                ),
                error = function(e) {
                  message(sprintf("  [ERROR] %s | %s | %s | %s_ordered: %s",
                                  cov_mode, stratum_name, prefix_name, predictor_name, conditionMessage(e)))
                  NULL
                }
              )

              if (isTRUE(GENERATE_TRANSPOSED) && !is.null(ord_res)) {
                tryCatch(
                  generate_correlation_bubble_plot(
                    stratum             = stratum_name,
                    prefix              = prefix_name,
                    predictor           = predictor_name,
                    x_order_override    = ref_x,
                    r_limit_override    = lims$r_limit,
                    size_limit_override = lims$size_limit,
                    covariate_label     = cov_label,
                    input_dir           = mode_in_dir,
                    meta_dir            = mode_meta_dir,
                    orientation         = "vertical",
                    output_dir          = sub_out_dir,
                    file_suffix         = "_ordered_transposed",
                    save_csv            = FALSE
                  ),
                  error = function(e) {
                    message(sprintf("  [ERROR] %s | %s | %s | %s_ordered_transposed: %s",
                                    cov_mode, stratum_name, prefix_name, predictor_name, conditionMessage(e)))
                  }
                )
              }
            }
          }
        }
      }
    }
  }

  # --- 4b. Curated cell-type subsets ----------------------------------------
  if (RUN_CUSTOM_COMBOS && length(CELL_TYPE_COMBOS) > 0L) {
    for (combo_name in names(CELL_TYPE_COMBOS)) {
      combo_cfg <- CELL_TYPE_COMBOS[[combo_name]]
      if (is.null(combo_cfg$prefix) || is.null(combo_cfg$cell_types) || length(combo_cfg$cell_types) == 0L) {
        warning(sprintf("Skipping malformed CELL_TYPE_COMBOS entry: '%s'", combo_name))
        next
      }
      combo_orient   <- if (!is.null(combo_cfg$orientation)) combo_cfg$orientation else "horizontal"
      swapped_orient <- if (combo_orient == "horizontal") "vertical" else "horizontal"

      combo_lims <- compute_shared_bubble_limits(
        prefix            = combo_cfg$prefix,
        strata            = ordered_strata,
        predictors        = PREDICTORS_TO_RUN,
        input_dir         = mode_in_dir,
        cell_types_subset = combo_cfg$cell_types
      )
      message(sprintf(
        "[%s] Shared scale for combo '%s': r in [%.2f, %.2f] | -log10(FDR) in [0, %.2f]",
        cov_mode, combo_name,
        -combo_lims$r_limit, combo_lims$r_limit, combo_lims$size_limit
      ))

      for (stratum_name in ordered_strata) {
        combo_out_dir <- file.path(mode_out_dir, "custom_combos", combo_name, stratum_name)
        for (predictor_name in PREDICTORS_TO_RUN) {
          combo_res <- tryCatch(
            generate_correlation_bubble_plot(
              stratum             = stratum_name,
              prefix              = combo_cfg$prefix,
              predictor           = predictor_name,
              cell_types_subset   = combo_cfg$cell_types,
              r_limit_override    = combo_lims$r_limit,
              size_limit_override = combo_lims$size_limit,
              covariate_label     = cov_label,
              input_dir           = mode_in_dir,
              meta_dir            = mode_meta_dir,
              orientation         = combo_orient,
              output_dir          = combo_out_dir,
              output_prefix       = paste0("correlation_bubble_plot_", combo_name),
              save_csv            = TRUE
            ),
            error = function(e) {
              message(sprintf("  [ERROR] %s | combo=%s | %s | %s: %s",
                              cov_mode, combo_name, stratum_name, predictor_name, conditionMessage(e)))
              NULL
            }
          )

          if (isTRUE(GENERATE_TRANSPOSED) && !is.null(combo_res)) {
            tryCatch(
              generate_correlation_bubble_plot(
                stratum             = stratum_name,
                prefix              = combo_cfg$prefix,
                predictor           = predictor_name,
                cell_types_subset   = combo_cfg$cell_types,
                r_limit_override    = combo_lims$r_limit,
                size_limit_override = combo_lims$size_limit,
                covariate_label     = cov_label,
                input_dir           = mode_in_dir,
                meta_dir            = mode_meta_dir,
                orientation         = swapped_orient,
                output_dir          = combo_out_dir,
                output_prefix       = paste0("correlation_bubble_plot_", combo_name),
                file_suffix         = "_transposed",
                save_csv            = FALSE
              ),
              error = function(e) {
                message(sprintf("  [ERROR] %s | combo=%s | %s | %s_transposed: %s",
                                cov_mode, combo_name, stratum_name, predictor_name, conditionMessage(e)))
              }
            )
          }
        }
      }
    }
  }

  # --- Reproducibility record ---
  writeLines(
    c(
      paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste("Project root:", BASE_DIR),
      paste("Covariate mode:", cov_mode, sprintf("(%s)", cov_label)),
      paste("Correlation input directory:", mode_in_dir),
      paste("Meta ordering directory:", mode_meta_dir),
      paste("Output directory:", mode_out_dir),
      paste("Predictors:", paste(PREDICTORS_TO_RUN, collapse = ", ")),
      paste("Strata:", paste(STRATA_TO_RUN, collapse = ", ")),
      paste("Prefixes:", paste(PREFIXES_TO_RUN, collapse = ", ")),
      sprintf(
        "Scale floors/caps: min |r| = %.2f | min -log10(FDR) = %.2f | max -log10(FDR) = %.2f (shared per prefix/combo)",
        MIN_COLOR_LIMIT_R, MIN_SIZE_LIMIT_NEG_LOG10_FDR, MAX_SIZE_LIMIT_NEG_LOG10_FDR
      ),
      sprintf(
        "RUN_FULL_PREFIX_PLOTS = %s | RUN_CUSTOM_COMBOS = %s | GENERATE_TRANSPOSED = %s | Combos: %s",
        RUN_FULL_PREFIX_PLOTS, RUN_CUSTOM_COMBOS, GENERATE_TRANSPOSED,
        if (length(CELL_TYPE_COMBOS) > 0L) paste(names(CELL_TYPE_COMBOS), collapse = ", ") else "none"
      ),
      sprintf("Bold outline cutoff: BH FDR < %.2g | DPI: %d", FDR_SIG_CUTOFF, OUT_DPI),
      "",
      utils::capture.output(utils::sessionInfo())
    ),
    file.path(mode_out_dir, "sessionInfo.txt")
  )
  invisible(NULL)
}

# ==============================================================================
# Section 5: Execute Across All Covariate Modes
# ==============================================================================

message("\n============================================================")
message("  CSN Protein vs Cell Type Cross-Dataset Bubble Plots")
message("  Project root    : ", BASE_DIR)
message("  Base input dir  : ", INPUT_DIR)
message("  Base output dir : ", OUTPUT_DIR)
message("  Covariate modes : ", paste(COVARIATE_MODES, collapse = ", "))
message("  Predictors      : ", paste(PREDICTORS_TO_RUN, collapse = ", "))
message("  Strata          : ", paste(STRATA_TO_RUN, collapse = ", "))
message("  Prefixes        : ", paste(PREFIXES_TO_RUN, collapse = ", "))
message("============================================================\n")

for (cov_mode in COVARIATE_MODES) {
  run_bubble_plots_for_mode(
    cov_mode        = cov_mode,
    base_input_dir  = INPUT_DIR,
    base_meta_dir   = META_DIR,
    base_output_dir = OUTPUT_DIR
  )
}

message("\nAll cross-dataset cell-type correlation bubble plots generated successfully in: ", OUTPUT_DIR)
