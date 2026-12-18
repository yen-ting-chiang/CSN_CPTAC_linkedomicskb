################################################################################
# CSN Subunits vs Cell-Type Single-Cohort Heatmaps
#
# Input : Per-cohort partial correlation outputs from CSN_subunits_protein_abundance_cell_type_correlation.R (PurityAdj and NoPurity).
# Method: Render per-cohort 1:1 partial Pearson r heatmaps (all, subunits_only, resid_only) with shared scales and grey NA tiles.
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

HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)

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

BASE_DIR  <- resolve_base_path()
INPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation")
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation_single_dataset_heatmap")
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# Color palette options
HM_COLORSET <- "BLUE_RED_CRIMSON"

HM_PALETTES <- list(
  GSEA_DEFAULT      = c(neg = "#053061", mid = "#FFFFFF", pos = "#67001F"),
  BLUE_RED          = c(neg = "#2166AC", mid = "#F7F7F7", pos = "#B2182B"),
  BLUE_ORANGE       = c(neg = "#2B8CBE", mid = "#F7F7F7", pos = "#E34A33"),
  GREEN_MAGENTA     = c(neg = "#1B7837", mid = "#F7F7F7", pos = "#762A83"),
  BLUE_RED_DEEP     = c(neg = "#08306B", mid = "#F7F7F7", pos = "#7F0000"),
  BLUE_RED_BRIGHT   = c(neg = "#1F78B4", mid = "#FFFFFF", pos = "#E31A1C"),
  BLUE_RED_LIGHT    = c(neg = "#6BAED6", mid = "#F7F7F7", pos = "#FB6A4A"),
  BLUE_RED_TWILIGHT = c(neg = "#2C7FB8", mid = "#EEEEEE", pos = "#D7301F"),
  BLUE_RED_CRIMSON  = c(neg = "#0B3C5D", mid = "#FAFAFA", pos = "#B80C09")
)

# Canonical x-axis predictor ordering and the 3 exported heatmap variants
SUBUNIT_NAMES <- c(
  "GPS1", "COPS2", "COPS3", "COPS4", "COPS5",
  "COPS6", "COPS7A", "COPS7B", "COPS8", "COPS9"
)
RESID_NAMES <- paste0("resid_", SUBUNIT_NAMES)

PRED_ORDER_ALL      <- c("CSN_SCORE", SUBUNIT_NAMES, RESID_NAMES)
PRED_ORDER_SUBUNITS <- c("CSN_SCORE", SUBUNIT_NAMES)
PRED_ORDER_RESID    <- c("CSN_SCORE", RESID_NAMES)

PRED_VARIANTS <- list(
  all = list(
    suffix = "",
    label  = NULL,
    preds  = PRED_ORDER_ALL
  ),
  subunits_only = list(
    suffix = "_subunits_only",
    label  = "CSN_SCORE & Subunits",
    preds  = PRED_ORDER_SUBUNITS
  ),
  resid_only = list(
    suffix = "_resid_only",
    label  = "CSN_SCORE & Residual Subunits",
    preds  = PRED_ORDER_RESID
  )
)

# Output settings: both 600 DPI raster TIFF and editable vector PDF
OUT_FORMATS <- c("TIFF", "PDF")
OUT_DPI     <- 600L

# Plot generation toggles
RUN_FULL_PREFIX_PLOTS <- TRUE  # plot all prefixes
RUN_CUSTOM_COMBOS     <- TRUE  # Set FALSE to skip CELL_TYPE_COMBOS

# Covariate adjustment modes mirrored from upstream cell_type_correlation.R
COVARIATE_MODES  <- c("PurityAdj", "NoPurity")
NO_PURITY_SUBDIR <- "NoPurity_SexAge_only"

# Minimum symmetric |r| color-scale floor
MIN_COLOR_LIMIT_R <- 0.40

# Optional curated cell-type subsets (top-to-bottom y-axis order)
CELL_TYPE_COMBOS <- list()

# ==============================================================================
# Section 2: Heatmap Helper Functions
# ==============================================================================

#' Compute x-axis positions with gaps between predictor blocks
compute_block_xpos <- function(present_preds, gap = 0.4) {
  block_of <- function(p) {
    if (p == "CSN_SCORE") return(1L)
    if (startsWith(p, "resid_")) return(3L)
    2L
  }
  pos_map <- numeric(length(present_preds))
  names(pos_map) <- present_preds
  pos <- 0
  prev_block <- NA_integer_
  for (p in present_preds) {
    blk <- block_of(p)
    if (!is.na(prev_block) && blk != prev_block) {
      pos <- pos + gap
    }
    pos <- pos + 1
    pos_map[p] <- pos
    prev_block <- blk
  }
  pos_map
}

#' Order cell types descending by CSN_SCORE pearson_r
compute_y_order <- function(sub_dt, pred_order = PRED_ORDER_ALL) {
  present_preds <- intersect(pred_order, unique(sub_dt$predictor))
  if (length(present_preds) == 0L) return(character(0))

  dt <- data.table::copy(sub_dt[predictor %in% present_preds])
  all_cts <- unique(dt$cell_type)

  mean_tbl <- dt[, .(
    m = if (any(is.finite(pearson_r))) mean(pearson_r[is.finite(pearson_r)]) else NA_real_
  ), by = cell_type]
  mean_order <- mean_tbl[order(-m, cell_type, na.last = TRUE)]$cell_type

  csn_dt <- dt[predictor == "CSN_SCORE" & is.finite(pearson_r)]
  if (nrow(csn_dt) > 0L) {
    csn_dt  <- unique(csn_dt, by = "cell_type")
    ord_csn <- csn_dt[order(-pearson_r, cell_type)]$cell_type
    extras  <- setdiff(mean_order, ord_csn)
    y_order <- unique(c(ord_csn, extras))
  } else {
    y_order <- unique(mean_order)
  }

  unique(c(y_order, setdiff(all_cts, y_order)))
}

#' Save ggplot object cleanly to TIFF (600 DPI LZW) and/or vector PDF
save_heatmap_files <- function(g, out_dir, base_bn, width, height,
                               out_formats = OUT_FORMATS, dpi = OUT_DPI,
                               log_tag = "") {
  fmts   <- toupper(out_formats)
  any_ok <- FALSE

  for (f in fmts) {
    target <- file.path(out_dir, paste0(base_bn, ".", tolower(f)))
    if (f == "TIFF") {
      tryCatch({
        if (HAS_RAGG) {
          ragg::agg_tiff(
            filename = target, width = width, height = height,
            units = "in", res = dpi, compression = "lzw"
          )
          invisible(print(g))
          grDevices::dev.off()
        } else {
          ggplot2::ggsave(
            filename = target, plot = g,
            width = width, height = height, units = "in", dpi = dpi,
            bg = "white", compression = "lzw", limitsize = FALSE
          )
        }
        message(sprintf("  %s Saved: %s", log_tag, basename(target)))
        any_ok <- TRUE
      }, error = function(e) {
        message(sprintf("  %s TIFF save failed: %s", log_tag, conditionMessage(e)))
        try(grDevices::dev.off(), silent = TRUE)
      })
    } else if (f %in% c("PDF", "PNG", "JPG", "JPEG")) {
      tryCatch({
        ggplot2::ggsave(
          filename = target, plot = g,
          width = width, height = height, units = "in", dpi = dpi,
          bg = "white", limitsize = FALSE
        )
        message(sprintf("  %s Saved: %s", log_tag, basename(target)))
        any_ok <- TRUE
      }, error = function(e) {
        message(sprintf("  %s %s save failed: %s", log_tag, f, conditionMessage(e)))
      })
    }
  }

  any_ok
}

#' Build wide-format Source Data table (cell_type x predictors)
build_wide_source_data <- function(plot_dt, y_order, present_preds) {
  sub <- data.table::copy(plot_dt[cell_type %in% y_order & predictor %in% present_preds])
  sub <- unique(sub, by = c("cell_type", "predictor"))

  wide_r   <- data.table::dcast(sub, cell_type ~ predictor, value.var = "pearson_r")
  wide_fdr <- data.table::dcast(sub, cell_type ~ predictor, value.var = "BH_FDR")

  r_cols   <- setdiff(names(wide_r), "cell_type")
  fdr_cols <- setdiff(names(wide_fdr), "cell_type")
  data.table::setnames(wide_r,   r_cols,   paste0("pearson_r_", r_cols))
  data.table::setnames(wide_fdr, fdr_cols, paste0("BH_FDR_",    fdr_cols))

  wide_out <- merge(wide_r, wide_fdr, by = "cell_type", all = TRUE)
  wide_out <- merge(
    data.table::data.table(cell_type = y_order),
    wide_out,
    by    = "cell_type",
    all.x = TRUE,
    sort  = FALSE
  )

  ord_cols <- c(
    "cell_type",
    intersect(paste0("pearson_r_", present_preds), names(wide_out)),
    intersect(paste0("BH_FDR_",    present_preds), names(wide_out))
  )
  data.table::setcolorder(wide_out, ord_cols)
  wide_out[match(y_order, wide_out$cell_type)]
}

#' Render and export one single-dataset heatmap (+ long and wide CSVs)
plot_correlation_single_dataset_heatmap <- function(
    plot_dt,
    dataset_name,
    stratum,
    prefix,
    out_dir,
    y_order_override     = NULL,
    file_suffix          = "",
    title_override       = NULL,
    base_name_prefix     = NULL,
    color_limit_override = NULL,
    covariate_label      = "Covariates: Sex, Age, WES_purity",
    palette              = HM_PALETTES[[HM_COLORSET]],
    pred_order           = PRED_ORDER_ALL,
    out_formats          = OUT_FORMATS,
    dpi                  = OUT_DPI
) {
  log_tag <- sprintf("[%s|%s|%s%s]", dataset_name, stratum, prefix, file_suffix)

  if (nrow(plot_dt) == 0L) {
    message(sprintf("  %s No data, skip.", log_tag))
    return(invisible(NULL))
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Retain only predictors that have at least one finite correlation value
  fin_preds     <- unique(plot_dt[is.finite(pearson_r)]$predictor)
  present_preds <- intersect(pred_order, fin_preds)
  if (length(present_preds) == 0L) {
    message(sprintf("  %s No predictors with finite correlations, skip.", log_tag))
    return(invisible(NULL))
  }

  work_dt <- data.table::copy(plot_dt[predictor %in% present_preds])
  work_dt <- unique(work_dt, by = c("predictor", "cell_type"))

  # Determine y-axis cell-type order (native or locked to same cohort's TP53_all)
  if (is.null(y_order_override)) {
    # Retain cell types with at least one finite correlation across predictors
    fin_cts <- unique(work_dt[is.finite(pearson_r)]$cell_type)
    work_dt <- work_dt[cell_type %in% fin_cts]
    y_order <- compute_y_order(work_dt, pred_order = present_preds)
  } else {
    y_order <- unique(y_order_override)
    if (!any(work_dt$cell_type %in% y_order & is.finite(work_dt$pearson_r))) {
      message(sprintf("  %s No overlapping finite cell types for ordered panel, skip.", log_tag))
      return(invisible(NULL))
    }
    work_dt <- work_dt[cell_type %in% y_order]
  }

  if (length(y_order) == 0L) {
    message(sprintf("  %s No evaluable cell types, skip.", log_tag))
    return(invisible(NULL))
  }

  # Complete full grid so missing cells render in grey
  pos_map <- compute_block_xpos(present_preds, gap = 0.4)
  grid_dt <- data.table::CJ(predictor = present_preds, cell_type = y_order, unique = TRUE)
  grid_dt <- merge(
    grid_dt,
    work_dt[, .(predictor, cell_type, pearson_r, BH_FDR)],
    by    = c("predictor", "cell_type"),
    all.x = TRUE
  )
  grid_dt[, cell_type := factor(cell_type, levels = rev(y_order))]
  grid_dt[, xpos      := unname(pos_map[predictor])]

  # Shared symmetric color scale floored at MIN_COLOR_LIMIT_R
  fin_vals <- grid_dt$pearson_r[is.finite(grid_dt$pearson_r)]
  obs_L    <- if (length(fin_vals) > 0L) max(abs(fin_vals)) else MIN_COLOR_LIMIT_R
  L <- if (!is.null(color_limit_override) && is.finite(color_limit_override) && color_limit_override > 0) {
    max(color_limit_override, MIN_COLOR_LIMIT_R)
  } else {
    max(obs_L, MIN_COLOR_LIMIT_R)
  }
  if (!is.finite(L) || L <= 0) L <- 1

  # Significant cells (BH_FDR < 0.05) marked with black asterisks
  sig_dt <- grid_dt[is.finite(BH_FDR) & BH_FDR < 0.05 & is.finite(pearson_r)]

  # Clean display labels (underscores -> spaces on y-axis only)
  y_display_map <- setNames(gsub("_", " ", y_order, fixed = TRUE), y_order)

  # Sample size annotation for subtitle
  n_str <- if ("n_samples" %in% names(work_dt) &&
               any(is.finite(work_dt$n_samples[is.finite(work_dt$pearson_r)]))) {
    n_fin <- work_dt$n_samples[is.finite(work_dt$pearson_r) & is.finite(work_dt$n_samples)]
    n_lo  <- min(n_fin)
    n_hi  <- max(n_fin)
    if (n_lo == n_hi) sprintf("n = %d", n_hi) else sprintf("n = %d-%d", n_lo, n_hi)
  } else {
    ""
  }

  title_txt <- if (!is.null(title_override)) {
    title_override
  } else if (nzchar(file_suffix)) {
    sprintf("CSN Subunit Protein vs %s (%s | %s; ordered by TP53_all)",
            prefix, dataset_name, stratum)
  } else {
    sprintf("CSN Subunit Protein vs %s (%s | %s)", prefix, dataset_name, stratum)
  }
  subtitle_txt <- if (nzchar(n_str)) {
    sprintf("%s | %s | Fill: Partial Pearson r | * BH FDR < 0.05 | Grey: NA", n_str, covariate_label)
  } else {
    sprintf("%s | Fill: Partial Pearson r | * BH FDR < 0.05 | Grey: NA", covariate_label)
  }

  # Compute canvas dimensions for exact 1:1 square cells with unclipped labels
  n_ct        <- length(y_order)
  x_span      <- (max(pos_map[present_preds]) - min(pos_map[present_preds])) + 1.2
  y_span      <- n_ct + 0.2
  cell_in     <- 0.24
  max_y_chars <- max(nchar(unname(y_display_map)), na.rm = TRUE)
  max_x_chars <- max(nchar(present_preds), na.rm = TRUE)
  left_in     <- max(1.6, min(6.5, max_y_chars * 0.082 + 0.55))
  right_in    <- max(1.8, max_x_chars * 0.060 + 1.20)
  W           <- max(5.5, x_span * cell_in + left_in + right_in)

  title_wrapped <- if (!is.null(title_txt) && nzchar(title_txt)) {
    paste(strwrap(title_txt, width = max(38L, floor(W * 8.0))), collapse = "\n")
  } else {
    NULL
  }
  subtitle_wrapped <- if (!is.null(subtitle_txt) && nzchar(subtitle_txt)) {
    paste(strwrap(subtitle_txt, width = max(44L, floor(W * 9.0))), collapse = "\n")
  } else {
    NULL
  }
  n_title_lines    <- if (!is.null(title_wrapped)) length(strsplit(title_wrapped, "\n", fixed = TRUE)[[1]]) else 0L
  n_subtitle_lines <- if (!is.null(subtitle_wrapped)) length(strsplit(subtitle_wrapped, "\n", fixed = TRUE)[[1]]) else 0L
  top_in           <- max(1.7, max_x_chars * 0.065 + 0.80 + n_title_lines * 0.24 + n_subtitle_lines * 0.20)
  bottom_in        <- 0.55
  H                <- max(3.4, y_span * cell_in + top_in + bottom_in)

  g <- ggplot2::ggplot(grid_dt, ggplot2::aes(x = xpos, y = cell_type, fill = pearson_r)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, colour = NA) +
    ggplot2::geom_text(
      data        = sig_dt,
      ggplot2::aes(x = xpos, y = cell_type, label = "*"),
      size        = 4.0,
      colour      = "black",
      fontface    = "bold",
      vjust       = 0.76,
      inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_gradient2(
      low      = palette[["neg"]],
      mid      = palette[["mid"]],
      high     = palette[["pos"]],
      limits   = c(-L, L),
      midpoint = 0,
      oob      = scales::squish,
      na.value = "grey88",
      name     = "Partial\nPearson r"
    ) +
    ggplot2::scale_x_continuous(
      breaks   = unname(pos_map[present_preds]),
      labels   = present_preds,
      expand   = ggplot2::expansion(add = c(0.6, 0.6)),
      position = "top"
    ) +
    ggplot2::scale_y_discrete(
      labels = y_display_map,
      expand = ggplot2::expansion(add = c(0.6, 0.6))
    ) +
    ggplot2::labs(
      x        = NULL,
      y        = NULL,
      title    = title_wrapped,
      subtitle = subtitle_wrapped
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid       = ggplot2::element_blank(),
      text             = ggplot2::element_text(color = "black"),
      plot.title       = ggplot2::element_text(size = 11.5, face = "bold", color = "black", hjust = 0, margin = ggplot2::margin(b = 6)),
      plot.subtitle    = ggplot2::element_text(size = 9.5, color = "black", hjust = 0, margin = ggplot2::margin(b = 6)),
      plot.caption     = ggplot2::element_text(size = 8.5, color = "black", hjust = 1, margin = ggplot2::margin(t = 6)),
      axis.title       = ggplot2::element_text(color = "black"),
      axis.text        = ggplot2::element_text(color = "black"),
      axis.text.x.top  = ggplot2::element_text(
        angle = 45, hjust = 0, vjust = 0, size = 9, color = "black",
        margin = ggplot2::margin(b = 8)
      ),
      axis.text.y      = ggplot2::element_text(size = 9, color = "black"),
      legend.title     = ggplot2::element_text(size = 10, color = "black"),
      legend.text      = ggplot2::element_text(size = 9, color = "black"),
      strip.text       = ggplot2::element_text(color = "black"),
      legend.position  = "right",
      plot.margin      = ggplot2::margin(10, 22, 10, 10),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA)
    ) +
    ggplot2::coord_fixed(ratio = 1, clip = "off")

  bn_head <- if (!is.null(base_name_prefix)) {
    base_name_prefix
  } else {
    paste0(dataset_name, "_", stratum, "_", prefix)
  }
  base_bn <- paste0(bn_head, "_single_dataset_correlation_heatmap", file_suffix)
  save_heatmap_files(
    g = g, out_dir = out_dir, base_bn = base_bn,
    width = W, height = H, out_formats = out_formats, dpi = dpi, log_tag = log_tag
  )

  # Export long-format plotted data
  export_long <- data.table::copy(work_dt)
  export_long[, predictor_f := factor(predictor, levels = present_preds)]
  export_long[, cell_type_f := factor(cell_type, levels = y_order)]
  export_long <- export_long[order(predictor_f, cell_type_f)]
  export_long[, c("predictor_f", "cell_type_f") := NULL]
  data.table::fwrite(export_long, file.path(out_dir, paste0(base_bn, "_data.csv")))

  # Export wide-format Source Data table
  wide_dt <- build_wide_source_data(work_dt, y_order = y_order, present_preds = present_preds)
  data.table::fwrite(wide_dt, file.path(out_dir, paste0(base_bn, "_wide.csv")))

  invisible(list(plot = g, width = W, height = H, y_order = y_order))
}

# ==============================================================================
# Section 3: Mode-Aware Single-Dataset Heatmap Runner
# ==============================================================================

run_single_dataset_heatmaps_for_mode <- function(cov_mode, base_input_dir, base_out_root) {
  is_purity_adj <- identical(cov_mode, "PurityAdj")
  mode_in_dir   <- if (is_purity_adj) base_input_dir else file.path(base_input_dir, NO_PURITY_SUBDIR)
  mode_out_root <- if (is_purity_adj) base_out_root  else file.path(base_out_root,  NO_PURITY_SUBDIR)
  cov_label     <- if (is_purity_adj) {
    "Covariates: Sex, Age, WES_purity"
  } else {
    "Covariates: Sex, Age (no purity)"
  }

  if (!dir.exists(mode_in_dir)) {
    message(sprintf("[%s] Input directory not found (%s); skipping mode.", cov_mode, mode_in_dir))
    return(invisible(NULL))
  }

  all_files <- list.files(
    mode_in_dir,
    pattern    = "_correlation_predictor_.*\\.csv$",
    recursive  = TRUE,
    full.names = TRUE
  )
  all_files <- all_files[!grepl("^ALL_", basename(all_files))]
  all_files <- all_files[!grepl("TP53_MUT_vs_WT_diff", all_files, fixed = TRUE)]
  if (is_purity_adj) {
    all_files <- all_files[!grepl(paste0("(^|/|\\\\)", NO_PURITY_SUBDIR, "(/|\\\\)"), all_files)]
  }

  if (length(all_files) == 0L) {
    if (is_purity_adj) {
      stop(
        "No per-cohort correlation result files found in: ", mode_in_dir,
        "\nPlease run CSN_subunits_protein_abundance_cell_type_correlation.R first.",
        call. = FALSE
      )
    } else {
      message(sprintf("[%s] No per-cohort correlation files found in %s; skipping mode.",
                      cov_mode, mode_in_dir))
      return(invisible(NULL))
    }
  }

  dir.create(mode_out_root, showWarnings = FALSE, recursive = TRUE)

  message("\n############################################################")
  message(sprintf("  Covariate Mode : %s (%s)", cov_mode, cov_label))
  message(sprintf("  Input dir      : %s", mode_in_dir))
  message(sprintf("  Output dir     : %s", mode_out_root))
  message("############################################################\n")

  message(sprintf("[%s] Found %d per-cohort result files. Loading ...", cov_mode, length(all_files)))
  dt_list <- lapply(all_files, data.table::fread)
  full_dt <- data.table::rbindlist(dt_list, use.names = TRUE, fill = TRUE)

  req_cols <- c("dataset", "stratum", "prefix", "predictor",
                "cell_type", "pearson_r", "BH_FDR")
  missing_cols <- setdiff(req_cols, names(full_dt))
  if (length(missing_cols) > 0L) {
    stop("[", cov_mode, "] Missing required column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  full_dt[, `:=`(
    pearson_r = as.numeric(pearson_r),
    BH_FDR    = as.numeric(BH_FDR)
  )]
  full_dt <- unique(full_dt, by = c("dataset", "stratum", "prefix", "predictor", "cell_type"))

  message(sprintf("[%s] Total unique records loaded : %d", cov_mode, nrow(full_dt)))
  message(sprintf("[%s] Datasets found              : %s", cov_mode, paste(sort(unique(full_dt$dataset)), collapse = ", ")))
  message(sprintf("[%s] Strata found                : %s", cov_mode, paste(sort(unique(full_dt$stratum)), collapse = ", ")))
  message(sprintf("[%s] Prefixes found              : %s\n", cov_mode, paste(sort(unique(full_dt$prefix)), collapse = ", ")))

  strata   <- sort(unique(full_dt$stratum))
  prefixes <- sort(unique(full_dt$prefix))
  datasets <- sort(unique(full_dt$dataset))

  # Pre-compute per-cohort TP53_all y-orderings and shared color limits
  tp53_all_orders  <- list()
  shared_ds_limits <- list()
  for (ds in datasets) {
    for (pfx in prefixes) {
      dp_key <- paste(ds, pfx, sep = "|")
      dp_dt  <- full_dt[dataset == ds & prefix == pfx & predictor %in% PRED_ORDER_ALL]
      vals   <- dp_dt$pearson_r[is.finite(dp_dt$pearson_r)]
      shared_ds_limits[[dp_key]] <- max(if (length(vals) > 0L) max(abs(vals)) else MIN_COLOR_LIMIT_R,
                                        MIN_COLOR_LIMIT_R)
      if ("TP53_all" %in% strata) {
        ref_dt <- dp_dt[stratum == "TP53_all"]
        if (nrow(ref_dt) > 0L) {
          fin_cts <- unique(ref_dt[is.finite(pearson_r)]$cell_type)
          if (length(fin_cts) > 0L) {
            tp53_all_orders[[dp_key]] <- compute_y_order(
              ref_dt[cell_type %in% fin_cts], pred_order = PRED_ORDER_ALL
            )
          }
        }
      }
    }
  }

  # --- 3a. Full per-prefix heatmaps -----------------------------------------
  if (RUN_FULL_PREFIX_PLOTS) {
    for (strat in strata) {
      for (pfx in prefixes) {
        for (ds in datasets) {
          sub_dt <- full_dt[stratum == strat & prefix == pfx & dataset == ds]
          if (nrow(sub_dt) == 0L) next

          dp_key  <- paste(ds, pfx, sep = "|")
          L_share <- shared_ds_limits[[dp_key]]
          message(sprintf("\n---------- [%s] %s | %s | %s (shared +/-%.2f) ----------",
                          cov_mode, ds, strat, pfx, L_share))
          pfx_out_dir <- file.path(mode_out_root, strat, pfx)

          fin_sub_cts <- unique(sub_dt[is.finite(pearson_r)]$cell_type)
          yo_native   <- compute_y_order(
            sub_dt[cell_type %in% fin_sub_cts],
            pred_order = PRED_ORDER_ALL
          )

          # 1. Native ordering across all 3 predictor variants
          if (length(yo_native) > 0L) {
            for (vname in names(PRED_VARIANTS)) {
              vinfo <- PRED_VARIANTS[[vname]]
              ttl <- if (is.null(vinfo$label)) {
                sprintf("CSN Subunit Protein vs %s (%s | %s)", pfx, ds, strat)
              } else {
                sprintf("CSN Subunit Protein vs %s (%s | %s | %s)", pfx, ds, strat, vinfo$label)
              }
              tryCatch(
                plot_correlation_single_dataset_heatmap(
                  plot_dt              = sub_dt,
                  dataset_name         = ds,
                  stratum              = strat,
                  prefix               = pfx,
                  out_dir              = pfx_out_dir,
                  y_order_override     = yo_native,
                  file_suffix          = vinfo$suffix,
                  title_override       = ttl,
                  color_limit_override = L_share,
                  covariate_label      = cov_label,
                  pred_order           = vinfo$preds
                ),
                error = function(e) {
                  message(sprintf("  [%s|%s|%s|%s%s] ERROR: %s",
                                  cov_mode, ds, strat, pfx, vinfo$suffix, conditionMessage(e)))
                }
              )
            }
          }

          # 2. Cross-stratum panels aligned to TP53_all y-axis order
          if (strat %in% c("TP53_MUT", "TP53_WT")) {
            ref_order <- tp53_all_orders[[dp_key]]
            if (!is.null(ref_order) && length(ref_order) > 0L) {
              for (vname in names(PRED_VARIANTS)) {
                vinfo <- PRED_VARIANTS[[vname]]
                ttl_ord <- if (is.null(vinfo$label)) {
                  sprintf("CSN Subunit Protein vs %s (%s | %s; ordered by TP53_all)", pfx, ds, strat)
                } else {
                  sprintf("CSN Subunit Protein vs %s (%s | %s | %s; ordered by TP53_all)",
                          pfx, ds, strat, vinfo$label)
                }
                tryCatch(
                  plot_correlation_single_dataset_heatmap(
                    plot_dt              = sub_dt,
                    dataset_name         = ds,
                    stratum              = strat,
                    prefix               = pfx,
                    out_dir              = pfx_out_dir,
                    y_order_override     = ref_order,
                    file_suffix          = paste0("_ordered", vinfo$suffix),
                    title_override       = ttl_ord,
                    color_limit_override = L_share,
                    covariate_label      = cov_label,
                    pred_order           = vinfo$preds
                  ),
                  error = function(e) {
                    message(sprintf("  [%s|%s|%s|%s_ordered%s] ERROR: %s",
                                    cov_mode, ds, strat, pfx, vinfo$suffix, conditionMessage(e)))
                  }
                )
              }
            }
          }
        }
      }
    }
  }

  # --- 3b. User-selected cell-type subsets ---
  if (RUN_CUSTOM_COMBOS && length(CELL_TYPE_COMBOS) > 0L) {
    for (combo_name in names(CELL_TYPE_COMBOS)) {
      combo_cfg <- CELL_TYPE_COMBOS[[combo_name]]
      if (is.null(combo_cfg$prefix) || is.null(combo_cfg$cell_types) || length(combo_cfg$cell_types) == 0L) {
        warning(sprintf("Skipping malformed CELL_TYPE_COMBOS entry: '%s'", combo_name))
        next
      }

      pfx        <- combo_cfg$prefix
      target_cts <- unique(as.character(combo_cfg$cell_types))
      avail_cts  <- unique(full_dt[prefix == pfx]$cell_type)
      missing_ct <- setdiff(target_cts, avail_cts)
      if (length(missing_ct) > 0L) {
        warning(sprintf(
          "[%s] CELL_TYPE_COMBOS[['%s']] (%s): cell type(s) not found in single-dataset data: %s",
          cov_mode, combo_name, pfx, paste(missing_ct, collapse = ", ")
        ))
      }

      for (ds in datasets) {
        c_dt    <- full_dt[dataset == ds & prefix == pfx & cell_type %in% target_cts & predictor %in% PRED_ORDER_ALL]
        c_vals  <- c_dt$pearson_r[is.finite(c_dt$pearson_r)]
        L_combo <- max(if (length(c_vals) > 0L) max(abs(c_vals)) else MIN_COLOR_LIMIT_R,
                       MIN_COLOR_LIMIT_R)

        for (strat in strata) {
          combo_out_dir <- file.path(mode_out_root, "custom_combos", combo_name, strat)
          sub_dt <- full_dt[stratum == strat & prefix == pfx & dataset == ds]
          if (nrow(sub_dt) == 0L) next

          message(sprintf("\n---------- [%s | Custom: %s] %s | %s | %s (shared +/-%.2f) ----------",
                          cov_mode, combo_name, ds, strat, pfx, L_combo))
          for (vname in names(PRED_VARIANTS)) {
            vinfo <- PRED_VARIANTS[[vname]]
            ttl_c <- if (is.null(vinfo$label)) {
              sprintf("CSN Subunit Protein vs %s (%s | %s | %s)", pfx, combo_name, ds, strat)
            } else {
              sprintf("CSN Subunit Protein vs %s (%s | %s | %s | %s)",
                      pfx, combo_name, ds, strat, vinfo$label)
            }
            tryCatch(
              plot_correlation_single_dataset_heatmap(
                plot_dt              = sub_dt,
                dataset_name         = ds,
                stratum              = strat,
                prefix               = pfx,
                out_dir              = combo_out_dir,
                y_order_override     = target_cts,
                file_suffix          = vinfo$suffix,
                title_override       = ttl_c,
                base_name_prefix     = paste0(ds, "_", strat, "_", pfx, "_", combo_name),
                color_limit_override = L_combo,
                covariate_label      = cov_label,
                pred_order           = vinfo$preds
              ),
              error = function(e) {
                message(sprintf("  [%s|Custom:%s|%s|%s|%s%s] ERROR: %s",
                                cov_mode, combo_name, ds, strat, pfx, vinfo$suffix, conditionMessage(e)))
              }
            )
          }
        }
      }
    }
  }

  # --- Reproducibility record ---
  session_file <- file.path(mode_out_root, "sessionInfo.txt")
  writeLines(
    c(
      paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste("Project root:", BASE_DIR),
      paste("Covariate mode:", cov_mode, sprintf("(%s)", cov_label)),
      paste("Input directory:", mode_in_dir),
      paste("Output directory:", mode_out_root),
      paste("Output formats:", paste(OUT_FORMATS, collapse = ", "), sprintf("(%d DPI)", OUT_DPI)),
      sprintf("Color scale floor: +/-%.2f (shared across strata & predictor variants per cohort/prefix)",
              MIN_COLOR_LIMIT_R),
      sprintf("RUN_FULL_PREFIX_PLOTS = %s | RUN_CUSTOM_COMBOS = %s | Combos: %s",
              RUN_FULL_PREFIX_PLOTS, RUN_CUSTOM_COMBOS,
              if (length(CELL_TYPE_COMBOS) > 0L) paste(names(CELL_TYPE_COMBOS), collapse = ", ") else "none"),
      "Variants exported: all, subunits_only, resid_only | Cell aspect ratio: 1:1 | Text color: black",
      "",
      utils::capture.output(utils::sessionInfo())
    ),
    session_file
  )
  invisible(NULL)
}

# ==============================================================================
# Section 4: Execute Across All Covariate Modes
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance vs Cell Type Single-Dataset Heatmaps")
message("  Project root    : ", BASE_DIR)
message("  Base input dir  : ", INPUT_DIR)
message("  Base output dir : ", OUT_ROOT)
message("  Covariate modes : ", paste(COVARIATE_MODES, collapse = ", "))
message("  Formats         : ", paste(OUT_FORMATS, collapse = ", "))
message("============================================================\n")

for (cov_mode in COVARIATE_MODES) {
  run_single_dataset_heatmaps_for_mode(
    cov_mode       = cov_mode,
    base_input_dir = INPUT_DIR,
    base_out_root  = OUT_ROOT
  )
}

message("\n============================================================")
message("  All single-dataset heatmaps completed successfully!")
message("  Base output directory: ", OUT_ROOT)
message("  Covariate modes run  : ", paste(COVARIATE_MODES, collapse = ", "))
message("============================================================\n")
