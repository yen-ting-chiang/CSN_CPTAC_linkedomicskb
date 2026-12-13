################################################################################
# CSN Subunits Protein Abundance vs Cell Type Correlation Single-Dataset Heatmaps
#
# Description:
#   Generate publication-quality per-cohort heatmaps of covariate-adjusted
#   partial Pearson correlations across CSN predictors (CSN_SCORE, individual
#   subunits, and CSN_SCORE-adjusted resid_* predictors) for each CPTAC cohort,
#   TP53 stratum, and deconvolution platform (CIBERSORT, ESTIMATE, xCell),
#   consuming outputs from CSN_subunits_protein_abundance_cell_type_correlation.R.
#
# Visualization Specifications:
#   - Tile fill: partial Pearson correlation (pearson_r), symmetric diverging
#     color scale centered at 0.
#   - Significance marker (*): black asterisk where BH_FDR < 0.05.
#   - x-axis: canonical CSN predictor ordering with automatic visual gaps
#     between CSN_SCORE, individual subunits, and resid_* blocks (robust to any
#     missing subunit, e.g., COPS9 in COAD/PDAC).
#   - y-axis: cell types ordered top-to-bottom by CSN_SCORE's pearson_r
#     descending (retaining any cell types absent from CSN_SCORE at the bottom).
#   - Cross-stratum alignment: for TP53_MUT and TP53_WT, also generates an
#     "_ordered" heatmap with y-axis ordering locked to the same cohort's
#     TP53_all panel (preserving exact row alignment with untested cells shown
#     in grey88).
#   - Dual output formats: 600 DPI LZW-compressed TIFF + editable vector PDF,
#     accompanied by long-format (*_data.csv) and wide Source Data (*_wide.csv).
#
# Output structure:
#   CSN_subunits_protein_abundance_cell_type_correlation_single_dataset_heatmap/
#     {TP53_all, TP53_MUT, TP53_WT}/
#       {CIBERSORT, ESTIMATE, xCell}/
#         {dataset}_{stratum}_{prefix}_single_dataset_correlation_heatmap.{tiff,pdf}
#         {dataset}_{stratum}_{prefix}_single_dataset_correlation_heatmap_data.csv
#         {dataset}_{stratum}_{prefix}_single_dataset_correlation_heatmap_wide.csv
#         (plus *_ordered.{tiff,pdf,_data.csv,_wide.csv} for TP53_MUT and TP53_WT)
#     sessionInfo.txt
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

# Canonical x-axis predictor ordering (identical to meta heatmaps)
PRED_ORDER_ALL <- c(
  "CSN_SCORE",
  "GPS1", "COPS2", "COPS3", "COPS4", "COPS5", "COPS6",
  "COPS7A", "COPS7B", "COPS8", "COPS9",
  "resid_GPS1", "resid_COPS2", "resid_COPS3", "resid_COPS4",
  "resid_COPS5", "resid_COPS6", "resid_COPS7A", "resid_COPS7B",
  "resid_COPS8", "resid_COPS9"
)

# Output settings: both 600 DPI raster TIFF and editable vector PDF
OUT_FORMATS <- c("TIFF", "PDF")
OUT_DPI     <- 600L

# ==============================================================================
# Section 2: Discover and Load Single-Dataset Correlation Result Files
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance vs Cell Type Single-Dataset Heatmaps")
message("  Project root : ", BASE_DIR)
message("  Input dir    : ", INPUT_DIR)
message("  Output dir   : ", OUT_ROOT)
message("  Formats      : ", paste(OUT_FORMATS, collapse = ", "))
message("============================================================\n")

all_files <- list.files(
  INPUT_DIR,
  pattern    = "_correlation_predictor_.*\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)
all_files <- all_files[!grepl("^ALL_", basename(all_files))]
all_files <- all_files[!grepl("TP53_MUT_vs_WT_diff", all_files, fixed = TRUE)]

if (length(all_files) == 0L) {
  stop(
    "No per-cohort correlation result files found in: ", INPUT_DIR,
    "\nPlease run CSN_subunits_protein_abundance_cell_type_correlation.R first.",
    call. = FALSE
  )
}

message(sprintf("Found %d per-cohort result files. Loading ...", length(all_files)))
dt_list <- lapply(all_files, data.table::fread)
full_dt <- data.table::rbindlist(dt_list, use.names = TRUE, fill = TRUE)

req_cols <- c("dataset", "stratum", "prefix", "predictor",
              "cell_type", "pearson_r", "BH_FDR")
missing_cols <- setdiff(req_cols, names(full_dt))
if (length(missing_cols) > 0L) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

full_dt[, `:=`(
  pearson_r = as.numeric(pearson_r),
  BH_FDR    = as.numeric(BH_FDR)
)]
full_dt <- unique(full_dt, by = c("dataset", "stratum", "prefix", "predictor", "cell_type"))

message(sprintf("Total unique records loaded : %d", nrow(full_dt)))
message(sprintf("Datasets found              : %s", paste(sort(unique(full_dt$dataset)), collapse = ", ")))
message(sprintf("Strata found                : %s", paste(sort(unique(full_dt$stratum)), collapse = ", ")))
message(sprintf("Prefixes found              : %s\n", paste(sort(unique(full_dt$prefix)), collapse = ", ")))

# ==============================================================================
# Section 3: Heatmap Helper Functions
# ==============================================================================

#' Compute x-axis positions with visual gaps between CSN_SCORE, individual
#' subunits, and resid_* blocks (robust to any missing subunit)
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

#' Compute deterministic y-axis cell-type ordering (descending by CSN_SCORE pearson_r)
#' Retains any cell types absent from CSN_SCORE at the bottom so no data are dropped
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

#' Build wide-format publication Source Data table (cell_type x predictors)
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
    y_order_override = NULL,
    file_suffix      = "",
    palette          = HM_PALETTES[[HM_COLORSET]],
    pred_order       = PRED_ORDER_ALL,
    out_formats      = OUT_FORMATS,
    dpi              = OUT_DPI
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

  # Complete (predictor x cell_type) grid so missing/untested cells render in grey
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

  # Symmetric color scale (safe against all-NA input)
  fin_vals <- grid_dt$pearson_r[is.finite(grid_dt$pearson_r)]
  L <- if (length(fin_vals) > 0L) max(abs(fin_vals)) else 1
  if (!is.finite(L) || L == 0) L <- 1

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

  title_txt <- if (nzchar(file_suffix)) {
    sprintf("CSN Subunit Protein vs %s (%s | %s; ordered by TP53_all)",
            prefix, dataset_name, stratum)
  } else {
    sprintf("CSN Subunit Protein vs %s (%s | %s)", prefix, dataset_name, stratum)
  }
  subtitle_txt <- if (nzchar(n_str)) {
    sprintf("%s | Fill: Partial Pearson r | * BH FDR < 0.05 | Grey: NA", n_str)
  } else {
    "Fill: Partial Pearson r | * BH FDR < 0.05 | Grey: NA"
  }

  g <- ggplot2::ggplot(grid_dt, ggplot2::aes(x = xpos, y = cell_type, fill = pearson_r)) +
    ggplot2::geom_tile(width = 1, height = 0.9, colour = NA) +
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
      expand   = ggplot2::expansion(mult = c(0.01, 0.02)),
      position = "top"
    ) +
    ggplot2::scale_y_discrete(labels = y_display_map) +
    ggplot2::labs(
      x        = NULL,
      y        = NULL,
      title    = title_txt,
      subtitle = subtitle_txt
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid       = ggplot2::element_blank(),
      axis.text.x.top  = ggplot2::element_text(
        angle = 45, hjust = 0, vjust = 0, size = 9,
        margin = ggplot2::margin(b = 8)
      ),
      axis.text.y      = ggplot2::element_text(size = 9),
      legend.position  = "right",
      plot.margin      = ggplot2::margin(8, 22, 8, 8),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title       = ggplot2::element_text(size = 11.5, face = "bold"),
      plot.subtitle    = ggplot2::element_text(size = 9.5, color = "grey35")
    ) +
    ggplot2::coord_cartesian(clip = "off")

  # Dynamic figure dimensions accounting for y-label width and compact ESTIMATE panels
  n_ct       <- length(y_order)
  max_y_char <- max(nchar(unname(y_display_map)), na.rm = TRUE)
  W <- max(8.5, length(present_preds) * 0.44 + max_y_char * 0.085 + 2.2)
  H <- max(2.8, n_ct * 0.28 + 1.8)

  base_bn <- paste0(
    dataset_name, "_", stratum, "_", prefix,
    "_single_dataset_correlation_heatmap", file_suffix
  )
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
# Section 4: Generate Single-Dataset Heatmaps Across Datasets, Strata, Prefixes
# ==============================================================================

strata   <- sort(unique(full_dt$stratum))
prefixes <- sort(unique(full_dt$prefix))
datasets <- sort(unique(full_dt$dataset))

# Pre-compute per-cohort TP53_all reference y-axis ordering for cross-stratum alignment
tp53_all_orders <- list()
if ("TP53_all" %in% strata) {
  for (ds in datasets) {
    for (pfx in prefixes) {
      ref_dt <- full_dt[dataset == ds & stratum == "TP53_all" & prefix == pfx]
      if (nrow(ref_dt) == 0L) next
      fin_cts <- unique(ref_dt[is.finite(pearson_r)]$cell_type)
      if (length(fin_cts) == 0L) next
      tp53_all_orders[[paste(ds, pfx, sep = "|")]] <- compute_y_order(
        ref_dt[cell_type %in% fin_cts], pred_order = PRED_ORDER_ALL
      )
    }
  }
}

for (strat in strata) {
  for (pfx in prefixes) {
    for (ds in datasets) {
      sub_dt <- full_dt[stratum == strat & prefix == pfx & dataset == ds]
      if (nrow(sub_dt) == 0L) next

      message(sprintf("\n---------- %s | %s | %s ----------", ds, strat, pfx))
      pfx_out_dir <- file.path(OUT_ROOT, strat, pfx)

      # 1. Native ordering (ordered by this cohort x stratum's CSN_SCORE)
      tryCatch(
        plot_correlation_single_dataset_heatmap(
          plot_dt      = sub_dt,
          dataset_name = ds,
          stratum      = strat,
          prefix       = pfx,
          out_dir      = pfx_out_dir
        ),
        error = function(e) {
          message(sprintf("  [%s|%s|%s] ERROR: %s", ds, strat, pfx, conditionMessage(e)))
        }
      )

      # 2. Cross-stratum aligned version locked to same cohort's TP53_all y-axis order
      if (strat %in% c("TP53_MUT", "TP53_WT")) {
        ref_order <- tp53_all_orders[[paste(ds, pfx, sep = "|")]]
        if (!is.null(ref_order) && length(ref_order) > 0L) {
          tryCatch(
            plot_correlation_single_dataset_heatmap(
              plot_dt          = sub_dt,
              dataset_name     = ds,
              stratum          = strat,
              prefix           = pfx,
              out_dir          = pfx_out_dir,
              y_order_override = ref_order,
              file_suffix      = "_ordered"
            ),
            error = function(e) {
              message(sprintf("  [%s|%s|%s_ordered] ERROR: %s",
                              ds, strat, pfx, conditionMessage(e)))
            }
          )
        }
      }
    }
  }
}

# ==============================================================================
# Section 5: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Input directory:", INPUT_DIR),
    paste("Output directory:", OUT_ROOT),
    paste("Output formats:", paste(OUT_FORMATS, collapse = ", "), sprintf("(%d DPI)", OUT_DPI)),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n============================================================")
message("  All single-dataset heatmaps completed successfully!")
message("  Output directory: ", OUT_ROOT)
message("============================================================\n")
