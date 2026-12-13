################################################################################
# CSN Subunits Phosphoprotein Abundance Pan-Cancer PTM-SEA Meta-Analysis Heatmaps
#
# Description:
#   Generate publication-quality heatmaps of pan-cancer Liptak-Stouffer PTM-SEA
#   meta Z-scores across CSN predictors for each TP53 stratum and PTMsigDB
#   collection, consuming outputs from
#   CSN_subunits_phosphoprotein_abundance_GSEA_meta.R.
#
# Configuration Note:
#   By default, only signatures beginning with "KINASE-PSP" or "PATH-NP" are
#   plotted (configurable via PATHWAY_PREFIXES below; set to NULL for all).
#
# Output Versions per (stratum, collection) [and "_ordered"]:
#   1. Full predictors (default filename): CSN_SCORE + subunits + resid_*
#   2. Subunits only (`_subunits_only`): CSN_SCORE + individual subunits
#      (preserving order and gap between CSN_SCORE and GPS1)
#   3. Residual subunits only (`_resid_only`): CSN_SCORE + resid_* subunits
#      (preserving order and gap between CSN_SCORE and resid_GPS1)
#   Each version exports 600 DPI LZW TIFF, vector PDF, and matching source CSV,
#   with exact 1:1 square cells and pure black text throughout.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "ggplot2", "scales")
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
  library(dplyr)
  library(ggplot2)
  library(scales)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_phosphoprotein_abundance_GSEA_meta")) ||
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

BASE_DIR  <- resolve_base_path()
INPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_GSEA_meta")
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_GSEA_meta_heatmap")
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ---- Pathway prefix filter ---------------------------------------------------
# Only signatures whose names start with one of these prefixes are plotted.
# Examples of PTMsigDB v2.0.0 human prefixes:
#   "KINASE-PSP"  : Kinase-substrate signatures from PhosphoSitePlus
#   "KINASE-iKiP" : Kinase-substrate signatures from iKiP
#   "PATH-NP"     : Pathway signatures from NetPath
#   "PATH-BI"     : Pathway signatures from Broad Institute
#   "PATH-WP"     : Pathway signatures from WikiPathways
#   "PERT-PSP"    : Perturbation signatures from PhosphoSitePlus
#   "PERT-P100"   : Perturbation signatures from P100
#   "DISEASE-PSP" : Disease signatures from PhosphoSitePlus
# Set to NULL to plot all signatures without prefix filtering.
PATHWAY_PREFIXES <- c("KINASE-PSP", "PATH-NP")

SUBUNIT_NAMES <- c(
  "GPS1", "COPS2", "COPS3", "COPS4", "COPS5",
  "COPS6", "COPS7A", "COPS7B", "COPS8", "COPS9"
)
RESID_NAMES <- paste0("resid_", SUBUNIT_NAMES)

PRED_ORDER_ALL      <- c("CSN_SCORE", SUBUNIT_NAMES, RESID_NAMES)
PRED_ORDER_META     <- paste0("Z_", PRED_ORDER_ALL)
PRED_ORDER_SUBUNITS <- paste0("Z_", c("CSN_SCORE", SUBUNIT_NAMES))
PRED_ORDER_RESID    <- paste0("Z_", c("CSN_SCORE", RESID_NAMES))

PRED_VARIANTS <- list(
  all = list(
    suffix = "",
    label  = NULL,
    preds  = PRED_ORDER_META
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

# ==============================================================================
# Section 2: Discover and Load PTM-SEA Meta-Analysis Input Files
# ==============================================================================

message("Scanning for PTM-SEA meta-analysis files in: ", INPUT_DIR)
all_csvs <- list.files(
  INPUT_DIR,
  pattern    = "_meta_GSEA_.*_predictor_.*\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)
all_csvs <- all_csvs[!grepl("^ALL_strata_", basename(all_csvs))]

if (length(all_csvs) == 0L) {
  stop(
    "No PTM-SEA meta-analysis result files found in: ", INPUT_DIR,
    "\nPlease run CSN_subunits_phosphoprotein_abundance_GSEA_meta.R first.",
    call. = FALSE
  )
}

message(sprintf("Found %d CSV files. Loading and aggregating ...", length(all_csvs)))
dt_list <- lapply(all_csvs, function(f) {
  dt <- try(data.table::fread(f), silent = TRUE)
  if (inherits(dt, "try-error") || nrow(dt) == 0L) return(NULL)

  req_cols <- c("pathway", "collection", "csn_subunit", "meta_Z_score", "meta_BH_FDR")
  if (!all(req_cols %in% names(dt))) return(NULL)

  keep_cols <- intersect(c("stratum", req_cols), names(dt))
  dt_sub <- dt[, ..keep_cols]
  if (!("stratum" %in% names(dt_sub))) {
    dt_sub[, stratum := basename(dirname(f))]
  }
  dt_sub
})

all_dt <- data.table::rbindlist(Filter(Negate(is.null), dt_list), use.names = TRUE, fill = TRUE)
if (nrow(all_dt) == 0L) {
  stop("No valid meta-PTM-SEA rows could be read from CSV files.", call. = FALSE)
}

if (!is.null(PATHWAY_PREFIXES) && length(PATHWAY_PREFIXES) > 0L) {
  prefix_pattern <- paste0("^(", paste(PATHWAY_PREFIXES, collapse = "|"), ")")
  n_before <- length(unique(all_dt$pathway))
  all_dt   <- all_dt[grepl(prefix_pattern, pathway)]
  n_after  <- length(unique(all_dt$pathway))
  message(sprintf("Signature prefix filter applied: %d -> %d unique signatures (prefixes: %s)",
                  n_before, n_after, paste(PATHWAY_PREFIXES, collapse = ", ")))
  if (nrow(all_dt) == 0L) {
    stop("No signatures remaining after prefix filter. Check PATHWAY_PREFIXES.", call. = FALSE)
  }
} else {
  message("No signature prefix filter applied. Plotting all signatures.")
}

all_dt[, predictor := paste0("Z_", csn_subunit)]
all_dt[, Z         := as.numeric(meta_Z_score)]
all_dt[, padj_meta := as.numeric(meta_BH_FDR)]
all_dt <- unique(all_dt, by = c("stratum", "collection", "predictor", "pathway"))

combinations <- unique(all_dt[, .(stratum, collection)])
combinations <- combinations[order(stratum, collection)]

# ==============================================================================
# Section 3: Heatmap Helper Functions
# ==============================================================================

#' Compute x-axis positions with visual gaps separating CSN_SCORE, individual,
#' and resid_* predictor blocks (robust to any missing subunit)
compute_block_xpos <- function(present_preds, prefix = "Z_", gap = 0.4) {
  block_of <- function(p) {
    if (p == paste0(prefix, "CSN_SCORE")) return(1L)
    if (startsWith(p, paste0(prefix, "resid_"))) return(3L)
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

.meta_compute_y_order <- function(df_long, coll_tok, top_n = 25L, bot_n = 25L) {
  present <- intersect(PRED_ORDER_META, unique(df_long$predictor))
  if (length(present) == 0L) stop("No available predictors.")

  df_long <- df_long[predictor %in% present]
  is_hallmark <- toupper(coll_tok) %in% c("HALLMARK", "H")

  if ("Z_CSN_SCORE" %in% present) {
    z_tbl <- unique(df_long[predictor == "Z_CSN_SCORE" & is.finite(Z), .(pathway, Z)])
    if (!is_hallmark && nrow(z_tbl) > (top_n + bot_n)) {
      keep_up <- head(z_tbl[order(-Z)], top_n)$pathway
      keep_dn <- head(z_tbl[order(Z)],  bot_n)$pathway
      z_tbl   <- z_tbl[pathway %in% unique(c(keep_up, keep_dn))]
    }
    ord <- z_tbl[order(-Z)]$pathway
  } else {
    mean_z <- df_long[is.finite(Z), .(m = mean(Z, na.rm = TRUE)), by = pathway]
    if (!is_hallmark && nrow(mean_z) > (top_n + bot_n)) {
      keep_up <- head(mean_z[order(-m)], top_n)$pathway
      keep_dn <- head(mean_z[order(m)],  bot_n)$pathway
      mean_z  <- mean_z[pathway %in% unique(c(keep_up, keep_dn))]
    }
    ord <- mean_z[order(-m)]$pathway
  }
  ord
}

.meta_make_heatmap_plot <- function(df_long, coll_tok, title_text = NULL,
                                    y_order = NULL,
                                    pred_subset = PRED_ORDER_META,
                                    palette = c(low = "#053061", mid = "#FFFFFF", high = "#67001F")) {
  present <- intersect(pred_subset, unique(df_long$predictor))
  if (length(present) == 0L) return(NULL)

  if (is.null(y_order)) {
    y_order <- .meta_compute_y_order(df_long, coll_tok)
  }

  df_long  <- data.table::copy(df_long[predictor %in% present & pathway %in% y_order])
  y_levels <- y_order[y_order %in% df_long$pathway]
  if (length(y_levels) == 0L) return(NULL)

  df_long[, pathway := factor(pathway, levels = rev(y_levels))]
  pos_map <- compute_block_xpos(present, prefix = "Z_", gap = 0.4)
  df_long[, xpos := unname(pos_map[predictor])]

  z_fin <- df_long$Z[is.finite(df_long$Z)]
  L <- if (length(z_fin) > 0L) max(abs(z_fin), na.rm = TRUE) else 1
  if (!is.finite(L) || L == 0) L <- 1

  sig_data <- df_long[is.finite(padj_meta) & padj_meta < 0.05]

  # Compute canvas dimensions for exact 1:1 square cells with unclipped labels
  n_path      <- nlevels(df_long$pathway)
  x_span      <- (max(pos_map[present]) - min(pos_map[present])) + 1.2
  y_span      <- n_path + 0.2
  cell_in     <- 0.24
  max_y_chars <- max(nchar(as.character(y_levels)), na.rm = TRUE)
  max_x_chars <- max(nchar(present), na.rm = TRUE)
  left_in     <- max(1.6, min(6.5, max_y_chars * 0.082 + 0.55))
  right_in    <- max(1.8, max_x_chars * 0.060 + 1.15)
  W           <- max(5.5, x_span * cell_in + left_in + right_in)

  title_wrapped <- if (!is.null(title_text) && nzchar(title_text)) {
    paste(strwrap(title_text, width = max(38L, floor(W * 8.0))), collapse = "\n")
  } else {
    NULL
  }
  n_title_lines <- if (!is.null(title_wrapped)) length(strsplit(title_wrapped, "\n", fixed = TRUE)[[1]]) else 0L
  top_in        <- max(1.6, max_x_chars * 0.065 + 0.75 + n_title_lines * 0.24)
  bottom_in     <- 0.55
  H             <- max(4.5, y_span * cell_in + top_in + bottom_in)

  p <- ggplot2::ggplot(df_long, ggplot2::aes(x = xpos, y = pathway, fill = Z)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, color = NA) +
    ggplot2::geom_point(
      data = sig_data,
      ggplot2::aes(x = xpos, y = pathway),
      shape = 16, size = 1.6, color = "black", inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_gradient2(
      low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]],
      limits = c(-L, L), midpoint = 0, oob = scales::squish, name = "Meta Z"
    ) +
    ggplot2::scale_x_continuous(
      breaks   = unname(pos_map[present]),
      labels   = present,
      expand   = ggplot2::expansion(add = c(0.6, 0.6)),
      position = "top"
    ) +
    ggplot2::scale_y_discrete(
      expand = ggplot2::expansion(add = c(0.6, 0.6))
    ) +
    ggplot2::labs(
      x       = NULL,
      y       = NULL,
      title   = title_wrapped,
      caption = "Black dot: meta BH FDR < 0.05"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid        = ggplot2::element_blank(),
      text              = ggplot2::element_text(color = "black"),
      plot.title        = ggplot2::element_text(size = 11, face = "bold", color = "black", hjust = 0, margin = ggplot2::margin(b = 8)),
      plot.subtitle     = ggplot2::element_text(size = 9.5, color = "black", hjust = 0, margin = ggplot2::margin(b = 6)),
      plot.caption      = ggplot2::element_text(size = 8.5, color = "black", hjust = 1, margin = ggplot2::margin(t = 6)),
      axis.title        = ggplot2::element_text(color = "black"),
      axis.text         = ggplot2::element_text(color = "black"),
      axis.text.x.top   = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0, size = 9, color = "black", margin = ggplot2::margin(b = 8)),
      axis.text.y       = ggplot2::element_text(size = 9, color = "black"),
      legend.title      = ggplot2::element_text(size = 10, color = "black"),
      legend.text       = ggplot2::element_text(size = 9, color = "black"),
      strip.text        = ggplot2::element_text(color = "black"),
      legend.position   = "right",
      plot.margin       = ggplot2::margin(10, 18, 10, 10),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA)
    ) +
    ggplot2::coord_fixed(ratio = 1, clip = "off")

  list(plot = p, width = W, height = H, data = df_long, present_preds = present)
}

build_wide_subset <- function(wide_out, plotted_pathways, present_preds) {
  cols_keep <- c(
    "pathway",
    intersect(present_preds, names(wide_out)),
    intersect(gsub("^Z_", "padj_meta_", present_preds), names(wide_out))
  )
  wide_out[match(rev(plotted_pathways), wide_out$pathway), ..cols_keep]
}

save_heatmap_outputs <- function(res, wide_out, strat_out_dir, out_name) {
  plotted_pathways <- levels(res$data$pathway)
  wide_sub <- build_wide_subset(wide_out, plotted_pathways, res$present_preds)

  data.table::fwrite(wide_sub, file.path(strat_out_dir, paste0(out_name, ".csv")))
  ggplot2::ggsave(
    file.path(strat_out_dir, paste0(out_name, ".tiff")),
    res$plot, width = res$width, height = res$height,
    units = "in", dpi = 600, bg = "white", compression = "lzw"
  )
  ggplot2::ggsave(
    file.path(strat_out_dir, paste0(out_name, ".pdf")),
    res$plot, width = res$width, height = res$height,
    units = "in", bg = "white"
  )
  message("  Saved ", out_name)
}

# ==============================================================================
# Section 4: Generate Heatmaps and Source CSVs (All 3 Predictor Versions)
# ==============================================================================

for (i in seq_len(nrow(combinations))) {
  strat <- combinations$stratum[i]
  coll  <- combinations$collection[i]

  message(sprintf("Generating heatmaps: Stratum = %s | Collection = %s", strat, coll))
  sub_dt <- all_dt[stratum == strat & collection == coll]

  # Diverging color palette: Blue-White-Red for main/subgroup effects,
  # Green-White-Orange for TP53 interaction models
  pal_cell <- if (grepl("interaction", tolower(strat))) {
    c(low = "#2E7D32", mid = "#FFFFFF", high = "#FB8C00")
  } else {
    c(low = "#053061", mid = "#FFFFFF", high = "#67001F")
  }

  present_all <- intersect(PRED_ORDER_META, unique(sub_dt$predictor))
  if (length(present_all) == 0L) next

  wide_z <- data.table::dcast(sub_dt, pathway ~ predictor, value.var = "Z")
  wide_p <- data.table::dcast(sub_dt, pathway ~ predictor, value.var = "padj_meta")
  p_cols <- setdiff(names(wide_p), "pathway")
  data.table::setnames(wide_p, p_cols, gsub("^Z_", "padj_meta_", p_cols))
  wide_out <- merge(wide_z, wide_p, by = "pathway", all = TRUE)

  strat_out_dir <- file.path(OUT_ROOT, strat)
  dir.create(strat_out_dir, recursive = TRUE, showWarnings = FALSE)
  base_name <- paste0(strat, "_meta_GSEA_heatmap_", coll)

  yo_native <- try(.meta_compute_y_order(sub_dt, coll_tok = coll), silent = TRUE)
  if (!inherits(yo_native, "try-error") && length(yo_native) > 0L) {
    for (vname in names(PRED_VARIANTS)) {
      vinfo <- PRED_VARIANTS[[vname]]
      ttl <- if (is.null(vinfo$label)) {
        sprintf("Pan-Cancer Phospho PTM-SEA Meta-Analysis (%s | %s)", strat, coll)
      } else {
        sprintf("Pan-Cancer Phospho PTM-SEA Meta-Analysis (%s | %s | %s)", strat, coll, vinfo$label)
      }
      res <- try(
        .meta_make_heatmap_plot(
          sub_dt,
          coll_tok    = coll,
          title_text  = ttl,
          y_order     = yo_native,
          pred_subset = vinfo$preds,
          palette     = pal_cell
        ),
        silent = TRUE
      )
      if (!inherits(res, "try-error") && !is.null(res)) {
        save_heatmap_outputs(res, wide_out, strat_out_dir, paste0(base_name, vinfo$suffix))
      } else {
        message("  Plotting failed or no data for: ", paste0(base_name, vinfo$suffix))
      }
    }
  } else {
    message("  Failed to compute y_order for: ", base_name)
  }

  # Also generate TP53_all-ordered versions for stratified/interaction models
  if (strat %in% c("TP53_interaction", "TP53_MUT", "TP53_WT")) {
    sub_dt_all <- all_dt[stratum == "TP53_all" & collection == coll]
    if (nrow(sub_dt_all) > 0L) {
      yo_full <- try(.meta_compute_y_order(sub_dt_all, coll_tok = coll), silent = TRUE)
      if (!inherits(yo_full, "try-error") && length(yo_full) > 0L) {
        for (vname in names(PRED_VARIANTS)) {
          vinfo <- PRED_VARIANTS[[vname]]
          ttl_ord <- if (is.null(vinfo$label)) {
            sprintf("Pan-Cancer Phospho PTM-SEA Meta-Analysis (%s | %s; ordered by TP53_all)", strat, coll)
          } else {
            sprintf("Pan-Cancer Phospho PTM-SEA Meta-Analysis (%s | %s | %s; ordered by TP53_all)",
                    strat, coll, vinfo$label)
          }
          res_ord <- try(
            .meta_make_heatmap_plot(
              sub_dt,
              coll_tok    = coll,
              title_text  = ttl_ord,
              y_order     = yo_full,
              pred_subset = vinfo$preds,
              palette     = pal_cell
            ),
            silent = TRUE
          )
          if (!inherits(res_ord, "try-error") && !is.null(res_ord)) {
            save_heatmap_outputs(res_ord, wide_out, strat_out_dir,
                                 paste0(base_name, "_ordered", vinfo$suffix))
          }
        }
      }
    }
  }
}

# ==============================================================================
# Section 5: Reproducibility Record
# ==============================================================================

writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Input directory:", INPUT_DIR),
    paste("Output directory:", OUT_ROOT),
    paste("PATHWAY_PREFIXES:", if (is.null(PATHWAY_PREFIXES)) "ALL" else paste(PATHWAY_PREFIXES, collapse = ", ")),
    "Variants exported: all, subunits_only, resid_only | Cell aspect ratio: 1:1 | Text color: black",
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUT_ROOT, "sessionInfo.txt")
)

message("\nAll PTM-SEA meta-analysis heatmaps generated successfully in: ", OUT_ROOT)
