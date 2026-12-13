################################################################################
# CSN Subunits Protein Abundance Per-Dataset GSEA Heatmaps
#
# Description:
#   Generate publication-quality per-cohort heatmaps of GSEA Normalized
#   Enrichment Scores (NES) across CSN predictors for each CPTAC dataset,
#   TP53 stratum, and MSigDB collection, consuming outputs from
#   CSN_subunits_protein_abundance_GSEA.R.
#
# Output Versions per (dataset, stratum, collection) [and "_ordered"]:
#   1. Full predictors (default filename): CSN_SCORE + subunits + resid_*
#   2. Subunits only (`_subunits_only`): CSN_SCORE + individual subunits
#      (preserving order and gap between CSN_SCORE and GPS1)
#   3. Residual subunits only (`_resid_only`): CSN_SCORE + resid_* subunits
#      (preserving order and gap between CSN_SCORE and resid_GPS1)
#   Each version exports 600 DPI LZW TIFF, vector PDF, and matching source CSV
#   (`*_data.csv`), with exact 1:1 square cells and pure black text throughout.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "tidyr", "ggplot2", "scales")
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
  library(tidyr)
  library(ggplot2)
  library(scales)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_GSEA")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj")) ||
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
      ))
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

BASE_DIR   <- resolve_base_path()
INPUT_FILE <- file.path(
  BASE_DIR,
  "CSN_subunits_protein_abundance_GSEA",
  "ALL_datasets_ALL_strata_GSEA_all_collections_all_CSN_subunits.csv"
)
OUT_ROOT   <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_GSEA_per_dataset_heatmap")

dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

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

# ==============================================================================
# Section 2: Helper Functions
# ==============================================================================

#' Compute x-axis positions with visual gaps separating CSN_SCORE, individual,
#' and resid_* predictor blocks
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

.compute_y_order <- function(df_long, coll_tok, top_n = 25L, bot_n = 25L) {
  present <- intersect(PRED_ORDER_ALL, unique(df_long$csn_subunit))
  if (length(present) == 0L) stop("No available predictors.")

  df_long <- df_long %>% dplyr::filter(csn_subunit %in% present, is.finite(NES))
  is_hallmark <- toupper(coll_tok) %in% c("HALLMARK", "H")

  if ("CSN_SCORE" %in% present) {
    csn_tbl <- df_long %>%
      dplyr::filter(csn_subunit == "CSN_SCORE") %>%
      dplyr::distinct(pathway, .keep_all = TRUE)
    if (!is_hallmark && nrow(csn_tbl) > (top_n + bot_n)) {
      keep_up <- csn_tbl %>% dplyr::arrange(dplyr::desc(NES)) %>% dplyr::slice_head(n = top_n) %>% dplyr::pull(pathway)
      keep_dn <- csn_tbl %>% dplyr::arrange(NES)              %>% dplyr::slice_head(n = bot_n) %>% dplyr::pull(pathway)
      csn_tbl <- csn_tbl %>% dplyr::filter(pathway %in% unique(c(keep_up, keep_dn)))
    }
    ord <- csn_tbl %>% dplyr::arrange(dplyr::desc(NES)) %>% dplyr::pull(pathway)
  } else {
    mean_tbl <- df_long %>%
      dplyr::group_by(pathway) %>%
      dplyr::summarise(m = mean(NES, na.rm = TRUE), .groups = "drop")
    if (!is_hallmark && nrow(mean_tbl) > (top_n + bot_n)) {
      keep_up <- mean_tbl %>% dplyr::arrange(dplyr::desc(m)) %>% dplyr::slice_head(n = top_n) %>% dplyr::pull(pathway)
      keep_dn <- mean_tbl %>% dplyr::arrange(m)              %>% dplyr::slice_head(n = bot_n) %>% dplyr::pull(pathway)
      mean_tbl <- mean_tbl %>% dplyr::filter(pathway %in% unique(c(keep_up, keep_dn)))
    }
    ord <- mean_tbl %>% dplyr::arrange(dplyr::desc(m)) %>% dplyr::pull(pathway)
  }
  ord
}

.make_heatmap_plot <- function(df_long, coll_tok, title_text = NULL,
                               y_order = NULL,
                               pred_subset = PRED_ORDER_ALL,
                               palette = c(low = "#053061", mid = "#FFFFFF", high = "#67001F")) {
  present_preds <- intersect(pred_subset, unique(df_long$csn_subunit))
  if (length(present_preds) == 0L) return(NULL)

  if (is.null(y_order)) {
    y_order <- .compute_y_order(df_long, coll_tok)
  }

  df_long <- df_long %>%
    dplyr::filter(csn_subunit %in% present_preds, pathway %in% y_order) %>%
    dplyr::distinct(pathway, csn_subunit, .keep_all = TRUE) %>%
    dplyr::mutate(csn_subunit = factor(csn_subunit, levels = present_preds))

  y_levels <- y_order[y_order %in% df_long$pathway]
  if (length(y_levels) == 0L) return(NULL)

  pos_map <- compute_block_xpos(present_preds, gap = 0.4)
  df_long <- df_long %>%
    dplyr::mutate(
      pathway = factor(pathway, levels = rev(y_levels)),
      xpos    = unname(pos_map[as.character(csn_subunit)])
    )

  nes_fin <- df_long$NES[is.finite(df_long$NES)]
  L <- if (length(nes_fin) > 0L) max(abs(nes_fin), na.rm = TRUE) else 1
  if (!is.finite(L) || L == 0) L <- 1

  # Compute canvas dimensions for exact 1:1 square cells with unclipped labels
  n_path      <- nlevels(df_long$pathway)
  x_span      <- (max(pos_map[present_preds]) - min(pos_map[present_preds])) + 1.2
  y_span      <- n_path + 0.2
  cell_in     <- 0.24
  max_y_chars <- max(nchar(as.character(y_levels)), na.rm = TRUE)
  max_x_chars <- max(nchar(present_preds), na.rm = TRUE)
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

  p <- ggplot2::ggplot(df_long, ggplot2::aes(x = xpos, y = pathway, fill = NES)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, color = NA) +
    ggplot2::geom_point(
      data = df_long %>% dplyr::filter(is.finite(padj) & padj < 0.05),
      ggplot2::aes(x = xpos, y = pathway),
      shape = 16, size = 1.6, color = "black", inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_gradient2(
      low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]],
      limits = c(-L, L), midpoint = 0, oob = scales::squish, name = "NES"
    ) +
    ggplot2::scale_x_continuous(
      breaks   = unname(pos_map[present_preds]),
      labels   = present_preds,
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
      caption = "Black dot: BH FDR < 0.05"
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

  list(plot = p, width = W, height = H, data = df_long, present_preds = present_preds)
}

build_wide_export <- function(sub_dt, plotted_pathways, present_preds) {
  df_out <- as.data.frame(sub_dt) %>%
    dplyr::filter(pathway %in% plotted_pathways, csn_subunit %in% present_preds) %>%
    dplyr::distinct(pathway, csn_subunit, .keep_all = TRUE) %>%
    dplyr::mutate(csn_subunit = factor(csn_subunit, levels = present_preds)) %>%
    dplyr::select(pathway, csn_subunit, NES, padj) %>%
    tidyr::pivot_wider(
      names_from  = csn_subunit,
      values_from = c(NES, padj),
      names_glue  = "{.value}_{csn_subunit}"
    ) %>%
    dplyr::arrange(match(pathway, rev(plotted_pathways)))

  ord_cols <- c(
    "pathway",
    intersect(paste0("NES_", present_preds), names(df_out)),
    intersect(paste0("padj_", present_preds), names(df_out))
  )
  df_out[, ord_cols, drop = FALSE]
}

save_per_dataset_outputs <- function(res, sub_dt, out_dir, out_name) {
  out_prefix <- file.path(out_dir, out_name)
  plotted_pathways <- levels(res$data$pathway)

  ggplot2::ggsave(
    paste0(out_prefix, ".tiff"), res$plot,
    width = res$width, height = res$height,
    units = "in", dpi = 600, bg = "white", compression = "lzw"
  )
  ggplot2::ggsave(
    paste0(out_prefix, ".pdf"), res$plot,
    width = res$width, height = res$height,
    units = "in", bg = "white"
  )
  data.table::fwrite(
    build_wide_export(sub_dt, plotted_pathways, res$present_preds),
    paste0(out_prefix, "_data.csv")
  )
  message("  Saved ", out_name)
}

# ==============================================================================
# Section 3: Load Data and Generate Per-Dataset Heatmaps (All 3 Variants)
# ==============================================================================

if (!file.exists(INPUT_FILE)) {
  stop(
    "Input file not found: ", INPUT_FILE,
    "\nPlease run CSN_subunits_protein_abundance_GSEA.R first.",
    call. = FALSE
  )
}

message("Loading grand GSEA result file: ", INPUT_FILE)
df_all <- data.table::fread(INPUT_FILE)

req_cols <- c("dataset", "stratum", "collection", "csn_subunit", "pathway", "NES", "padj")
missing_cols <- setdiff(req_cols, names(df_all))
if (length(missing_cols) > 0L) {
  stop("Missing required column(s) in input file: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

combinations <- unique(df_all[, .(dataset, stratum, collection)])
combinations <- combinations[order(dataset, stratum, collection)]

for (i in seq_len(nrow(combinations))) {
  ds    <- combinations$dataset[i]
  strat <- combinations$stratum[i]
  coll  <- combinations$collection[i]

  message(sprintf("Processing: Dataset = %s | Stratum = %s | Collection = %s", ds, strat, coll))
  sub_dt <- df_all[dataset == ds & stratum == strat & collection == coll]

  pal_cell <- if (grepl("interaction", tolower(strat))) {
    c(low = "#2E7D32", mid = "#FFFFFF", high = "#FB8C00")
  } else {
    c(low = "#053061", mid = "#FFFFFF", high = "#67001F")
  }

  out_dir <- file.path(OUT_ROOT, ds)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  safe_strat <- gsub("[^A-Za-z0-9._-]+", "_", strat)
  safe_coll  <- gsub("[^A-Za-z0-9._-]+", "_", coll)
  base_name  <- sprintf("heatmap_%s_%s_%s", ds, safe_strat, safe_coll)

  yo_native <- try(.compute_y_order(sub_dt, coll_tok = coll), silent = TRUE)
  if (!inherits(yo_native, "try-error") && length(yo_native) > 0L) {
    for (vname in names(PRED_VARIANTS)) {
      vinfo <- PRED_VARIANTS[[vname]]
      ttl <- if (is.null(vinfo$label)) {
        sprintf("%s Protein GSEA (%s | %s)", ds, strat, coll)
      } else {
        sprintf("%s Protein GSEA (%s | %s | %s)", ds, strat, coll, vinfo$label)
      }
      res <- try(
        .make_heatmap_plot(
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
        save_per_dataset_outputs(res, sub_dt, out_dir, paste0(base_name, vinfo$suffix))
      } else {
        message("  Plotting failed or no data for: ", paste0(base_name, vinfo$suffix))
      }
    }
  } else {
    message("  Failed to compute y_order for: ", base_name)
  }

  if (strat %in% c("TP53_interaction", "TP53_MUT", "TP53_WT")) {
    sub_dt_all <- df_all[dataset == ds & stratum == "TP53_all" & collection == coll]
    if (nrow(sub_dt_all) > 0L) {
      yo_full <- try(.compute_y_order(sub_dt_all, coll_tok = coll), silent = TRUE)
      if (!inherits(yo_full, "try-error") && length(yo_full) > 0L) {
        for (vname in names(PRED_VARIANTS)) {
          vinfo <- PRED_VARIANTS[[vname]]
          ttl_ord <- if (is.null(vinfo$label)) {
            sprintf("%s Protein GSEA (%s | %s; ordered by TP53_all)", ds, strat, coll)
          } else {
            sprintf("%s Protein GSEA (%s | %s | %s; ordered by TP53_all)",
                    ds, strat, coll, vinfo$label)
          }
          res_ord <- try(
            .make_heatmap_plot(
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
            save_per_dataset_outputs(res_ord, sub_dt, out_dir,
                                     paste0(base_name, "_ordered", vinfo$suffix))
          }
        }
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
    paste("Input file:", INPUT_FILE),
    paste("Output directory:", OUT_ROOT),
    "Variants exported: all, subunits_only, resid_only | Cell aspect ratio: 1:1 | Text color: black",
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUT_ROOT, "sessionInfo.txt")
)

message("\nAll per-dataset GSEA heatmaps generated successfully in: ", OUT_ROOT)
