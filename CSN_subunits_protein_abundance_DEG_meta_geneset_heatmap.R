################################################################################
# CSN Subunits Protein Meta-DEG Gene-Set Member Heatmaps
#
# Input : Pan-cancer meta-DEG outputs from CSN_subunits_protein_abundance_limma_DEG_meta.R and MSigDB Hallmark sets.
# Method: Plot top/bottom 15 proteins per Hallmark gene set ranked by CSN_SCORE Meta Z with shared scales across variants and grey NA tiles.
# Output: 600 DPI TIFF, vector PDF, and source CSV files (all, subunits_only, resid_only).
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "tidyr", "ggplot2", "scales", "msigdbr")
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
  library(msigdbr)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_limma_DEG_meta")) ||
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
INPUT_DIR  <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_limma_DEG_meta")
OUTPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_DEG_meta_geneset_heatmap")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Target Hallmark gene sets
GENESETS_TOP15 <- c(
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_MYC_TARGETS_V1"
)

GENESETS_BOTTOM15 <- c(
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT"
)

SUBUNIT_PREDS <- paste0(
  "Z_",
  c("GPS1", "COPS2", "COPS3", "COPS4", "COPS5",
    "COPS6", "COPS7A", "COPS7B", "COPS8", "COPS9")
)
RESID_PREDS <- paste0(
  "Z_RESIDUAL_",
  c("GPS1", "COPS2", "COPS3", "COPS4", "COPS5",
    "COPS6", "COPS7A", "COPS7B", "COPS8", "COPS9")
)

PRED_ORDER          <- c("Z_CSN_SCORE", SUBUNIT_PREDS, RESID_PREDS)
PRED_ORDER_SUBUNITS <- c("Z_CSN_SCORE", SUBUNIT_PREDS)
PRED_ORDER_RESID    <- c("Z_CSN_SCORE", RESID_PREDS)

PRED_VARIANTS <- list(
  all = list(
    suffix = "",
    label  = NULL,
    preds  = PRED_ORDER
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
# Section 2: Retrieve MSigDB Hallmark Gene Sets (msigdbr v7.x & v10.x)
# ==============================================================================

fetch_hallmark_sets <- function() {
  msig_formals <- names(formals(msigdbr::msigdbr))
  df <- if ("collection" %in% msig_formals) {
    msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  } else {
    msigdbr::msigdbr(species = "Homo sapiens", category = "H")
  }
  lapply(split(df$gene_symbol, df$gs_name), unique)
}

hallmark_list <- fetch_hallmark_sets()
message(sprintf("[MSigDB] Loaded %d Hallmark gene sets (msigdbr %s)",
                length(hallmark_list), as.character(utils::packageVersion("msigdbr"))))

# ==============================================================================
# Section 3: Helper Functions
# ==============================================================================

#' Parse formatted predictor label from per-predictor meta-DEG filename
get_predictor_name <- function(file_path, stratum) {
  fname  <- tools::file_path_sans_ext(basename(file_path))
  prefix <- paste0(stratum, "_meta_limma_DEG_predictor_")
  p_name <- sub(paste0("^", prefix), "", fname)
  if (startsWith(p_name, "resid_")) {
    p_name <- sub("^resid_", "RESIDUAL_", p_name)
  }
  paste0("Z_", p_name)
}

#' Compute x-axis positions with gaps between predictor blocks
compute_block_xpos <- function(present_preds, gap = 0.4) {
  block_of <- function(p) {
    if (p == "Z_CSN_SCORE") return(1L)
    if (startsWith(p, "Z_RESIDUAL_")) return(3L)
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

#' Read and deduplicate predictor CSVs for one stratum
read_stratum_data <- function(stratum) {
  stratum_dir <- file.path(INPUT_DIR, stratum)
  if (!dir.exists(stratum_dir)) {
    warning("Stratum directory does not exist: ", stratum_dir)
    return(NULL)
  }

  csv_files <- list.files(
    stratum_dir,
    pattern    = "_meta_limma_DEG_predictor_.*\\.csv$",
    full.names = TRUE
  )
  if (length(csv_files) == 0L) {
    warning("No predictor meta-DEG CSV files found in: ", stratum_dir)
    return(NULL)
  }

  all_data <- lapply(csv_files, function(file) {
    pred_name <- get_predictor_name(file, stratum)
    df <- tryCatch(data.table::fread(file), error = function(e) NULL)
    if (is.null(df) || !all(c("gene_symbol", "meta_Z_score", "meta_BH_FDR") %in% names(df))) {
      return(NULL)
    }

    if ("is_predictor" %in% names(df)) {
      df <- df[is.na(is_predictor) | !as.logical(is_predictor)]
    }
    df <- df[!is.na(gene_symbol) & nzchar(trimws(gene_symbol)) & !grepl("^ENSG", gene_symbol)]
    if (nrow(df) == 0L) return(NULL)

    if (anyDuplicated(df$gene_symbol)) {
      ord_ds  <- if ("n_datasets" %in% names(df))    -as.numeric(df$n_datasets)    else rep(0, nrow(df))
      ord_tot <- if ("total_samples" %in% names(df)) -as.numeric(df$total_samples) else rep(0, nrow(df))
      ord_id  <- if ("ensembl_id_base" %in% names(df)) as.character(df$ensembl_id_base) else seq_len(nrow(df))
      ord_ds[!is.finite(ord_ds)]   <- Inf
      ord_tot[!is.finite(ord_tot)] <- Inf
      df <- df[order(ord_ds, ord_tot, ord_id)]
      df <- df[!duplicated(df$gene_symbol)]
    }

    data.frame(
      gene_symbol  = as.character(df$gene_symbol),
      meta_Z_score = as.numeric(df$meta_Z_score),
      meta_BH_FDR  = as.numeric(df$meta_BH_FDR),
      predictor    = pred_name,
      stringsAsFactors = FALSE
    )
  })

  valid_data <- Filter(Negate(is.null), all_data)
  if (length(valid_data) == 0L) return(NULL)
  as.data.frame(data.table::rbindlist(valid_data, use.names = TRUE))
}

#' Plot top/bottom N gene-set members ranked by Z_CSN_SCORE
plot_geneset_heatmap <- function(df_long, gs_name, stratum,
                                 direction            = c("top", "bottom"),
                                 n_genes              = 15L,
                                 pred_subset          = PRED_ORDER,
                                 variant_lbl          = NULL,
                                 color_limit_override = NULL) {
  direction <- match.arg(direction)

  if (!(gs_name %in% names(hallmark_list))) {
    warning("Gene set not found in MSigDB Hallmark collection: ", gs_name)
    return(NULL)
  }

  gs_genes <- hallmark_list[[gs_name]]
  df_sub   <- df_long %>% dplyr::filter(gene_symbol %in% gs_genes)
  if (nrow(df_sub) == 0L) {
    message("  No intersecting proteins found for ", gs_name, " in ", stratum)
    return(NULL)
  }

  df_csn <- df_sub %>%
    dplyr::filter(predictor == "Z_CSN_SCORE", is.finite(meta_Z_score)) %>%
    dplyr::distinct(gene_symbol, .keep_all = TRUE)

  if (nrow(df_csn) == 0L) {
    message("  No Z_CSN_SCORE records found to order proteins for ", gs_name, " in ", stratum)
    return(NULL)
  }

  ordered_genes <- if (direction == "top") {
    df_csn %>% dplyr::arrange(dplyr::desc(meta_Z_score)) %>% dplyr::slice_head(n = n_genes) %>% dplyr::pull(gene_symbol)
  } else {
    df_csn %>% dplyr::arrange(meta_Z_score) %>% dplyr::slice_head(n = n_genes) %>% dplyr::pull(gene_symbol)
  }
  ordered_genes <- unique(ordered_genes)
  if (length(ordered_genes) == 0L) return(NULL)

  present_preds <- intersect(pred_subset, unique(df_sub$predictor))
  if (length(present_preds) == 0L) return(NULL)

  df_plot <- df_sub %>%
    dplyr::filter(gene_symbol %in% ordered_genes, predictor %in% present_preds) %>%
    dplyr::distinct(gene_symbol, predictor, .keep_all = TRUE)

  pos_map <- compute_block_xpos(present_preds, gap = 0.4)

  # Complete full grid so untested cells render in grey
  grid_plot <- expand.grid(
    gene_symbol = ordered_genes,
    predictor   = present_preds,
    stringsAsFactors = FALSE
  )
  grid_plot <- dplyr::left_join(
    grid_plot,
    df_plot[, c("gene_symbol", "predictor", "meta_Z_score", "meta_BH_FDR"), drop = FALSE],
    by = c("gene_symbol", "predictor")
  )
  grid_plot$gene_symbol <- factor(grid_plot$gene_symbol, levels = rev(ordered_genes))
  grid_plot$xpos        <- unname(pos_map[grid_plot$predictor])

  is_interaction <- grepl("interaction", tolower(stratum))
  palette <- if (is_interaction) {
    c(low = "#2E7D32", mid = "#FFFFFF", high = "#FB8C00")
  } else {
    c(low = "#053061", mid = "#FFFFFF", high = "#67001F")
  }

  # Shared symmetric color limit across all predictor variants
  z_all_fin <- df_sub$meta_Z_score[
    df_sub$gene_symbol %in% ordered_genes &
      df_sub$predictor %in% PRED_ORDER &
      is.finite(df_sub$meta_Z_score)
  ]
  obs_L <- if (length(z_all_fin) > 0L) ceiling(max(abs(z_all_fin), na.rm = TRUE)) else 1
  L <- if (!is.null(color_limit_override) && is.finite(color_limit_override) && color_limit_override > 0) {
    color_limit_override
  } else {
    obs_L
  }
  if (!is.finite(L) || L <= 0) L <- 1

  raw_title <- if (is.null(variant_lbl)) {
    sprintf("%s (%s %d | %s)", gs_name, direction, length(ordered_genes), stratum)
  } else {
    sprintf("%s (%s %d | %s | %s)", gs_name, direction, length(ordered_genes), stratum, variant_lbl)
  }

  # Compute canvas dimensions for exact 1:1 square cells with unclipped labels
  n_rows      <- length(ordered_genes)
  x_span      <- (max(pos_map[present_preds]) - min(pos_map[present_preds])) + 1.2
  y_span      <- n_rows + 0.2
  cell_in     <- 0.26
  max_y_chars <- max(nchar(ordered_genes), na.rm = TRUE)
  max_x_chars <- max(nchar(present_preds), na.rm = TRUE)
  left_in     <- max(1.6, min(4.5, max_y_chars * 0.085 + 0.55))
  right_in    <- max(1.9, max_x_chars * 0.062 + 1.15)
  W           <- max(5.8, x_span * cell_in + left_in + right_in)

  raw_caption <- if (is_interaction) {
    "Black dot: meta BH FDR < 0.05 | Grey tile: not tested (NA) | Positive Meta Z: TP53_MUT > TP53_WT (MUT - WT)"
  } else {
    "Black dot: meta BH FDR < 0.05 | Grey tile: not tested (NA)"
  }
  caption_txt <- paste(strwrap(raw_caption, width = max(44L, floor(W * 10.0))), collapse = "\n")
  n_cap_lines <- length(strsplit(caption_txt, "\n", fixed = TRUE)[[1]])

  title_wrapped <- paste(strwrap(raw_title, width = max(36L, floor(W * 8.0))), collapse = "\n")
  n_title_lines <- length(strsplit(title_wrapped, "\n", fixed = TRUE)[[1]])
  top_in        <- max(1.7, max_x_chars * 0.068 + 0.75 + n_title_lines * 0.24)
  bottom_in     <- 0.55 + max(0L, n_cap_lines - 1L) * 0.18
  H             <- max(4.5, y_span * cell_in + top_in + bottom_in)

  p <- ggplot2::ggplot(grid_plot, ggplot2::aes(x = xpos, y = gene_symbol, fill = meta_Z_score)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, color = NA) +
    ggplot2::geom_point(
      data = dplyr::filter(grid_plot, is.finite(meta_BH_FDR) & meta_BH_FDR < 0.05 & is.finite(meta_Z_score)),
      ggplot2::aes(x = xpos, y = gene_symbol),
      shape = 16, size = 1.6, color = "black", inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_gradient2(
      low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]],
      limits = c(-L, L), midpoint = 0, oob = scales::squish,
      na.value = "grey85", name = "Meta Z"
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
      caption = caption_txt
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

  df_wide <- df_plot %>%
    dplyr::mutate(
      gene_symbol = as.character(gene_symbol),
      predictor   = factor(predictor, levels = present_preds)
    ) %>%
    dplyr::select(gene_symbol, predictor, meta_Z_score, meta_BH_FDR) %>%
    tidyr::pivot_wider(
      names_from  = predictor,
      values_from = c(meta_Z_score, meta_BH_FDR)
    ) %>%
    dplyr::arrange(match(gene_symbol, ordered_genes))

  ord_cols <- c(
    "gene_symbol",
    intersect(paste0("meta_Z_score_", present_preds), names(df_wide)),
    intersect(paste0("meta_BH_FDR_",  present_preds), names(df_wide))
  )
  df_wide <- df_wide[, ord_cols, drop = FALSE]

  list(plot = p, data = df_wide, width = W, height = H)
}

# ==============================================================================
# Section 4: Execute Heatmap Pipeline Across Available Strata (All 3 Variants)
# ==============================================================================

run_heatmap_pipeline <- function(
    strata = c("TP53_all", "TP53_MUT", "TP53_WT", "TP53_interaction")
) {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

  for (stratum in strata) {
    message("\nProcessing stratum: ", stratum)
    df_long <- read_stratum_data(stratum)
    if (is.null(df_long) || nrow(df_long) == 0L) next

    for (gs in GENESETS_TOP15) {
      for (vname in names(PRED_VARIANTS)) {
        vinfo <- PRED_VARIANTS[[vname]]
        res <- plot_geneset_heatmap(
          df_long, gs, stratum,
          direction   = "top",
          n_genes     = 15L,
          pred_subset = vinfo$preds,
          variant_lbl = vinfo$label
        )
        if (!is.null(res)) {
          base_name <- file.path(
            OUTPUT_DIR,
            paste0("heatmap_DEG_", stratum, "_", gs, "_top15", vinfo$suffix)
          )
          ggplot2::ggsave(paste0(base_name, ".tiff"), res$plot,
                          width = res$width, height = res$height,
                          units = "in", dpi = 600, bg = "white", compression = "lzw")
          ggplot2::ggsave(paste0(base_name, ".pdf"), res$plot,
                          width = res$width, height = res$height,
                          units = "in", bg = "white")
          data.table::fwrite(res$data, paste0(base_name, "_data.csv"))
          message("  Saved: ", basename(base_name))
        }
      }
    }

    for (gs in GENESETS_BOTTOM15) {
      for (vname in names(PRED_VARIANTS)) {
        vinfo <- PRED_VARIANTS[[vname]]
        res <- plot_geneset_heatmap(
          df_long, gs, stratum,
          direction   = "bottom",
          n_genes     = 15L,
          pred_subset = vinfo$preds,
          variant_lbl = vinfo$label
        )
        if (!is.null(res)) {
          base_name <- file.path(
            OUTPUT_DIR,
            paste0("heatmap_DEG_", stratum, "_", gs, "_bottom15", vinfo$suffix)
          )
          ggplot2::ggsave(paste0(base_name, ".tiff"), res$plot,
                          width = res$width, height = res$height,
                          units = "in", dpi = 600, bg = "white", compression = "lzw")
          ggplot2::ggsave(paste0(base_name, ".pdf"), res$plot,
                          width = res$width, height = res$height,
                          units = "in", bg = "white")
          data.table::fwrite(res$data, paste0(base_name, "_data.csv"))
          message("  Saved: ", basename(base_name))
        }
      }
    }
  }
}

if (!dir.exists(INPUT_DIR)) {
  stop(
    "Meta-DEG input directory not found: ", INPUT_DIR,
    "\nPlease run CSN_subunits_protein_abundance_limma_DEG_meta.R first.",
    call. = FALSE
  )
}

available_strata <- list.dirs(INPUT_DIR, full.names = FALSE, recursive = FALSE)
available_strata <- available_strata[nzchar(available_strata)]

if (length(available_strata) == 0L) {
  stop("No stratum subdirectories found in: ", INPUT_DIR, call. = FALSE)
}

run_heatmap_pipeline(strata = available_strata)

# ==============================================================================
# Section 5: Reproducibility Record
# ==============================================================================

writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Input directory:", INPUT_DIR),
    paste("Output directory:", OUTPUT_DIR),
    "Variants exported: all, subunits_only, resid_only | Cell aspect ratio: 1:1 | Text color: black",
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)

message("\nAll Meta-DEG gene-set heatmaps generated successfully in: ", OUTPUT_DIR)
