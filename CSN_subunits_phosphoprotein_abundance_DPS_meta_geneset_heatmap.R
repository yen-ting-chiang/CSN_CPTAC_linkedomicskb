################################################################################
# CSN Subunits Meta-DPS Phosphosite-Set Member Heatmaps
#
# Input : Pan-cancer meta-DPS outputs and PTMsigDB v2.0.0 human phosphorylation signatures.
# Method: Rank top/bottom phosphosites per signature by direction-aligned CSN_SCORE Meta Z after isoform deduplication; shared scales across variants.
# Output: 600 DPI TIFF, vector PDF, and source CSV files (all, subunits_only, resid_only).
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "tidyr", "ggplot2", "scales", "openxlsx")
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
  library(openxlsx)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_phosphoprotein_abundance_limma_DPS_meta")) ||
      file.exists(file.path(dir_path, "data_PTMsigDB_all_sites_v2.0.0.xlsx")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj"))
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

BASE_DIR      <- resolve_base_path()
INPUT_DIR     <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_limma_DPS_meta")
OUTPUT_DIR    <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_DPS_meta_phosphosite_set_heatmap")
PTMSIGDB_FILE <- file.path(BASE_DIR, "data_PTMsigDB_all_sites_v2.0.0.xlsx")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Target PTMsigDB phosphosite sets
PHOSPHOSITE_SETS_TOP20 <- c(
  "KINASE-PSP_Akt1/AKT1",
  "KINASE-PSP_PKACA/PRKACA",
  "PATH-NP_EGFR1_PATHWAY",
  "KINASE-PSP_AurB/AURKB",
  "KINASE-PSP_CAMK2A",
  "PATH-BI_ISCHEMIA",
  "KINASE-iKiP_AKT2"
)

PHOSPHOSITE_SETS_BOTTOM20 <- c(
  "KINASE-PSP_CDK2",
  "KINASE-PSP_CDK1",
  "KINASE-PSP_CDC7"
)

N_SITES <- 20L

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
# Section 2: Load PTMsigDB v2.0.0 (Human Phosphorylation, 15-mer Flanking Sets)
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Phosphoprotein Meta-DPS Phosphosite-Set Heatmaps")
message("  Project root : ", BASE_DIR)
message("  Input dir    : ", INPUT_DIR)
message("  Output dir   : ", OUTPUT_DIR)
message("============================================================\n")

if (!file.exists(PTMSIGDB_FILE)) {
  stop("[PTMsigDB] File does not exist: ", PTMSIGDB_FILE, call. = FALSE)
}

sheets <- openxlsx::getSheetNames(PTMSIGDB_FILE)
if (!("human" %in% sheets)) {
  stop("[PTMsigDB] Expected worksheet 'human' not found in: ", basename(PTMSIGDB_FILE), call. = FALSE)
}

ptm_raw <- openxlsx::read.xlsx(PTMSIGDB_FILE, sheet = "human")
req_ptm <- c("signature", "site.annotation", "site.flanking", "site.ptm", "site.direction")
missing_ptm <- setdiff(req_ptm, names(ptm_raw))
if (length(missing_ptm) > 0L) {
  stop("[PTMsigDB] Missing required column(s): ", paste(missing_ptm, collapse = ", "), call. = FALSE)
}

sig_clean   <- trimws(as.character(ptm_raw$signature))
ptm_clean   <- tolower(trimws(as.character(ptm_raw$site.ptm)))
flank_clean <- toupper(trimws(as.character(ptm_raw$site.flanking)))
dir_clean   <- tolower(trimws(as.character(ptm_raw$site.direction)))
gs_annot    <- toupper(sub(":.*$", "", trimws(as.character(ptm_raw$site.annotation))))

valid_ptm <- !is.na(sig_clean) & nzchar(sig_clean) &
  !is.na(ptm_clean) & (ptm_clean == "p") &
  !is.na(flank_clean) & (nchar(flank_clean) == 15L) &
  !is.na(dir_clean) & (dir_clean %in% c("u", "d"))

ptm_df <- data.frame(
  signature = sig_clean[valid_ptm],
  flanking  = flank_clean[valid_ptm],
  direction = dir_clean[valid_ptm],
  gene_site = gs_annot[valid_ptm],
  stringsAsFactors = FALSE
)

# Build per-signature 15-mer direction lookup (excluding ambiguous u/d sites)
sig_names_all <- sort(unique(ptm_df$signature))
sig_split_df  <- split(ptm_df, ptm_df$signature)
ptmsigdb_sig_dir <- vector("list", length(sig_names_all))
names(ptmsigdb_sig_dir) <- sig_names_all
n_ptm_conflicts <- 0L

for (sg in sig_names_all) {
  sub_sg   <- sig_split_df[[sg]]
  u_flanks <- unique(sub_sg$flanking[sub_sg$direction == "u"])
  d_flanks <- unique(sub_sg$flanking[sub_sg$direction == "d"])
  conflict <- intersect(u_flanks, d_flanks)
  if (length(conflict) > 0L) {
    n_ptm_conflicts <- n_ptm_conflicts + length(conflict)
    u_flanks <- setdiff(u_flanks, conflict)
    d_flanks <- setdiff(d_flanks, conflict)
  }
  if (length(u_flanks) == 0L && length(d_flanks) == 0L) next
  ptmsigdb_sig_dir[[sg]] <- c(
    setNames(rep("u", length(u_flanks)), u_flanks),
    setNames(rep("d", length(d_flanks)), d_flanks)
  )
}
ptmsigdb_sig_dir <- Filter(Negate(is.null), ptmsigdb_sig_dir)
ptmsigdb_flank_sets <- lapply(ptmsigdb_sig_dir, names)

flank_to_annot <- vapply(
  split(ptm_df$gene_site, ptm_df$flanking),
  function(v) {
    v <- sort(unique(v[!is.na(v) & nzchar(v)]))
    if (length(v) == 0L) NA_character_ else paste(v, collapse = "/")
  },
  character(1)
)

message(sprintf("[PTMsigDB] Loaded %d human phosphorylation signatures (%d unique 15-mer flanks; %d conflicting u&d entries removed)",
                length(ptmsigdb_flank_sets), length(flank_to_annot), n_ptm_conflicts))

# ==============================================================================
# Section 3: Helper Functions
# ==============================================================================

get_predictor_name <- function(file_path, stratum) {
  fname  <- tools::file_path_sans_ext(basename(file_path))
  prefix <- paste0(stratum, "_meta_limma_DPS_predictor_")
  p_name <- sub(paste0("^", prefix), "", fname)
  if (startsWith(p_name, "resid_")) {
    p_name <- sub("^resid_", "RESIDUAL_", p_name)
  }
  paste0("Z_", p_name)
}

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

extract_flanking_15mer <- function(df) {
  if ("flanking_15mer" %in% names(df)) {
    return(toupper(trimws(as.character(df$flanking_15mer))))
  }
  parts <- data.table::tstrsplit(as.character(df$phospho_site_id), "|", fixed = TRUE)
  if (length(parts) >= 4L) toupper(trimws(as.character(parts[[4]]))) else rep(NA_character_, nrow(df))
}

extract_multiplicity <- function(site_ids) {
  parts <- data.table::tstrsplit(as.character(site_ids), "|", fixed = TRUE)
  if (length(parts) >= 5L) {
    mult <- suppressWarnings(as.numeric(parts[[5]]))
    mult[!is.finite(mult)] <- Inf
    return(mult)
  }
  rep(Inf, length(site_ids))
}

read_stratum_data <- function(stratum) {
  stratum_dir <- file.path(INPUT_DIR, stratum)
  if (!dir.exists(stratum_dir)) {
    warning("Stratum directory does not exist: ", stratum_dir)
    return(NULL)
  }

  csv_files <- list.files(
    stratum_dir,
    pattern    = "_meta_limma_DPS_predictor_.*\\.csv$",
    full.names = TRUE
  )
  if (length(csv_files) == 0L) {
    warning("No predictor meta-DPS CSV files found in: ", stratum_dir)
    return(NULL)
  }

  all_data <- lapply(csv_files, function(file) {
    pred_name <- get_predictor_name(file, stratum)
    df <- tryCatch(data.table::fread(file), error = function(e) NULL)
    req <- c("phospho_site_id", "gene_symbol", "phospho_site", "meta_Z_score", "meta_BH_FDR")
    if (is.null(df) || !all(req %in% names(df))) return(NULL)

    if ("is_predictor" %in% names(df)) {
      df <- df[is.na(is_predictor) | !as.logical(is_predictor)]
    }
    if (nrow(df) == 0L) return(NULL)

    data.frame(
      phospho_site_id = as.character(df$phospho_site_id),
      gene_symbol     = as.character(df$gene_symbol),
      phospho_site    = as.character(df$phospho_site),
      flanking_15mer  = extract_flanking_15mer(df),
      n_datasets      = if ("n_datasets" %in% names(df)) as.numeric(df$n_datasets) else NA_real_,
      total_samples   = if ("total_samples" %in% names(df)) as.numeric(df$total_samples) else NA_real_,
      meta_Z_score    = as.numeric(df$meta_Z_score),
      meta_BH_FDR     = as.numeric(df$meta_BH_FDR),
      predictor       = pred_name,
      stringsAsFactors = FALSE
    )
  })

  valid_data <- Filter(Negate(is.null), all_data)
  if (length(valid_data) == 0L) return(NULL)
  as.data.frame(data.table::rbindlist(valid_data, use.names = TRUE))
}

#' Plot top or bottom N phosphosite members of a PTMsigDB signature
plot_phosphosite_set_heatmap <- function(df_long, ps_set_name, stratum,
                                         direction            = c("top", "bottom"),
                                         n_sites              = N_SITES,
                                         pred_subset          = PRED_ORDER,
                                         variant_lbl          = NULL,
                                         color_limit_override = NULL) {
  direction <- match.arg(direction)

  if (!(ps_set_name %in% names(ptmsigdb_sig_dir))) {
    warning("Phosphosite set not found in PTMsigDB human phospho catalog: ", ps_set_name)
    return(NULL)
  }

  sig_dir_map <- ptmsigdb_sig_dir[[ps_set_name]]
  ps_flanks   <- names(sig_dir_map)
  has_d_sites <- any(sig_dir_map == "d")

  df_sub <- df_long[
    !is.na(df_long$flanking_15mer) & (df_long$flanking_15mer %in% ps_flanks),
    , drop = FALSE
  ]
  if (nrow(df_sub) == 0L) {
    message("  No intersecting phosphosites found for ", ps_set_name, " in ", stratum)
    return(NULL)
  }

  df_sub$ptm_direction      <- unname(sig_dir_map[df_sub$flanking_15mer])
  df_sub$display_label      <- if (has_d_sites) {
    paste0(df_sub$gene_symbol, "_", df_sub$phospho_site, " [", df_sub$ptm_direction, "]")
  } else {
    paste0(df_sub$gene_symbol, "_", df_sub$phospho_site)
  }
  df_sub$ptmsigdb_gene_site <- unname(flank_to_annot[df_sub$flanking_15mer])

  # Deduplicate identical-peptide isoform rows by coverage on Z_CSN_SCORE
  df_csn <- df_sub[df_sub$predictor == "Z_CSN_SCORE" & is.finite(df_sub$meta_Z_score), , drop = FALSE]
  if (nrow(df_csn) == 0L) {
    message("  No Z_CSN_SCORE records found to order phosphosites for ", ps_set_name, " in ", stratum)
    return(NULL)
  }

  ord_ds   <- ifelse(is.finite(df_csn$n_datasets),    -df_csn$n_datasets,    Inf)
  ord_tot  <- ifelse(is.finite(df_csn$total_samples), -df_csn$total_samples, Inf)
  ord_mult <- extract_multiplicity(df_csn$phospho_site_id)
  df_csn   <- df_csn[order(ord_ds, ord_tot, ord_mult, df_csn$phospho_site_id), , drop = FALSE]
  gene_flank_key <- paste(df_csn$gene_symbol, df_csn$flanking_15mer, sep = "||")
  df_csn   <- df_csn[!duplicated(gene_flank_key), , drop = FALSE]
  df_csn   <- df_csn[!duplicated(df_csn$display_label), , drop = FALSE]

  # Rank by direction-aligned CSN_SCORE Meta Z; display observed Meta Z
  df_csn$concordant_Z <- ifelse(
    df_csn$ptm_direction == "d",
    -df_csn$meta_Z_score,
    df_csn$meta_Z_score
  )

  df_csn <- if (direction == "top") {
    df_csn[order(-df_csn$concordant_Z, df_csn$display_label), , drop = FALSE]
  } else {
    df_csn[order(df_csn$concordant_Z, df_csn$display_label), , drop = FALSE]
  }

  selected_csn   <- utils::head(df_csn, n_sites)
  selected_ids   <- selected_csn$phospho_site_id
  ordered_labels <- make.unique(selected_csn$display_label, sep = "#")
  id_to_label    <- setNames(ordered_labels, selected_ids)

  present_preds <- intersect(pred_subset, unique(df_sub$predictor))
  if (length(present_preds) == 0L) return(NULL)

  df_plot <- df_sub[
    df_sub$phospho_site_id %in% selected_ids & df_sub$predictor %in% present_preds,
    , drop = FALSE
  ]
  df_plot$display_label <- unname(id_to_label[df_plot$phospho_site_id])
  df_plot <- df_plot[!duplicated(paste(df_plot$phospho_site_id, df_plot$predictor, sep = "||")), , drop = FALSE]

  pos_map <- compute_block_xpos(present_preds, gap = 0.4)

  # Complete full grid so untested cells render in grey
  grid_plot <- expand.grid(
    display_label = ordered_labels,
    predictor     = present_preds,
    stringsAsFactors = FALSE
  )
  grid_plot <- dplyr::left_join(
    grid_plot,
    df_plot[, c("display_label", "predictor", "meta_Z_score", "meta_BH_FDR"), drop = FALSE],
    by = c("display_label", "predictor")
  )
  grid_plot$display_label <- factor(grid_plot$display_label, levels = rev(ordered_labels))
  grid_plot$xpos          <- unname(pos_map[grid_plot$predictor])

  is_interaction <- grepl("interaction", tolower(stratum))
  palette <- if (is_interaction) {
    c(low = "#2E7D32", mid = "#FFFFFF", high = "#FB8C00")
  } else {
    c(low = "#053061", mid = "#FFFFFF", high = "#67001F")
  }

  # Shared symmetric color limit across all predictor variants
  z_all_fin <- df_sub$meta_Z_score[
    df_sub$phospho_site_id %in% selected_ids &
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

  dir_label <- sprintf("%s %d", direction, length(ordered_labels))
  raw_title <- if (is.null(variant_lbl)) {
    sprintf("%s (%s by CSN_SCORE | %s)", ps_set_name, dir_label, stratum)
  } else {
    sprintf("%s (%s by CSN_SCORE | %s | %s)", ps_set_name, dir_label, stratum, variant_lbl)
  }

  # Compute canvas dimensions for exact 1:1 square cells with unclipped labels
  n_rows      <- length(ordered_labels)
  x_span      <- (max(pos_map[present_preds]) - min(pos_map[present_preds])) + 1.2
  y_span      <- n_rows + 0.2
  cell_in     <- 0.25
  max_y_chars <- max(nchar(ordered_labels), na.rm = TRUE)
  max_x_chars <- max(nchar(present_preds), na.rm = TRUE)
  left_in     <- max(1.7, min(4.8, max_y_chars * 0.085 + 0.55))
  right_in    <- max(1.9, max_x_chars * 0.062 + 1.15)
  W           <- max(5.8, x_span * cell_in + left_in + right_in)

  raw_caption <- if (has_d_sites) {
    "Black dot: meta BH FDR < 0.05 | Grey tile: not tested (NA) | [u]/[d]: PTMsigDB up/down site (ranked by direction-aligned CSN_SCORE Meta Z; tile fill shows observed Meta Z)"
  } else {
    "Black dot: meta BH FDR < 0.05 | Grey tile: not tested (NA)"
  }
  if (is_interaction) {
    raw_caption <- paste0(raw_caption, " | Positive Meta Z: TP53_MUT > TP53_WT (MUT - WT)")
  }
  caption_txt <- paste(strwrap(raw_caption, width = max(44L, floor(W * 10.0))), collapse = "\n")
  n_cap_lines <- length(strsplit(caption_txt, "\n", fixed = TRUE)[[1]])

  title_wrapped <- paste(strwrap(raw_title, width = max(36L, floor(W * 8.0))), collapse = "\n")
  n_title_lines <- length(strsplit(title_wrapped, "\n", fixed = TRUE)[[1]])
  top_in        <- max(1.7, max_x_chars * 0.068 + 0.75 + n_title_lines * 0.24)
  bottom_in     <- 0.55 + max(0L, n_cap_lines - 1L) * 0.18
  H             <- max(4.5, y_span * cell_in + top_in + bottom_in)

  p <- ggplot2::ggplot(grid_plot, ggplot2::aes(x = xpos, y = display_label, fill = meta_Z_score)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, color = NA) +
    ggplot2::geom_point(
      data = dplyr::filter(grid_plot, is.finite(meta_BH_FDR) & meta_BH_FDR < 0.05 & is.finite(meta_Z_score)),
      ggplot2::aes(x = xpos, y = display_label),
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
      display_label = as.character(display_label),
      predictor     = factor(predictor, levels = present_preds)
    ) %>%
    dplyr::select(
      display_label, phospho_site_id, gene_symbol, phospho_site,
      flanking_15mer, ptmsigdb_gene_site, ptm_direction, predictor, meta_Z_score, meta_BH_FDR
    ) %>%
    tidyr::pivot_wider(
      id_cols     = c(display_label, phospho_site_id, gene_symbol, phospho_site,
                      flanking_15mer, ptmsigdb_gene_site, ptm_direction),
      names_from  = predictor,
      values_from = c(meta_Z_score, meta_BH_FDR)
    ) %>%
    dplyr::arrange(match(display_label, ordered_labels))

  ord_cols <- c(
    "display_label", "phospho_site_id", "gene_symbol", "phospho_site",
    "flanking_15mer", "ptmsigdb_gene_site", "ptm_direction",
    intersect(paste0("meta_Z_score_", present_preds), names(df_wide)),
    intersect(paste0("meta_BH_FDR_",  present_preds), names(df_wide))
  )
  df_wide <- df_wide[, ord_cols, drop = FALSE]

  list(plot = p, data = df_wide, width = W, height = H)
}

# ==============================================================================
# Section 4: Execute Heatmap Pipeline Across Available Strata (All 3 Variants)
# ==============================================================================

run_heatmap_pipeline <- function(strata = NULL) {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

  if (is.null(strata)) {
    strata <- list.dirs(INPUT_DIR, full.names = FALSE, recursive = FALSE)
    strata <- strata[nzchar(strata)]
  }
  if (length(strata) == 0L) {
    stop("No stratum subdirectories found in: ", INPUT_DIR, call. = FALSE)
  }

  message(sprintf("Will process %d strata: %s", length(strata), paste(strata, collapse = ", ")))

  for (stratum in strata) {
    message("\n========================================")
    message("Processing stratum: ", stratum)
    message("========================================")
    df_long <- read_stratum_data(stratum)
    if (is.null(df_long) || nrow(df_long) == 0L) {
      message("Skipping stratum (no data): ", stratum)
      next
    }

    stratum_out_dir <- file.path(OUTPUT_DIR, stratum)
    dir.create(stratum_out_dir, recursive = TRUE, showWarnings = FALSE)

    for (ps_set in PHOSPHOSITE_SETS_TOP20) {
      message(sprintf("  [%s] Phosphosite set: %s (top %d)", stratum, ps_set, N_SITES))
      ps_set_safe <- gsub("[/\\\\:]", "_", ps_set)
      for (vname in names(PRED_VARIANTS)) {
        vinfo <- PRED_VARIANTS[[vname]]
        res <- plot_phosphosite_set_heatmap(
          df_long, ps_set, stratum,
          direction   = "top",
          n_sites     = N_SITES,
          pred_subset = vinfo$preds,
          variant_lbl = vinfo$label
        )
        if (!is.null(res)) {
          base_name <- file.path(
            stratum_out_dir,
            paste0("heatmap_DPS_", stratum, "_", ps_set_safe, "_top", N_SITES, vinfo$suffix)
          )
          ggplot2::ggsave(paste0(base_name, ".tiff"), res$plot, width = res$width, height = res$height,
                          units = "in", dpi = 600, bg = "white", compression = "lzw")
          ggplot2::ggsave(paste0(base_name, ".pdf"), res$plot, width = res$width, height = res$height,
                          units = "in", bg = "white")
          data.table::fwrite(res$data, paste0(base_name, "_data.csv"))
          message("    Saved: ", basename(base_name))
        }
      }
    }

    for (ps_set in PHOSPHOSITE_SETS_BOTTOM20) {
      message(sprintf("  [%s] Phosphosite set: %s (bottom %d)", stratum, ps_set, N_SITES))
      ps_set_safe <- gsub("[/\\\\:]", "_", ps_set)
      for (vname in names(PRED_VARIANTS)) {
        vinfo <- PRED_VARIANTS[[vname]]
        res <- plot_phosphosite_set_heatmap(
          df_long, ps_set, stratum,
          direction   = "bottom",
          n_sites     = N_SITES,
          pred_subset = vinfo$preds,
          variant_lbl = vinfo$label
        )
        if (!is.null(res)) {
          base_name <- file.path(
            stratum_out_dir,
            paste0("heatmap_DPS_", stratum, "_", ps_set_safe, "_bottom", N_SITES, vinfo$suffix)
          )
          ggplot2::ggsave(paste0(base_name, ".tiff"), res$plot, width = res$width, height = res$height,
                          units = "in", dpi = 600, bg = "white", compression = "lzw")
          ggplot2::ggsave(paste0(base_name, ".pdf"), res$plot, width = res$width, height = res$height,
                          units = "in", bg = "white")
          data.table::fwrite(res$data, paste0(base_name, "_data.csv"))
          message("    Saved: ", basename(base_name))
        }
      }
    }
  }
}

if (!dir.exists(INPUT_DIR)) {
  stop(
    "Meta-DPS input directory not found: ", INPUT_DIR,
    "\nPlease run CSN_subunits_phosphoprotein_abundance_limma_DPS_meta.R first.",
    call. = FALSE
  )
}

run_heatmap_pipeline()

# ==============================================================================
# Section 5: Reproducibility Record
# ==============================================================================

writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Input directory:", INPUT_DIR),
    paste("PTMsigDB file:", PTMSIGDB_FILE),
    paste("Output directory:", OUTPUT_DIR),
    "Variants exported: all, subunits_only, resid_only | Cell aspect ratio: 1:1 | Text color: black",
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)

message("\nAll Meta-DPS phosphosite-set heatmaps generated successfully in: ", OUTPUT_DIR)
