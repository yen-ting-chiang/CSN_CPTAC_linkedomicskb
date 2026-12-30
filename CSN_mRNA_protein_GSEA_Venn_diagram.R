################################################################################
# CSN Score Meta-GSEA Hallmark Pathway Overlap: Protein Level vs. mRNA Level
#
# Input : Pre-computed TP53_all Hallmark meta-GSEA summary tables in
#         mRNA_protein_Venn_diagram/:
#           - TP53_all_meta_GSEA_heatmap_Hallmark_protein_level.csv (Left circle)
#           - TP53_all_meta_GSEA_heatmap_Hallmark_mRNA_level.csv    (Right circle)
# Method: Identify significantly up-regulated (Z_CSN_SCORE > 0,
#         padj_meta_CSN_SCORE < 0.05) and down-regulated (Z_CSN_SCORE < 0,
#         padj_meta_CSN_SCORE < 0.05) Hallmark pathways at protein vs. mRNA
#         levels, compute exact shared-scale area-proportional 2-set Venn
#         geometry, and evaluate overlap statistics (Jaccard index, overlap
#         coefficient, and Fisher's exact test against the shared Hallmark
#         background).
# Output: Publication-grade 600 DPI LZW TIFF and vector PDF Venn diagrams
#         across multiple journal-style professional color palettes (both with
#         numbers and without numbers; individual Up/Down panels, side-by-side
#         combined panels, and a multi-palette comparison sheet), matching
#         pathway-level and summary CSV tables, and sessionInfo.txt in
#         mRNA_protein_Venn_diagram/.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "ggplot2", "cowplot")
missing_cran  <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0L) {
  stop(
    "Missing required CRAN package(s). Install via: install.packages(c(",
    paste(sprintf('"%s"', missing_cran), collapse = ", "), "))",
    call. = FALSE
  )
}

HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "mRNA_protein_Venn_diagram")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj"))
  }

  # 1. Current working directory or its immediate parent
  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }
  if (is_project_root(dirname(getwd()))) {
    return(normalizePath(dirname(getwd()), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript <script>.R`
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
    if (is_project_root(script_dir)) {
      return(normalizePath(script_dir, winslash = "/"))
    }
    if (is_project_root(dirname(script_dir))) {
      return(normalizePath(dirname(script_dir), winslash = "/"))
    }
  }

  # 3. Active source editor directory when sourced interactively in RStudio
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(
      rstudioapi::getSourceEditorContext()$path,
      error = function(e) ""
    )
    if (nzchar(ctx_path)) {
      script_dir <- dirname(ctx_path)
      if (is_project_root(script_dir)) {
        return(normalizePath(script_dir, winslash = "/"))
      }
      if (is_project_root(dirname(script_dir))) {
        return(normalizePath(dirname(script_dir), winslash = "/"))
      }
    }
  }

  stop(
    "Could not locate project root containing 'mRNA_protein_Venn_diagram' relative to ",
    "working directory (", getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj or ",
    "setwd() to the project root before running this script.",
    call. = FALSE
  )
}

BASE_DIR   <- resolve_base_path()
INPUT_DIR  <- file.path(BASE_DIR, "mRNA_protein_Venn_diagram")
OUTPUT_DIR <- INPUT_DIR
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

PROTEIN_CSV <- file.path(INPUT_DIR, "TP53_all_meta_GSEA_heatmap_Hallmark_protein_level.csv")
MRNA_CSV    <- file.path(INPUT_DIR, "TP53_all_meta_GSEA_heatmap_Hallmark_mRNA_level.csv")

# Statistical selection criteria
Z_COL      <- "Z_CSN_SCORE"
PADJ_COL   <- "padj_meta_CSN_SCORE"
FDR_CUTOFF <- 0.05

# Geometry and aesthetic parameters
# Set PROPORTIONAL_AREA = TRUE for exact shared-scale area-proportional circles
# across both Up- and Down-regulated diagrams; set FALSE for equal-radius circles.
PROPORTIONAL_AREA     <- FALSE
MAX_CIRCLE_RADIUS     <- 1.50   # radius (data units) assigned to the largest set across panels
EQUAL_CIRCLE_RADIUS   <- 1.25   # radius (data units) used when PROPORTIONAL_AREA = FALSE
CIRCLE_VERTICES       <- 720L   # polygon resolution for smooth vector circles

# Publication-grade two-omics color palettes (consistent across Up and Down)
# Left circle  : Protein level
# Right circle : mRNA level
# Each pair is calibrated for crisp overlap blending, strong border definition,
# and WCAG AAA contrast (>= 7:1) with bold black count labels.
COLOR_PALETTES <- list(
  MCP_Blue_Rose = list(
    label          = "MCP Heatmap-Matched (Cerulean Blue vs. Rose-Crimson)",
    protein_fill   = "#3274B5",
    protein_border = "#1F5A93",
    mrna_fill      = "#D9536E",
    mrna_border    = "#B0304B",
    fill_alpha     = 0.38
  ),
  NPG_Cyan_Coral = list(
    label          = "Nature / NPG (Sky Cyan vs. Coral-Vermilion)",
    protein_fill   = "#4DBBD5",
    protein_border = "#268BA3",
    mrna_fill      = "#E64B35",
    mrna_border    = "#B83220",
    fill_alpha     = 0.36
  ),
  NEJM_Blue_Crimson = list(
    label          = "NEJM / Lancet (Steel Blue vs. Brick Crimson)",
    protein_fill   = "#0072B5",
    protein_border = "#004E7C",
    mrna_fill      = "#BC3C29",
    mrna_border    = "#8C2819",
    fill_alpha     = 0.36
  ),
  OkabeIto_Blue_Amber = list(
    label          = "Okabe-Ito Colorblind-Safe (Deep Blue vs. Golden Amber)",
    protein_fill   = "#0072B2",
    protein_border = "#005282",
    mrna_fill      = "#E69F00",
    mrna_border    = "#A86F00",
    fill_alpha     = 0.38
  ),
  Cell_Teal_Violet = list(
    label          = "Cell Systems / ColorBrewer (Deep Teal vs. Royal Violet)",
    protein_fill   = "#2A9D8F",
    protein_border = "#1A756A",
    mrna_fill      = "#8856A7",
    mrna_border    = "#5E347A",
    fill_alpha     = 0.38
  ),
  AAAS_Indigo_Teal = list(
    label          = "Science / AAAS Cool-Toned (Indigo vs. Seafoam Teal)",
    protein_fill   = "#3B4992",
    protein_border = "#28336B",
    mrna_fill      = "#00A087",
    mrna_border    = "#006E5C",
    fill_alpha     = 0.36
  ),
  Editorial_Blue_Slate = list(
    label          = "Minimalist Print Editorial (Steel Blue vs. Cool Slate)",
    protein_fill   = "#2B6CB0",
    protein_border = "#1A497D",
    mrna_fill      = "#6B7280",
    mrna_border    = "#4B5563",
    fill_alpha     = 0.36
  )
)

# Select palettes to export (default: all curated journal palettes)
# To render only a subset, e.g.: PALETTES_TO_RUN <- c("MCP_Blue_Rose", "NPG_Cyan_Coral")
PALETTES_TO_RUN           <- names(COLOR_PALETTES)
GENERATE_PALETTE_OVERVIEW <- TRUE   # export one overview sheet comparing all selected palettes
CIRCLE_BORDER_WIDTH       <- 0.75   # mm

# Typography and export parameters
COUNT_TEXT_SIZE       <- 5.3    # mm (~15 pt) bold region count labels
SET_LABEL_TEXT_SIZE   <- 4.1    # mm (~11.6 pt) set headers
SINGLE_WIDTH_IN       <- 5.6
SINGLE_HEIGHT_IN      <- 5.2
COMBINED_WIDTH_IN     <- 10.8
COMBINED_HEIGHT_IN    <- 5.2
COMBINED_PANEL_LABELS <- NULL   # set to c("A", "B") to add panel letters on combined figure
OUT_DPI               <- 600L
OVERVIEW_DPI          <- 300L   # crisp preview resolution for multi-row palette comparison sheet

# ==============================================================================
# Section 2: Helper Functions (I/O, Statistics, Geometry, and Plotting)
# ==============================================================================

#' Read and validate a Hallmark meta-GSEA CSV table
read_meta_gsea_table <- function(csv_path, level_label) {
  if (!file.exists(csv_path)) {
    stop(sprintf("Required %s input file not found: %s", level_label, csv_path), call. = FALSE)
  }

  dt <- data.table::fread(csv_path, na.strings = c("NA", "NaN", ""))
  req_cols <- c("pathway", Z_COL, PADJ_COL)
  missing_cols <- setdiff(req_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(
      sprintf(
        "Missing required column(s) in %s (%s): %s",
        level_label, basename(csv_path), paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  out <- data.table::data.table(
    pathway   = trimws(as.character(dt[["pathway"]])),
    Z_score   = as.numeric(dt[[Z_COL]]),
    padj_meta = as.numeric(dt[[PADJ_COL]])
  )
  out <- out[nzchar(pathway)]

  if (anyDuplicated(out$pathway) > 0L) {
    warning(
      sprintf("Duplicate pathway entries detected in %s; keeping first occurrence.", basename(csv_path)),
      call. = FALSE
    )
    out <- out[!duplicated(pathway)]
  }

  out
}

#' Format a p-value cleanly in ASCII for figure captions
format_p_value <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.001) return(sprintf("%.2e", p))
  sprintf("%.3f", p)
}

#' Extract significant pathway sets and overlap statistics for one direction
compute_direction_overlap <- function(protein_dt,
                                      mrna_dt,
                                      direction = c("Up-regulated", "Down-regulated"),
                                      fdr_cutoff = FDR_CUTOFF) {
  direction <- match.arg(direction)

  if (identical(direction, "Up-regulated")) {
    prot_sig <- protein_dt[is.finite(Z_score) & is.finite(padj_meta) &
                             Z_score > 0 & padj_meta < fdr_cutoff, pathway]
    mrna_sig <- mrna_dt[is.finite(Z_score) & is.finite(padj_meta) &
                          Z_score > 0 & padj_meta < fdr_cutoff, pathway]
    rule_label <- sprintf("%s > 0 & %s < %s", Z_COL, PADJ_COL, format(fdr_cutoff, trim = TRUE))
    subtitle_label <- sprintf("CSN score (meta-Z > 0, meta BH FDR < %s)", format(fdr_cutoff, trim = TRUE))
  } else {
    prot_sig <- protein_dt[is.finite(Z_score) & is.finite(padj_meta) &
                             Z_score < 0 & padj_meta < fdr_cutoff, pathway]
    mrna_sig <- mrna_dt[is.finite(Z_score) & is.finite(padj_meta) &
                          Z_score < 0 & padj_meta < fdr_cutoff, pathway]
    rule_label <- sprintf("%s < 0 & %s < %s", Z_COL, PADJ_COL, format(fdr_cutoff, trim = TRUE))
    subtitle_label <- sprintf("CSN score (meta-Z < 0, meta BH FDR < %s)", format(fdr_cutoff, trim = TRUE))
  }

  prot_sig <- unique(prot_sig)
  mrna_sig <- unique(mrna_sig)

  background <- intersect(protein_dt$pathway, mrna_dt$pathway)
  n_bg       <- length(background)

  shared_pw    <- intersect(prot_sig, mrna_sig)
  prot_only_pw <- setdiff(prot_sig, mrna_sig)
  mrna_only_pw <- setdiff(mrna_sig, prot_sig)
  union_pw     <- union(prot_sig, mrna_sig)

  n_prot       <- length(prot_sig)
  n_mrna       <- length(mrna_sig)
  n_shared     <- length(shared_pw)
  n_prot_only  <- length(prot_only_pw)
  n_mrna_only  <- length(mrna_only_pw)
  n_union      <- length(union_pw)

  # Contingency table within the shared background for Fisher's exact test
  prot_bg    <- intersect(prot_sig, background)
  mrna_bg    <- intersect(mrna_sig, background)
  a_both     <- length(intersect(prot_bg, mrna_bg))
  b_prot_bg  <- length(setdiff(prot_bg, mrna_bg))
  c_mrna_bg  <- length(setdiff(mrna_bg, prot_bg))
  d_neither  <- max(0L, n_bg - a_both - b_prot_bg - c_mrna_bg)

  cont_mat <- matrix(c(a_both, c_mrna_bg, b_prot_bg, d_neither), nrow = 2L)
  fisher_two <- tryCatch(stats::fisher.test(cont_mat, alternative = "two.sided"), error = function(e) NULL)
  fisher_one <- tryCatch(stats::fisher.test(cont_mat, alternative = "greater"),   error = function(e) NULL)

  jaccard      <- if (n_union > 0L) n_shared / n_union else NA_real_
  overlap_coef <- if (min(n_prot, n_mrna) > 0L) n_shared / min(n_prot, n_mrna) else NA_real_

  # Build detailed pathway-level CSV table for the union
  prot_sub <- protein_dt[, .(
    pathway,
    Z_CSN_SCORE_protein         = Z_score,
    padj_meta_CSN_SCORE_protein = padj_meta
  )]
  mrna_sub <- mrna_dt[, .(
    pathway,
    Z_CSN_SCORE_mRNA         = Z_score,
    padj_meta_CSN_SCORE_mRNA = padj_meta
  )]

  detail_dt <- data.table::data.table(
    direction        = rep(direction, length(union_pw)),
    pathway          = union_pw,
    venn_region      = ifelse(
      union_pw %in% shared_pw, "Shared",
      ifelse(union_pw %in% prot_only_pw, "Protein_only", "mRNA_only")
    ),
    in_protein_level = union_pw %in% prot_sig,
    in_mRNA_level    = union_pw %in% mrna_sig
  )
  detail_dt <- merge(detail_dt, prot_sub, by = "pathway", all.x = TRUE, sort = FALSE)
  detail_dt <- merge(detail_dt, mrna_sub, by = "pathway", all.x = TRUE, sort = FALSE)

  data.table::setcolorder(detail_dt, c(
    "direction", "venn_region", "pathway",
    "in_protein_level", "in_mRNA_level",
    "Z_CSN_SCORE_protein", "padj_meta_CSN_SCORE_protein",
    "Z_CSN_SCORE_mRNA", "padj_meta_CSN_SCORE_mRNA"
  ))

  if (nrow(detail_dt) > 0L) {
    region_rank <- match(detail_dt$venn_region, c("Shared", "Protein_only", "mRNA_only"))
    if (identical(direction, "Up-regulated")) {
      ord <- order(region_rank, -detail_dt$Z_CSN_SCORE_protein, -detail_dt$Z_CSN_SCORE_mRNA, detail_dt$pathway)
    } else {
      ord <- order(region_rank, detail_dt$Z_CSN_SCORE_protein, detail_dt$Z_CSN_SCORE_mRNA, detail_dt$pathway)
    }
    detail_dt <- detail_dt[ord]
  }

  # Summary row
  summary_dt <- data.table::data.table(
    direction                      = direction,
    selection_rule                 = rule_label,
    n_background_pathways          = n_bg,
    n_protein_total                = n_prot,
    n_mRNA_total                   = n_mrna,
    n_protein_only                 = n_prot_only,
    n_shared                       = n_shared,
    n_mRNA_only                    = n_mrna_only,
    n_union                        = n_union,
    pct_shared_of_union            = if (n_union > 0L) 100 * n_shared / n_union else NA_real_,
    pct_shared_of_protein          = if (n_prot > 0L) 100 * n_shared / n_prot else NA_real_,
    pct_shared_of_mRNA             = if (n_mrna > 0L) 100 * n_shared / n_mrna else NA_real_,
    jaccard_index                  = jaccard,
    overlap_coefficient            = overlap_coef,
    fisher_odds_ratio              = if (!is.null(fisher_two)) unname(as.numeric(fisher_two$estimate)) else NA_real_,
    fisher_p_two_sided             = if (!is.null(fisher_two)) as.numeric(fisher_two$p.value) else NA_real_,
    fisher_p_enrichment_one_sided  = if (!is.null(fisher_one)) as.numeric(fisher_one$p.value) else NA_real_,
    protein_only_pathways          = paste(detail_dt[venn_region == "Protein_only", pathway], collapse = "; "),
    shared_pathways                = paste(detail_dt[venn_region == "Shared", pathway], collapse = "; "),
    mRNA_only_pathways             = paste(detail_dt[venn_region == "mRNA_only", pathway], collapse = "; ")
  )

  list(
    direction      = direction,
    subtitle_label = subtitle_label,
    n_bg           = n_bg,
    n_prot         = n_prot,
    n_mrna         = n_mrna,
    n_prot_only    = n_prot_only,
    n_shared       = n_shared,
    n_mrna_only    = n_mrna_only,
    n_union        = n_union,
    jaccard        = jaccard,
    overlap_coef   = overlap_coef,
    fisher_p       = summary_dt$fisher_p_two_sided,
    detail_dt      = detail_dt,
    summary_dt     = summary_dt
  )
}

#' Guard circle radius against non-positive or non-finite values
safe_radius <- function(r) {
  if (is.finite(r) && r > 0) r else 0
}

#' Exact intersection area of two circles with radii r1, r2 and center distance d
circle_intersection_area <- function(d, r1, r2) {
  if (r1 <= 0 || r2 <= 0) return(0)
  if (d >= r1 + r2) return(0)
  if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)

  cos_a <- max(-1, min(1, (d^2 + r1^2 - r2^2) / (2 * d * r1)))
  cos_b <- max(-1, min(1, (d^2 + r2^2 - r1^2) / (2 * d * r2)))

  radicand <- (-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)
  radicand <- max(0, radicand)

  r1^2 * acos(cos_a) + r2^2 * acos(cos_b) - 0.5 * sqrt(radicand)
}

#' Solve exact circle centers and radii for a 2-set Venn diagram (Left = Protein, Right = mRNA)
compute_venn_geometry <- function(n_left,
                                  n_right,
                                  n_shared,
                                  n_max_global,
                                  proportional = PROPORTIONAL_AREA,
                                  max_radius = MAX_CIRCLE_RADIUS,
                                  equal_radius = EQUAL_CIRCLE_RADIUS) {
  n_left_only  <- n_left - n_shared
  n_right_only <- n_right - n_shared

  if (isTRUE(proportional) && n_max_global > 0L) {
    unit_area <- (pi * max_radius^2) / n_max_global
    r_left    <- if (n_left  > 0L) sqrt((n_left  * unit_area) / pi) else 0
    r_right   <- if (n_right > 0L) sqrt((n_right * unit_area) / pi) else 0

    if (n_left == 0L || n_right == 0L) {
      d <- r_left + r_right + 0.35
    } else if (n_shared == 0L) {
      d <- r_left + r_right + 0.35
    } else if (n_shared >= min(n_left, n_right)) {
      if (n_left == n_right) {
        d <- 0
      } else {
        # Nest the smaller circle slightly off-center to preserve clean label space
        d <- abs(r_left - r_right) * 0.45
      }
    } else {
      target_area <- n_shared * unit_area
      d_low       <- abs(r_left - r_right)
      d_high      <- r_left + r_right
      d <- stats::uniroot(
        f        = function(x) circle_intersection_area(x, r_left, r_right) - target_area,
        interval = c(d_low, d_high),
        tol      = 1e-12
      )$root
    }
  } else {
    r_left  <- equal_radius
    r_right <- equal_radius
    d <- if (n_shared == 0L) {
      r_left + r_right + 0.35
    } else if (n_left_only == 0L && n_right_only == 0L) {
      0
    } else {
      equal_radius * 1.15
    }
  }

  # Place Left circle at x = 0, Right circle at x = d, then center bounding box at x = 0
  x_L_raw <- 0
  x_R_raw <- d

  left_edges  <- c(if (r_left > 0) x_L_raw - r_left else NULL, if (r_right > 0) x_R_raw - r_right else NULL)
  right_edges <- c(if (r_left > 0) x_L_raw + r_left else NULL, if (r_right > 0) x_R_raw + r_right else NULL)

  x_min_raw <- if (length(left_edges)  > 0L) min(left_edges)  else -1
  x_max_raw <- if (length(right_edges) > 0L) max(right_edges) else  1
  x_shift   <- 0.5 * (x_min_raw + x_max_raw)

  x_L <- x_L_raw - x_shift
  x_R <- x_R_raw - x_shift

  # Compute exact optical horizontal centers along y = 0 for each region
  r_L_ok <- safe_radius(r_left)
  r_R_ok <- safe_radius(r_right)

  a_lo <- x_L - r_L_ok
  b_lo <- min(x_L + r_L_ok, x_R - r_R_ok)
  x_left_only <- 0.5 * (a_lo + b_lo)
  w_left_only <- max(0, b_lo - a_lo)

  a_sh <- max(x_L - r_L_ok, x_R - r_R_ok)
  b_sh <- min(x_L + r_L_ok, x_R + r_R_ok)
  x_shared <- 0.5 * (a_sh + b_sh)
  w_shared <- max(0, b_sh - a_sh)

  a_ro <- max(x_R - r_R_ok, x_L + r_L_ok)
  b_ro <- x_R + r_R_ok
  x_right_only <- 0.5 * (a_ro + b_ro)
  w_right_only <- max(0, b_ro - a_ro)

  list(
    x_L          = x_L,
    x_R          = x_R,
    r_L          = r_left,
    r_R          = r_right,
    d            = d,
    x_min        = x_min_raw - x_shift,
    x_max        = x_max_raw - x_shift,
    y_max        = max(r_left, r_right),
    x_left_only  = x_left_only,
    w_left_only  = w_left_only,
    x_shared     = x_shared,
    w_shared     = w_shared,
    x_right_only = x_right_only,
    w_right_only = w_right_only
  )
}

#' Generate smooth closed circle polygon coordinates
make_circle_df <- function(cx, cy, r, n_points = CIRCLE_VERTICES) {
  theta <- seq(0, 2 * pi, length.out = n_points + 1L)
  data.frame(
    x = cx + r * cos(theta),
    y = cy + r * sin(theta)
  )
}

#' Render a publication-grade 2-set Venn diagram (with or without numbers)
build_venn_plot <- function(overlap_res,
                            geom_info,
                            palette,
                            show_numbers = TRUE,
                            xlim_shared = c(-2.00, 2.00),
                            ylim_shared = c(-1.68, 2.18),
                            y_set_lbl = NULL,
                            x_lbl_sep = NULL) {
  title_txt    <- sprintf("%s Hallmark Pathways", overlap_res$direction)
  subtitle_txt <- overlap_res$subtitle_label

  caption_txt <- if (isTRUE(show_numbers)) {
    sprintf(
      "Union: %d/%d pathways | Jaccard = %.3f | Fisher's exact P = %s",
      overlap_res$n_union,
      overlap_res$n_bg,
      overlap_res$jaccard,
      format_p_value(overlap_res$fisher_p)
    )
  } else {
    NULL
  }

  # Set headers above the circles (aligned identically across Up and Down panels)
  lbl_left <- if (isTRUE(show_numbers)) {
    sprintf("Protein level\n(n = %d)", overlap_res$n_prot)
  } else {
    "Protein level"
  }
  lbl_right <- if (isTRUE(show_numbers)) {
    sprintf("mRNA level\n(n = %d)", overlap_res$n_mrna)
  } else {
    "mRNA level"
  }

  if (is.null(y_set_lbl)) {
    y_set_lbl <- max(1.68, geom_info$y_max + 0.18)
  }
  if (is.null(x_lbl_sep)) {
    x_lbl_sep <- max(1.05, min(1.22, 0.66 * max(abs(geom_info$x_min), abs(geom_info$x_max))))
  }

  p <- ggplot2::ggplot()

  # Layer 1-2: Translucent circle fills (no borders yet so overlap keeps sharp outlines)
  if (geom_info$r_L > 0) {
    poly_L <- make_circle_df(geom_info$x_L, 0, geom_info$r_L)
    p <- p + ggplot2::geom_polygon(
      data    = poly_L,
      mapping = ggplot2::aes(x = x, y = y),
      fill    = palette$protein_fill,
      color   = NA,
      alpha   = palette$fill_alpha
    )
  }
  if (geom_info$r_R > 0) {
    poly_R <- make_circle_df(geom_info$x_R, 0, geom_info$r_R)
    p <- p + ggplot2::geom_polygon(
      data    = poly_R,
      mapping = ggplot2::aes(x = x, y = y),
      fill    = palette$mrna_fill,
      color   = NA,
      alpha   = palette$fill_alpha
    )
  }

  # Layer 3-4: Crisp vector circle borders drawn on top of fills
  if (geom_info$r_L > 0) {
    p <- p + ggplot2::geom_polygon(
      data      = poly_L,
      mapping   = ggplot2::aes(x = x, y = y),
      fill      = NA,
      color     = palette$protein_border,
      linewidth = CIRCLE_BORDER_WIDTH
    )
  }
  if (geom_info$r_R > 0) {
    p <- p + ggplot2::geom_polygon(
      data      = poly_R,
      mapping   = ggplot2::aes(x = x, y = y),
      fill      = NA,
      color     = palette$mrna_border,
      linewidth = CIRCLE_BORDER_WIDTH
    )
  }

  # Layer 5: Color-matched set headers above Left and Right circles
  p <- p +
    ggplot2::annotate(
      "text",
      x          = -x_lbl_sep,
      y          = y_set_lbl,
      label      = lbl_left,
      color      = palette$protein_border,
      size       = SET_LABEL_TEXT_SIZE,
      fontface   = "bold",
      hjust      = 0.5,
      vjust      = 0,
      lineheight = 1.12
    ) +
    ggplot2::annotate(
      "text",
      x          = x_lbl_sep,
      y          = y_set_lbl,
      label      = lbl_right,
      color      = palette$mrna_border,
      size       = SET_LABEL_TEXT_SIZE,
      fontface   = "bold",
      hjust      = 0.5,
      vjust      = 0,
      lineheight = 1.12
    )

  # Layer 6: Region count labels inside the Venn diagram (only when show_numbers = TRUE)
  if (isTRUE(show_numbers)) {
    count_rows <- list()

    if (overlap_res$n_prot_only > 0L) {
      count_rows[[length(count_rows) + 1L]] <- data.frame(
        x      = geom_info$x_left_only,
        y      = 0,
        label  = as.character(overlap_res$n_prot_only),
        region = "Protein_only",
        width  = geom_info$w_left_only,
        stringsAsFactors = FALSE
      )
    }
    if (overlap_res$n_shared > 0L) {
      count_rows[[length(count_rows) + 1L]] <- data.frame(
        x      = geom_info$x_shared,
        y      = 0,
        label  = as.character(overlap_res$n_shared),
        region = "Shared",
        width  = geom_info$w_shared,
        stringsAsFactors = FALSE
      )
    }
    if (overlap_res$n_mrna_only > 0L) {
      count_rows[[length(count_rows) + 1L]] <- data.frame(
        x      = geom_info$x_right_only,
        y      = 0,
        label  = as.character(overlap_res$n_mrna_only),
        region = "mRNA_only",
        width  = geom_info$w_right_only,
        stringsAsFactors = FALSE
      )
    }

    if (length(count_rows) > 0L) {
      count_df <- do.call(rbind, count_rows)
      # Gracefully reduce font size only if a multi-digit count occupies a very narrow sliver
      est_char_w <- 0.12 * nchar(count_df$label)
      count_df$text_size <- ifelse(
        count_df$width > 0 & est_char_w > 0.72 * count_df$width,
        pmax(3.6, COUNT_TEXT_SIZE * (0.72 * count_df$width / est_char_w)),
        COUNT_TEXT_SIZE
      )

      for (k in seq_len(nrow(count_df))) {
        p <- p + ggplot2::annotate(
          "text",
          x        = count_df$x[k],
          y        = count_df$y[k],
          label    = count_df$label[k],
          size     = count_df$text_size[k],
          fontface = "bold",
          color    = "#111111",
          hjust    = 0.5,
          vjust    = 0.5
        )
      }
    }
  }

  p +
    ggplot2::coord_fixed(
      ratio  = 1,
      xlim   = xlim_shared,
      ylim   = ylim_shared,
      expand = FALSE,
      clip   = "off"
    ) +
    ggplot2::labs(
      title    = title_txt,
      subtitle = subtitle_txt,
      caption  = caption_txt
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(
        size   = 13.5,
        face   = "bold",
        color  = "black",
        hjust  = 0.5,
        margin = ggplot2::margin(b = 4)
      ),
      plot.subtitle    = ggplot2::element_text(
        size   = 9.8,
        color  = "#333333",
        hjust  = 0.5,
        margin = ggplot2::margin(b = 8)
      ),
      plot.caption     = ggplot2::element_text(
        size   = 8.5,
        color  = "#333333",
        hjust  = 0.5,
        margin = ggplot2::margin(t = 8)
      ),
      plot.margin      = ggplot2::margin(t = 14, r = 16, b = 12, l = 16),
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

#' Open a portable 600 DPI TIFF graphics device across macOS, Linux, and Windows
open_tiff_device <- function(filename, width, height, dpi = OUT_DPI) {
  if (HAS_RAGG) {
    ragg::agg_tiff(
      filename    = filename,
      width       = width,
      height      = height,
      units       = "in",
      res         = dpi,
      compression = "lzw",
      background  = "white"
    )
  } else if (identical(Sys.info()[["sysname"]], "Darwin")) {
    grDevices::tiff(
      filename = filename,
      width    = width,
      height   = height,
      units    = "in",
      res      = dpi,
      bg       = "white"
    )
  } else {
    grDevices::tiff(
      filename    = filename,
      width       = width,
      height      = height,
      units       = "in",
      res         = dpi,
      compression = "lzw",
      bg          = "white"
    )
  }
}

#' Export a ggplot/cowplot object as vector PDF and 600 DPI LZW TIFF
save_pdf_and_tiff <- function(plot_obj, out_base, width, height, dpi = OUT_DPI) {
  pdf_file  <- paste0(out_base, ".pdf")
  tiff_file <- paste0(out_base, ".tiff")

  ggplot2::ggsave(
    filename  = pdf_file,
    plot      = plot_obj,
    width     = width,
    height    = height,
    units     = "in",
    bg        = "white",
    limitsize = FALSE
  )

  open_tiff_device(filename = tiff_file, width = width, height = height, dpi = dpi)
  tryCatch(print(plot_obj), finally = grDevices::dev.off())

  message(sprintf("  Saved figure: %s (.pdf, .tiff)", basename(out_base)))
  invisible(list(pdf = pdf_file, tiff = tiff_file))
}

# ==============================================================================
# Section 3: Load Inputs and Compute Up- and Down-regulated Pathway Overlaps
# ==============================================================================

message("Loading Hallmark meta-GSEA input tables from: ", INPUT_DIR)
protein_dt <- read_meta_gsea_table(PROTEIN_CSV, "protein-level")
mrna_dt    <- read_meta_gsea_table(MRNA_CSV,    "mRNA-level")

message(sprintf(
  "Loaded %d protein-level and %d mRNA-level Hallmark pathways (%d shared background).",
  nrow(protein_dt), nrow(mrna_dt), length(intersect(protein_dt$pathway, mrna_dt$pathway))
))

up_res   <- compute_direction_overlap(protein_dt, mrna_dt, direction = "Up-regulated",   fdr_cutoff = FDR_CUTOFF)
down_res <- compute_direction_overlap(protein_dt, mrna_dt, direction = "Down-regulated", fdr_cutoff = FDR_CUTOFF)

message(sprintf(
  "Up-regulated   (Z > 0, FDR < %.2f): Protein = %d, mRNA = %d | Protein-only = %d, Shared = %d, mRNA-only = %d (Fisher P = %s)",
  FDR_CUTOFF, up_res$n_prot, up_res$n_mrna,
  up_res$n_prot_only, up_res$n_shared, up_res$n_mrna_only, format_p_value(up_res$fisher_p)
))
message(sprintf(
  "Down-regulated (Z < 0, FDR < %.2f): Protein = %d, mRNA = %d | Protein-only = %d, Shared = %d, mRNA-only = %d (Fisher P = %s)",
  FDR_CUTOFF, down_res$n_prot, down_res$n_mrna,
  down_res$n_prot_only, down_res$n_shared, down_res$n_mrna_only, format_p_value(down_res$fisher_p)
))

# ==============================================================================
# Section 4: Export CSV Tables
# ==============================================================================

up_csv_file      <- file.path(OUTPUT_DIR, "Hallmark_Up_regulated_Pathways_Venn.csv")
down_csv_file    <- file.path(OUTPUT_DIR, "Hallmark_Down_regulated_Pathways_Venn.csv")
summary_csv_file <- file.path(OUTPUT_DIR, "Hallmark_mRNA_vs_protein_Venn_summary.csv")

data.table::fwrite(up_res$detail_dt,   up_csv_file)
data.table::fwrite(down_res$detail_dt, down_csv_file)
data.table::fwrite(
  data.table::rbindlist(list(up_res$summary_dt, down_res$summary_dt), use.names = TRUE),
  summary_csv_file
)

message("  Saved CSV tables:")
message("    - ", basename(up_csv_file))
message("    - ", basename(down_csv_file))
message("    - ", basename(summary_csv_file))

# ==============================================================================
# Section 5: Compute Shared-Scale Geometry and Export Venn Diagrams
# ==============================================================================

n_max_global <- max(c(up_res$n_prot, up_res$n_mrna, down_res$n_prot, down_res$n_mrna, 1L))

up_geom <- compute_venn_geometry(
  n_left       = up_res$n_prot,
  n_right      = up_res$n_mrna,
  n_shared     = up_res$n_shared,
  n_max_global = n_max_global
)
down_geom <- compute_venn_geometry(
  n_left       = down_res$n_prot,
  n_right      = down_res$n_mrna,
  n_shared     = down_res$n_shared,
  n_max_global = n_max_global
)

# Shared coordinate frame and header anchors across both panels (1:1 identical area scale)
max_abs_x        <- max(abs(c(up_geom$x_min, up_geom$x_max, down_geom$x_min, down_geom$x_max, 1.2)))
max_abs_y        <- max(c(up_geom$y_max, down_geom$y_max, 1.0))
xlim_shared      <- c(-(max_abs_x + 0.36), max_abs_x + 0.36)
ylim_shared      <- c(-(max_abs_y + 0.18), max_abs_y + 0.72)
y_set_lbl_shared <- max_abs_y + 0.18
x_lbl_sep_shared <- if (isTRUE(PROPORTIONAL_AREA)) {
  max(1.05, min(1.22, 0.66 * max_abs_x))
} else {
  max(0.95, min(1.12, 0.56 * max_abs_x))
}

# Validate requested palettes
unknown_palettes <- setdiff(PALETTES_TO_RUN, names(COLOR_PALETTES))
if (length(unknown_palettes) > 0L) {
  stop(
    "Unknown palette name(s) in PALETTES_TO_RUN: ",
    paste(unknown_palettes, collapse = ", "),
    "\nAvailable palettes: ", paste(names(COLOR_PALETTES), collapse = ", "),
    call. = FALSE
  )
}
if (length(PALETTES_TO_RUN) == 0L) {
  stop("PALETTES_TO_RUN must contain at least one palette name.", call. = FALSE)
}

PALETTE_ROOT <- file.path(OUTPUT_DIR, "palettes")
dir.create(PALETTE_ROOT, showWarnings = FALSE, recursive = TRUE)

overview_rows <- list()

for (pal_name in PALETTES_TO_RUN) {
  pal_cfg <- COLOR_PALETTES[[pal_name]]
  pal_dir <- file.path(PALETTE_ROOT, pal_name)
  dir.create(pal_dir, showWarnings = FALSE, recursive = TRUE)

  message(sprintf("\nRendering palette: %s (%s)", pal_name, pal_cfg$label))

  # Render both variants (with numbers inside Venn diagram vs. without numbers)
  p_up_num <- build_venn_plot(
    up_res, up_geom, palette = pal_cfg, show_numbers = TRUE,
    xlim_shared = xlim_shared, ylim_shared = ylim_shared,
    y_set_lbl = y_set_lbl_shared, x_lbl_sep = x_lbl_sep_shared
  )
  p_up_nonum <- build_venn_plot(
    up_res, up_geom, palette = pal_cfg, show_numbers = FALSE,
    xlim_shared = xlim_shared, ylim_shared = ylim_shared,
    y_set_lbl = y_set_lbl_shared, x_lbl_sep = x_lbl_sep_shared
  )
  p_down_num <- build_venn_plot(
    down_res, down_geom, palette = pal_cfg, show_numbers = TRUE,
    xlim_shared = xlim_shared, ylim_shared = ylim_shared,
    y_set_lbl = y_set_lbl_shared, x_lbl_sep = x_lbl_sep_shared
  )
  p_down_nonum <- build_venn_plot(
    down_res, down_geom, palette = pal_cfg, show_numbers = FALSE,
    xlim_shared = xlim_shared, ylim_shared = ylim_shared,
    y_set_lbl = y_set_lbl_shared, x_lbl_sep = x_lbl_sep_shared
  )

  # Export individual Venn diagrams (PDF + 600 DPI TIFF)
  save_pdf_and_tiff(
    p_up_num,
    file.path(pal_dir, sprintf("Hallmark_Up_regulated_Pathways_Venn_with_numbers_%s", pal_name)),
    width  = SINGLE_WIDTH_IN,
    height = SINGLE_HEIGHT_IN
  )
  save_pdf_and_tiff(
    p_up_nonum,
    file.path(pal_dir, sprintf("Hallmark_Up_regulated_Pathways_Venn_no_numbers_%s", pal_name)),
    width  = SINGLE_WIDTH_IN,
    height = SINGLE_HEIGHT_IN
  )
  save_pdf_and_tiff(
    p_down_num,
    file.path(pal_dir, sprintf("Hallmark_Down_regulated_Pathways_Venn_with_numbers_%s", pal_name)),
    width  = SINGLE_WIDTH_IN,
    height = SINGLE_HEIGHT_IN
  )
  save_pdf_and_tiff(
    p_down_nonum,
    file.path(pal_dir, sprintf("Hallmark_Down_regulated_Pathways_Venn_no_numbers_%s", pal_name)),
    width  = SINGLE_WIDTH_IN,
    height = SINGLE_HEIGHT_IN
  )

  # Export side-by-side combined Up & Down Venn diagrams (PDF + 600 DPI TIFF)
  p_comb_num <- cowplot::plot_grid(
    p_up_num, p_down_num,
    ncol           = 2L,
    align          = "h",
    axis           = "tb",
    labels         = COMBINED_PANEL_LABELS,
    label_size     = 14,
    label_fontface = "bold",
    label_colour   = "black"
  ) + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA))

  p_comb_nonum <- cowplot::plot_grid(
    p_up_nonum, p_down_nonum,
    ncol           = 2L,
    align          = "h",
    axis           = "tb",
    labels         = COMBINED_PANEL_LABELS,
    label_size     = 14,
    label_fontface = "bold",
    label_colour   = "black"
  ) + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA))

  save_pdf_and_tiff(
    p_comb_num,
    file.path(pal_dir, sprintf("Hallmark_Up_and_Down_regulated_Pathways_Venn_combined_with_numbers_%s", pal_name)),
    width  = COMBINED_WIDTH_IN,
    height = COMBINED_HEIGHT_IN
  )
  save_pdf_and_tiff(
    p_comb_nonum,
    file.path(pal_dir, sprintf("Hallmark_Up_and_Down_regulated_Pathways_Venn_combined_no_numbers_%s", pal_name)),
    width  = COMBINED_WIDTH_IN,
    height = COMBINED_HEIGHT_IN
  )

  if (isTRUE(GENERATE_PALETTE_OVERVIEW)) {
    row_banner <- cowplot::ggdraw() +
      cowplot::draw_label(
        label    = sprintf("%s  |  %s", pal_name, pal_cfg$label),
        fontface = "bold",
        size     = 11.5,
        x        = 0.02,
        y        = 0.50,
        hjust    = 0,
        vjust    = 0.5,
        colour   = "#111111"
      ) +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = "#F3F4F6", color = NA))

    overview_rows[[pal_name]] <- cowplot::plot_grid(
      row_banner, p_comb_num,
      ncol        = 1L,
      rel_heights = c(0.08, 0.92)
    ) + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA))
  }
}

# Export multi-palette visual comparison sheet for quick side-by-side selection
if (isTRUE(GENERATE_PALETTE_OVERVIEW) && length(overview_rows) >= 2L) {
  message("\nGenerating multi-palette comparison overview sheet ...")
  p_overview <- cowplot::plot_grid(
    plotlist = overview_rows,
    ncol     = 1L
  ) + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA))

  save_pdf_and_tiff(
    p_overview,
    file.path(OUTPUT_DIR, "Hallmark_Venn_palette_comparison_sheet"),
    width  = COMBINED_WIDTH_IN,
    height = (COMBINED_HEIGHT_IN + 0.45) * length(overview_rows),
    dpi    = OVERVIEW_DPI
  )
}

# ==============================================================================
# Section 6: Reproducibility Record
# ==============================================================================

writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Input directory:", INPUT_DIR),
    paste("Output directory:", OUTPUT_DIR),
    paste("Palette output root:", PALETTE_ROOT),
    paste("Protein-level CSV:", basename(PROTEIN_CSV)),
    paste("mRNA-level CSV:", basename(MRNA_CSV)),
    sprintf("Criteria: Up (%s > 0 & %s < %s) | Down (%s < 0 & %s < %s)",
            Z_COL, PADJ_COL, format(FDR_CUTOFF, trim = TRUE),
            Z_COL, PADJ_COL, format(FDR_CUTOFF, trim = TRUE)),
    paste("Area-proportional circles:", PROPORTIONAL_AREA),
    paste("Palettes exported:", paste(PALETTES_TO_RUN, collapse = ", ")),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)

message("\nAll mRNA vs. protein Hallmark Venn diagrams and CSV files generated in: ", OUTPUT_DIR)
