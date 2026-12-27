# =============================================================================
# Shared Utility Functions for RNA-seq Analysis Pipeline
# =============================================================================
# This file provides reusable functions used across the pipeline scripts.
# Source this file at the beginning of each script:
#   source("utils/utils.R")
# =============================================================================

library(yaml)

#' Load project configuration
#'
#' Reads config.yml and returns a structured list. Optionally overrides
#' the project name to allow running on different projects.
#'
#' @param project Optional character string to override the project name
#'                specified in config.yml. If NULL (default), uses the
#'                project from config.yml.
#' @return Named list containing all configuration sections (paths, groups,
#'         thresholds, species, plotting).
#' @examples
#'   config <- load_config()
#'   config <- load_config("Nav_repair")
load_config <- function(project = NULL) {
  config <- yaml::yaml.load_file("config/config.yml")

  if (!is.null(project)) {
    config$project <- project
    # Derive paths from project name
    config$paths$base_dir <- paste0("output/", project, "/")
    config$paths$salmon_dir <- paste0("salmon_out/", project)
  }

  return(config)
}


#' Get a categorized output directory for a pipeline stage
#'
#' Pipeline results are stored under output/<project>/<stage>/. The directory
#' is created on demand when create = TRUE.
#'
#' @param config Configuration list returned by load_config().
#' @param stage One of "qc", "deseq2", "volcano", "heatmap", "enrich", "gsea".
#' @param create Logical; create the directory if it does not exist.
#' @return Path to the stage output directory.
get_stage_output_dir <- function(config, stage, create = TRUE) {
  stage_dirs <- c(
    qc = "qc",
    deseq2 = "deseq2",
    volcano = "volcano",
    heatmap = "heatmap",
    enrich = "enrich",
    gsea = "gsea"
  )

  stage <- tolower(stage)
  if (length(stage) != 1L || !stage %in% names(stage_dirs)) {
    stop(
      "Unknown pipeline stage: ", paste(stage, collapse = ", "),
      ". Expected one of: ", paste(names(stage_dirs), collapse = ", "), ".",
      call. = FALSE
    )
  }

  base_dir <- sub("[/\\\\]+$", "", config$paths$base_dir)
  stage_dir <- file.path(base_dir, unname(stage_dirs[[stage]]))

  if (isTRUE(create) && !dir.exists(stage_dir)) {
    dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(stage_dir)) {
      stop("Cannot create output directory: ", stage_dir, call. = FALSE)
    }
  }

  stage_dir
}


#' Classify gene significance based on fold change and p-value
#'
#' Assigns each gene to one of three categories: UP, DOWN, or NOT_SIGNIFICANT
#' based on thresholds.
#'
#' @param data DataFrame with 'log2FoldChange' and 'pvalue' columns.
#' @param log2FC_cutoff Numeric threshold for absolute log2 fold change.
#'                      E.g., log2(1.5) ≈ 0.585 for 1.5-fold change.
#' @param pvalue Numeric threshold for p-value significance.
#' @return Factor with levels "UP", "DOWN", "NOT_SIGNIFICANT".
classify_significance <- function(data, log2FC_cutoff, pvalue) {
  stopifnot(c("log2FoldChange", "pvalue") %in% colnames(data))

  signfc <- ifelse(
    data$pvalue < pvalue & abs(data$log2FoldChange) > log2FC_cutoff,
    ifelse(data$log2FoldChange > 0, "UP", "DOWN"),
    "NOT_SIGNIFICANT"
  )
  as.factor(signfc)
}


#' Strip transcript version suffix from gene IDs
#'
#' Converts Ensembl gene IDs with version numbers (e.g., ENSMUSG00000064842.3)
#' to bare gene IDs (ENSMUSG00000064842).
#'
#' @param gene_ids Character vector of gene IDs.
#' @return Character vector with version suffixes removed.
strip_gene_version <- function(gene_ids) {
  gsub("\\.\\d+$", "", gene_ids)
}


#' Generate heatmap color palette
#'
#' Returns a blue-white-red color ramp, suitable for heatmaps showing
#' up/down expression changes.
#'
#' @param n Integer number of colors in the palette (default 50).
#' @return Character vector of hex color codes.
heatmap_colors <- function(n = 50) {
  colorRampPalette(c("#0000FF", "white", "#FF0000"))(n)
}


#' Build annotation_col data.frame for pheatmap
#'
#' Creates an annotation data.frame from a group vector, with sample names
#' as row names.
#'
#' @param group Character vector of group labels (e.g., c("control","control","treat","treat")).
#' @param sample_names Character vector of sample names (should match column names
#'                      of the expression matrix).
#' @return DataFrame with one column 'group' and sample_names as row names.
build_annotation_col <- function(group, sample_names) {
  stopifnot(length(group) == length(sample_names))
  ac <- data.frame(group = group, row.names = sample_names)
  return(ac)
}


#' Filter differential genes by thresholds
#'
#' Subsets differential expression results by log2FC, pvalue, and optionally
#' direction (up/down).
#'
#' @param diff_res DataFrame with 'log2FoldChange' and 'pvalue' columns.
#' @param log2FC_cutoff Numeric threshold for log2 fold change.
#' @param pvalue Numeric threshold for p-value.
#' @param direction Character: "up" (only upregulated), "down" (only downregulated),
#'                  or "both" (default, all significant genes).
#' @return Filtered DataFrame.
filter_diff_genes <- function(diff_res, log2FC_cutoff, pvalue,
                              direction = c("both", "up", "down")) {
  direction <- match.arg(direction)

  idx <- switch(direction,
    "up"   = diff_res$log2FoldChange > log2FC_cutoff & diff_res$pvalue < pvalue,
    "down" = diff_res$log2FoldChange < -log2FC_cutoff & diff_res$pvalue < pvalue,
    "both" = abs(diff_res$log2FoldChange) > log2FC_cutoff & diff_res$pvalue < pvalue
  )

  diff_res[idx, , drop = FALSE]
}


#' Parse sample groups from metadata based on desc patterns
#'
#' Reads the 'desc' column of metadata and assigns group labels (control/treat)
#' based on pattern matching.
#'
#' @param metadata DataFrame with 'name_list' (sample names) and 'desc' columns.
#' @param control_pattern Pattern (regex) to identify control samples in 'desc'.
#' @param treat_pattern Pattern (regex) to identify treatment samples in 'desc'.
#' @return DataFrame with columns: sample (from name_list), group (control/treat),
#'         with sample as row names.
parse_groups <- function(metadata, control_pattern, treat_pattern) {
  stopifnot(c("name_list", "desc") %in% colnames(metadata))

  group <- ifelse(
    grepl(control_pattern, metadata$desc),
    "control",
    ifelse(grepl(treat_pattern, metadata$desc), "treat", NA)
  )

  result <- data.frame(
    sample = metadata$name_list,
    group = group,
    row.names = metadata$name_list,
    stringsAsFactors = FALSE
  )

  if (any(is.na(result$group))) {
    warning("Some samples could not be assigned to a group. Check desc values.")
  }

  return(result)
}


#' Check that required files exist before loading
#'
#' Stops with an informative error if any file is missing.
#'
#' @param ... Character paths to files that must exist.
#' @return Invisible NULL. Stops if any file is missing.
check_files_exist <- function(...) {
  files <- c(...)
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) {
    stop(paste0(
      "Required file(s) not found:\n  ",
      paste(missing, collapse = "\n  ")
    ))
  }
  invisible(NULL)
}


#' Extract upregulated or downregulated genes from DESeq2 results
#'
#' @param diff_res DataFrame with 'symbol', 'log2FoldChange', and 'pvalue' columns.
#' @param log2FC_cutoff Numeric threshold.
#' @param pvalue Numeric threshold.
#' @param direction Either "up" or "down".
#' @return DataFrame filtered for the specified direction.
get_direction_genes <- function(diff_res, log2FC_cutoff, pvalue, direction) {
  direction <- match.arg(direction, c("up", "down"))

  filter_diff_genes(diff_res, log2FC_cutoff, pvalue, direction) %>%
    dplyr::filter(symbol != "", !is.na(symbol))
}


# =============================================================================
# Shared figure output helpers
# =============================================================================

#' Derive matching PNG and PDF paths from one output filename
#'
#' @param filename Output filename ending in .png or .pdf (optionally with a
#'   directory component).
#' @return Named character vector with entries "png" and "pdf".
plot_output_paths <- function(filename) {
  if (!grepl("\\.(png|pdf)$", filename, ignore.case = TRUE)) {
    stop("Figure filename must end in .png or .pdf.", call. = FALSE)
  }
  stem <- sub("\\.(png|pdf)$", "", filename, ignore.case = TRUE)
  c(
    png = paste0(stem, ".png"),
    pdf = paste0(stem, ".pdf")
  )
}


#' Save a ggplot or grid grob as both high-resolution PNG and vector PDF
#'
#' @param plot A ggplot, patchwork, gtable, or other object accepted by
#'   ggplot2::ggsave().
#' @param filename Output filename; matching PNG and PDF files are written.
#' @param width,height Figure dimensions in inches.
#' @param dpi Resolution used for PNG output.
#' @return Invisibly returns the named PNG/PDF paths.
save_ggplot_pair <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  paths <- plot_output_paths(filename)
  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  ggplot2::ggsave(
    filename = paths[["png"]],
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  ggplot2::ggsave(
    filename = paths[["pdf"]],
    plot = plot,
    width = width,
    height = height,
    bg = "white",
    device = pdf_device
  )

  invisible(paths)
}


#' Save a base-graphics drawing function as both PNG and vector PDF
#'
#' @param draw_fun A zero-argument function that draws on the active device.
#' @param filename Output filename; matching PNG and PDF files are written.
#' @param width,height Figure dimensions in inches.
#' @param dpi Resolution used for PNG output.
#' @return Invisibly returns the named PNG/PDF paths.
save_base_plot_pair <- function(draw_fun, filename, width = 8, height = 6,
                                dpi = 300) {
  paths <- plot_output_paths(filename)

  grDevices::png(
    filename = paths[["png"]],
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = "white"
  )
  tryCatch(
    draw_fun(),
    finally = grDevices::dev.off()
  )

  if (capabilities("cairo")) {
    grDevices::cairo_pdf(
      filename = paths[["pdf"]],
      width = width,
      height = height,
      family = "sans",
      bg = "white"
    )
  } else {
    grDevices::pdf(
      file = paths[["pdf"]],
      width = width,
      height = height,
      family = "Helvetica",
      bg = "white",
      useDingbats = FALSE
    )
  }
  tryCatch(
    draw_fun(),
    finally = grDevices::dev.off()
  )

  invisible(paths)
}
