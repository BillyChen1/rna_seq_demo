### =============================================================================
### VST Heatmap Visualization
### =============================================================================
### Pipeline step 03: Load VST expression and DESeq2 results, then draw two
###                     heatmaps of differentially expressed genes.
###
### Input:
###   - paths.output/deseq2/exprSet_vst.Rdata          (VST matrix and metadata)
###   - paths.output/deseq2/DEseq2_final_diffRes.Rdata (from step 01)
###
### Output (each saved as PNG and vector PDF under paths.output/heatmap/):
###   - heatmap_all_genes: every gene passing the configured DEG thresholds
###   - heatmap_topn:      top N up- and top N down-regulated genes
### =============================================================================

rm(list = ls())

bulk_module_dir <- local({
  sources <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  script <- if (length(sources)) tail(sources, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
})
source(file.path(bulk_module_dir, "module.R"), encoding = "UTF-8")
bulk_context <- init_module(bulk_module_dir, commandArgs(trailingOnly = TRUE))
config <- bulk_context$config

library(pheatmap)

# Unpack config
deseq2_dir    <- get_stage_output_dir(config, "deseq2", create = FALSE)
heatmap_dir   <- get_stage_output_dir(config, "heatmap")
log2FC_cutoff <- log(config$thresholds$log2FC, 2)  # log2(1.5) ≈ 0.585
significance_setting <- get_significance_setting(config)
significance_metric  <- significance_setting$metric
significance_cutoff  <- significance_setting$cutoff
plot_colors   <- config$plotting$heatmap_n_colors
z_limit       <- config$plotting$heatmap_z_limit
top_n         <- config$plotting$top_genes_heatmap
show_top_symbols <- config$plotting$top_genes_show_symbols

# Save a pheatmap object as matching high-resolution PNG and vector PDF files.
save_heatmap_pair <- function(plot, filename, width = 8, height = 8, dpi = 300) {
  save_ggplot_pair(
    plot = plot$gtable,
    filename = file.path(heatmap_dir, filename),
    width = width,
    height = height,
    dpi = dpi
  )
}

# =============================================================================
# 1. Load VST expression, sample metadata and differential results
# =============================================================================

check_files_exist(
  file.path(deseq2_dir, "exprSet_vst.Rdata"),
  file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata")
)
load(file.path(deseq2_dir, "exprSet_vst.Rdata"))
load(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))

if (!exists("metadata", inherits = FALSE)) {
  stop("exprSet_vst.Rdata does not contain sample metadata; rerun step 01.",
       call. = FALSE)
}

# Clean gene IDs in the expression matrix and keep the samples in configured
# group order (control followed by treatment) rather than arbitrary sheet order.
experSet_heatmap <- as.matrix(exprSet_vst)
storage.mode(experSet_heatmap) <- "double"
rownames(experSet_heatmap) <- strip_gene_version(rownames(experSet_heatmap))
if (!identical(colnames(experSet_heatmap), rownames(metadata))) {
  stop("VST matrix columns do not match sample metadata row names.", call. = FALSE)
}

group_vec <- metadata$group
if (!is.factor(group_vec)) group_vec <- factor(group_vec)
sample_order <- order(group_vec)
experSet_heatmap <- experSet_heatmap[, sample_order, drop = FALSE]
group_vec <- droplevels(group_vec[sample_order])
group_levels <- levels(group_vec)
group_gap <- sum(group_vec == group_levels[[1L]])

annotation_col <- build_annotation_col(group_vec, colnames(experSet_heatmap))
group_palette <- c("#4C78A8", "#F58518", "#54A24B", "#E45756")
annotation_colors <- list(group = stats::setNames(
  group_palette[seq_along(group_levels)],
  group_levels
))

# Every displayed value is a row z-score clipped to [-z_limit, z_limit]. Use a
# symmetric, saturated blue-white-red scale: white is centred on zero and the
# deeper intermediate and endpoint colours keep moderate changes visible.
centered_color_count <- if (plot_colors %% 2L == 0L) plot_colors + 1L else plot_colors
heatmap_palette <- colorRampPalette(
  c(
    "#053061", "#2166AC", "#4393C3", "#92C5DE", "#FFFFFF",
    "#F4A582", "#D6604D", "#B2182B", "#67001F"
  )
)(centered_color_count)
heatmap_breaks <- seq(-z_limit, z_limit, length.out = centered_color_count + 1L)
legend_breaks <- seq(-z_limit, z_limit, length.out = 5L)
legend_labels <- format(legend_breaks, trim = TRUE, scientific = FALSE)
figure_width <- max(8, 4 + 0.4 * ncol(experSet_heatmap))

# Return genes that can be row-standardized. This is used before taking the
# Top N so a constant or non-finite row cannot leave the candidate heatmap with
# fewer than N genes while another plottable significant gene is available.
plottable_vst_genes <- function(gene_ids) {
  gene_ids <- unique(as.character(gene_ids))
  gene_ids <- gene_ids[gene_ids %in% rownames(experSet_heatmap)]
  if (!length(gene_ids)) return(character())

  mat <- experSet_heatmap[gene_ids, , drop = FALSE]
  row_means <- rowMeans(mat)
  centered <- sweep(mat, 1L, row_means, "-")
  row_sd <- sqrt(rowSums(centered^2) / (ncol(mat) - 1L))
  gene_ids[is.finite(row_means) & is.finite(row_sd) & row_sd > 0]
}

# Subset the VST matrix and standardize each gene across samples. Genes with
# missing/non-finite values or zero variance cannot be row-standardized and are
# reported rather than producing NaN colours or failing the clustering step.
prepare_vst_zscore <- function(gene_ids) {
  gene_ids <- unique(as.character(gene_ids))
  if (!length(gene_ids)) return(NULL)

  missing <- setdiff(gene_ids, rownames(experSet_heatmap))
  if (length(missing)) {
    stop(
      "Selected DE gene(s) are absent from the VST matrix: ",
      paste(utils::head(missing, 5L), collapse = ", "),
      if (length(missing) > 5L) " ..." else "",
      call. = FALSE
    )
  }

  mat <- experSet_heatmap[gene_ids, , drop = FALSE]
  row_means <- rowMeans(mat)
  centered <- sweep(mat, 1L, row_means, "-")
  row_sd <- sqrt(rowSums(centered^2) / (ncol(mat) - 1L))
  keep <- is.finite(row_means) & is.finite(row_sd) & row_sd > 0
  if (any(!keep)) {
    warning(
      sprintf(
        "[03] Dropped %d selected gene(s) with missing or zero-variance VST values.",
        sum(!keep)
      ),
      call. = FALSE
    )
  }
  if (!any(keep)) return(NULL)

  z <- sweep(centered[keep, , drop = FALSE], 1L, row_sd[keep], "/")
  z[z > z_limit] <- z_limit
  z[z < -z_limit] <- -z_limit
  z
}

save_empty_heatmap <- function(filename, message) {
  plot <- ggplot2::ggplot() +
    ggplot2::annotate(
      "text", x = 0, y = 0, label = message, size = 5, colour = "#4D4D4D"
    ) +
    ggplot2::theme_void()
  save_ggplot_pair(
    plot,
    file.path(heatmap_dir, filename),
    width = figure_width,
    height = 6
  )
}

save_vst_heatmap <- function(mat, filename, title, show_rownames,
                             cluster_rows, gaps_row = NULL, height = 8,
                             row_fontsize = 10) {
  if (is.null(mat) || !nrow(mat)) {
    save_empty_heatmap(filename, title)
    return(invisible(NULL))
  }

  plot <- pheatmap(
    mat,
    silent = TRUE,
    border_color = NA,
    cluster_rows = isTRUE(cluster_rows) && nrow(mat) >= 2L,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    annotation_legend = TRUE,
    annotation_names_col = TRUE,
    gaps_col = group_gap,
    gaps_row = gaps_row,
    show_colnames = TRUE,
    show_rownames = show_rownames,
    scale = "none",
    color = heatmap_palette,
    breaks = heatmap_breaks,
    legend = TRUE,
    legend_breaks = legend_breaks,
    legend_labels = legend_labels,
    angle_col = 45,
    fontsize = 10,
    fontsize_row = row_fontsize,
    main = title
  )
  save_heatmap_pair(
    plot,
    filename,
    width = figure_width,
    height = height
  )
  invisible(plot)
}

# =============================================================================
# 2. All genes passing DEG thresholds: clustered overview without row labels
# =============================================================================

all_diff_genes <- filter_diff_genes(
  diff_res,
  log2FC_cutoff,
  significance_cutoff,
  direction = "both",
  metric = significance_metric
)
all_heatdata <- prepare_vst_zscore(all_diff_genes$gene_id)
all_gene_count <- if (is.null(all_heatdata)) 0L else nrow(all_heatdata)
all_title <- sprintf(
  "All significant genes (n = %d; VST row z-score)",
  all_gene_count
)
save_vst_heatmap(
  all_heatdata,
  "heatmap_all_genes.png",
  all_title,
  show_rownames = FALSE,
  cluster_rows = TRUE
)

# =============================================================================
# 3. Top N genes per direction: ranked, labelled candidate heatmap
# =============================================================================

# Rank significant genes by the configured significance metric and keep the N
# strongest genes separately for up- and down-regulation.
genes_sorted <- diff_res[
  order(
    diff_res[[significance_metric]],
    diff_res$padj,
    diff_res$pvalue,
    diff_res$gene_id,
    na.last = TRUE
  ),
  ,
  drop = FALSE
]
up_genes <- get_direction_genes(
  genes_sorted,
  log2FC_cutoff,
  significance_cutoff,
  direction = "up",
  metric = significance_metric
)
down_genes <- get_direction_genes(
  genes_sorted,
  log2FC_cutoff,
  significance_cutoff,
  direction = "down",
  metric = significance_metric
)
up_genes <- up_genes[
  up_genes$gene_id %in% plottable_vst_genes(up_genes$gene_id),
  ,
  drop = FALSE
]
down_genes <- down_genes[
  down_genes$gene_id %in% plottable_vst_genes(down_genes$gene_id),
  ,
  drop = FALSE
]
top_up <- head(up_genes, top_n)
top_down <- head(down_genes, top_n)
top_selected <- rbind(top_up, top_down)
top_heatdata <- prepare_vst_zscore(top_selected$gene_id)

n_up_plotted <- 0L
n_down_plotted <- 0L
if (!is.null(top_heatdata)) {
  plotted_ids <- rownames(top_heatdata)
  n_up_plotted <- sum(plotted_ids %in% top_up$gene_id)
  n_down_plotted <- sum(plotted_ids %in% top_down$gene_id)

  # Display HGNC/MGI symbols; keep a deterministic suffix for duplicate
  # symbols, and fall back to the Ensembl gene ID if a symbol is unavailable.
  symbol_lookup <- stats::setNames(
    as.character(top_selected$symbol),
    top_selected$gene_id
  )
  labels <- trimws(unname(symbol_lookup[plotted_ids]))
  labels[is.na(labels) | !nzchar(labels)] <- plotted_ids[is.na(labels) | !nzchar(labels)]
  rownames(top_heatdata) <- make.unique(labels, sep = ".")
}

top_gene_count <- if (is.null(top_heatdata)) 0L else nrow(top_heatdata)
top_title <- sprintf(
  "Top %d up + %d down genes by %s (VST row z-score)",
  n_up_plotted,
  n_down_plotted,
  significance_metric
)
top_height <- if (show_top_symbols) {
  max(8, min(36, 3 + 0.18 * top_gene_count))
} else {
  8
}
top_fontsize <- if (top_gene_count <= 60L) 10 else if (top_gene_count <= 120L) 8 else 6
top_gaps_row <- if (n_up_plotted > 0L && n_down_plotted > 0L) n_up_plotted else NULL
save_vst_heatmap(
  top_heatdata,
  "heatmap_topn.png",
  top_title,
  show_rownames = show_top_symbols,
  cluster_rows = FALSE,
  gaps_row = top_gaps_row,
  height = top_height,
  row_fontsize = top_fontsize
)

cat(
  sprintf(
    "[03] Heatmaps completed: all genes = %d, top up = %d, top down = %d\n",
    all_gene_count,
    n_up_plotted,
    n_down_plotted
  )
)
