### =============================================================================
### Heatmap Visualization
### =============================================================================
### Pipeline step 03: Load VST expression and DESeq2 results, generate heatmaps
###                     of differentially expressed genes.
###
### Input:
###   - output/{project}/deseq2/exprSet_vst.Rdata       (from step 01)
###   - output/{project}/deseq2/DEseq2_final_diffRes.Rdata (from step 01)
###   - output/{project}/qc/counts.Rdata                (from step 00, for TPM heatmap)
###
### Output:
###   - Heatmaps saved as PNG and vector PDF files in output/{project}/heatmap/
### =============================================================================

rm(list = ls())

# Work from the project root so config and utility paths always resolve.
local({
  script_file <- sub(
    "^--file=", "",
    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  )
  if (length(script_file) == 0L) {
    script_file <- tryCatch(
      get("ofile", envir = parent.frame(), inherits = TRUE),
      error = function(e) ""
    )
  }
  if (length(script_file) == 1L && nzchar(script_file)) {
    script_dir <- dirname(
      normalizePath(script_file, winslash = "/", mustWork = TRUE)
    )
    project_root <- dirname(script_dir)
    if (file.exists(file.path(project_root, "config", "config.yml"))) {
      setwd(project_root)
    }
  }
})

# Load required libraries
library(dplyr)
library(tibble)
library(pheatmap)
library(viridisLite)
library(export)

# Load utility functions and project configuration
source("utils/utils.R")
config <- load_config()

# Unpack config
deseq2_dir    <- get_stage_output_dir(config, "deseq2", create = FALSE)
qc_dir        <- get_stage_output_dir(config, "qc", create = FALSE)
heatmap_dir   <- get_stage_output_dir(config, "heatmap")
log2FC_cutoff <- log(config$thresholds$log2FC, 2)  # log2(1.5) ≈ 0.585
pvalue_cutoff <- config$thresholds$pvalue

# Save a pheatmap object as matching high-resolution PNG and vector PDF files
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
# 1. Load expression and differential results
# =============================================================================

check_files_exist(
  file.path(deseq2_dir, "exprSet_vst.Rdata"),
  file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"),
  file.path(qc_dir, "counts.Rdata")
)
load(file.path(deseq2_dir, "exprSet_vst.Rdata"))
load(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))
load(file.path(qc_dir, "counts.Rdata"))

# Clean gene IDs in expression matrix (remove version suffixes)
experSet_heatmap <- exprSet_vst
rownames(experSet_heatmap) <- strip_gene_version(rownames(experSet_heatmap))

# =============================================================================
# 2. Build annotation column from group assignments in metadata
# =============================================================================

# Re-parse groups from metadata using config patterns
group_vec   <- metadata$group

annotation_col <- build_annotation_col(group_vec, colnames(experSet_heatmap))

# =============================================================================
# 3. Filter significantly different genes
# =============================================================================

very_diff_genes <- filter_diff_genes(diff_res, log2FC_cutoff, pvalue_cutoff, "both")
heatdata <- experSet_heatmap[very_diff_genes$gene_id, , drop = FALSE]

# =============================================================================
# 4. Heatmap of all significant genes (scaled by row)
# =============================================================================

p_heatmap_significant <- pheatmap(
  heatdata,
  silent = TRUE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  annotation_legend = TRUE,
  show_rownames = FALSE,
  scale = "row",
  color = heatmap_colors(50),
  fontsize = 10
)
save_heatmap_pair(p_heatmap_significant, "heatmap_significant.png")

# =============================================================================
# 5. Top 50 up- and down-regulated genes (sorted by padj)
# =============================================================================

# Sort by padj and separate into up/down
genes_sorted <- diff_res[order(diff_res$padj), , drop = FALSE]
rownames(genes_sorted) <- genes_sorted$gene_id

gene_ids_up   <- rownames(genes_sorted)[
  genes_sorted$log2FoldChange > log2FC_cutoff & genes_sorted$pvalue < pvalue_cutoff
]
gene_ids_down <- rownames(genes_sorted)[
  genes_sorted$log2FoldChange < -log2FC_cutoff & genes_sorted$pvalue < pvalue_cutoff
]

# Take top 50 of each direction
top_n <- config$plotting$top_genes_heatmap
filterd_gene_ids <- c(head(gene_ids_up, top_n), head(gene_ids_down, top_n))
top50_heatdata   <- experSet_heatmap[filterd_gene_ids, , drop = FALSE]

p_heatmap_top50 <- pheatmap(
  top50_heatdata,
  silent = TRUE,
  border = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  annotation_legend = TRUE,
  show_rownames = FALSE,
  scale = "row",
  color = heatmap_colors(50),
  fontsize = 10
)
save_heatmap_pair(p_heatmap_top50, "heatmap_top50.png")

# graph2ppt(file = file.path(heatmap_dir, "figure.pdf"), append = TRUE)

# =============================================================================
# 6. TPM-based heatmap using original scale data
# =============================================================================

dat <- log2(tpm_filter + 1)
rownames(dat) <- strip_gene_version(rownames(dat))

cg <- na.omit(match(filterd_gene_ids, rownames(dat)))
n <- t(scale(t(dat[cg, ])))

p_heatmap_tpm <- pheatmap(
  n,
  silent = TRUE,
  show_colnames = TRUE,
  show_rownames = FALSE,
  annotation_col = annotation_col,
  color = heatmap_colors(50),
  border = FALSE
)
save_heatmap_pair(p_heatmap_tpm, "heatmap_top50_tpm.png")

cat("[03] Heatmaps completed\n")
