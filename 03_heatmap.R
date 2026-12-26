### =============================================================================
### Heatmap Visualization
### =============================================================================
### Pipeline step 03: Load VST expression and DESeq2 results, generate heatmaps
###                     of differentially expressed genes.
###
### Input:
###   - output/{project}/exprSet_vst.Rdata       (from step 01)
###   - output/{project}/DEseq2_final_diffRes.Rdata (from step 01)
###   - output/{project}/counts.Rdata            (from step 00, for TPM heatmap)
###
### Output:
###   - Heatmaps saved as PNG and vector PDF files in output/{project}/
### =============================================================================

rm(list = ls())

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
base_dir      <- config$paths$base_dir
log2FC_cutoff <- log(config$thresholds$log2FC, 2)  # log2(1.5) ≈ 0.585
pvalue_cutoff <- config$thresholds$pvalue

# Save a pheatmap object as matching high-resolution PNG and vector PDF files
save_heatmap_pair <- function(plot, filename, width = 8, height = 8, dpi = 300) {
  save_ggplot_pair(
    plot = plot$gtable,
    filename = file.path(base_dir, filename),
    width = width,
    height = height,
    dpi = dpi
  )
}

# =============================================================================
# 1. Load expression and differential results
# =============================================================================

check_files_exist(
  file.path(base_dir, "exprSet_vst.Rdata"),
  file.path(base_dir, "DEseq2_final_diffRes.Rdata"),
  file.path(base_dir, "counts.Rdata")
)
load(file.path(base_dir, "exprSet_vst.Rdata"))
load(file.path(base_dir, "DEseq2_final_diffRes.Rdata"))
load(file.path(base_dir, "counts.Rdata"))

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

# graph2ppt(file = file.path(base_dir, "figure.pdf"), append = TRUE)

# =============================================================================
# 6. TPM-based heatmap using original scale data
# =============================================================================

dat <- log2(tpm_filter + 1)
rownames(dat) <- strip_gene_version(rownames(dat))

cg <- na.omit(match(filterd_gene_ids, rownames(dat)))
n <- t(scale(t(dat[cg, ])))

p_heatmap_tpm <- pheatmap(
  n,
  show_colnames = TRUE,
  show_rownames = FALSE,
  annotation_col = annotation_col,
  color = heatmap_colors(50),
  border = FALSE
)
save_heatmap_pair(p_heatmap_tpm, "heatmap_top50_tpm.png")

cat("[03] Heatmaps completed\n")
