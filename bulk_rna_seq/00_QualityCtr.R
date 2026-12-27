### =============================================================================
### Data Preprocessing and Quality Control
### =============================================================================
### Pipeline step 00: Read salmon quant files, build counts/TPM matrices,
###                     filter low-expression genes, perform QC visualization.
###
### Input (paths come from this module's config.yml):
###   - paths.samples: sample,group table
###   - paths.quant_dir/<sample>/quant.sf (or an explicit file column)
###   - paths.tx2gene: transcript-to-gene mapping
###
### Output:
###   - paths.output/qc/counts.Rdata
###   - QC plots saved as PNG and vector PDF files under paths.output/qc/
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

# Load required libraries
library(tximport)
library(dplyr)
library(RColorBrewer)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(pheatmap)
library(export)

qc_dir <- get_stage_output_dir(config, "qc")
plot_colors <- config$plotting$heatmap_n_colors

# =============================================================================
# 1. Read salmon quant files and build expression matrices
# =============================================================================

# Select samples and resolve quantification files from the module configuration.
inputs <- read_samples(config)
files <- inputs$files
tx2gene <- read_tx_map(config$paths$tx2gene)
metadata <- inputs$metadata
group_list <- metadata$group

# Import with tximport — rows are transcripts, columns are samples
sample_names <- names(files)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreAfterBar = TRUE)
stopifnot(identical(colnames(txi$counts), metadata$sample))

# Build counts matrix (genes x samples)
counts <- txi$counts
colnames(counts) <- sample_names
counts <- as.data.frame(apply(counts, 2, as.integer))
rownames(counts) <- rownames(txi$counts)

# Build TPM matrix
tpm <- as.data.frame(txi$abundance)
colnames(tpm) <- sample_names

# =============================================================================
# 3. Filter low-expression genes
# =============================================================================

# Keep genes with count > low_expression threshold in at least min_replicates samples
min_rep <- config$thresholds$min_replicates
low_exp <- config$thresholds$low_expression
keep_feature <- rowSums(counts > low_exp) >= min_rep
counts_filter <- counts[keep_feature, ]
tpm_filter     <- tpm[keep_feature, ]

# =============================================================================
# 4. Save processed data
# =============================================================================

save(counts, counts_filter, tpm, tpm_filter,
     metadata, group_list, txi,
     file = file.path(qc_dir, "counts.Rdata"))

cat("[00] counts.Rdata saved to", qc_dir, "\n")

# =============================================================================
# 5. Quality Control Visualizations
# =============================================================================

# Log-transform for downstream QC
dat <- log2(tpm_filter + 1)

# Boxplot of log2(TPM+1) per sample
draw_qc_boxplot <- function() {
  boxplot(dat,
          col = "red",
          ylab = "log2(TPM+1)",
          main = "Sample expression distribution",
          outline = FALSE,
          notch = FALSE)
}
save_base_plot_pair(
  draw_qc_boxplot,
  file.path(qc_dir, "qc_boxplot.png"),
  width = 8,
  height = 6
)

# Sample-to-sample distance heatmap
sampleDists <- dist(t(dat))
sampleDistMatrix <- as.matrix(sampleDists)
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
p_sample_distance <- pheatmap::pheatmap(
  sampleDistMatrix,
  silent = TRUE,
  fontsize = 7,
  clustering_distance_rows = sampleDists,
  clustering_distance_cols = sampleDists,
  angle_col = 45,
  color = colors
)
save_ggplot_pair(
  p_sample_distance$gtable,
  file.path(qc_dir, "qc_sample_distance_heatmap.png"),
  width = 8,
  height = 7
)

# Hierarchical clustering dendrogram
hc <- hclust(sampleDists)
draw_qc_hclust <- function() plot(hc, main = "Sample clustering")
save_base_plot_pair(
  draw_qc_hclust,
  file.path(qc_dir, "qc_hclust.png"),
  width = 8,
  height = 6
)

# PCA visualization
dat.pca <- PCA(t(dat), graph = FALSE)
p_pca <- fviz_pca_ind(
  dat.pca,
  title = "Principal Component Analysis",
  legend.title = "Groups",
  geom.ind = c("point"),
  pointsize = 2,
  labelsize = 4,
  col.ind = group_list,
  axes.linetype = NA,
  mean.point = FALSE
) + coord_fixed(ratio = 1)
if (interactive()) print(p_pca)
save_ggplot_pair(
  p_pca,
  file.path(qc_dir, "qc_pca.png"),
  width = 8,
  height = 7
)

# Heatmap of top 500 most variable genes
cg <- names(tail(sort(apply(dat, 1, sd)), 500))
n <- t(scale(t(dat[cg, ])))
ac <- data.frame(group = group_list)
rownames(ac) <- colnames(n)
p_top500 <- pheatmap(
  n,
  silent = TRUE,
  show_colnames = TRUE,
  show_rownames = FALSE,
  annotation_col = ac,
  color = heatmap_colors(plot_colors),
  border = FALSE
)
save_ggplot_pair(
  p_top500$gtable,
  file.path(qc_dir, "qc_top500_heatmap.png"),
  width = 8,
  height = 8
)

# Correlation heatmap of top 500 most variable genes
dat_500 <- dat[names(sort(apply(dat, 1, mad), decreasing = TRUE)[1:500]), ]
M <- cor(dat_500)
gl_df <- data.frame(row.names = metadata$sample, group_list = metadata$group)
p_correlation <- pheatmap::pheatmap(
  M,
  silent = TRUE,
  show_rownames = TRUE,
  angle_col = 45,
  fontsize = 7,
  annotation_col = gl_df
)
save_ggplot_pair(
  p_correlation$gtable,
  file.path(qc_dir, "qc_correlation_heatmap.png"),
  width = 8,
  height = 7
)

cat("[00] QC plots completed\n")
