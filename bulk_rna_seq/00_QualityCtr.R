### =============================================================================
### Data Preprocessing and Quality Control
### =============================================================================
### Pipeline step 00: Read salmon quant files, build counts/TPM matrices,
###                     filter low-expression genes, perform QC visualization.
###
### Input:
###   - salmon_out/{project}/*_quant/quant.sf  (Salmon quantification files)
###   - data/tx2gene_grcm39.csv               (transcript-to-gene mapping)
###   - output/{project}/group_info.csv       (sample metadata)
###
### Output:
###   - output/{project}/qc/counts.Rdata      (counts, counts_filter, tpm,
###                                             tpm_filter, metadata, group_list, txi)
###   - QC plots saved as PNG and vector PDF files in output/{project}/qc/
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
library(tximport)
library(dplyr)
library(RColorBrewer)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(pheatmap)
library(export)

# Load utility functions and project configuration
source("utils/utils.R")
config <- load_config()

# Unpack config for convenience
base_dir    <- config$paths$base_dir
qc_dir      <- get_stage_output_dir(config, "qc")
salmon_dir  <- config$paths$salmon_dir
tx2gene_path <- config$paths$tx2gene
control_lbl <- config$groups$control
treat_lbl   <- config$groups$treat
control_pat <- config$groups$control_desc   # "WT"
treat_pat   <- config$groups$treat_desc      # "CKO"

# =============================================================================
# 1. Read salmon quant files and build expression matrices
# =============================================================================

# tx2gene mapping from Gencode (https://www.gencodegenes.org/mouse/release_M36.html)
check_files_exist(tx2gene_path)
tx2gene <- read.csv(tx2gene_path)

# Find all Salmon quant.sf files for this project
files <- list.files(
  path = salmon_dir,
  pattern = "*quant.sf",
  recursive = TRUE,
  full.names = TRUE
)
check_files_exist(files)

# Import with tximport — rows are transcripts, columns are samples
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreAfterBar = TRUE)

# Derive sample names from file paths: .../sample_quant/quant.sf
sample_names <- sapply(strsplit(files, "/"), function(x) x[length(x) - 1])
sample_names <- gsub("_quant", "", sample_names)

# Build counts matrix (genes x samples)
counts <- txi$counts
colnames(counts) <- gsub("_quant", "", sample_names)
counts <- as.data.frame(apply(counts, 2, as.integer))
rownames(counts) <- rownames(txi$counts)

# Build TPM matrix
tpm <- as.data.frame(txi$abundance)
colnames(tpm) <- sample_names

# =============================================================================
# 2. Prepare metadata and group assignments
# =============================================================================

check_files_exist(file.path(base_dir, "group_info.csv"))
group_info <- read.csv(file.path(base_dir, "group_info.csv"))

# Parse group labels from the 'desc' column using control/treat patterns
metadata <- parse_groups(group_info, control_pattern = control_pat, treat_pattern = treat_pat)
group_list <- metadata$group
# names(group_list) <- rownames(group_df)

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

# Reload counts.Rdata in a fresh environment for QC (as original script did)
rm(list = ls())

# Reload required libraries (cleared by rm(list = ls()))
library(tximport)
library(dplyr)
library(RColorBrewer)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(pheatmap)
library(export)
library(yaml)

# Reload utils and config (cleared by rm(list = ls()))
source("utils/utils.R")
config <- load_config()
qc_dir <- get_stage_output_dir(config, "qc")

load(file.path(qc_dir, "counts.Rdata"))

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
  color = heatmap_colors(50),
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
