### =============================================================================
### DESeq2 Differential Expression Analysis
### =============================================================================
### Pipeline step 01: Load counts from step 00, run DESeq2 normalization and
###                     differential expression analysis, annotate with gene
###                     symbols and Entrez IDs.
###
### Input:
###   - output/{project}/counts.Rdata  (from step 00)
###
### Output:
###   - output/{project}/exprSet_vst.Rdata      (VST-normalized expression matrix)
###   - output/{project}/deseq2_pca.png/.pdf    (PCA of VST expression)
###   - output/{project}/DEseq2_final_diffRes.Rdata (annotated DE results)
###   - output/{project}/DEseq2_final_diffRes.csv   (annotated DE results)
### =============================================================================

rm(list = ls())

# Load required libraries
library(DESeq2)
library(tximport)
library(ggplot2)
library(dplyr)
library(tibble)
library(tidyr)
library(AnnotationDbi)
library(org.Mm.eg.db)

# Load utility functions and project configuration
source("utils/utils.R")
config <- load_config()

# Unpack config
base_dir    <- config$paths$base_dir
control <- config$groups$control     # "control"
treat   <- config$groups$treat       # "treat"

# Load shared data from step 00
check_files_exist(file.path(base_dir, "counts.Rdata"))
load(file.path(base_dir, "counts.Rdata"))

# =============================================================================
# 1. Build DESeq2 dataset and filter low-expression genes
# =============================================================================

dds <- DESeqDataSetFromTximport(
  txi = txi,
  colData = metadata,
  design = ~group
)

# Filter: keep genes with average count > 1.5 per sample
# (original: rowSums >= 1.5 * ncol(counts))
keep <- rowSums(counts(dds)) >= 1.5 * ncol(counts)
dds <- dds[keep, ]
nrow(dds)

# =============================================================================
# 2. VST normalization and PCA
# =============================================================================

vsd <- vst(dds, blind = FALSE)
p_deseq2_pca <- plotPCA(vsd, "group")
print(p_deseq2_pca)
save_ggplot_pair(
  p_deseq2_pca,
  file.path(base_dir, "deseq2_pca.png"),
  width = 8,
  height = 7
)

# Export VST-normalized expression matrix for downstream use (e.g., heatmaps)
exprSet_vst <- as.data.frame(assay(vsd))
save(exprSet_vst, file = file.path(base_dir, "exprSet_vst.Rdata"))
cat("[01] exprSet_vst.Rdata saved\n")

# =============================================================================
# 3. Run DESeq2 differential expression
# =============================================================================

dds <- DESeq(dds)
resultsNames(dds)

# Define contrast: treatment vs control
contrast <- c("group", treat, control)
dd <- results(dds, contrast = contrast)

# =============================================================================
# 4. Annotate results with gene symbols and Entrez IDs
# =============================================================================

library(AnnotationDbi)
library(org.Mm.eg.db)

# Convert results to a clean tibble with gene_id as first column
diff_res <- dd %>%
  as.data.frame() %>%
  rownames_to_column("gene_id")

# Remove transcript version suffixes from gene IDs
diff_res$gene_id <- strip_gene_version(diff_res$gene_id)

# Map Ensembl gene IDs to SYMBOL and ENTREZID
diff_res$symbol <- mapIds(
  org.Mm.eg.db,
  keys = diff_res$gene_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
diff_res$entrez <- mapIds(
  org.Mm.eg.db,
  keys = diff_res$gene_id,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Remove rows with missing symbols or entrez
diff_res <- na.omit(diff_res)

# =============================================================================
# 5. Save final results
# =============================================================================

save(diff_res, file = file.path(base_dir, "DEseq2_final_diffRes.Rdata"))
cat("[01] DEseq2_final_diffRes.Rdata saved (", nrow(diff_res), "genes)\n")

write.csv(
  diff_res,
  file = file.path(base_dir, "DEseq2_final_diffRes.csv"),
  row.names = FALSE
)
cat("[01] DEseq2_final_diffRes.csv saved (", nrow(diff_res), "genes)\n")
