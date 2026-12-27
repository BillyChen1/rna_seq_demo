### =============================================================================
### DESeq2 Differential Expression Analysis
### =============================================================================
### Pipeline step 01: Load counts from step 00, run DESeq2 normalization and
###                     differential expression analysis, annotate with gene
###                     symbols and Entrez IDs.
###
### Input:
###   - output/{project}/qc/counts.Rdata  (from step 00)
###
### Output:
###   - output/{project}/deseq2/exprSet_vst.Rdata      (VST-normalized expression matrix)
###   - output/{project}/deseq2/deseq2_pca.png/.pdf    (PCA of VST expression)
###   - output/{project}/deseq2/DEseq2_final_diffRes.Rdata (annotated DE results)
###   - output/{project}/deseq2/DEseq2_final_diffRes.csv   (annotated DE results)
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
qc_dir     <- get_stage_output_dir(config, "qc", create = FALSE)
deseq2_dir <- get_stage_output_dir(config, "deseq2")
control    <- config$groups$control     # "control"
treat      <- config$groups$treat       # "treat"

# Load shared data from step 00
check_files_exist(file.path(qc_dir, "counts.Rdata"))
load(file.path(qc_dir, "counts.Rdata"))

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
if (interactive()) print(p_deseq2_pca)
save_ggplot_pair(
  p_deseq2_pca,
  file.path(deseq2_dir, "deseq2_pca.png"),
  width = 8,
  height = 7
)

# Export VST-normalized expression matrix for downstream use (e.g., heatmaps)
exprSet_vst <- as.data.frame(assay(vsd))
save(exprSet_vst, file = file.path(deseq2_dir, "exprSet_vst.Rdata"))
cat("[01] exprSet_vst.Rdata saved to", deseq2_dir, "\n")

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

save(diff_res, file = file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))
cat("[01] DEseq2_final_diffRes.Rdata saved (", nrow(diff_res), "genes)\n")

write.csv(
  diff_res,
  file = file.path(deseq2_dir, "DEseq2_final_diffRes.csv"),
  row.names = FALSE
)
cat("[01] DEseq2_final_diffRes.csv saved (", nrow(diff_res), "genes)\n")
