### =============================================================================
### DESeq2 Differential Expression Analysis
### =============================================================================
### Pipeline step 01: Load counts from step 00, run DESeq2 normalization and
###                     differential expression analysis, annotate with gene
###                     symbols and Entrez IDs.
###
### Input:
###   - paths.output/qc/counts.Rdata  (from step 00)
###
### Output:
###   - paths.output/deseq2/exprSet_vst.Rdata      (VST matrix and sample metadata)
###   - paths.output/deseq2/deseq2_pca.png/.pdf    (PCA of VST expression)
###   - paths.output/deseq2/DEseq2_final_diffRes.Rdata (annotated DE results)
###   - paths.output/deseq2/DEseq2_final_diffRes.csv   (annotated DE results)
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
library(DESeq2)
library(tximport)
library(ggplot2)
library(dplyr)
library(tibble)
library(tidyr)
library(AnnotationDbi)
orgdb_name <- config$species$orgdb
if (!requireNamespace(orgdb_name, quietly = TRUE)) {
  stop("Organism annotation package is not installed: ", orgdb_name, call. = FALSE)
}
orgdb <- getExportedValue(orgdb_name, orgdb_name)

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
save(exprSet_vst, metadata, file = file.path(deseq2_dir, "exprSet_vst.Rdata"))
cat("[01] exprSet_vst.Rdata saved to", deseq2_dir, "\n")

# =============================================================================
# 3. Run DESeq2 differential expression
# =============================================================================

dds <- DESeq(dds)
resultsNames(dds)

# Define contrast: treatment vs control. DESeq2 uses alpha only to optimize
# independent filtering; it does not change the BH-adjusted P values. Use the
# configured padj cutoff so filtering is tuned for the reported FDR threshold,
# even when downstream DEG selection uses the raw pvalue.
contrast <- c("group", treat, control)
dd <- results(
  dds,
  contrast = contrast,
  alpha = config$thresholds$padj,
  pAdjustMethod = "BH"
)

# =============================================================================
# 4. Annotate results with gene symbols and Entrez IDs
# =============================================================================

# Convert results to a clean tibble with gene_id as first column
diff_res <- dd %>%
  as.data.frame() %>%
  rownames_to_column("gene_id")

# Remove transcript version suffixes from gene IDs
diff_res$gene_id <- strip_gene_version(diff_res$gene_id)

# Map Ensembl gene IDs to SYMBOL and ENTREZID
diff_res$symbol <- mapIds(
  orgdb,
  keys = diff_res$gene_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
diff_res$entrez <- mapIds(
  orgdb,
  keys = diff_res$gene_id,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Remove rows without annotation, but retain NA padj values. DESeq2 may set
# padj to NA after independent filtering or outlier handling; those genes can
# still be selected when thresholds.pvalue_type is set to "pvalue".
diff_res <- diff_res[
  !is.na(diff_res$symbol) & nzchar(as.character(diff_res$symbol)) &
    !is.na(diff_res$entrez) & nzchar(as.character(diff_res$entrez)),
  ,
  drop = FALSE
]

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
