# Fit each contrast independently. Preserve sample-sheet order within each pair.
suppressPackageStartupMessages(library(DESeq2))
orgdb <- getExportedValue(config$species$orgdb, config$species$orgdb)
threshold <- config$differential
lfc <- log2(threshold$fold_change)
significance_setting <- get_significance_setting(config)
significance_metric <- significance_setting$metric
significance_cutoff <- significance_setting$cutoff
txmap <- inputs$txmap
manifest <- inputs$manifest
samples <- inputs$samples
save_table(manifest, "input_manifest.csv")
save_table(samples, "samples.csv")
tpm <- NULL
fit_pair <- function(pair) {
  message("Fitting ", pair)
  groups <- contrasts_by_name[[pair]]
  meta <- pair_metadata(manifest, groups)
  files <- setNames(manifest$file, manifest$name_list)[meta$sample]
  txi <- tximport::tximport(files, type = "salmon", tx2gene = txmap, ignoreAfterBar = TRUE)
  stopifnot(identical(rownames(meta), colnames(txi$counts)))
  dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ group)
  dds <- dds[rowSums(counts(dds)) >= threshold$min_count_per_sample * ncol(dds), ]
  dds <- DESeq(dds, quiet = TRUE)
  # Tune DESeq2 independent filtering for the configured adjusted-P cutoff,
  # even when clustering selects genes with the raw pvalue.
  dd <- as.data.frame(results(
    dds,
    contrast = c("group", "treat", "control"),
    alpha = threshold$padj,
    pAdjustMethod = "BH"
  ))
  tab <- data.frame(gene_id = strip_gene_version(rownames(dd)), dd, row.names = NULL)
  stopifnot(!anyDuplicated(tab$gene_id))
  for (col in c("SYMBOL","ENTREZID")) {
    nm <- if (col == "SYMBOL") "symbol" else "entrez"
    tab[[nm]] <- unname(AnnotationDbi::mapIds(orgdb, keys = tab$gene_id,
      column = col, keytype = "ENSEMBL", multiVals = "first"))
  }
  # Retain rows whose padj is NA after independent filtering or outlier
  # handling: raw-p mode must still be able to select them.
  tab <- tab[
    !is.na(tab$symbol) & nzchar(as.character(tab$symbol)) &
      !is.na(tab$entrez) & nzchar(as.character(tab$entrez)),
    ,
    drop = FALSE
  ]
  tab$direction <- classify_direction(tab, lfc, significance_cutoff,
                                      metric = significance_metric)
  tab$passes_padj <- passes_significance(
    tab, lfc, threshold$padj, metric = "padj"
  )
  save_table(tab, paste0(pair, ".csv"))
  prior <- file.path(config$paths$bulk_reference, pair, "deseq2", "DEseq2_final_diffRes.csv")
  agrees <- NA
  if (length(prior) && file.exists(prior)) {
    ref <- read.csv(prior)
    ii <- match(tab$gene_id, ref$gene_id)
    agrees <- setequal(tab$gene_id, ref$gene_id) && all(vapply(
      c("log2FoldChange","pvalue","padj"), function(k)
        isTRUE(all.equal(tab[[k]], ref[[k]][ii], tolerance = 1e-7)), logical(1)))
    if (!agrees) warning("Differences from prior output: ", pair)
  }
  stats <- data.frame(contrast = pair, annotated = nrow(tab), up = sum(tab$direction == "UP"),
    down = sum(tab$direction == "DOWN"), passes_padj = sum(tab$passes_padj), matches_bulk = agrees)
  abundance <- txi$abundance
  rownames(abundance) <- strip_gene_version(rownames(abundance))
  stopifnot(!anyDuplicated(rownames(abundance)))
  list(stats = stats, tab = tab, tpm = abundance)
}
fits <- setNames(lapply(comparisons, fit_pair), comparisons)
stats <- do.call(rbind, lapply(fits, "[[", "stats"))
print(stats)
save_table(stats, "contrast_summary.csv")
for (fit in fits) {
  mat <- fit$tpm
  if (is.null(tpm)) tpm <- mat else {
    stopifnot(identical(rownames(mat), rownames(tpm)))
    common <- intersect(colnames(tpm), colnames(mat))
    stopifnot(isTRUE(all.equal(tpm[,common,drop=FALSE], mat[,common,drop=FALSE])))
    tpm <- cbind(tpm, mat[,setdiff(colnames(mat),colnames(tpm)),drop=FALSE])
  }
}
tpm <- tpm[,samples$name_list]
tabs <- lapply(fits, "[[", "tab")
saveRDS(
  list(
    tabs = tabs,
    samples = samples,
    tpm = tpm,
    lfc = lfc,
    alpha = significance_cutoff,
    metric = significance_metric,
    cutoff = significance_cutoff,
    pvalue_cutoff = threshold$pvalue,
    padj_cutoff = threshold$padj,
    settings = de_settings
  ),
  file.path(out, "de_input.rds")
)
