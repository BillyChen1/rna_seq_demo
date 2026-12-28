# Fit the configured DE method. Pairwise keeps the legacy six-sample fits;
# LRT uses one omnibus model containing all samples.
suppressPackageStartupMessages(library(DESeq2))
orgdb <- getExportedValue(config$species$orgdb, config$species$orgdb)
threshold <- config$differential
lfc <- log2(threshold$fold_change)
significance_setting <- get_significance_setting(config)
significance_metric <- significance_setting$metric
significance_cutoff <- significance_setting$cutoff
method <- de_settings$method
if (!method %in% c("pairwise", "lrt") || !identical(method, de_settings$method))
  stop("Invalid or inconsistent DE method: ", method)
txmap <- inputs$txmap
manifest <- inputs$manifest
samples <- inputs$samples
save_table(manifest, "input_manifest.csv")
save_table(samples, "samples.csv")

annotate_genes <- function(tab) {
  for (col in c("SYMBOL", "ENTREZID")) {
    nm <- if (col == "SYMBOL") "symbol" else "entrez"
    tab[[nm]] <- unname(AnnotationDbi::mapIds(
      orgdb, keys = tab$gene_id, column = col,
      keytype = "ENSEMBL", multiVals = "first"
    ))
  }
  # Keep rows with padj/pvalue NA when they can still pass the selected raw
  # metric; only missing annotation excludes a row at this stage.
  tab[
    !is.na(tab$symbol) & nzchar(as.character(tab$symbol)) &
      !is.na(tab$entrez) & nzchar(as.character(tab$entrez)),
    ,
    drop = FALSE
  ]
}

strip_abundance <- function(txi) {
  abundance <- txi$abundance
  rownames(abundance) <- strip_gene_version(rownames(abundance))
  stopifnot(!anyDuplicated(rownames(abundance)))
  abundance
}

fit_pair <- function(pair) {
  message("Fitting pairwise: ", pair)
  groups <- contrasts_by_name[[pair]]
  meta <- pair_metadata(manifest, groups)
  files <- setNames(manifest$file, manifest$name_list)[meta$sample]
  txi <- tximport::tximport(files, type = "salmon", tx2gene = txmap, ignoreAfterBar = TRUE)
  stopifnot(identical(rownames(meta), colnames(txi$counts)))
  dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ group)
  dds <- dds[rowSums(counts(dds)) >= threshold$min_count_per_sample * ncol(dds), ]
  dds <- DESeq(dds, quiet = TRUE)
  # Tune DESeq2 independent filtering for the configured adjusted-P cutoff,
  # even when selection uses the raw pvalue.
  dd <- as.data.frame(results(
    dds,
    contrast = c("group", "treat", "control"),
    alpha = threshold$padj,
    pAdjustMethod = "BH"
  ))
  tab <- data.frame(gene_id = strip_gene_version(rownames(dd)), dd, row.names = NULL)
  stopifnot(!anyDuplicated(tab$gene_id))
  tab <- annotate_genes(tab)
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
      c("log2FoldChange", "pvalue", "padj"), function(k)
        isTRUE(all.equal(tab[[k]], ref[[k]][ii], tolerance = 1e-7)), logical(1)))
    if (!agrees) warning("Differences from prior output: ", pair)
  }
  stats <- data.frame(
    contrast = pair,
    annotated = nrow(tab),
    up = sum(tab$direction == "UP"),
    down = sum(tab$direction == "DOWN"),
    passes_padj = sum(tab$passes_padj),
    matches_bulk = agrees
  )
  list(stats = stats, tab = tab, tpm = strip_abundance(txi))
}

fit_lrt <- function() {
  message("Fitting LRT: all groups")
  meta <- data.frame(
    group = factor(manifest$desc, levels = stages),
    row.names = manifest$name_list
  )
  stopifnot(!anyNA(meta$group))
  files <- setNames(manifest$file, manifest$name_list)[rownames(meta)]
  txi <- tximport::tximport(files, type = "salmon", tx2gene = txmap, ignoreAfterBar = TRUE)
  stopifnot(identical(rownames(meta), colnames(txi$counts)))
  dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ group)
  # Unlike pairwise, this filter is evaluated once across every sample.
  dds <- dds[rowSums(counts(dds)) >= threshold$min_count_per_sample * ncol(dds), ]
  dds <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)
  dd <- as.data.frame(results(
    dds,
    alpha = threshold$padj,
    pAdjustMethod = "BH"
  ))
  # The default log2FoldChange of a multi-level LRT is not a direction for an
  # omnibus effect. Extract three explicit contrasts from the same full fit.
  contrast_lfc <- vapply(comparisons, function(pair) {
    groups <- contrasts_by_name[[pair]]
    wd <- as.data.frame(results(
      dds,
      test = "Wald",
      contrast = c("group", groups[1], groups[2]),
      alpha = threshold$padj,
      pAdjustMethod = "BH"
    ))
    stopifnot(identical(rownames(wd), rownames(dd)))
    wd$log2FoldChange
  }, numeric(nrow(dd)))
  if (is.null(dim(contrast_lfc))) contrast_lfc <- matrix(contrast_lfc, nrow = 1L)
  colnames(contrast_lfc) <- paste0(comparisons, "_log2FC")
  abs_lfc <- abs(contrast_lfc)
  max_abs <- apply(abs_lfc, 1, max, na.rm = TRUE)
  max_abs[!rowSums(is.finite(abs_lfc))] <- NA_real_
  tab <- data.frame(
    gene_id = strip_gene_version(rownames(dd)),
    baseMean = dd$baseMean,
    stat = dd$stat,
    pvalue = dd$pvalue,
    padj = dd$padj,
    contrast_lfc,
    max_abs_log2FC = max_abs,
    row.names = NULL,
    check.names = FALSE
  )
  stopifnot(!anyDuplicated(tab$gene_id))
  tab <- annotate_genes(tab)
  passed <- passes_lrt(tab, lfc, significance_cutoff, metric = significance_metric)
  tab$passes_significance <- passed$passes_significance
  tab$passes_effect <- passed$passes_effect
  tab$selected <- passed$selected
  save_table(tab, "lrt_omnibus.csv")
  selected <- tab[tab$selected, , drop = FALSE]
  selected <- selected[order(selected$gene_id, method = "radix"), , drop = FALSE]
  save_table(selected, "lrt_selected_genes.csv")
  padj_check <- passes_lrt(tab, lfc, threshold$padj, metric = "padj")
  stats <- data.frame(
    method = "lrt",
    samples = ncol(dds),
    tested = nrow(tab),
    metric = significance_metric,
    cutoff = significance_cutoff,
    fold_change = 2^lfc,
    passes_significance = sum(tab$passes_significance),
    passes_effect = sum(tab$passes_effect),
    selected = nrow(selected),
    passes_padj = sum(padj_check$selected),
    pvalue_cutoff = threshold$pvalue,
    padj_cutoff = threshold$padj
  )
  print(stats)
  save_table(stats, "lrt_summary.csv")
  list(selected_tab = selected, all_tab = tab, tpm = strip_abundance(txi))
}

if (method == "pairwise") {
  fits <- setNames(lapply(comparisons, fit_pair), comparisons)
  stats <- do.call(rbind, lapply(fits, "[[", "stats"))
  print(stats)
  save_table(stats, "contrast_summary.csv")
  tpm <- NULL
  for (fit in fits) {
    mat <- fit$tpm
    if (is.null(tpm)) tpm <- mat else {
      stopifnot(identical(rownames(mat), rownames(tpm)))
      common <- intersect(colnames(tpm), colnames(mat))
      stopifnot(isTRUE(all.equal(tpm[, common, drop = FALSE], mat[, common, drop = FALSE])))
      tpm <- cbind(tpm, mat[, setdiff(colnames(mat), colnames(tpm)), drop = FALSE])
    }
  }
  tpm <- tpm[, samples$name_list]
  tabs <- lapply(fits, "[[", "tab")
  cache <- list(
    method = "pairwise",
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
  )
} else {
  fit <- fit_lrt()
  tpm <- fit$tpm[, samples$name_list, drop = FALSE]
  stopifnot(identical(colnames(tpm), samples$name_list))
  cache <- list(
    method = "lrt",
    all_tab = fit$all_tab,
    selected_tab = fit$selected_tab,
    samples = samples,
    tpm = tpm,
    lfc = lfc,
    alpha = significance_cutoff,
    metric = significance_metric,
    cutoff = significance_cutoff,
    pvalue_cutoff = threshold$pvalue,
    padj_cutoff = threshold$padj,
    settings = de_settings
  )
}
saveRDS(cache, file.path(out, "de_input.rds"))
