# Cluster genes selected by either the pairwise or LRT DE branch.
suppressPackageStartupMessages(library(Mfuzz))
de <- readRDS(file.path(out, "de_input.rds"))
significance_setting <- get_significance_setting(config)
if (!identical(de$method, de_settings$method) ||
    !isTRUE(all.equal(de$lfc, log2(config$differential$fold_change))) ||
    !identical(de$metric, significance_setting$metric) ||
    !isTRUE(all.equal(de$cutoff, significance_setting$cutoff)) ||
    !identical(de$settings, de_settings))
  stop("The DE cache does not match the configured method, contrasts, species or thresholds.")
n_clusters <- config$clustering$centers
iterations <- config$clustering$iter_max

if (identical(de$method, "pairwise")) {
  if (!identical(names(de$tabs), comparisons))
    stop("The pairwise DE cache does not match the configured contrasts.")
  up <- lapply(de$tabs, function(d) d$gene_id[d$direction == "UP"])
  down <- lapply(de$tabs, function(d) d$gene_id[d$direction == "DOWN"])
  sets <- c(setNames(up, paste0(comparisons, "_up")),
            setNames(down, paste0(comparisons, "_down")))
  all_pairs <- Map(union, up, down)
  ids <- sort(unique(unlist(sets, use.names = FALSE)), method = "radix")
  if (length(ids) < n_clusters) stop("Fewer selected genes than configured clusters.")
  flags <- vapply(sets, function(x) ids %in% x, logical(length(ids)))
  stopifnot(all(rowSums(flags) > 0), all(colSums(flags) == lengths(sets)))
  code <- apply(flags * 1L, 1, paste0, collapse = "")
  regions <- function(incidence, filename) {
    patterns <- apply(incidence * 1L, 1, paste0, collapse = "")
    n <- ncol(incidence)
    bins <- vapply(seq_len(2^n - 1), function(i)
      paste(rev(as.integer(intToBits(i)[seq_len(n)])), collapse = ""), character(1))
    freq <- tabulate(match(patterns, bins), nbins = length(bins))
    stopifnot(sum(freq) == length(patterns))
    label <- vapply(strsplit(bins, ""), function(z)
      paste(colnames(incidence)[z == "1"], collapse = " & "), character(1))
    save_table(data.frame(region = paste0("b", bins), sets = label, n = freq), filename)
    setNames(freq, bins)
  }
  six <- regions(flags, "venn6_regions.csv")
  three <- regions(
    vapply(all_pairs, function(x) ids %in% x, logical(length(ids))),
    "venn3_regions.csv"
  )
  anno <- do.call(rbind, lapply(de$tabs, function(x) x[c("gene_id", "symbol", "entrez")]))
  genes <- anno[match(ids, anno$gene_id), ]
  stopifnot(identical(ids, genes$gene_id))
  genes$region <- paste0("b", code)
  for (pair in comparisons) {
    d <- de$tabs[[pair]]
    for (v in c("direction", "log2FoldChange", "pvalue", "padj"))
      genes[[paste0(pair, "_", v)]] <- d[[v]][match(ids, d$gene_id)]
  }
  save_table(cbind(genes, flags), "deg_union.csv")
  sample_tpm_name <- "union_sample_tpm.csv"
} else {
  if (!identical(de$method, "lrt"))
    stop("Unsupported DE method in cache: ", de$method)
  required <- c("gene_id", "symbol", "entrez", "pvalue", "padj", "selected")
  if (!is.data.frame(de$selected_tab) ||
      !all(required %in% names(de$selected_tab)) ||
      anyDuplicated(de$selected_tab$gene_id) ||
      any(!de$selected_tab$selected))
    stop("The LRT DE cache has an invalid selected gene table.")
  ids <- sort(unique(de$selected_tab$gene_id), method = "radix")
  if (length(ids) < n_clusters) stop("Fewer selected genes than configured clusters.")
  genes <- de$selected_tab[match(ids, de$selected_tab$gene_id),
                           c("gene_id", "symbol", "entrez"), drop = FALSE]
  rownames(genes) <- NULL
  stopifnot(identical(ids, genes$gene_id))
  sample_tpm_name <- "selected_sample_tpm.csv"
}

sample_tpm <- de$tpm[ids, de$samples$name_list, drop = FALSE]
means <- sapply(stages, function(g)
  rowMeans(sample_tpm[, de$samples$desc == g, drop = FALSE]))
stopifnot(identical(rownames(means), ids), all(is.finite(means)), all(means >= 0))
save_table(data.frame(gene_id = ids, sample_tpm, check.names = FALSE), sample_tpm_name)
keep <- apply(means, 1, sd) > 0
save_table(genes[!keep, ], "excluded_constant.csv")
if (sum(keep) < n_clusters) stop("Fewer nonconstant profiles than configured clusters.")

es <- Mfuzz::standardise(Biobase::ExpressionSet(assayData = means[keep, , drop = FALSE]))
z <- Biobase::exprs(es)
m <- Mfuzz::mestimate(es)
seed <- as.integer(config$clustering$seed)
set.seed(seed)
cl <- Mfuzz::mfuzz(es, centers = n_clusters, m = m, iter.max = iterations)
stopifnot(all(is.finite(cl$membership)), max(abs(rowSums(cl$membership) - 1)) < 1e-6,
          identical(rownames(cl$membership), rownames(z)), cl$iter < iterations)
mapping <- display_order(cl$centers)
centers <- cl$centers[mapping, , drop = FALSE]
membership <- cl$membership[, mapping, drop = FALSE]
colnames(membership) <- paste0("membership_C", seq_len(n_clusters))
cluster <- match(cl$cluster, mapping)
score <- apply(membership, 1, max)
stopifnot(all(membership[cbind(seq_along(cluster), cluster)] == score))
summary_tab <- data.frame(cluster = seq_len(n_clusters), original_cluster = mapping,
  n = tabulate(cluster, n_clusters), centers, row.names = NULL)
stopifnot(all(summary_tab$n > 0), sum(summary_tab$n) == nrow(z))
save_table(summary_tab, "cluster_centers.csv")
result <- data.frame(genes[keep, c("gene_id", "symbol", "entrez")], cluster,
  membership_max = score, membership,
  setNames(as.data.frame(means[keep, ]), paste0("TPM_", stages)),
  setNames(as.data.frame(z), paste0("Z_", stages)))
ord <- order(cluster, -score, result$gene_id)
result <- result[ord, ]
save_table(result, "mfuzz_genes.csv")
for (k in seq_len(n_clusters)) save_table(result[result$cluster == k, ], paste0("cluster_", k, ".csv"))
saveRDS(list(eset = es, fit = cl, display_to_original = mapping, m = m, seed = seed),
        file.path(out, "mfuzz_fit.rds"))

if (identical(de$method, "pairwise")) {
  fdr_union <- unique(unlist(lapply(de$tabs, function(x) x$gene_id[x$passes_padj])))
  summary_out <- data.frame(
    method = "pairwise",
    fold_change = 2^de$lfc,
    significance_metric = de$metric,
    significance_cutoff = de$cutoff,
    pvalue_cutoff = de$pvalue_cutoff,
    padj_cutoff = de$padj_cutoff,
    union_genes = length(ids),
    padj_union = length(fdr_union),
    clustered = nrow(z),
    m = m,
    seed = seed
  )
  message("Pairwise union: ", length(ids), ", adjusted union: ", length(fdr_union),
          ", m: ", round(m, 4))
} else {
  summary_out <- data.frame(
    method = "lrt",
    fold_change = 2^de$lfc,
    significance_metric = de$metric,
    significance_cutoff = de$cutoff,
    pvalue_cutoff = de$pvalue_cutoff,
    padj_cutoff = de$padj_cutoff,
    selected_genes = length(ids),
    clustered = nrow(z),
    m = m,
    seed = seed
  )
  message("LRT selected: ", length(ids), ", clustered: ", nrow(z),
          ", m: ", round(m, 4))
}
save_table(summary_out, "summary.csv")
print(summary_tab)
