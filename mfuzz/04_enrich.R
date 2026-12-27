# Keep the previous standalone entry, routing it through the same config and guards.
if (!exists("run_step", inherits = FALSE)) {
  local({
    sources <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
    script <- if (length(sources)) tail(sources, 1) else
      sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
    mfuzz_args <- c("--enrich-only", if (!length(sources)) commandArgs(trailingOnly = TRUE))
    source(file.path(dirname(script), "run_all.R"), local = TRUE)
  })
} else local({
  cfg <- config
  settings <- cfg$enrichment
  input <- file.path(out, "mfuzz_genes.csv")
  target <- file.path(dirname(input), "enrich")
  if (!file.exists(input)) stop("Missing ", input, ". Run the Mfuzz clustering step first.")
  genes <- read.csv(input, stringsAsFactors = FALSE, colClasses = c(symbol = "character"))
  stopifnot(nrow(genes) > 0, all(c("cluster","symbol","gene_id") %in% names(genes)),
            !anyDuplicated(genes$gene_id), !anyNA(genes$cluster),
            all(grepl("^[1-9][0-9]*$", genes$cluster)))
  groups <- split(genes$symbol, genes$cluster)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(cfg$species$orgdb, character.only = TRUE)
  })
  db <- cfg$species$orgdb
  top_n <- cfg$plotting$show_categories
  ids <- lapply(groups, function(symbols) {
    symbols <- unique(symbols[!is.na(symbols) & nzchar(symbols)])
    mapped <- clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = db)
    unique(mapped$ENTREZID)
  })
  if (any(lengths(ids) == 0)) stop("No mapped genes in cluster(s) ", paste(names(ids)[!lengths(ids)], collapse=", "))

  save_ggplot_pair <- function(plot, stem) {
    pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggplot2::ggsave(paste0(stem, ".png"), plot, width=10, height=7, dpi=300, bg="white")
    ggplot2::ggsave(paste0(stem, ".pdf"), plot, width=10, height=7, device=pdf_device, bg="white")
  }
  export_result <- function(fit, type, k) {
    stem <- file.path(target, paste0(type, "_cluster_", k))
    if (is.null(fit) || !nrow(as.data.frame(fit))) {
      # Preserve the same file structure without presenting stale plots as hits.
      cols <- c(if (type == "go") "ONTOLOGY", "ID","Description","GeneRatio","BgRatio",
                "RichFactor","FoldEnrichment","zScore","pvalue","p.adjust","qvalue","geneID","Count")
      tab <- as.data.frame(matrix(nrow=0, ncol=length(cols), dimnames=list(NULL, cols)))
      bar <- dot <- ggplot2::ggplot() + ggplot2::theme_void() +
        ggplot2::annotate("text", x=0, y=0, label=paste(toupper(type), "cluster", k, "- no terms returned"))
    } else {
      readable <- clusterProfiler::setReadable(fit, OrgDb=db, keyType="ENTREZID")
      tab <- as.data.frame(readable)
      if (type == "kegg") tab <- tab[, !names(tab) %in% c("category","subcategory"), drop=FALSE]
      bar <- graphics::barplot(fit, showCategory=top_n)
      dot <- clusterProfiler::dotplot(fit, showCategory=top_n)
    }
    write.csv(tab, paste0(stem, ".csv"), row.names=FALSE)
    save_ggplot_pair(bar, stem)
    save_ggplot_pair(dot, paste0(stem, "_dot"))
    message("[04] ", basename(stem), " | input: ", length(groups[[k]]),
            " | Entrez: ", length(ids[[k]]), " | terms: ", nrow(tab))
  }

  # Complete offline GO first. Use the database's default background.
  for (k in names(ids)) {
    fit <- clusterProfiler::enrichGO(gene=ids[[k]], OrgDb=db, keyType="ENTREZID",
                                    ont="ALL", pvalueCutoff=settings$go_pvalue,
                                    qvalueCutoff=settings$go_qvalue)
    export_result(fit, "go", k)
  }

  # Use existing proxy settings first. On a connection error retry with the
  # optional proxy and restore environment variables on exit.
  kegg <- function(entrez) clusterProfiler::enrichKEGG(
    gene=entrez, organism=cfg$species$kegg_organism, pvalueCutoff=settings$kegg_pvalue,
    qvalueCutoff=settings$kegg_qvalue)
  kegg_retry <- function(entrez) {
    prior <- Sys.getenv(c("http_proxy","https_proxy"), unset=NA_character_)
    on.exit({
      Sys.unsetenv(names(prior)[is.na(prior)])
      if (any(!is.na(prior))) do.call(Sys.setenv, as.list(prior[!is.na(prior)]))
    })
    Sys.setenv(http_proxy=settings$proxy_retry, https_proxy=settings$proxy_retry)
    kegg(entrez)
  }
  for (k in names(ids)) {
    fit <- tryCatch(kegg(ids[[k]]), error=function(e) {
      if (is.null(settings$proxy_retry) || !grepl("connection|URL|timeout|download|network|HTTP", conditionMessage(e),
                 ignore.case=TRUE)) stop(e)
      message("[04] KEGG request failed, retrying with the configured proxy.")
      kegg_retry(ids[[k]])
    })
    export_result(fit, "kegg", k)
  }
})
