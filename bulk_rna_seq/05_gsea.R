### =============================================================================
### Preranked Gene Set Enrichment Analysis (GSEA)
### =============================================================================
### Pipeline step 05: use Entrez IDs and the DESeq2 Wald statistic to run
### preranked GSEA. Gene sets can come from local mouse GO annotations, a custom
### Entrez GMT file, or MSigDB through msigdbr.
###
### Input:
###   - output/{project}/deseq2/DEseq2_final_diffRes.Rdata  (from step 01)
###   - config/config.yml: gsea section
###
### Output:
###   - output/{project}/gsea/gsea_entrez_ranking.csv
###   - output/{project}/gsea/gsea_results.csv, gsea_significant.csv
###   - output/{project}/gsea/gsea_results.Rdata
###   - output/{project}/gsea/gsea_top_pathways.png/.pdf
###   - output/{project}/gsea/gsea_enrichment_*.png/.pdf
###   - output/{project}/gsea/gsea_session_info.txt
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

suppressPackageStartupMessages({
  library(fgsea)
  library(ggplot2)
  library(AnnotationDbi)
  library(GO.db)
})

# Load utility functions and project configuration
source("utils/utils.R")
config <- load_config()

deseq2_dir <- get_stage_output_dir(config, "deseq2", create = FALSE)
gsea_dir   <- get_stage_output_dir(config, "gsea")
gsea_cfg   <- config$gsea

if (is.null(gsea_cfg)) {
  stop("Missing 'gsea' section in config/config.yml.", call. = FALSE)
}

# =============================================================================
# 1. Build a unique, finite Entrez-ID ranking from the existing DE results
# =============================================================================

build_entrez_ranking <- function(diff_res, gene_col, stat_col,
                                 duplicate_policy = "max_abs") {
  required <- c(gene_col, stat_col)
  missing_cols <- setdiff(required, colnames(diff_res))
  if (length(missing_cols) > 0) {
    stop(
      "DE result is missing column(s): ", paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  entrez <- trimws(as.character(diff_res[[gene_col]]))
  stat <- suppressWarnings(as.numeric(diff_res[[stat_col]]))
  valid <- !is.na(entrez) & nzchar(entrez) & is.finite(stat)

  if (!any(valid)) {
    stop("No finite Entrez-statistic pairs are available for GSEA.", call. = FALSE)
  }

  entrez <- entrez[valid]
  stat <- stat[valid]
  split_stat <- split(stat, entrez)

  duplicate_policy <- tolower(trimws(duplicate_policy))
  collapse_stat <- switch(
    duplicate_policy,
    max_abs = function(x) x[which.max(abs(x))],
    mean = function(x) mean(x),
    median = function(x) stats::median(x),
    stop(
      "Unsupported gsea.ranking.duplicate_policy: ", duplicate_policy,
      ". Use max_abs, mean, or median.",
      call. = FALSE
    )
  )

  collapsed <- vapply(split_stat, collapse_stat, numeric(1))
  source_counts <- vapply(split_stat, length, integer(1))
  ranked_stats <- stats::setNames(as.numeric(collapsed), names(collapsed))
  ranked_stats <- ranked_stats[order(ranked_stats, decreasing = TRUE)]

  ranking_table <- data.frame(
    entrez = names(ranked_stats),
    stat = unname(ranked_stats),
    n_source_records = unname(source_counts[names(ranked_stats)]),
    stringsAsFactors = FALSE
  )

  list(
    stats = ranked_stats,
    table = ranking_table,
    input_rows = nrow(diff_res),
    valid_rows = sum(valid),
    duplicate_entrez = sum(source_counts > 1)
  )
}

check_files_exist(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))
load(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))

ranking_cfg <- gsea_cfg$ranking
ranking <- build_entrez_ranking(
  diff_res = diff_res,
  gene_col = ranking_cfg$gene_id_column,
  stat_col = ranking_cfg$stat_column,
  duplicate_policy = ranking_cfg$duplicate_policy
)
ranked_stats <- ranking$stats
ranking_table <- ranking$table

cat(
  sprintf(
    "[05] Ranking: %d input rows -> %d finite records -> %d unique Entrez IDs\n",
    ranking$input_rows, ranking$valid_rows, length(ranked_stats)
  )
)
if (ranking$duplicate_entrez > 0) {
  cat(
    sprintf(
      "[05] Duplicate Entrez IDs collapsed with '%s': %d ID(s)\n",
      ranking_cfg$duplicate_policy, ranking$duplicate_entrez
    )
  )
}

# =============================================================================
# 2. Load gene sets and convert them to Entrez-ID pathway lists
# =============================================================================

get_go_metadata <- function(go_ids) {
  go_ids <- unique(as.character(go_ids))
  if (length(go_ids) == 0) {
    return(data.frame(
      GOID = character(), TERM = character(), ONTOLOGY = character(),
      stringsAsFactors = FALSE
    ))
  }

  info <- suppressMessages(
    AnnotationDbi::select(
      GO.db,
      keys = go_ids,
      columns = c("TERM", "ONTOLOGY"),
      keytype = "GOID"
    )
  )
  info[!duplicated(info$GOID), c("GOID", "TERM", "ONTOLOGY"), drop = FALSE]
}

load_go_entrez_pathways <- function(orgdb, ontology, term_ids, ranked_entrez,
                                    min_size, max_size) {
  ontology <- toupper(trimws(ontology))
  if (!ontology %in% c("BP", "MF", "CC")) {
    stop("gsea.gene_sets.go.ontology must be BP, MF, or CC.", call. = FALSE)
  }

  term_ids <- unlist(term_ids, use.names = FALSE)
  term_ids <- unique(trimws(as.character(term_ids)))
  term_ids <- term_ids[!is.na(term_ids) & nzchar(term_ids)]

  if (length(term_ids) > 0) {
    selected_info <- get_go_metadata(term_ids)
    invalid <- setdiff(term_ids, selected_info$GOID)
    if (length(invalid) > 0) {
      stop(
        "Invalid GO ID(s): ", paste(invalid, collapse = ", "),
        call. = FALSE
      )
    }

    wrong_ontology <- selected_info$GOID[selected_info$ONTOLOGY != ontology]
    if (length(wrong_ontology) > 0) {
      stop(
        "Selected GO ID(s) are not in ontology ", ontology, ": ",
        paste(wrong_ontology, collapse = ", "),
        call. = FALSE
      )
    }
  }

  # GOALL includes parent terms, matching the usual propagated GO GSEA universe.
  annotations <- suppressMessages(
    AnnotationDbi::select(
      orgdb,
      keys = ranked_entrez,
      columns = c("GOALL", "ONTOLOGYALL"),
      keytype = "ENTREZID"
    )
  )
  annotations <- annotations[
    !is.na(annotations$GOALL) &
      !is.na(annotations$ONTOLOGYALL) &
      annotations$ONTOLOGYALL == ontology,
    c("GOALL", "ENTREZID"),
    drop = FALSE
  ]
  annotations <- unique(annotations)

  if (length(term_ids) > 0) {
    annotations <- annotations[annotations$GOALL %in% term_ids, , drop = FALSE]
  }

  pathways <- split(
    as.character(annotations$ENTREZID),
    as.character(annotations$GOALL)
  )
  pathways <- lapply(pathways, unique)

  if (length(term_ids) > 0) {
    no_ranked_genes <- setdiff(term_ids, names(pathways))
    if (length(no_ranked_genes) > 0) {
      stop(
        "Selected GO term(s) have no genes in the ranked Entrez universe: ",
        paste(no_ranked_genes, collapse = ", "),
        call. = FALSE
      )
    }

    pathways <- pathways[term_ids]
    sizes <- lengths(pathways)
    out_of_range <- sizes < min_size | sizes > max_size
    if (any(out_of_range)) {
      stop(
        "Selected GO term(s) fall outside min_size/max_size [",
        min_size, ", ", max_size, "]: ",
        paste(
          sprintf("%s (%d genes)", names(sizes)[out_of_range], sizes[out_of_range]),
          collapse = ", "
        ),
        call. = FALSE
      )
    }
  }

  list(
    pathways = pathways,
    metadata = get_go_metadata(names(pathways)),
    description = sprintf("local OrgDb GO:%s", ontology)
  )
}

load_gmt_entrez_pathways <- function(gmt_file) {
  if (is.null(gmt_file) || !nzchar(trimws(gmt_file))) {
    stop(
      "gsea.gene_sets.gmt.file must be set when source is 'gmt'.",
      call. = FALSE
    )
  }
  check_files_exist(gmt_file)

  pathways <- fgsea::gmtPathways(gmt_file)
  pathways <- lapply(pathways, function(x) {
    x <- unique(trimws(as.character(x)))
    x[!is.na(x) & nzchar(x)]
  })

  list(
    pathways = pathways,
    metadata = data.frame(
      pathway = names(pathways), description = NA_character_, ontology = NA_character_,
      stringsAsFactors = FALSE
    ),
    description = paste("GMT file", gmt_file)
  )
}

load_msigdbr_entrez_pathways <- function(msig_cfg) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop(
      "Package 'msigdbr' is required when gsea.gene_sets.source is 'msigdbr'.",
      call. = FALSE
    )
  }

  msig_args <- list(
    db_species = msig_cfg$db_species,
    species = msig_cfg$species
  )
  if (!is.null(msig_cfg$collection) &&
      nzchar(trimws(as.character(msig_cfg$collection)))) {
    msig_args$collection <- msig_cfg$collection
  }
  if (!is.null(msig_cfg$subcollection) &&
      nzchar(trimws(as.character(msig_cfg$subcollection)))) {
    msig_args$subcollection <- msig_cfg$subcollection
  }

  msig_sets <- tryCatch(
    do.call(msigdbr::msigdbr, msig_args),
    error = function(e) {
      stop(
        "Could not load MSigDB gene sets. Check network/data access and ",
        "msigdbr settings. Original error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )

  set_col <- intersect(c("gs_name", "term", "pathway"), colnames(msig_sets))[1]
  id_col <- intersect(
    c("ncbi_gene", "entrez_gene", "entrez", "ENTREZID"),
    colnames(msig_sets)
  )[1]
  if (is.na(set_col) || is.na(id_col)) {
    stop(
      "msigdbr output does not expose a pathway column and an Entrez/NCBI gene column.",
      call. = FALSE
    )
  }

  keep <- !is.na(msig_sets[[set_col]]) & !is.na(msig_sets[[id_col]])
  sets_df <- data.frame(
    pathway = as.character(msig_sets[[set_col]][keep]),
    entrez = trimws(as.character(msig_sets[[id_col]][keep])),
    stringsAsFactors = FALSE
  )
  sets_df <- unique(sets_df[nzchar(sets_df$entrez), , drop = FALSE])
  pathways <- split(sets_df$entrez, sets_df$pathway)
  pathways <- lapply(pathways, unique)

  list(
    pathways = pathways,
    metadata = data.frame(
      pathway = names(pathways), description = NA_character_, ontology = NA_character_,
      stringsAsFactors = FALSE
    ),
    description = sprintf(
      "MSigDB db_species=%s, species=%s, collection=%s, subcollection=%s",
      msig_cfg$db_species, msig_cfg$species, msig_cfg$collection,
      ifelse(is.null(msig_cfg$subcollection), "", msig_cfg$subcollection)
    )
  )
}

param_cfg <- gsea_cfg$parameters
gene_sets_cfg <- gsea_cfg$gene_sets
source_type <- tolower(trimws(gene_sets_cfg$source))
min_size <- as.integer(param_cfg$min_size)
max_size <- as.integer(param_cfg$max_size)

if (is.na(min_size) || is.na(max_size) || min_size < 1 || max_size <= min_size) {
  stop("Invalid GSEA min_size/max_size settings.", call. = FALSE)
}

gene_sets <- switch(
  source_type,
  go = {
    orgdb_name <- config$species$orgdb
    if (!requireNamespace(orgdb_name, quietly = TRUE)) {
      stop("Organism annotation package is not installed: ", orgdb_name, call. = FALSE)
    }
    orgdb <- getExportedValue(orgdb_name, orgdb_name)
    go_cfg <- gene_sets_cfg$go
    load_go_entrez_pathways(
      orgdb = orgdb,
      ontology = go_cfg$ontology,
      term_ids = go_cfg$term_ids,
      ranked_entrez = names(ranked_stats),
      min_size = min_size,
      max_size = max_size
    )
  },
  gmt = load_gmt_entrez_pathways(gene_sets_cfg$gmt$file),
  msigdbr = load_msigdbr_entrez_pathways(gene_sets_cfg$msigdbr),
  stop(
    "Unsupported gsea.gene_sets.source: ", source_type,
    ". Use go, gmt, or msigdbr.",
    call. = FALSE
  )
)

pathways <- gene_sets$pathways
if (length(pathways) == 0) {
  stop("No gene sets were loaded from the configured source.", call. = FALSE)
}
if (is.null(names(pathways)) || any(!nzchar(names(pathways))) ||
    anyDuplicated(names(pathways))) {
  stop("Gene set names must be non-empty and unique.", call. = FALSE)
}

# Restrict every gene set to the ranked universe before applying size filters.
pathways <- lapply(pathways, function(x) {
  intersect(unique(as.character(x)), names(ranked_stats))
})
raw_sizes <- lengths(pathways)
keep_set <- raw_sizes >= min_size & raw_sizes <= max_size

cat(
  sprintf(
    "[05] Gene sets: %s | %d loaded | %d in size range [%d, %d]\n",
    gene_sets$description, length(pathways), sum(keep_set), min_size, max_size
  )
)

if (!any(keep_set)) {
  stop(
    "No gene sets overlap the ranked Entrez IDs within the configured size range.",
    call. = FALSE
  )
}
pathways <- pathways[keep_set]

# =============================================================================
# 3. Run preranked GSEA
# =============================================================================

set.seed(as.integer(param_cfg$seed))
gsea_res <- fgsea::fgsea(
  pathways = pathways,
  stats = ranked_stats,
  minSize = min_size,
  maxSize = max_size,
  gseaParam = as.numeric(param_cfg$gsea_param),
  eps = as.numeric(param_cfg$eps),
  nPermSimple = as.integer(param_cfg$n_perm_simple),
  scoreType = "std"
)
gsea_res <- as.data.frame(gsea_res)

if (nrow(gsea_res) == 0) {
  stop("fgsea returned no tested pathways.", call. = FALSE)
}

gsea_res$direction <- ifelse(gsea_res$NES >= 0, "Positive_NES", "Negative_NES")
gsea_res$significant <- !is.na(gsea_res$padj) &
  gsea_res$padj < as.numeric(param_cfg$padj_cutoff)

# Add human-readable GO metadata when GO annotations are used.
if (source_type == "go") {
  go_idx <- match(gsea_res$pathway, gene_sets$metadata$GOID)
  gsea_res$Description <- gene_sets$metadata$TERM[go_idx]
  gsea_res$Ontology <- gene_sets$metadata$ONTOLOGY[go_idx]
} else {
  source_idx <- match(gsea_res$pathway, gene_sets$metadata$pathway)
  gsea_res$Description <- gene_sets$metadata$description[source_idx]
  gsea_res$Ontology <- gene_sets$metadata$ontology[source_idx]
}

gsea_res <- gsea_res[
  order(gsea_res$padj, gsea_res$pval, -abs(gsea_res$NES), na.last = TRUE),
  ,
  drop = FALSE
]
rownames(gsea_res) <- NULL

gsea_export <- gsea_res
gsea_export$leadingEdge <- vapply(
  gsea_res$leadingEdge,
  function(x) paste(as.character(x), collapse = ";"),
  character(1)
)

write.csv(
  ranking_table,
  file = file.path(gsea_dir, "gsea_entrez_ranking.csv"),
  row.names = FALSE
)
write.csv(
  gsea_export,
  file = file.path(gsea_dir, "gsea_results.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  gsea_export[gsea_export$significant, , drop = FALSE],
  file = file.path(gsea_dir, "gsea_significant.csv"),
  row.names = FALSE,
  na = ""
)
save(
  ranked_stats,
  pathways,
  gsea_res,
  gsea_export,
  ranking_table,
  file = file.path(gsea_dir, "gsea_results.Rdata")
)

cat(
  sprintf(
    "[05] GSEA tested %d pathways; %d passed padj < %.3g\n",
    nrow(gsea_res), sum(gsea_res$significant), as.numeric(param_cfg$padj_cutoff)
  )
)

# =============================================================================
# 4. Export overview and enrichment plots
# =============================================================================

display_label <- function(pathway_id, description, max_chars = 72) {
  label <- ifelse(
    is.na(description) | !nzchar(description),
    pathway_id,
    paste0(pathway_id, " | ", description)
  )
  ifelse(
    nchar(label) > max_chars,
    paste0(substr(label, 1, max_chars - 3), "..."),
    label
  )
}

top_n <- min(as.integer(param_cfg$top_n), nrow(gsea_res))
top_df <- gsea_res[seq_len(top_n), , drop = FALSE]
top_labels <- display_label(
  top_df$pathway,
  top_df$Description
)
plot_labels <- paste0(sprintf("%02d  ", seq_len(top_n)), top_labels)
top_df$label <- factor(plot_labels, levels = rev(plot_labels))

p_overview <- ggplot2::ggplot(
  top_df,
  ggplot2::aes(x = NES, y = label)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  ggplot2::geom_segment(
    ggplot2::aes(x = 0, xend = NES, y = label, yend = label, color = direction),
    linewidth = 0.7,
    alpha = 0.55,
    show.legend = FALSE
  ) +
  ggplot2::geom_point(
    ggplot2::aes(size = size, fill = direction),
    shape = 21,
    color = "white",
    stroke = 0.5
  ) +
  ggplot2::scale_fill_manual(
    values = c(Positive_NES = "#D73027", Negative_NES = "#4575B4"),
    drop = FALSE,
    name = "Direction"
  ) +
  ggplot2::scale_size_area(max_size = 7, name = "Genes in set") +
  ggplot2::labs(
    title = "Top GSEA pathways",
    subtitle = sprintf(
      "Positive NES: higher in %s | Negative NES: lower in %s",
      config$groups$treat_desc, config$groups$treat_desc
    ),
    x = "Normalized enrichment score (NES)",
    y = NULL,
    fill = NULL
  ) +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "right",
    plot.title = ggplot2::element_text(face = "bold")
  )

save_ggplot_pair(
  plot = p_overview,
  filename = file.path(gsea_dir, "gsea_top_pathways.png"),
  width = 12,
  height = max(5, 0.55 * top_n + 2)
)

old_enrichment_plots <- c(
  Sys.glob(file.path(gsea_dir, "gsea_enrichment_*.png")),
  Sys.glob(file.path(gsea_dir, "gsea_enrichment_*.pdf"))
)
if (length(old_enrichment_plots) > 0) {
  unlink(old_enrichment_plots)
}

n_enrichment_plots <- min(as.integer(param_cfg$enrichment_plots), nrow(gsea_res))
for (i in seq_len(n_enrichment_plots)) {
  pathway_id <- gsea_res$pathway[i]
  label <- display_label(pathway_id, gsea_res$Description[i])
  wrapped_label <- paste(strwrap(label, width = 72), collapse = "\n")
  p_enrichment <- fgsea::plotEnrichment(
    pathway = pathways[[pathway_id]],
    stats = ranked_stats,
    gseaParam = as.numeric(param_cfg$gsea_param)
  ) +
    ggplot2::labs(
      title = wrapped_label,
      subtitle = sprintf(
        "NES = %.2f | p = %.2e | padj = %.2e",
        gsea_res$NES[i], gsea_res$pval[i], gsea_res$padj[i]
      ),
      x = "Gene rank (high to low DESeq2 Wald statistic)",
      y = "Enrichment score"
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 11, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9)
    )

  safe_id <- gsub("[^A-Za-z0-9_.-]+", "_", pathway_id)
  save_ggplot_pair(
    plot = p_enrichment,
    filename = file.path(
      gsea_dir,
      sprintf("gsea_enrichment_%02d_%s.png", i, safe_id)
    ),
    width = 9,
    height = 6
  )
}

writeLines(
  c(
    capture.output(sessionInfo()),
    "",
    paste("GSEA source:", gene_sets$description),
    paste("Ranking:", length(ranked_stats), "unique Entrez IDs"),
    paste("Parameters:", paste(capture.output(dput(param_cfg)), collapse = " "))
  ),
  con = file.path(gsea_dir, "gsea_session_info.txt")
)

cat(
  sprintf(
    "[05] Saved GSEA results and plots to %s (top %d pathways)\n",
    gsea_dir, top_n
  )
)
