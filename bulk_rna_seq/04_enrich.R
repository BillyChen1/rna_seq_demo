### =============================================================================
### KEGG and GO Enrichment Analysis
### =============================================================================
### Pipeline step 04: Load DESeq2 results, perform KEGG pathway and GO term
###                     enrichment analysis for up- and down-regulated genes.
###
### Input:
###   - paths.output/deseq2/DEseq2_final_diffRes.Rdata  (from step 01)
###
### Output:
###   - paths.output/enrich/kegg_up.csv, kegg_down.csv
###   - paths.output/enrich/go_up.csv, go_down.csv
###   - Enrichment bar/dot plots saved as PNG and vector PDF files under paths.output/enrich/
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
library(clusterProfiler)
library(dplyr)
orgdb_name <- config$species$orgdb
if (!requireNamespace(orgdb_name, quietly = TRUE)) {
  stop("Organism annotation package is not installed: ", orgdb_name, call. = FALSE)
}
library(orgdb_name, character.only = TRUE)
orgdb <- getExportedValue(orgdb_name, orgdb_name)

# Unpack config
deseq2_dir    <- get_stage_output_dir(config, "deseq2", create = FALSE)
enrich_dir    <- get_stage_output_dir(config, "enrich")
log2FC_cutoff <- log(config$thresholds$log2FC, 2)
significance_setting <- get_significance_setting(config)
significance_metric  <- significance_setting$metric
significance_cutoff  <- significance_setting$cutoff
kegg_org      <- config$species$kegg_organism
enrichment_cfg <- config$enrichment

# Display each enrichment plot and save matching high-resolution PNG and vector PDF
save_enrichment_plot <- function(plot, filename, width = 10, height = 7, dpi = 300) {
  if (interactive()) print(plot)
  save_ggplot_pair(
    plot = plot,
    filename = file.path(enrich_dir, filename),
    width = width,
    height = height,
    dpi = dpi
  )
}

# Load differential expression results
check_files_exist(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))
load(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))

# =============================================================================
# Enrichment Analysis Functions
# =============================================================================

#' Perform KEGG pathway enrichment analysis
#'
#' @param diffgene DataFrame with 'symbol' column containing gene symbols.
#' @param org Organism KEGG code (e.g., "mmu" for mouse).
#' @param org_db Annotation database object (e.g., org.Mm.eg.db).
#' @return List with enrichResult object and readable data.frame.
perform_KEGG_analysis <- function(diffgene, org, org_db, pvalue_cutoff, qvalue_cutoff) {
  gene_names <- diffgene$symbol

  # Convert gene symbols to Entrez IDs
  gene <- bitr(
    gene_names,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  # KEGG enrichment; all terms passing the configured cutoffs are saved
  EGG <- enrichKEGG(
    gene = gene$ENTREZID,
    organism = org,
    pvalueCutoff = pvalue_cutoff,
    qvalueCutoff = qvalue_cutoff
  )

  # Convert to readable format with gene symbols instead of Entrez IDs
  symboldata <- setReadable(EGG, OrgDb = org_db, keyType = "ENTREZID")
  egg_df <- as.data.frame(symboldata)

  # Drop category/subcategory columns for cleaner output
  egg_df <- egg_df %>% dplyr::select(-c("category", "subcategory"))

  return(list(EGG = EGG, egg_df = egg_df))
}


#' Perform GO term enrichment analysis
#'
#' @param diffgene DataFrame with 'symbol' column containing gene symbols.
#' @param org_db Annotation database object.
#' @return List with enrichResult object and readable data.frame.
perform_GO_analysis <- function(diffgene, org_db, pvalue_cutoff, qvalue_cutoff) {
  gene_names <- diffgene$symbol

  # Convert gene symbols to Entrez IDs
  gene <- bitr(
    gene_names,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  # GO enrichment across all ontologies (BP, MF, CC)
  GO <- enrichGO(
    gene = gene$ENTREZID,
    OrgDb = org_db,
    keyType = "ENTREZID",
    ont = "ALL",
    pvalueCutoff = pvalue_cutoff,
    qvalueCutoff = qvalue_cutoff
  )

  # Convert to readable format
  symboldata <- setReadable(GO, OrgDb = org_db, keyType = "ENTREZID")
  go_df <- as.data.frame(symboldata)

  return(list(GO = GO, go_df = go_df))
}

# =============================================================================
# Extract up- and down-regulated genes using utility functions
# =============================================================================

diffgene_up <- get_direction_genes(
  diff_res,
  log2FC_cutoff,
  significance_cutoff,
  direction = "up",
  metric = significance_metric
)
diffgene_down <- get_direction_genes(
  diff_res,
  log2FC_cutoff,
  significance_cutoff,
  direction = "down",
  metric = significance_metric
)

cat("[04] Up genes:", nrow(diffgene_up), "| Down genes:", nrow(diffgene_down), "\n")

# =============================================================================
# KEGG Analysis
# =============================================================================
run_kegg <- function(diffgene) {
  prior <- Sys.getenv(c("http_proxy", "https_proxy"), unset = NA_character_)
  on.exit({
    Sys.unsetenv(names(prior)[is.na(prior)])
    if (any(!is.na(prior))) do.call(Sys.setenv, as.list(prior[!is.na(prior)]))
  })
  proxy <- enrichment_cfg$proxy_retry
  if (!is.null(proxy)) Sys.setenv(http_proxy = proxy, https_proxy = proxy)
  perform_KEGG_analysis(
    diffgene, kegg_org, orgdb,
    enrichment_cfg$kegg_pvalue, enrichment_cfg$kegg_qvalue
  )
}

result_up_kegg   <- run_kegg(diffgene_up)
result_down_kegg <- run_kegg(diffgene_down)

EGG_UP   <- result_up_kegg$EGG
egg_df_UP   <- result_up_kegg$egg_df
EGG_DOWN <- result_down_kegg$EGG
egg_df_DOWN <- result_down_kegg$egg_df

# =============================================================================
# GO Analysis
# =============================================================================

result_up_go <- perform_GO_analysis(
  diffgene_up, orgdb, enrichment_cfg$go_pvalue, enrichment_cfg$go_qvalue
)
result_down_go <- perform_GO_analysis(
  diffgene_down, orgdb, enrichment_cfg$go_pvalue, enrichment_cfg$go_qvalue
)

GO_UP   <- result_up_go$GO
go_df_UP   <- result_up_go$go_df
GO_DOWN <- result_down_go$GO
go_df_DOWN <- result_down_go$go_df

# =============================================================================
# Save results to CSV files
# =============================================================================

write.csv(egg_df_UP,   file = file.path(enrich_dir, "kegg_up.csv"),   row.names = FALSE)
write.csv(egg_df_DOWN, file = file.path(enrich_dir, "kegg_down.csv"), row.names = FALSE)
write.csv(go_df_UP,    file = file.path(enrich_dir, "go_up.csv"),    row.names = FALSE)
write.csv(go_df_DOWN,  file = file.path(enrich_dir, "go_down.csv"),  row.names = FALSE)

# =============================================================================
# Generate enrichment plots
# =============================================================================

n_cats <- config$plotting$show_categories

# KEGG bar and dot plots
p_kegg_up_bar <- barplot(EGG_UP, showCategory = n_cats)
save_enrichment_plot(p_kegg_up_bar, "kegg_up.png")
p_kegg_up_dot <- dotplot(EGG_UP, showCategory = n_cats)
save_enrichment_plot(p_kegg_up_dot, "kegg_up_dot.png")
p_kegg_down_bar <- barplot(EGG_DOWN, showCategory = n_cats)
save_enrichment_plot(p_kegg_down_bar, "kegg_down.png")
p_kegg_down_dot <- dotplot(EGG_DOWN, showCategory = n_cats)
save_enrichment_plot(p_kegg_down_dot, "kegg_down_dot.png")

# GO bar and dot plots
p_go_up_bar <- barplot(GO_UP, showCategory = n_cats)
save_enrichment_plot(p_go_up_bar, "go_up.png")
p_go_up_dot <- dotplot(GO_UP, showCategory = n_cats)
save_enrichment_plot(p_go_up_dot, "go_up_dot.png")
p_go_down_bar <- barplot(GO_DOWN, showCategory = n_cats)
save_enrichment_plot(p_go_down_bar, "go_down.png")
p_go_down_dot <- dotplot(GO_DOWN, showCategory = n_cats)
save_enrichment_plot(p_go_down_dot, "go_down_dot.png")

cat("[04] Enrichment analysis completed\n")
