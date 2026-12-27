### =============================================================================
### KEGG and GO Enrichment Analysis
### =============================================================================
### Pipeline step 04: Load DESeq2 results, perform KEGG pathway and GO term
###                     enrichment analysis for up- and down-regulated genes.
###
### Input:
###   - output/{project}/deseq2/DEseq2_final_diffRes.Rdata  (from step 01)
###
### Output:
###   - output/{project}/enrich/kegg_up.csv, kegg_down.csv
###   - output/{project}/enrich/go_up.csv, go_down.csv
###   - Enrichment bar/dot plots saved as PNG and vector PDF files in output/{project}/enrich/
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
library(clusterProfiler)
library(dplyr)
library(org.Mm.eg.db)

# Load utility functions and project configuration
source("utils/utils.R")
config <- load_config()

# Unpack config
deseq2_dir    <- get_stage_output_dir(config, "deseq2", create = FALSE)
enrich_dir    <- get_stage_output_dir(config, "enrich")
log2FC_cutoff <- log(config$thresholds$log2FC, 2)
pvalue_cutoff <- config$thresholds$pvalue
orgdb         <- config$species$orgdb
kegg_org      <- config$species$kegg_organism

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

diff_res <- na.omit(diff_res)

# =============================================================================
# Enrichment Analysis Functions
# =============================================================================

#' Perform KEGG pathway enrichment analysis
#'
#' @param diffgene DataFrame with 'symbol' column containing gene symbols.
#' @param org Organism KEGG code (e.g., "mmu" for mouse).
#' @param org_db Annotation database object (e.g., org.Mm.eg.db).
#' @return List with enrichResult object and readable data.frame.
perform_KEGG_analysis <- function(diffgene, org, org_db) {
  gene_names <- diffgene$symbol

  # Convert gene symbols to Entrez IDs
  gene <- bitr(
    gene_names,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  # KEGG enrichment with conservative thresholds (all results saved)
  EGG <- enrichKEGG(
    gene = gene$ENTREZID,
    organism = org,
    pvalueCutoff = 1.0,
    qvalueCutoff = 1.0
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
perform_GO_analysis <- function(diffgene, org_db) {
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
    pvalueCutoff = 1.0
  )

  # Convert to readable format
  symboldata <- setReadable(GO, OrgDb = org_db, keyType = "ENTREZID")
  go_df <- as.data.frame(symboldata)

  return(list(GO = GO, go_df = go_df))
}

# =============================================================================
# Extract up- and down-regulated genes using utility functions
# =============================================================================

diffgene_up <- get_direction_genes(diff_res, log2FC_cutoff, pvalue_cutoff, "up")
diffgene_down <- get_direction_genes(diff_res, log2FC_cutoff, pvalue_cutoff, "down")

cat("[04] Up genes:", nrow(diffgene_up), "| Down genes:", nrow(diffgene_down), "\n")

# Load annotation database
# library(orgdb)

# =============================================================================
# KEGG Analysis
# =============================================================================
Sys.setenv(http_proxy  = "http://127.0.0.1:7897")
Sys.setenv(https_proxy  = "http://127.0.0.1:7897")

result_up_kegg   <- perform_KEGG_analysis(diffgene_up, kegg_org, orgdb)
result_down_kegg <- perform_KEGG_analysis(diffgene_down, kegg_org, orgdb)

EGG_UP   <- result_up_kegg$EGG
egg_df_UP   <- result_up_kegg$egg_df
EGG_DOWN <- result_down_kegg$EGG
egg_df_DOWN <- result_down_kegg$egg_df

# =============================================================================
# GO Analysis
# =============================================================================

result_up_go   <- perform_GO_analysis(diffgene_up, orgdb)
result_down_go <- perform_GO_analysis(diffgene_down, orgdb)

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
