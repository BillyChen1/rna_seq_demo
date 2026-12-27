### =============================================================================
### Volcano Plot Visualization
### =============================================================================
### Pipeline step 02: Load DESeq2 results and generate volcano plots showing
###                     differential gene expression with significance coloring.
###
### Input:
###   - output/{project}/deseq2/DEseq2_final_diffRes.Rdata  (from step 01)
###
### Output:
###   - Volcano plots saved as PNG and vector PDF files in output/{project}/volcano/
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
library(ggplot2)
library(ggrepel)
library(export)

# Load utility functions and project configuration
source("utils/utils.R")
config <- load_config()

# Unpack config
deseq2_dir      <- get_stage_output_dir(config, "deseq2", create = FALSE)
volcano_dir     <- get_stage_output_dir(config, "volcano")
log2FC_cutoff   <- log(config$thresholds$log2FC, 2)  # log2(1.5) ≈ 0.585
pvalue_cutoff   <- config$thresholds$pvalue
volcano_xlim    <- config$plotting$volcano_xlim
volcano_ylim    <- config$plotting$volcano_ylim

# Display each plot and save matching high-resolution PNG and vector PDF files
save_volcano_plot <- function(plot, filename, width = 8, height = 8, dpi = 300) {
  if (interactive()) print(plot)
  save_ggplot_pair(
    plot = plot,
    filename = file.path(volcano_dir, filename),
    width = width,
    height = height,
    dpi = dpi
  )
}

# Load differential expression results
check_files_exist(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))
load(file.path(deseq2_dir, "DEseq2_final_diffRes.Rdata"))

data <- diff_res

# =============================================================================
# 1. Classify gene significance
# =============================================================================

# Use utility function instead of inline ifelse chain
data$significance <- classify_significance(data, log2FC_cutoff, pvalue_cutoff)

# =============================================================================
# 2. Basic volcano plot (log2FC vs -log10(pvalue))
# =============================================================================

p_volcano_basic <- ggplot(data = data,
       aes(x = log2FoldChange, y = -log10(pvalue), color = significance)) +
  geom_point(alpha = 0.8, size = 1) +
  theme_classic() +
  xlab("log2FoldChange") +
  ylab("-log10pval") +
  xlim(-volcano_xlim, volcano_xlim) +
  ylim(0, volcano_ylim) +
  scale_colour_manual(values = c("UP" = "#e94234",
                                  "NOT_SIGNIFICANT" = "#b4b4d8",
                                  "DOWN" = "#1212dd")) +
  theme(legend.position = "none")

save_volcano_plot(p_volcano_basic, "volcano_basic.png")

# graph2ppt(file = file.path(volcano_dir, "figure.pdf"), append = TRUE,
#           height = 8, width = 8)

# =============================================================================
# 3. Enhanced volcano plot with labeled top genes
# =============================================================================

logFCcolor <- 3  # Label genes with |log2FC| >= 3 and pvalue < 0.05

p_volcano_enhanced <- ggplot(data = data,
       aes(x = log2FoldChange, y = -log10(pvalue), color = significance)) +
  geom_point(alpha = 0.8, size = 1.2) +
  scale_color_manual(values = c("UP" = "red",
                                 "NOT_SIGNIFICANT" = "grey50",
                                 "DOWN" = "blue4")) +
  labs(x = "log2 (fold change)", y = "-log10pval") +
  xlim(-volcano_xlim, volcano_xlim) +
  ylim(0, volcano_ylim) +
  theme(plot.title = element_text(hjust = 0.4)) +
  geom_hline(yintercept = -log10(pvalue_cutoff),
             lty = 4, lwd = 0.6, alpha = 0.8) +
  geom_vline(xintercept = c(-log2FC_cutoff, log2FC_cutoff),
             lty = 4, lwd = 0.6, alpha = 0.8) +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")) +
  theme(legend.position = "top") +
  ggrepel::geom_text_repel(
    data = subset(data, abs(log2FoldChange) >= logFCcolor & pvalue < pvalue_cutoff),
    aes(label = symbol),
    col = "black",
    alpha = 0.8
  )

save_volcano_plot(p_volcano_enhanced, "volcano_enhanced.png")

# graph2ppt(file = file.path(volcano_dir, "figure.pdf"), append = TRUE)

# =============================================================================
# 4. Mean expression vs log2FC plot (MD plot style)
# =============================================================================

p_volcano_md <- ggplot(data = data,
       aes(x = log2(baseMean), y = log2FoldChange, color = significance)) +
  geom_point(alpha = 0.8, size = 1.2) +
  scale_color_manual(values = c("UP" = "darkred",
                                 "NOT_SIGNIFICANT" = "grey50",
                                 "DOWN" = "royalblue4")) +
  labs(y = "log2 (Fold Change)", x = "log2 (Base Mean)") +
  theme(plot.title = element_text(hjust = 0.4)) +
  geom_hline(yintercept = c(log2FC_cutoff, -log2FC_cutoff),
             lty = 2, lwd = 1) +
  geom_hline(yintercept = 0, lwd = 1.2) +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")) +
  theme(legend.position = "top") +
  geom_point(
    data = subset(data, abs(log2FoldChange) >= logFCcolor & pvalue < pvalue_cutoff),
    alpha = 0.8, size = 3, col = "green4"
  ) +
  ggrepel::geom_text_repel(
    data = subset(data, abs(log2FoldChange) >= logFCcolor & pvalue < pvalue_cutoff),
    aes(label = symbol),
    col = "black",
    alpha = 0.8
  )

save_volcano_plot(p_volcano_md, "volcano_md.png")

cat("[02] Volcano plots completed\n")
