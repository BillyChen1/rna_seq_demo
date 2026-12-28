### =============================================================================
### Volcano Plot Visualization
### =============================================================================
### Pipeline step 02: Load DESeq2 results and generate volcano plots showing
###                     differential gene expression with significance coloring.
###
### Input:
###   - paths.output/deseq2/DEseq2_final_diffRes.Rdata  (from step 01)
###
### Output:
###   - Volcano plots saved as PNG and vector PDF files under paths.output/volcano/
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
library(ggplot2)
library(ggrepel)
library(export)

# Unpack config
deseq2_dir      <- get_stage_output_dir(config, "deseq2", create = FALSE)
volcano_dir     <- get_stage_output_dir(config, "volcano")
log2FC_cutoff   <- log(config$thresholds$log2FC, 2)  # log2(1.5) ≈ 0.585
significance_setting <- get_significance_setting(config)
significance_metric  <- significance_setting$metric
significance_cutoff  <- significance_setting$cutoff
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
if (!significance_metric %in% names(data)) {
  stop("DE results are missing configured significance column: ",
       significance_metric, call. = FALSE)
}
# Plot and threshold on the same metric selected in config.yml.
data$significance_value <- data[[significance_metric]]

# =============================================================================
# 1. Classify gene significance
# =============================================================================

data$significance <- classify_significance(
  data, log2FC_cutoff, significance_cutoff, metric = significance_metric
)

# =============================================================================
# 2. Basic volcano plot (log2FC vs -log10(selected metric))
# =============================================================================

p_volcano_basic <- ggplot(data = data,
       aes(x = log2FoldChange, y = -log10(significance_value),
           color = significance)) +
  geom_point(alpha = 0.8, size = 1) +
  theme_classic() +
  xlab("log2FoldChange") +
  ylab(paste0("-log10(", significance_metric, ")")) +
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

logFCcolor <- 3  # Label genes with |log2FC| >= 3 and selected metric below cutoff

p_volcano_enhanced <- ggplot(data = data,
       aes(x = log2FoldChange, y = -log10(significance_value),
           color = significance)) +
  geom_point(alpha = 0.8, size = 1.2) +
  scale_color_manual(values = c("UP" = "red",
                                 "NOT_SIGNIFICANT" = "grey50",
                                 "DOWN" = "blue4")) +
  labs(x = "log2 (fold change)",
       y = paste0("-log10(", significance_metric, ")")) +
  xlim(-volcano_xlim, volcano_xlim) +
  ylim(0, volcano_ylim) +
  theme(plot.title = element_text(hjust = 0.4)) +
  geom_hline(yintercept = -log10(significance_cutoff),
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
    data = subset(data, abs(log2FoldChange) >= logFCcolor &
                    !is.na(significance_value) &
                    significance_value < significance_cutoff),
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
    data = subset(data, abs(log2FoldChange) >= logFCcolor &
                    !is.na(significance_value) &
                    significance_value < significance_cutoff),
    alpha = 0.8, size = 3, col = "green4"
  ) +
  ggrepel::geom_text_repel(
    data = subset(data, abs(log2FoldChange) >= logFCcolor &
                    !is.na(significance_value) &
                    significance_value < significance_cutoff),
    aes(label = symbol),
    col = "black",
    alpha = 0.8
  )

save_volcano_plot(p_volcano_md, "volcano_md.png")

cat("[02] Volcano plots completed\n")
