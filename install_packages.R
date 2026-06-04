# ==============================================================================
# RNA-seq Analysis Pipeline — Dependency Installation
# ==============================================================================
# Run this script ONCE before running the pipeline (00 → 01 → 02 → 03 → 04).
# It installs all required CRAN and Bioconductor packages.
# Re-running is safe — already-installed packages will be skipped.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Configure mirrors
# ------------------------------------------------------------------------------
options("repos" = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")

# ------------------------------------------------------------------------------
# 2. Install BiocManager (required to install Bioconductor packages)
# ------------------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# ------------------------------------------------------------------------------
# 3. CRAN packages — core pipeline
# ------------------------------------------------------------------------------
cran_core <- c(
  "tximport",         # Salmon quant import
  "DESeq2",           # Differential expression analysis (also on Bioc)
  "dplyr",            # Data manipulation
  "tibble",           # Modern data frames
  "tidyr",            # Data reshaping
  "ggplot2",          # Plotting
  "ggrepel",          # Repel labels on volcano plots
  "pheatmap",         # Heatmaps
  "RColorBrewer",     # Color palettes
  "viridisLite",      # Viridis color scales
  "FactoMineR",       # PCA
  "factoextra",       # PCA visualization
  "clusterProfiler",  # Enrichment analysis
  "AnnotationDbi",    # Annotation mapping
  "yaml",             # Config file parsing
  "export"            # Export graphs to PPT/PDF
)

for (pkg in cran_core) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, update = FALSE, ask = FALSE)
}

# ------------------------------------------------------------------------------
# 4. Bioconductor packages — pipeline essentials
# ------------------------------------------------------------------------------
bioc_pipeline <- c(
  "org.Mm.eg.db",     # Mouse gene annotation (change for other species)
  "org.Hs.eg.db",     # Human gene annotation
  "enrichplot",       # Enrichment visualization
  "DOSE",             # Disease Ontology enrichment
  "GSEABase",         # Gene set enrichment
  "GSVA",             # Gene set variation analysis
  "limma",            # Linear models for microarray/RNA-seq
  "edgeR"             # Differential expression
)

for (pkg in bioc_pipeline) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
}

# ------------------------------------------------------------------------------
# 5. Additional CRAN packages (useful utilities, not in core pipeline)
# ------------------------------------------------------------------------------
cran_extra <- c(
  "stringr", "stringi", "data.table", "devtools", "ggfortify",
  "survival", "survminer", "glmnet", "ggpubr", "ggsignif",
  "cowplot", "xfun", "randomForest", "Hmisc", "jsonlite",
  "corrplot", "R.utils", "purrr", "future.apply", "rngtools",
  "bigmemory", "caret", "forcats", "GOplot", "ggupset",
  "XML", "png", "msigdbr", "table1", "ggExtra", "patchwork",
  "ggstatsplot", "dendextend", "NMF",
  "officer", "rvg", "flextable", "rgl", "stargazer"
)

for (pkg in cran_extra) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, update = FALSE, ask = FALSE)
}

# ------------------------------------------------------------------------------
# 6. Additional Bioconductor packages (extended analysis)
# ------------------------------------------------------------------------------
bioc_extra <- c(
  "Biobase", "IRanges", "GenomeInfoDbData",
  "DO.db", "GO.db", "fgsea", "gridGraphics",
  "GEOquery", "hugene10sttranscriptcluster.db",
  "pathview", "BiocParallel",
  "impute", "hgu133plus2.db", "ensembldb",
  "AnnotationHub", "createKEGGdb"
)

for (pkg in bioc_extra) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
}

# ------------------------------------------------------------------------------
# 7. Verification: check all pipeline-critical packages
# ------------------------------------------------------------------------------
critical <- c(
  "tximport", "DESeq2", "dplyr", "tibble", "tidyr",
  "ggplot2", "ggrepel", "pheatmap", "RColorBrewer",
  "FactoMineR", "factoextra", "clusterProfiler",
  "org.Mm.eg.db", "yaml", "export"
)

cat("\n--- Checking pipeline-critical packages ---\n")
for (pkg in critical) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  cat(sprintf("  %-22s %s\n", pkg, if (ok) "OK" else "MISSING"))
}

cat("\nInstallation complete.\n")
