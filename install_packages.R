# ==============================================================================
# RNA-seq Analysis Pipeline - Dependency Installation
# ==============================================================================
# Install dependencies for the bulk RNA-seq and standalone Mfuzz workflows.
# Re-running is safe: installed packages are skipped.
#
# Official repositories only:
#   CRAN:         https://cran.r-project.org
#   Bioconductor: https://bioconductor.org
#
# All downloads use the local HTTP/HTTPS proxy at http://127.0.0.1:7897 by
# default. There is no direct-connection fallback. To use a different proxy,
# set the RNA_SEQ_INSTALL_PROXY environment variable before running the script.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Configure official repositories
# ------------------------------------------------------------------------------
official_cran <- "https://cran.r-project.org"
official_bioc <- "https://bioconductor.org"
local_proxy <- Sys.getenv(
  "RNA_SEQ_INSTALL_PROXY",
  unset = "http://127.0.0.1:7897"
)

options(repos = c(CRAN = official_cran))
options(BioC_mirror = official_bioc)
options(download.file.method = "libcurl")
options(timeout = max(300, getOption("timeout", 60)))

# ------------------------------------------------------------------------------
# 2. Route all downloads through the local proxy (no direct fallback)
# ------------------------------------------------------------------------------
.probe_url <- function(url) {
  dest <- tempfile("r-install-probe-")
  on.exit(unlink(dest), add = TRUE)

  old_timeout <- getOption("timeout")
  options(timeout = 60)
  on.exit(options(timeout = old_timeout), add = TRUE)

  downloaded <- tryCatch(
    suppressWarnings(
      download.file(url, destfile = dest, method = "libcurl",
                    mode = "wb", quiet = TRUE)
    ),
    error = function(e) 1L
  )
  isTRUE(downloaded == 0L) && file.exists(dest) && file.info(dest)$size > 0
}

.official_repos_reachable <- function() {
  urls <- c(
    paste0(official_cran, "/src/contrib/PACKAGES.gz"),
    paste0(official_bioc, "/config.yaml")
  )
  all(vapply(urls, .probe_url, logical(1)))
}

if (!nzchar(local_proxy)) {
  stop(
    "RNA_SEQ_INSTALL_PROXY is empty; a local proxy URL is required.",
    call. = FALSE
  )
}

message("[network] Using local proxy: ", local_proxy)
Sys.setenv(
  http_proxy = local_proxy,
  https_proxy = local_proxy,
  HTTP_PROXY = local_proxy,
  HTTPS_PROXY = local_proxy
)

if (!.official_repos_reachable()) {
  stop(
    "Cannot reach the official CRAN or Bioconductor repositories through ",
    local_proxy, ". Make sure the proxy is running and supports HTTP/HTTPS.",
    call. = FALSE
  )
}
message("[network] Official repositories are reachable through the local proxy.")

# ------------------------------------------------------------------------------
# 3. Install BiocManager and validate the version-matched Bioconductor repo
# ------------------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = official_cran)
}
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  stop("BiocManager could not be installed from CRAN.", call. = FALSE)
}

options(BioC_mirror = official_bioc)
bioc_version <- tryCatch(
  as.character(BiocManager::version()),
  error = function(e) NA_character_
)
if (is.na(bioc_version)) {
  stop("BiocManager could not determine the matching Bioconductor version.",
       call. = FALSE)
}

bioc_urls <- c(
  paste0(official_bioc, "/packages/", bioc_version,
         "/bioc/src/contrib/PACKAGES.gz"),
  paste0(official_bioc, "/packages/", bioc_version,
         "/data/annotation/src/contrib/PACKAGES.gz")
)
if (!all(vapply(bioc_urls, .probe_url, logical(1)))) {
  stop("The official Bioconductor ", bioc_version,
       " package repositories are not reachable.", call. = FALSE)
}
message("[repos] CRAN: ", official_cran)
message("[repos] Bioconductor: ", official_bioc, " (", bioc_version, ")")

# ------------------------------------------------------------------------------
# 4. Package lists (CRAN and Bioconductor packages are kept separate)
# ------------------------------------------------------------------------------
cran_core <- c(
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
  "yaml",             # Config file parsing
  "e1071",            # Fuzzy c-means used by Mfuzz
  "venn",             # Three- and six-set overlap diagrams
  "export"            # Export graphs to PPT/PDF
)

bioc_core <- c(
  "tximport",         # Salmon quant import
  "DESeq2",           # Differential expression analysis
  "Biobase",          # ExpressionSet and expression matrices
  "tkWidgets",        # Imported by Mfuzz even for non-interactive runs
  "Mfuzz",            # Fuzzy clustering of group expression profiles
  "GO.db",            # GO annotation for per-cluster enrichment
  "clusterProfiler",  # Enrichment analysis
  "AnnotationDbi",    # Annotation mapping
  "org.Mm.eg.db",     # Mouse gene annotation
  "org.Hs.eg.db",     # Human gene annotation
  "enrichplot",       # Enrichment visualization
  "DOSE",             # Disease Ontology enrichment
  "GSEABase",         # Gene set enrichment
  "GSVA",             # Gene set variation analysis
  "limma",            # Linear models for RNA-seq
  "edgeR"             # Differential expression
)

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

# createKEGGdb is not available from CRAN or Bioconductor 3.21, so it is not
# included here. Every package listed below is available from Bioconductor 3.21.
bioc_extra <- c(
  "IRanges", "GenomeInfoDbData",
  "DO.db", "fgsea", "gridGraphics",
  "GEOquery", "hugene10sttranscriptcluster.db",
  "pathview", "BiocParallel",
  "impute", "hgu133plus2.db", "ensembldb",
  "AnnotationHub"
)

# The entire core is required for the pipeline to run.
critical <- unique(c(cran_core, bioc_core))

# ------------------------------------------------------------------------------
# 5. Install missing packages from their correct repository
# ------------------------------------------------------------------------------
.loadable_in_clean_r <- function(pkgs) {
  if (!length(pkgs)) {
    return(logical())
  }

  script <- tempfile(fileext = ".R")
  output <- tempfile(fileext = ".txt")
  on.exit(unlink(c(script, output)), add = TRUE)

  pkg_literals <- paste(sprintf('"%s"', pkgs), collapse = ", ")
  writeLines(c(
    sprintf("pkgs <- c(%s)", pkg_literals),
    "ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)",
    'cat(paste(ifelse(ok, "OK", "BROKEN"), collapse = "\\n"), "\\n", sep = "")'
  ), script)

  rscript <- file.path(
    R.home("bin"),
    if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  )
  status <- suppressWarnings(system2(
    rscript,
    c("--vanilla", shQuote(script)),
    stdout = output,
    stderr = FALSE
  ))
  result <- if (file.exists(output)) {
    readLines(output, warn = FALSE)
  } else {
    character()
  }

  if (!identical(as.integer(status), 0L) || length(result) != length(pkgs)) {
    stop("Could not check package loadability in a clean R process.",
         call. = FALSE)
  }
  result == "OK"
}

.missing_packages <- function(pkgs) {
  # Load tests run in a child R process so DLLs in the installer process are
  # never locked while install.packages() updates dependencies on Windows.
  pkgs[!.loadable_in_clean_r(pkgs)]
}

.install_group <- function(label, pkgs, installer) {
  todo <- .missing_packages(pkgs)
  if (!length(todo)) {
    message("[", label, "] All packages already installed.")
    return(invisible(NULL))
  }

  message("[", label, "] Installing ", length(todo), " package(s): ",
          paste(todo, collapse = ", "))
  tryCatch(
    installer(todo),
    error = function(e) {
      message("[", label, "] Installation error: ", conditionMessage(e))
    }
  )
  invisible(NULL)
}

.install_cran <- function(pkgs) {
  install.packages(pkgs, repos = official_cran)
}

.install_bioc <- function(pkgs) {
  BiocManager::install(pkgs, update = FALSE, ask = FALSE)
}

.install_group("CRAN core", cran_core, .install_cran)
.install_group("Bioconductor core", bioc_core, .install_bioc)
.install_group("CRAN extra", cran_extra, .install_cran)
.install_group("Bioconductor extra", bioc_extra, .install_bioc)

# ------------------------------------------------------------------------------
# 6. Verify every package can be loaded; fail loudly if anything is missing
# ------------------------------------------------------------------------------
# These capabilities come with R, not from CRAN or Bioconductor.
mfuzz_caps <- capabilities(c("tcltk", "cairo", "png"))
if (!all(mfuzz_caps)) {
  warning("Mfuzz clustering or graphics may fail. Missing R capabilities: ",
          paste(names(mfuzz_caps)[!mfuzz_caps], collapse = ", "), call. = FALSE)
}
all_packages <- unique(c(cran_core, bioc_core, cran_extra, bioc_extra))
loadable <- vapply(all_packages, requireNamespace, logical(1), quietly = TRUE)
missing <- all_packages[!loadable]

cat("\n--- Installation verification ---\n")
for (pkg in all_packages) {
  cat(sprintf("  %-36s %s\n", pkg, if (loadable[[pkg]]) "OK" else "MISSING"))
}

if (length(missing)) {
  stop(
    sprintf(
      "%d package(s) are still missing: %s",
      length(missing), paste(missing, collapse = ", ")
    ),
    call. = FALSE
  )
}

cat(sprintf(
  "\nInstallation complete: all %d packages are installed and loadable.\n",
  length(all_packages)
))
