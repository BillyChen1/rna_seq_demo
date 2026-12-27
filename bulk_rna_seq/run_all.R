#!/usr/bin/env Rscript

# =============================================================================
# Run the complete RNA-seq pipeline in order: 00 -> 05
# =============================================================================
# Usage (from any directory, if Rscript is on PATH):
#   Rscript /path/to/bulk_rna_seq/run_all.R
#
# Or from an RStudio console in the project:
#   source("bulk_rna_seq/run_all.R")
#
# Each stage runs in a fresh R process so objects and options from one stage do
# not affect the next. The runner stops at the first failing stage and writes
# separate logs under output/logs/run_<timestamp>/. Analysis results are
# written to output/<project>/{qc,deseq2,volcano,heatmap,enrich,gsea}/.
# =============================================================================

pipeline_scripts <- c(
  "00_QualityCtr.R",
  "01_Desseq2.R",
  "02_volcano.R",
  "03_heatmap.R",
  "04_enrich.R",
  "05_gsea.R"
)


get_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)

  if (length(file_arg) > 0L) {
    script_path <- sub("^--file=", "", file_arg[[1L]])
    script_dir <- dirname(
      normalizePath(script_path, winslash = "/", mustWork = TRUE)
    )
  } else {
    # When sourced from RStudio, use the sourced file's directory if available.
    sourced_file <- tryCatch(
      get("ofile", envir = parent.frame(), inherits = TRUE),
      error = function(e) NULL
    )
    if (is.character(sourced_file) && length(sourced_file) == 1L &&
        nzchar(sourced_file)) {
      script_dir <- dirname(
        normalizePath(sourced_file, winslash = "/", mustWork = TRUE)
      )
    } else {
      script_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
    }
  }

  candidates <- unique(c(dirname(script_dir), script_dir, getwd()))
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "config", "config.yml")) &&
        dir.exists(file.path(candidate, "bulk_rna_seq"))) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }

  stop(
    "Cannot locate the project root containing bulk_rna_seq/ and config/config.yml.",
    call. = FALSE
  )
}


find_rscript <- function() {
  executable <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  candidate <- file.path(R.home("bin"), executable)

  if (file.exists(candidate)) {
    return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
  }

  candidate <- Sys.which("Rscript")
  if (nzchar(candidate)) {
    return(unname(candidate))
  }

  stop("Cannot find Rscript. Run this file from an R installation.", call. = FALSE)
}


show_log_tail <- function(log_file, n = 30L) {
  if (!file.exists(log_file)) {
    return(invisible(NULL))
  }

  lines <- readLines(log_file, warn = FALSE)
  if (length(lines) == 0L) {
    return(invisible(NULL))
  }

  lines <- tail(lines, n)
  cat(sprintf("--- Last %d line(s) of %s ---\n", length(lines), log_file))
  cat(paste(lines, collapse = "\n"), "\n", sep = "")
}


run_pipeline <- function() {
  project_root <- get_project_root()
  rscript <- find_rscript()

  script_paths <- file.path(project_root, "bulk_rna_seq", pipeline_scripts)
  missing_scripts <- pipeline_scripts[!file.exists(script_paths)]
  if (length(missing_scripts) > 0L) {
    stop(
      sprintf(
        "Missing pipeline script(s) in %s: %s",
        project_root,
        paste(missing_scripts, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Pipeline scripts use paths relative to the project root.
  old_wd <- setwd(project_root)
  on.exit(setwd(old_wd), add = TRUE)

  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  log_dir <- file.path(project_root, "output", "logs", paste0("run_", stamp))
  suffix <- 1L
  while (dir.exists(log_dir)) {
    suffix <- suffix + 1L
    log_dir <- file.path(
      project_root, "output", "logs", paste0("run_", stamp, "_", suffix)
    )
  }

  if (!dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop(sprintf("Cannot create log directory: %s", log_dir), call. = FALSE)
  }

  cat("============================================================\n")
  cat("RNA-seq pipeline: 00 -> 05 (serial)\n")
  cat("Project : ", project_root, "\n", sep = "")
  cat("Logs    : ", log_dir, "\n", sep = "")
  cat("============================================================\n")

  for (i in seq_along(pipeline_scripts)) {
    script <- pipeline_scripts[[i]]
    script_path <- script_paths[[i]]
    log_file <- file.path(
      log_dir,
      paste0(tools::file_path_sans_ext(script), ".log")
    )

    cat(sprintf("[%d/%d] %-20s ... ", i, length(pipeline_scripts), script))
    flush.console()

    start_time <- proc.time()[["elapsed"]]
    invoke_error <- NULL
    # Capture through a pipe so stdout and stderr are recorded even on Windows
    # terminals where Rscript ignores a redirected output file.
    output <- tryCatch(
      suppressWarnings(
        system2(
          rscript,
          args = c("--no-save", "--no-restore", shQuote(script_path)),
          stdout = TRUE,
          stderr = TRUE
        )
      ),
      error = function(e) {
        invoke_error <<- conditionMessage(e)
        character()
      }
    )
    elapsed <- proc.time()[["elapsed"]] - start_time

    exit_status <- attr(output, "status")
    if (is.null(exit_status)) {
      exit_status <- 0L
    }
    exit_status <- suppressWarnings(as.integer(exit_status))
    if (length(exit_status) != 1L || is.na(exit_status)) {
      exit_status <- 1L
    }

    writeLines(output, log_file, useBytes = TRUE)

    if (exit_status != 0L) {
      cat(sprintf("FAILED (exit %d, %.1fs)\n", exit_status, elapsed))
      if (!is.null(invoke_error)) {
        cat("Launch error: ", invoke_error, "\n", sep = "")
      }
      show_log_tail(log_file)
      cat("\nPipeline stopped at ", script, ".\n", sep = "")
      cat("Logs: ", log_dir, "\n", sep = "")
      return(exit_status)
    }

    cat(sprintf("OK (%.1fs)\n", elapsed))
  }

  cat("\nAll 6 steps completed successfully.\n")
  cat("Logs: ", log_dir, "\n", sep = "")
  return(0L)
}


pipeline_status <- run_pipeline()
if (pipeline_status != 0L) {
  stop(
    sprintf("RNA-seq pipeline failed with exit status %d.", pipeline_status),
    call. = FALSE
  )
}
