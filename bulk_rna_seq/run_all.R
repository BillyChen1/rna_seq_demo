#!/usr/bin/env Rscript

# Standalone bulk RNA-seq runner. Usage:
#   Rscript run_all.R [--config FILE] [--check]
# Each analysis stage runs in a fresh R process. Results go to paths.output.
find_rscript <- function() {
  executable <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  candidate <- file.path(R.home("bin"), executable)
  if (file.exists(candidate)) {
    return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
  }
  candidate <- Sys.which("Rscript")
  if (nzchar(candidate)) return(unname(candidate))
  stop("Cannot find Rscript. Run this file from an R installation.", call. = FALSE)
}

show_log_tail <- function(log_file, n = 30L) {
  if (!file.exists(log_file)) return(invisible(NULL))
  lines <- readLines(log_file, warn = FALSE)
  if (!length(lines)) return(invisible(NULL))
  lines <- tail(lines, n)
  cat(sprintf("--- Last %d line(s) of %s ---\n", length(lines), log_file))
  cat(paste(lines, collapse = "\n"), "\n", sep = "")
}

local({
  sources <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  script <- if (length(sources)) tail(sources, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  module_dir <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
  args <- if (length(sources)) character() else commandArgs(trailingOnly = TRUE)
  if (length(sources) && exists("bulk_args", inherits = TRUE)) {
    args <- get("bulk_args", inherits = TRUE)
  }
  source(file.path(module_dir, "module.R"), local = TRUE, encoding = "UTF-8")
  parsed <- extract_config_arg(args, module_dir)
  args <- parsed$args
  if (length(args) > 1L || (length(args) && args != "--check")) {
    stop("Choose at most one mode: --check", call. = FALSE)
  }
  mode <- if (length(args)) args else "full"
  config_file <- parsed$config_file
  config <- read_config(config_file)

  pipeline_scripts <- c(
    "00_QualityCtr.R",
    "01_Desseq2.R",
    "02_volcano.R",
    "03_heatmap.R",
    "04_enrich.R"
  )
  if (config$gsea$enabled) pipeline_scripts <- c(pipeline_scripts, "05_gsea.R")
  pipeline_range <- sprintf("00 -> %02d", length(pipeline_scripts) - 1L)
  if (mode == "--check") {
    inputs <- read_pipeline_inputs(config)
    message("Project: ", config$project)
    message("Output: ", config$paths$output)
    message("Contrast: ", config$groups$treat_desc, " vs ", config$groups$control_desc)
    message(
      nrow(inputs$manifest), " selected samples (",
      paste(inputs$manifest$sample, collapse = ", "), "), ",
      nrow(inputs$txmap), " transcript IDs"
    )
    message("GSEA: ", if (config$gsea$enabled) "enabled" else "disabled")
    message("Input check passed. No analysis or output files created.")
  } else {
    rscript <- find_rscript()
    script_paths <- file.path(module_dir, pipeline_scripts)
    missing_scripts <- pipeline_scripts[!file.exists(script_paths)]
    if (length(missing_scripts)) {
      stop("Missing pipeline script(s): ", paste(missing_scripts, collapse = ", "),
           call. = FALSE)
    }
    check_destination(config)
    out <- config$paths$output
    stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    log_dir <- file.path(out, "logs", paste0("run_", stamp))
    suffix <- 1L
    while (dir.exists(log_dir)) {
      suffix <- suffix + 1L
      log_dir <- file.path(out, "logs", paste0("run_", stamp, "_", suffix))
    }
    if (!dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)) {
      stop("Cannot create log directory: ", log_dir, call. = FALSE)
    }
    cat("============================================================\n")
    cat("Bulk RNA-seq pipeline: ", pipeline_range, " (serial)\n", sep = "")
    cat("Project : ", config$project, "\n", sep = "")
    cat("Config  : ", config_file, "\n", sep = "")
    cat("Output  : ", out, "\n", sep = "")
    cat("Logs    : ", log_dir, "\n", sep = "")
    cat("============================================================\n")
    for (i in seq_along(pipeline_scripts)) {
      script <- pipeline_scripts[[i]]
      log_file <- file.path(log_dir, paste0(tools::file_path_sans_ext(script), ".log"))
      cat(sprintf("[%d/%d] %-20s ... ", i, length(pipeline_scripts), script))
      flush.console()
      start_time <- proc.time()[["elapsed"]]
      invoke_error <- NULL
      output <- tryCatch(
        suppressWarnings(system2(
          rscript,
          args = c("--no-save", "--no-restore", shQuote(script_paths[[i]]),
                   "--config", shQuote(config_file)),
          stdout = TRUE, stderr = TRUE
        )),
        error = function(e) {
          invoke_error <<- conditionMessage(e)
          character()
        }
      )
      elapsed <- proc.time()[["elapsed"]] - start_time
      status <- attr(output, "status")
      if (is.null(status)) status <- 0L
      status <- suppressWarnings(as.integer(status))
      if (length(status) != 1L || is.na(status)) status <- 1L
      writeLines(output, log_file, useBytes = TRUE)
      if (status != 0L) {
        cat(sprintf("FAILED (exit %d, %.1fs)\n", status, elapsed))
        if (!is.null(invoke_error)) cat("Launch error: ", invoke_error, "\n", sep = "")
        show_log_tail(log_file)
        cat("\nPipeline stopped at ", script, ".\nLogs: ", log_dir, "\n", sep = "")
        stop(sprintf("Bulk RNA-seq pipeline failed with exit status %d.", status),
             call. = FALSE)
      }
      cat(sprintf("OK (%.1fs)\n", elapsed))
    }
    cat(sprintf(
      "\nAll %d steps completed successfully.\nLogs: %s\n",
      length(pipeline_scripts), log_dir
    ))
  }
})
