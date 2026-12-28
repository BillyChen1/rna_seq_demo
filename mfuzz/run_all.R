# Rscript /path/to/mfuzz/run_all.R [--config FILE] [--check|--de-only|--plots-only|--enrich-only]
local({
  sources <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  script <- if (length(sources)) tail(sources, 1) else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  module_dir <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
  args <- if (length(sources)) character() else commandArgs(trailingOnly = TRUE)
  if (length(sources) && exists("mfuzz_args", inherits = TRUE)) args <- get("mfuzz_args", inherits = TRUE)
  config_file <- file.path(module_dir, "config.yml")
  index <- which(args == "--config")
  if (length(index)) {
    if (length(index) != 1 || index == length(args) || startsWith(args[index + 1L], "--"))
      stop("Use --config FILE once.")
    config_file <- args[index + 1L]
    args <- args[-c(index, index + 1L)]
  }
  modes <- c("--check", "--de-only", "--plots-only", "--enrich-only")
  if (length(args) > 1L || (length(args) && !args %in% modes))
    stop("Choose at most one mode: ", paste(modes, collapse = ", "))
  mode <- if (length(args)) args else "full"
  old_libs <- .libPaths()
  on.exit(.libPaths(old_libs), add = TRUE)
  .libPaths(c(file.path(module_dir, "library"), old_libs))
  run_step <- function(name) source(file.path(module_dir, name), local = parent.frame(),
                                    encoding = "UTF-8")
  run_step("module.R")
  config <- read_settings(config_file)
  methods <- selected_methods(config)
  stages <- config$stages
  contrasts_by_name <- make_contrasts(stages)
  comparisons <- names(contrasts_by_name)
  output_root <- config$paths$output
  message("Output root: ", output_root)
  message("Methods: ", paste(methods, collapse = ", "))
  if (mode != "--check") check_destinations(output_root, mode, methods)
  if (mode %in% c("--check", "full", "--de-only")) {
    inputs <- read_inputs(config)
    message(nrow(inputs$samples), " samples, ", nrow(inputs$txmap), " transcript IDs")
    if ("pairwise" %in% methods) {
      for (pair in comparisons) {
        meta <- pair_metadata(inputs$manifest, contrasts_by_name[[pair]])
        message("pairwise | ", pair, ": ", paste(meta$sample, collapse = ", "))
      }
    }
    if ("lrt" %in% methods) {
      message("lrt | all groups: ", paste(inputs$samples$name_list, collapse = ", "))
    }
  }
  if (mode == "--check") {
    message("Input check passed. No analysis or output files created.")
  } else {
    if (!dir.exists(output_root) && !dir.create(output_root, recursive = TRUE))
      stop("Cannot create output directory: ", output_root)
    for (method_name in methods) {
      out <- method_output_dir(output_root, method_name)
      if (!dir.exists(out) && !dir.create(out, recursive = TRUE))
        stop("Cannot create output directory: ", out)
      de_settings <- list(method = method_name,
                          differential = config$differential,
                          orgdb = config$species$orgdb)
      save_table <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
      if (mode %in% c("full", "--de-only")) run_step("01_deseq2.R")
      if (mode %in% c("full", "--plots-only")) {
        run_step("02_cluster.R")
        run_step("03_figures.R")
      }
      if (mode %in% c("full", "--enrich-only")) run_step("04_enrich.R")
      log_name <- switch(mode, "--plots-only" = "plot_session.txt",
                         "--enrich-only" = "enrich_session.txt", "session_info.txt")
      writeLines(capture.output(sessionInfo()), file.path(out, log_name))
    }
  }
})
