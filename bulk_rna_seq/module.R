# Shared configuration, input and plotting helpers for the standalone bulk module.
# All paths are resolved from the YAML file, never from a parent project layout.

resolve_path <- function(path, base) {
  if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\|~)", path)) {
    path <- file.path(base, path)
  }
  path.expand(path)
}

read_config <- function(file) {
  file <- normalizePath(file, winslash = "/", mustWork = TRUE)
  lines <- readLines(file, encoding = "UTF-8", warn = FALSE)
  cfg <- yaml::yaml.load(paste(lines, collapse = "\n"), eval.expr = FALSE)
  if (!is.list(cfg)) stop("Configuration must be a YAML mapping: ", file, call. = FALSE)

  string <- function(x) {
    is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
  }
  number <- function(x, min, max = Inf, integer = FALSE) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x <= max &&
      (!integer || (x == floor(x) && x <= .Machine$integer.max))
  }
  check <- function(ok, name) {
    if (!ok) stop("Missing or invalid setting: ", name, call. = FALSE)
  }

  check(string(cfg$project), "project")
  for (key in c("samples", "quant_dir", "tx2gene", "output")) {
    check(string(cfg$paths[[key]]), paste0("paths.", key))
    cfg$paths[[key]] <- resolve_path(cfg$paths[[key]], dirname(file))
  }

  for (key in c("control", "control_desc", "treat", "treat_desc")) {
    check(string(cfg$groups[[key]]), paste0("groups.", key))
  }
  check(cfg$groups$control_desc != cfg$groups$treat_desc,
        "groups.control_desc and groups.treat_desc (must differ)")
  check(cfg$groups$control != cfg$groups$treat,
        "groups.control and groups.treat (must differ)")

  thresholds <- cfg$thresholds
  check(number(thresholds$log2FC, 1) && thresholds$log2FC > 1,
        "thresholds.log2FC")
  # Older configurations only define thresholds.pvalue and implicitly use it.
  if (is.null(thresholds$pvalue_type)) thresholds$pvalue_type <- "pvalue"
  check(string(thresholds$pvalue_type) &&
          thresholds$pvalue_type %in% c("pvalue", "padj"),
        "thresholds.pvalue_type")
  if (is.null(thresholds$padj) && thresholds$pvalue_type == "pvalue") {
    thresholds$padj <- thresholds$pvalue
  }
  for (key in c("pvalue", "padj")) {
    check(number(thresholds[[key]], 0, 1) && thresholds[[key]] > 0,
          paste0("thresholds.", key))
  }
  check(number(thresholds$low_expression, 0), "thresholds.low_expression")
  check(number(thresholds$min_replicates, 2, integer = TRUE),
        "thresholds.min_replicates")
  cfg$thresholds <- thresholds

  for (key in c("orgdb", "kegg_organism")) {
    check(string(cfg$species[[key]]), paste0("species.", key))
  }

  for (key in c("go_pvalue", "go_qvalue", "kegg_pvalue", "kegg_qvalue")) {
    check(number(cfg$enrichment[[key]], 0, 1), paste0("enrichment.", key))
  }
  check(is.logical(cfg$enrichment$proxy_enabled) &&
          length(cfg$enrichment$proxy_enabled) == 1L &&
          !is.na(cfg$enrichment$proxy_enabled),
        "enrichment.proxy_enabled")
  proxy <- cfg$enrichment$proxy_url
  check(is.null(proxy) || string(proxy), "enrichment.proxy_url")
  if (cfg$enrichment$proxy_enabled) {
    check(string(proxy), "enrichment.proxy_url")
  }

  # Existing configurations without an explicit switch keep GSEA enabled.
  if (is.null(cfg$gsea$enabled)) cfg$gsea$enabled <- TRUE
  check(is.logical(cfg$gsea$enabled) && length(cfg$gsea$enabled) == 1L &&
          !is.na(cfg$gsea$enabled), "gsea.enabled")
  if (cfg$gsea$enabled) {
    for (key in c("gene_id_column", "stat_column", "duplicate_policy")) {
      check(string(cfg$gsea$ranking[[key]]), paste0("gsea.ranking.", key))
    }
    check(cfg$gsea$ranking$duplicate_policy %in% c("max_abs", "mean", "median"),
          "gsea.ranking.duplicate_policy")
    source <- cfg$gsea$gene_sets$source
    check(string(source) && source %in% c("go", "gmt", "msigdbr"),
          "gsea.gene_sets.source")
    if (source == "go") {
      check(string(cfg$gsea$gene_sets$go$ontology) &&
              toupper(cfg$gsea$gene_sets$go$ontology) %in% c("BP", "MF", "CC"),
            "gsea.gene_sets.go.ontology")
    }
    if (source == "gmt") {
      gmt <- cfg$gsea$gene_sets$gmt$file
      check(string(gmt), "gsea.gene_sets.gmt.file")
      cfg$gsea$gene_sets$gmt$file <- resolve_path(gmt, dirname(file))
    }
    if (source == "msigdbr") {
      for (key in c("db_species", "species", "collection")) {
        check(string(cfg$gsea$gene_sets$msigdbr[[key]]),
              paste0("gsea.gene_sets.msigdbr.", key))
      }
    }
    p <- cfg$gsea$parameters
    check(number(p$min_size, 1, integer = TRUE), "gsea.parameters.min_size")
    check(number(p$max_size, 2, integer = TRUE) && p$max_size > p$min_size,
          "gsea.parameters.max_size")
    check(number(p$gsea_param, 0), "gsea.parameters.gsea_param")
    check(number(p$eps, 0), "gsea.parameters.eps")
    check(number(p$n_perm_simple, 1, integer = TRUE), "gsea.parameters.n_perm_simple")
    check(number(p$seed, 0, integer = TRUE), "gsea.parameters.seed")
    check(number(p$padj_cutoff, 0, 1), "gsea.parameters.padj_cutoff")
    check(number(p$top_n, 1, integer = TRUE), "gsea.parameters.top_n")
    check(number(p$enrichment_plots, 0, integer = TRUE),
          "gsea.parameters.enrichment_plots")
  }

  plotting <- cfg$plotting
  # Configurations created before clipped z-score heatmaps omit this setting.
  if (is.null(plotting$heatmap_z_limit)) plotting$heatmap_z_limit <- 2
  if (is.null(plotting$top_genes_show_symbols)) plotting$top_genes_show_symbols <- TRUE
  check(is.logical(plotting$top_genes_show_symbols) &&
          length(plotting$top_genes_show_symbols) == 1L &&
          !is.na(plotting$top_genes_show_symbols),
        "plotting.top_genes_show_symbols")
  for (key in c("heatmap_n_colors", "top_genes_heatmap", "show_categories",
                "heatmap_z_limit", "volcano_xlim", "volcano_ylim")) {
    minimum <- switch(key, heatmap_n_colors = 2, heatmap_z_limit = 0.1, 1)
    check(number(plotting[[key]], minimum,
                 integer = key %in% c("heatmap_n_colors", "top_genes_heatmap",
                                      "show_categories")),
          paste0("plotting.", key))
  }
  cfg$plotting <- plotting
  cfg
}

get_significance_setting <- function(config) {
  metric <- config$thresholds$pvalue_type
  if (!is.character(metric) || length(metric) != 1L || is.na(metric) ||
      !metric %in% c("pvalue", "padj")) {
    stop("Missing or invalid setting: thresholds.pvalue_type", call. = FALSE)
  }
  cutoff <- config$thresholds[[metric]]
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) ||
      cutoff <= 0 || cutoff > 1) {
    stop("Missing or invalid setting: thresholds.", metric, call. = FALSE)
  }
  list(metric = metric, cutoff = cutoff)
}

# Run one KEGG request through the configured proxy or directly, then restore
# the caller's proxy environment even if the request fails.
with_kegg_proxy <- function(enabled, proxy_url, expr) {
  if (!is.logical(enabled) || length(enabled) != 1L || is.na(enabled)) {
    stop("enabled must be TRUE or FALSE.", call. = FALSE)
  }
  proxy_vars <- c(
    "http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY",
    "all_proxy", "ALL_PROXY", "no_proxy", "NO_PROXY"
  )
  prior <- Sys.getenv(proxy_vars, unset = NA_character_)
  on.exit({
    absent <- is.na(prior)
    if (any(absent)) Sys.unsetenv(names(prior)[absent])
    if (any(!absent)) do.call(Sys.setenv, as.list(prior[!absent]))
  }, add = TRUE)

  if (enabled) {
    if (!is.character(proxy_url) || length(proxy_url) != 1L ||
        is.na(proxy_url) || !nzchar(trimws(proxy_url))) {
      stop("proxy_url must be a non-empty string when the proxy is enabled.",
           call. = FALSE)
    }
    # Remove fallback/bypass variables so KEGG uses exactly the configured proxy.
    Sys.unsetenv(c("all_proxy", "ALL_PROXY", "no_proxy", "NO_PROXY"))
    Sys.setenv(
      http_proxy = proxy_url,
      https_proxy = proxy_url,
      HTTP_PROXY = proxy_url,
      HTTPS_PROXY = proxy_url
    )
  } else {
    # Direct mode must not silently inherit a shell-level proxy.
    Sys.unsetenv(proxy_vars)
  }
  force(expr)
}

extract_config_arg <- function(args, module_dir) {
  config_file <- file.path(module_dir, "config.yml")
  index <- which(args == "--config")
  if (length(index)) {
    if (length(index) != 1L || index == length(args) ||
        startsWith(args[[index + 1L]], "--")) {
      stop("Use --config FILE once.", call. = FALSE)
    }
    config_file <- args[[index + 1L]]
    args <- args[-c(index, index + 1L)]
  }
  list(
    config_file = normalizePath(config_file, winslash = "/", mustWork = TRUE),
    args = args
  )
}

init_module <- function(module_dir, args = character()) {
  old_libs <- .libPaths()
  .libPaths(c(file.path(module_dir, "library"), old_libs))
  parsed <- extract_config_arg(args, module_dir)
  if (length(parsed$args)) {
    stop("Unknown argument(s): ", paste(parsed$args, collapse = " "), call. = FALSE)
  }
  list(config_file = parsed$config_file, config = read_config(parsed$config_file))
}

get_stage_output_dir <- function(config, stage, create = TRUE) {
  stages <- c("qc", "deseq2", "volcano", "heatmap", "enrich", "gsea")
  stage <- tolower(stage)
  if (length(stage) != 1L || !stage %in% stages) {
    stop("Unknown pipeline stage: ", paste(stage, collapse = ", "), call. = FALSE)
  }
  stage_dir <- file.path(sub("[/\\\\]+$", "", config$paths$output), stage)
  if (isTRUE(create) && !dir.exists(stage_dir)) {
    dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(stage_dir)) {
      stop("Cannot create output directory: ", stage_dir, call. = FALSE)
    }
  }
  stage_dir
}

read_samples <- function(config) {
  sheet <- read.csv(
    config$paths$samples,
    colClasses = "character",
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM",
    na.strings = character()
  )
  required <- c("sample", "group")
  if (!all(required %in% names(sheet)) || anyDuplicated(names(sheet)) || !nrow(sheet)) {
    stop("Sample sheet must contain sample and group columns and at least one row.",
         call. = FALSE)
  }
  if (anyNA(sheet$sample) || anyNA(sheet$group) ||
      any(!nzchar(sheet$sample)) || any(!nzchar(sheet$group)) ||
      anyDuplicated(tolower(sheet$sample)) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", sheet$sample))) {
    stop("Sample IDs must be non-empty, unique and use letters, digits, _, . or -.",
         call. = FALSE)
  }

  groups <- config$groups
  selected <- sheet$group %in% c(groups$control_desc, groups$treat_desc)
  sheet <- sheet[selected, , drop = FALSE]
  counts <- table(factor(sheet$group, levels = c(groups$control_desc, groups$treat_desc)))
  if (any(counts == 0L)) {
    stop("Sample sheet has no rows for configured group(s): ",
         paste(names(counts)[counts == 0L], collapse = ", "), call. = FALSE)
  }
  min_rep <- config$thresholds$min_replicates
  if (any(counts < min_rep)) {
    stop("Each selected group needs at least thresholds.min_replicates samples.",
         call. = FALSE)
  }

  files <- file.path(config$paths$quant_dir, sheet$sample, "quant.sf")
  if ("file" %in% names(sheet)) {
    custom <- !is.na(sheet$file) & nzchar(trimws(sheet$file))
    files[custom] <- vapply(
      sheet$file[custom],
      resolve_path,
      character(1),
      base = dirname(config$paths$samples),
      USE.NAMES = FALSE
    )
  }
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    stop("Required quantification file(s) not found:\n  ",
         paste(missing, collapse = "\n  "), call. = FALSE)
  }
  files <- normalizePath(files, winslash = "/", mustWork = TRUE)
  if (anyDuplicated(if (.Platform$OS.type == "windows") tolower(files) else files)) {
    stop("Multiple samples point to the same quantification file.", call. = FALSE)
  }

  internal <- ifelse(
    sheet$group == groups$treat_desc,
    groups$treat,
    groups$control
  )
  metadata <- data.frame(
    sample = sheet$sample,
    group = factor(internal, levels = c(groups$control, groups$treat)),
    row.names = sheet$sample,
    stringsAsFactors = FALSE
  )
  manifest <- data.frame(
    sample = sheet$sample,
    group = internal,
    desc = sheet$group,
    file = files,
    stringsAsFactors = FALSE
  )
  list(
    metadata = metadata,
    files = stats::setNames(files, sheet$sample),
    manifest = manifest
  )
}

read_tx_map <- function(path) {
  txmap <- read.csv(
    path,
    colClasses = "character",
    fileEncoding = "UTF-8-BOM",
    check.names = FALSE
  )
  if (ncol(txmap) < 2L || !nrow(txmap)) {
    stop("Expected a transcript-to-gene table with two columns: ", path,
         call. = FALSE)
  }
  txmap <- txmap[, 1:2, drop = FALSE]
  names(txmap) <- c("tx_id", "gene_id")
  if (anyNA(txmap) || any(!nzchar(txmap$tx_id)) || any(!nzchar(txmap$gene_id)) ||
      anyDuplicated(txmap$tx_id)) {
    stop("Missing IDs or duplicate transcript IDs in ", path, call. = FALSE)
  }
  txmap
}

read_pipeline_inputs <- function(config) {
  samples <- read_samples(config)
  txmap <- read_tx_map(config$paths$tx2gene)
  required <- c("Name", "Length", "EffectiveLength", "TPM", "NumReads")
  for (file in samples$files) {
    header <- names(read.delim(file, nrows = 0, check.names = FALSE))
    if (!identical(header, required)) {
      stop("Invalid Salmon header: ", file, call. = FALSE)
    }
  }
  md5 <- unname(tools::md5sum(samples$files))
  if (anyNA(md5)) stop("Cannot read one or more quantification files.", call. = FALSE)
  samples$manifest$md5 <- md5
  samples$txmap <- txmap
  samples
}

check_destination <- function(config) {
  out <- config$paths$output
  if (file.exists(out) && !dir.exists(out)) {
    stop("Configured output path is not a directory: ", out, call. = FALSE)
  }
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
    stop("Existing results protected. Choose a new paths.output directory: ", out,
         call. = FALSE)
  }
  invisible(out)
}

check_files_exist <- function(...) {
  files <- c(...)
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    stop("Required file(s) not found:\n  ", paste(missing, collapse = "\n  "),
         call. = FALSE)
  }
  invisible(NULL)
}

strip_gene_version <- function(gene_ids) gsub("\\.\\d+$", "", gene_ids)

passes_significance <- function(data, log2FC_cutoff, significance_cutoff,
                                metric = c("pvalue", "padj"),
                                direction = c("both", "up", "down")) {
  metric <- match.arg(metric)
  direction <- match.arg(direction)
  if (!"log2FoldChange" %in% names(data)) {
    stop("DE results are missing column: log2FoldChange", call. = FALSE)
  }
  if (!metric %in% names(data)) {
    stop("DE results are missing significance column: ", metric, call. = FALSE)
  }
  fc <- data$log2FoldChange
  value <- data[[metric]]
  if (!is.numeric(fc) || !is.numeric(value)) {
    stop("DE fold change and significance columns must be numeric.", call. = FALSE)
  }

  # Missing DESeq2 statistics (for example, an NA padj after independent
  # filtering) never count as significant for either metric.
  valid <- is.finite(fc) & is.finite(value)
  fc_pass <- switch(
    direction,
    both = abs(fc) > log2FC_cutoff,
    up = fc > log2FC_cutoff,
    down = fc < -log2FC_cutoff
  )
  valid & value < significance_cutoff & fc_pass
}

classify_significance <- function(data, log2FC_cutoff, significance_cutoff,
                                  metric = c("pvalue", "padj")) {
  metric <- match.arg(metric)
  up <- passes_significance(
    data, log2FC_cutoff, significance_cutoff, metric, direction = "up"
  )
  down <- passes_significance(
    data, log2FC_cutoff, significance_cutoff, metric, direction = "down"
  )
  signfc <- rep("NOT_SIGNIFICANT", nrow(data))
  signfc[up] <- "UP"
  signfc[down] <- "DOWN"
  as.factor(signfc)
}

heatmap_colors <- function(n = 50) {
  colorRampPalette(c("#0000FF", "white", "#FF0000"))(n)
}

build_annotation_col <- function(group, sample_names) {
  stopifnot(length(group) == length(sample_names))
  data.frame(group = group, row.names = sample_names)
}

filter_diff_genes <- function(diff_res, log2FC_cutoff, significance_cutoff,
                              direction = c("both", "up", "down"),
                              metric = c("pvalue", "padj")) {
  direction <- match.arg(direction)
  metric <- match.arg(metric)
  idx <- passes_significance(
    diff_res, log2FC_cutoff, significance_cutoff,
    metric = metric, direction = direction
  )
  diff_res[idx, , drop = FALSE]
}

get_direction_genes <- function(diff_res, log2FC_cutoff, significance_cutoff,
                                direction, metric = c("pvalue", "padj")) {
  direction <- match.arg(direction, c("up", "down"))
  metric <- match.arg(metric)
  out <- filter_diff_genes(
    diff_res, log2FC_cutoff, significance_cutoff,
    direction = direction, metric = metric
  )
  out[!is.na(out$symbol) & out$symbol != "", , drop = FALSE]
}

plot_output_paths <- function(filename) {
  if (!grepl("\\.(png|pdf)$", filename, ignore.case = TRUE)) {
    stop("Figure filename must end in .png or .pdf.", call. = FALSE)
  }
  stem <- sub("\\.(png|pdf)$", "", filename, ignore.case = TRUE)
  c(png = paste0(stem, ".png"), pdf = paste0(stem, ".pdf"))
}

save_ggplot_pair <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  paths <- plot_output_paths(filename)
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(
    filename = paths[["png"]], plot = plot, width = width, height = height,
    dpi = dpi, bg = "white"
  )
  ggplot2::ggsave(
    filename = paths[["pdf"]], plot = plot, width = width, height = height,
    bg = "white", device = pdf_device
  )
  invisible(paths)
}

save_base_plot_pair <- function(draw_fun, filename, width = 8, height = 6, dpi = 300) {
  paths <- plot_output_paths(filename)
  grDevices::png(
    filename = paths[["png"]], width = width, height = height,
    units = "in", res = dpi, bg = "white"
  )
  tryCatch(draw_fun(), finally = grDevices::dev.off())
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(
      filename = paths[["pdf"]], width = width, height = height,
      family = "sans", bg = "white"
    )
  } else {
    grDevices::pdf(
      file = paths[["pdf"]], width = width, height = height,
      family = "Helvetica", bg = "white", useDingbats = FALSE
    )
  }
  tryCatch(draw_fun(), finally = grDevices::dev.off())
  invisible(paths)
}
