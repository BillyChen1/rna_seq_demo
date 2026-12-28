# Paths in YAML belong to that YAML file, even when launched from another folder.
resolve_path <- function(path, base) {
  if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\|~)", path))
    path <- file.path(base, path)
  path.expand(path)
}

read_settings <- function(file) {
  file <- normalizePath(file, winslash = "/", mustWork = TRUE)
  lines <- readLines(file, encoding = "UTF-8", warn = FALSE)
  cfg <- yaml::yaml.load(paste(lines, collapse = "\n"), eval.expr = FALSE)
  string <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
  number <- function(x, min, max = Inf, integer = FALSE) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x <= max &&
      (!integer || (x == floor(x) && x <= .Machine$integer.max))
  }
  check <- function(ok, name) {
    if (!ok) stop("Missing or invalid setting: ", name, call. = FALSE)
  }
  for (key in c("samples", "quant_dir", "tx2gene", "output", "bulk_reference")) {
    value <- cfg$paths[[key]]
    if (key == "bulk_reference" && is.null(value)) next
    check(string(value), paste0("paths.", key))
    cfg$paths[[key]] <- resolve_path(value, dirname(file))
  }
  s <- cfg$stages
  check(is.character(s) && length(s) == 3L && !anyNA(s) &&
        !anyDuplicated(tolower(s)) && all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", s)) &&
        !any(grepl("_vs_", s, fixed = TRUE)), "stages (three distinct labels)")
  for (key in c("orgdb", "kegg_organism"))
    check(string(cfg$species[[key]]), paste0("species.", key))
  d <- cfg$differential
  check(number(d$min_replicates, 2, integer = TRUE), "differential.min_replicates")
  check(number(d$min_count_per_sample, 0), "differential.min_count_per_sample")
  check(number(d$fold_change, 1), "differential.fold_change")
  # Existing configurations predate method selection and remain pairwise runs.
  if (is.null(d$method)) d$method <- "pairwise"
  check(string(d$method) && d$method %in% c("pairwise", "lrt", "both"),
        "differential.method")
  # Older configurations only define differential.pvalue and implicitly use it.
  if (is.null(d$pvalue_type)) d$pvalue_type <- "pvalue"
  check(string(d$pvalue_type) && d$pvalue_type %in% c("pvalue", "padj"),
        "differential.pvalue_type")
  if (is.null(d$padj) && d$pvalue_type == "pvalue") d$padj <- d$pvalue
  for (key in c("pvalue", "padj"))
    check(number(d[[key]], 0, 1) && d[[key]] > 0, paste0("differential.", key))
  cfg$differential <- d
  for (key in c("centers", "seed", "iter_max"))
    check(number(cfg$clustering[[key]], if (key == "seed") 0 else 2, integer = TRUE),
          paste0("clustering.", key))
  for (key in c("dataset", "title"))
    check(string(cfg$plotting[[key]]), paste0("plotting.", key))
  check(number(cfg$plotting$show_categories, 1, integer = TRUE), "plotting.show_categories")
  for (key in c("go_pvalue", "go_qvalue", "kegg_pvalue", "kegg_qvalue"))
    check(number(cfg$enrichment[[key]], 0, 1), paste0("enrichment.", key))
  check(is.logical(cfg$enrichment$proxy_enabled) &&
          length(cfg$enrichment$proxy_enabled) == 1L &&
          !is.na(cfg$enrichment$proxy_enabled),
        "enrichment.proxy_enabled")
  proxy <- cfg$enrichment$proxy_url
  check(is.null(proxy) || string(proxy), "enrichment.proxy_url")
  if (cfg$enrichment$proxy_enabled) {
    check(string(proxy), "enrichment.proxy_url")
  }
  cfg
}

get_significance_setting <- function(config) {
  metric <- config$differential$pvalue_type
  if (!is.character(metric) || length(metric) != 1L || is.na(metric) ||
      !metric %in% c("pvalue", "padj"))
    stop("Missing or invalid setting: differential.pvalue_type", call. = FALSE)
  cutoff <- config$differential[[metric]]
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) ||
      cutoff <= 0 || cutoff > 1)
    stop("Missing or invalid setting: differential.", metric, call. = FALSE)
  list(metric = metric, cutoff = cutoff)
}

selected_methods <- function(config) {
  method <- config$differential$method
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("pairwise", "lrt", "both"))
    stop("Missing or invalid setting: differential.method", call. = FALSE)
  if (method == "both") c("pairwise", "lrt") else method
}

method_output_dir <- function(root, method) file.path(root, method)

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

make_contrasts <- function(stages) {
  pairs <- combn(stages, 2, FUN = rev, simplify = FALSE)
  setNames(pairs, vapply(pairs, paste, character(1), collapse = "_vs_"))
}

read_inputs <- function(cfg) {
  paths <- cfg$paths
  sheet <- read.csv(paths$samples, colClasses = "character", check.names = FALSE,
                    fileEncoding = "UTF-8-BOM", na.strings = character())
  if (!all(c("sample", "group") %in% names(sheet)) || anyDuplicated(names(sheet)) ||
      !nrow(sheet) || anyNA(sheet$sample) || anyDuplicated(tolower(sheet$sample)) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", sheet$sample)))
    stop("Expected sample,group columns and unique sample IDs using letters, digits, _, . or -.")
  if (!setequal(sheet$group, cfg$stages) ||
      any(table(sheet$group) < cfg$differential$min_replicates))
    stop("Sample groups must match stages and meet differential.min_replicates.")
  files <- file.path(paths$quant_dir, sheet$sample, "quant.sf")
  if ("file" %in% names(sheet)) {
    custom <- which(!is.na(sheet$file) & nzchar(sheet$file))
    files[custom] <- vapply(sheet$file[custom], resolve_path, character(1),
                            base = dirname(paths$samples), USE.NAMES = FALSE)
  }
  files <- normalizePath(files, winslash = "/", mustWork = TRUE)
  if (anyDuplicated(if (.Platform$OS.type == "windows") tolower(files) else files))
    stop("Multiple samples point to the same quantification file.")
  required <- c("Name", "Length", "EffectiveLength", "TPM", "NumReads")
  for (file in files) {
    if (!identical(names(read.delim(file, nrows = 0)), required))
      stop("Invalid Salmon header: ", file)
  }
  txmap <- read.csv(paths$tx2gene, colClasses = "character", fileEncoding = "UTF-8-BOM")
  if (ncol(txmap) < 2 || !nrow(txmap)) stop("Expected a transcript-to-gene table with two columns.")
  txmap <- txmap[, 1:2]
  if (anyNA(txmap) || any(txmap == "") || anyDuplicated(txmap[[1]]))
    stop("Missing IDs or duplicate transcript IDs in ", paths$tx2gene)
  manifest <- data.frame(name_list = sheet$sample, desc = sheet$group, file = files,
                         md5 = unname(tools::md5sum(files)), stringsAsFactors = FALSE)
  if (anyNA(manifest$md5)) stop("Cannot read one or more quantification files.")
  samples <- manifest[order(match(manifest$desc, cfg$stages), manifest$name_list),
                      c("name_list", "desc")]
  rownames(samples) <- NULL
  list(manifest = manifest, samples = samples, txmap = txmap)
}

pair_metadata <- function(manifest, groups) {
  m <- manifest[manifest$desc %in% groups, ]
  group <- ifelse(m$desc == groups[1], "treat", "control")
  data.frame(sample = m$name_list, group = factor(group, levels = c("control", "treat")),
             row.names = m$name_list)
}

strip_gene_version <- function(ids) sub("\\.[0-9]+$", "", ids)

classify_direction <- function(tab, lfc, alpha, metric = c("pvalue", "padj")) {
  metric <- match.arg(metric)
  up <- passes_significance(tab, lfc, alpha, metric = metric, direction = "up")
  down <- passes_significance(tab, lfc, alpha, metric = metric, direction = "down")
  out <- rep("NOT_SIGNIFICANT", nrow(tab))
  out[up] <- "UP"
  out[down] <- "DOWN"
  out
}

passes_significance <- function(data, lfc, cutoff,
                                metric = c("pvalue", "padj"),
                                direction = c("both", "up", "down")) {
  metric <- match.arg(metric)
  direction <- match.arg(direction)
  if (!"log2FoldChange" %in% names(data))
    stop("DE results are missing column: log2FoldChange", call. = FALSE)
  if (!metric %in% names(data))
    stop("DE results are missing significance column: ", metric, call. = FALSE)
  fc <- data$log2FoldChange
  value <- data[[metric]]
  if (!is.numeric(fc) || !is.numeric(value))
    stop("DE fold change and significance columns must be numeric.", call. = FALSE)
  valid <- is.finite(fc) & is.finite(value)
  fc_pass <- switch(direction, both = abs(fc) > lfc, up = fc > lfc, down = fc < -lfc)
  valid & value < cutoff & fc_pass
}

# LRT has one omnibus test and no directional log2 fold change of its own.
# Apply the selected significance metric to the omnibus result and a separate
# effect-size guard to the largest absolute model-based pairwise contrast.
passes_lrt <- function(data, lfc, cutoff, metric = c("pvalue", "padj")) {
  metric <- match.arg(metric)
  if (!"max_abs_log2FC" %in% names(data))
    stop("LRT results are missing column: max_abs_log2FC", call. = FALSE)
  if (!metric %in% names(data))
    stop("LRT results are missing significance column: ", metric, call. = FALSE)
  value <- data[[metric]]
  effect <- data$max_abs_log2FC
  if (!is.numeric(value) || !is.numeric(effect))
    stop("LRT significance and effect columns must be numeric.", call. = FALSE)
  metric_pass <- is.finite(value) & value < cutoff
  effect_pass <- is.finite(effect) & effect > lfc
  list(
    passes_significance = metric_pass,
    passes_effect = effect_pass,
    selected = metric_pass & effect_pass
  )
}

# Each configured method owns a complete branch below the run root. Validate
# every target before starting so differential.method=both cannot fail only at branch two.
check_destinations <- function(root, mode, methods) {
  if (file.exists(root) && !dir.exists(root))
    stop("paths.output exists and is not a directory: ", root)
  if (dir.exists(root)) {
    entries <- list.files(root, all.files = TRUE, no.. = TRUE)
    unexpected <- setdiff(entries, c("pairwise", "lrt"))
    if (length(unexpected))
      stop("paths.output contains files outside method directories: ", root,
           ". Choose a new output root.")
  }
  for (method in methods) {
    out <- method_output_dir(root, method)
    if (mode == "--plots-only") {
      if (!file.exists(file.path(out, "de_input.rds"))) stop("Missing de_input.rds in ", out)
      files <- list.files(out, all.files = TRUE, no.. = TRUE)
      occupied <- any(grepl("^(venn|cluster_|mfuzz_|enrich|deg_union|union_sample_tpm|selected_sample_tpm|excluded_constant|summary[.]csv|plot_session|lrt_overview)", files))
    } else if (mode == "--enrich-only") {
      if (!file.exists(file.path(out, "mfuzz_genes.csv"))) stop("Missing mfuzz_genes.csv in ", out)
      occupied <- any(file.exists(file.path(out, c("enrich", "enrich_session.txt"))))
    } else {
      occupied <- file.exists(out) && (!dir.exists(out) ||
                   length(list.files(out, all.files = TRUE, no.. = TRUE)) > 0L)
    }
    if (occupied) stop("Existing results protected. Choose a new paths.output directory: ", root)
  }
  invisible(TRUE)
}

# The four reference shapes have a defined display order. Other fits retain model IDs.
display_order <- function(centers) {
  if (nrow(centers) != 4L) return(seq_len(nrow(centers)))
  templates <- rbind(c(-1,1,0), c(1,-1,0), c(-1,0,1), c(1,0,-1))
  perms <- as.matrix(expand.grid(rep(list(1:4), 4)))
  perms <- perms[apply(perms, 1, function(x) !anyDuplicated(x)), ]
  scores <- apply(perms, 1, function(p) sum(templates * centers[p, ]))
  perms[which.max(scores), ]
}
