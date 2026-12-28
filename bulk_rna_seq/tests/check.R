# Offline interface tests. No biological data or analysis packages are needed.
args <- commandArgs(FALSE)
here <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
module <- dirname(dirname(here))
for (file in list.files(module, pattern = "[.]R$", full.names = TRUE)) invisible(parse(file))
source(file.path(module, "module.R"))

expect_error <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) {
    stop("Expected '", pattern, "', got '", msg, "'")
  }
}

# Isolated copy: only the real launcher and module helpers are present.
box <- tempfile("isolated bulk module ")
dir.create(box)
stopifnot(all(file.copy(file.path(module, c("run_all.R", "module.R")), box)))
case <- file.path(box, "my project")
dir.create(case)
config_file <- file.path(case, "custom.yml")
lines <- readLines(file.path(module, "config.yml"), encoding = "UTF-8")
lines <- sub('^  samples:.*$', '  samples: "samples.csv"', lines)
lines <- sub('^  quant_dir:.*$', '  quant_dir: "quant"', lines)
lines <- sub('^  tx2gene:.*$', '  tx2gene: "tx2gene.csv"', lines)
lines <- sub('^  output:.*$', '  output: "runs/default"', lines)
lines <- sub('^  control_desc:.*$', '  control_desc: "ctrl"', lines)
lines <- sub('^  treat_desc:.*$', '  treat_desc: "case"', lines)
lines <- sub('^  enabled:.*$', '  enabled: true', lines)
lines <- sub('^  top_genes_heatmap:.*$', '  top_genes_heatmap: 20', lines)
lines <- sub('^  top_genes_show_symbols:.*$', '  top_genes_show_symbols: true', lines)
writeLines(lines, config_file, useBytes = TRUE)

cfg <- read_config(config_file)
stopifnot(normalizePath(cfg$paths$samples, winslash = "/", mustWork = FALSE) ==
            normalizePath(file.path(case, "samples.csv"), winslash = "/", mustWork = FALSE),
          cfg$groups$control_desc == "ctrl", cfg$groups$treat_desc == "case")

# Defaults and the pvalue/padj selection interface.
stopifnot(
  identical(get_significance_setting(cfg), list(metric = "padj", cutoff = 0.05)),
  cfg$thresholds$pvalue == 0.05,
  cfg$thresholds$padj == 0.05,
  cfg$enrichment$go_pvalue == 0.05,
  cfg$enrichment$go_qvalue == 0.2,
  cfg$enrichment$kegg_pvalue == 0.05,
  cfg$enrichment$kegg_qvalue == 0.2,
  isTRUE(cfg$enrichment$proxy_enabled),
  identical(cfg$enrichment$proxy_url, "http://127.0.0.1:7897"),
  isTRUE(cfg$gsea$enabled),
  cfg$gsea$parameters$padj_cutoff == 0.05,
  cfg$plotting$heatmap_z_limit == 2,
  cfg$plotting$top_genes_heatmap == 20,
  isTRUE(cfg$plotting$top_genes_show_symbols)
)

write_case_config <- function(name, x) {
  path <- file.path(case, name)
  writeLines(x, path, useBytes = TRUE)
  path
}

raw_cfg <- read_config(write_case_config(
  "raw.yml", sub('^  pvalue_type:.*$', '  pvalue_type: "pvalue"', lines)
))
stopifnot(identical(get_significance_setting(raw_cfg), list(metric = "pvalue", cutoff = 0.05)))

custom_cfg <- read_config(write_case_config(
  "custom-thresholds.yml",
  sub('^  padj:.*$', '  padj: 0.1', lines)
))
stopifnot(identical(get_significance_setting(custom_cfg), list(metric = "padj", cutoff = 0.1)))

expect_error(
  read_config(write_case_config(
    "bad-metric.yml",
    sub('^  pvalue_type:.*$', '  pvalue_type: "fdr"', lines)
  )),
  "thresholds.pvalue_type"
)
expect_error(
  read_config(write_case_config(
    "bad-padj.yml",
    sub('^  padj:.*$', '  padj: 0', lines)
  )),
  "thresholds.padj"
)
direct_cfg <- read_config(write_case_config(
  "direct-kegg.yml",
  sub('^  proxy_enabled:.*$', '  proxy_enabled: false', lines)
))
stopifnot(!direct_cfg$enrichment$proxy_enabled)
direct_null_cfg <- read_config(write_case_config(
  "direct-kegg-null-url.yml",
  sub('^  proxy_url:.*$', '  proxy_url: null',
      sub('^  proxy_enabled:.*$', '  proxy_enabled: false', lines))
))
stopifnot(is.null(direct_null_cfg$enrichment$proxy_url))
expect_error(
  read_config(write_case_config(
    "bad-proxy-switch.yml",
    sub('^  proxy_enabled:.*$', '  proxy_enabled: "sometimes"', lines)
  )),
  "enrichment.proxy_enabled"
)
expect_error(
  read_config(write_case_config(
    "missing-proxy-url.yml",
    sub('^  proxy_url:.*$', '  proxy_url: null', lines)
  )),
  "enrichment.proxy_url"
)

# KEGG proxy mode sets exactly the configured route, direct mode clears
# inherited proxies, and both restore the caller's environment afterwards.
proxy_vars <- c(
  "http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY",
  "all_proxy", "ALL_PROXY", "no_proxy", "NO_PROXY"
)
proxy_state <- function() Sys.getenv(proxy_vars, unset = NA_character_)
prior_proxy_state <- proxy_state()
test_proxy_url <- "http://127.0.0.1:17897"
proxied_state <- with_kegg_proxy(TRUE, test_proxy_url, proxy_state())
stopifnot(
  all(proxied_state[c("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY")] ==
        test_proxy_url),
  all(is.na(proxied_state[c("all_proxy", "ALL_PROXY", "no_proxy", "NO_PROXY")])),
  identical(proxy_state(), prior_proxy_state)
)
direct_state <- with_kegg_proxy(FALSE, NULL, proxy_state())
stopifnot(all(is.na(direct_state)), identical(proxy_state(), prior_proxy_state))
expect_error(
  with_kegg_proxy(FALSE, NULL, stop("expected request failure", call. = FALSE)),
  "expected request failure"
)
stopifnot(identical(proxy_state(), prior_proxy_state))

legacy_cfg <- read_config(write_case_config(
  "legacy.yml",
  lines[!grepl('^  (pvalue_type|padj):', lines)]
))
stopifnot(
  identical(get_significance_setting(legacy_cfg), list(metric = "pvalue", cutoff = 0.05)),
  legacy_cfg$thresholds$padj == legacy_cfg$thresholds$pvalue
)
legacy_plot_cfg <- read_config(write_case_config(
  "legacy-plot.yml",
  lines[!grepl('^  (heatmap_z_limit|top_genes_show_symbols):', lines)]
))
stopifnot(
  legacy_plot_cfg$plotting$heatmap_z_limit == 2,
  isTRUE(legacy_plot_cfg$plotting$top_genes_show_symbols)
)
no_symbols_cfg <- read_config(write_case_config(
  "no-heatmap-symbols.yml",
  sub('^  top_genes_show_symbols:.*$', '  top_genes_show_symbols: false', lines)
))
stopifnot(!no_symbols_cfg$plotting$top_genes_show_symbols)
expect_error(
  read_config(write_case_config(
    "bad-heatmap-symbols.yml",
    sub('^  top_genes_show_symbols:.*$', '  top_genes_show_symbols: "many"', lines)
  )),
  "plotting.top_genes_show_symbols"
)

legacy_gsea_cfg <- read_config(write_case_config(
  "legacy-gsea.yml",
  lines[!grepl('^  enabled:', lines)]
))
stopifnot(isTRUE(legacy_gsea_cfg$gsea$enabled))
expect_error(
  read_config(write_case_config(
    "bad-gsea-switch.yml",
    sub('^  enabled:.*$', '  enabled: "sometimes"', lines)
  )),
  "gsea.enabled"
)
disabled_bad_gsea <- sub('^  enabled:.*$', '  enabled: false', lines)
disabled_bad_gsea <- sub('^    source:.*$', '    source: ""', disabled_bad_gsea)
stopifnot(!isTRUE(read_config(write_case_config(
  "disabled-bad-gsea.yml", disabled_bad_gsea
))$gsea$enabled))

# Raw p and adjusted p select different genes; NA and exact-boundary values
# must never be treated as significant.
toy <- data.frame(
  gene_id = paste0("g", seq_len(10)),
  symbol = c("g1", "g2", "g3", "g4", "g5", "g6", "", "g8", "g9", "g10"),
  log2FoldChange = c(2, 2, 2, -2, 2, 1, 2, -2, 0.5, NA),
  pvalue = c(0.01, 0.20, 0.01, 0.20, 0.05, 0.001, 0.001, NA, 0.001, 0.001),
  padj = c(0.01, 0.01, 0.20, 0.02, 0.05, 0.001, NA, 0.001, 0.001, 0.001)
)
raw_classes <- classify_significance(toy, 1, 0.05, metric = "pvalue")
adj_classes <- classify_significance(toy, 1, 0.05, metric = "padj")
stopifnot(
  identical(as.character(raw_classes), c(
    "UP", "NOT_SIGNIFICANT", "UP", "NOT_SIGNIFICANT", "NOT_SIGNIFICANT",
    "NOT_SIGNIFICANT", "UP", "NOT_SIGNIFICANT", "NOT_SIGNIFICANT", "NOT_SIGNIFICANT"
  )),
  identical(as.character(adj_classes), c(
    "UP", "UP", "NOT_SIGNIFICANT", "DOWN", "NOT_SIGNIFICANT",
    "NOT_SIGNIFICANT", "NOT_SIGNIFICANT", "DOWN", "NOT_SIGNIFICANT", "NOT_SIGNIFICANT"
  )),
  identical(as.character(classify_significance(toy, 1, 0.05)), as.character(raw_classes)),
  !anyNA(raw_classes), !anyNA(adj_classes),
  identical(filter_diff_genes(toy, 1, 0.05, "up")$gene_id, c("g1", "g3", "g7")),
  identical(filter_diff_genes(
    toy, 1, 0.05, direction = "up", metric = "padj"
  )$gene_id, c("g1", "g2")),
  identical(filter_diff_genes(
    toy, 1, 0.05, direction = "down", metric = "padj"
  )$gene_id, c("g4", "g8")),
  identical(get_direction_genes(
    toy, 1, 0.05, direction = "up", metric = "pvalue"
  )$gene_id, c("g1", "g3"))
)
expect_error(
  classify_significance(toy[, c("log2FoldChange", "pvalue")], 1, 0.05, "padj"),
  "missing significance column: padj"
)

dir.create(cfg$paths$quant_dir)
writeLines(c("tx_id,gene_id", "tx1,gene1.1"), cfg$paths$tx2gene)
sheet <- data.frame(
  sample = c("c1", "c2", "t1", "t2"),
  group = c("ctrl", "ctrl", "case", "case"),
  file = c("", "", "", "")
)
for (i in seq_len(nrow(sheet))) {
  dir <- file.path(cfg$paths$quant_dir, sheet$sample[i])
  dir.create(dir)
  writeLines(
    c("Name\tLength\tEffectiveLength\tTPM\tNumReads", "tx1\t10\t9\t1\t1"),
    file.path(dir, "quant.sf")
  )
}
save_sheet <- function(x) write.csv(x, cfg$paths$samples, row.names = FALSE)
save_sheet(sheet)
inputs <- read_pipeline_inputs(cfg)
stopifnot(
  identical(names(inputs$files), sheet$sample),
  identical(as.character(inputs$metadata$group), c("control", "control", "treat", "treat")),
  nrow(inputs$txmap) == 1L,
  all(nchar(inputs$manifest$md5) == 32L)
)

save_sheet(transform(sheet, sample = c("dup", "dup", "t1", "t2")))
expect_error(read_samples(cfg), "unique")
save_sheet(sheet[-4, ])
expect_error(read_samples(cfg), "at least thresholds.min_replicates")
save_sheet(transform(sheet, file = c("", "", "", "quant/t2/quant.sf")))
inputs <- read_samples(cfg)
stopifnot(identical(as.character(inputs$metadata$group), c("control", "control", "treat", "treat")))
save_sheet(transform(sheet, file = c("", "", "", "other/missing.sf")))
expect_error(read_samples(cfg), "not found")
save_sheet(sheet)

# The full runner dispatches all six stages in order in fresh processes.
out <- cfg$paths$output
steps <- c("00_QualityCtr.R", "01_Desseq2.R", "02_volcano.R",
           "03_heatmap.R", "04_enrich.R", "05_gsea.R")
calls <- file.path(out, "calls.txt")
for (i in seq_along(steps)) {
  stub <- sprintf('cat("%02d\\n", file = %s, append = TRUE)', i - 1L, deparse(calls))
  writeLines(stub, file.path(box, steps[i]))
}
launch <- function(mode = character()) {
  bulk_args <- c("--config", config_file, mode)
  source(file.path(box, "run_all.R"), local = TRUE)
}
old_libs <- .libPaths()
launch("--check")
stopifnot(!file.exists(out), identical(.libPaths(), old_libs))
expect_error(launch("--typo"), "Choose at most one mode")
expect_error(launch(c("--check", "--check")), "Choose at most one mode")
launch()
stopifnot(identical(readLines(calls, warn = FALSE), sprintf("%02d", 0:5)))
stopifnot(all(file.exists(file.path(out, "logs", list.files(file.path(out, "logs"))))))
expect_error(launch(), "Existing results protected")

writeLines(sub('  output: "runs/default"', '  output: "runs/custom"', lines, fixed = TRUE),
           config_file, useBytes = TRUE)
launch()
stopifnot(
  identical(readLines(calls, warn = FALSE), rep(sprintf("%02d", 0:5), 2L)),
  length(list.files(file.path(case, "runs/custom/logs"))) == 1L,
  length(list.files(file.path(case, "runs/custom/logs", list.files(file.path(case, "runs/custom/logs"))))) == 6L
)

# Disabling GSEA dispatches only steps 00-04 and creates five stage logs.
disabled_lines <- sub('^  enabled:.*$', '  enabled: false', lines)
disabled_lines <- sub('^  output:.*$', '  output: "runs/no-gsea"', disabled_lines)
config_file <- write_case_config("disabled.yml", disabled_lines)
launch()
no_gsea_out <- file.path(case, "runs/no-gsea")
no_gsea_logs <- list.files(file.path(no_gsea_out, "logs"), full.names = TRUE)
stopifnot(
  identical(tail(readLines(calls, warn = FALSE), 5L), sprintf("%02d", 0:4)),
  length(no_gsea_logs) == 1L,
  length(list.files(no_gsea_logs)) == 5L,
  !file.exists(file.path(no_gsea_logs, "05_gsea.log"))
)

message("Offline bulk module tests passed.")
