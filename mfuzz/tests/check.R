# Offline interface tests. Supply no biological data and never load analysis steps.
args <- commandArgs(FALSE)
here <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
module <- dirname(dirname(here))
for (file in list.files(module, pattern = "[.]R$", full.names = TRUE)) invisible(parse(file))
source(file.path(module, "module.R"))
expect_error <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected '", pattern, "', got '", msg, "'")
}

# In the isolated copy only the real launcher and input helpers are present.
box <- tempfile("isolated module ")
dir.create(box)
stopifnot(all(file.copy(file.path(module, c("run_all.R", "module.R")), box)))
case <- file.path(box, "my project")
dir.create(case)
config_file <- file.path(case, "custom.yml")
lines <- readLines(file.path(module, "config.yml"), encoding = "UTF-8")
lines <- sub("^stages:.*", "stages: [A, A2, B]", lines)
lines <- sub("^  centers:.*", "  centers: 3", lines)
lines <- sub("^  output:.*", "  output: runs/default", lines)
writeLines(lines, config_file, useBytes = TRUE)
cfg <- read_settings(config_file)
stopifnot(
  cfg$clustering$centers == 3,
  identical(cfg$stages, c("A", "A2", "B")),
  identical(cfg$differential$method, "both"),
  identical(selected_methods(cfg), c("pairwise", "lrt")),
  identical(get_significance_setting(cfg), list(metric = "padj", cutoff = 0.05)),
  cfg$differential$pvalue == 0.05,
  cfg$differential$padj == 0.05,
  cfg$enrichment$go_pvalue == 0.05,
  cfg$enrichment$go_qvalue == 0.2,
  cfg$enrichment$kegg_pvalue == 0.05,
  cfg$enrichment$kegg_qvalue == 0.2,
  isTRUE(cfg$enrichment$proxy_enabled),
  identical(cfg$enrichment$proxy_url, "http://127.0.0.1:7897")
)

write_case_settings <- function(name, x) {
  path <- file.path(case, name)
  writeLines(x, path, useBytes = TRUE)
  path
}
raw_cfg <- read_settings(write_case_settings(
  "raw.yml", sub('^  pvalue_type:.*$', '  pvalue_type: "pvalue"', lines)
))
stopifnot(identical(get_significance_setting(raw_cfg), list(metric = "pvalue", cutoff = 0.05)))
custom_cfg <- read_settings(write_case_settings(
  "custom.yml", sub('^  padj:.*$', '  padj: 0.1', lines)
))
stopifnot(identical(get_significance_setting(custom_cfg), list(metric = "padj", cutoff = 0.1)))
expect_error(
  read_settings(write_case_settings(
    "bad-metric.yml", sub('^  pvalue_type:.*$', '  pvalue_type: "fdr"', lines)
  )),
  "differential.pvalue_type"
)
expect_error(
  read_settings(write_case_settings(
    "bad-method.yml", sub('^  method:.*$', '  method: "anova"', lines)
  )),
  "differential.method"
)
for (method in c("pairwise", "lrt")) {
  method_cfg <- read_settings(write_case_settings(
    paste0("method-", method, ".yml"),
    sub('^  method:.*$', paste0('  method: "', method, '"'), lines)
  ))
  stopifnot(identical(selected_methods(method_cfg), method))
}
expect_error(
  read_settings(write_case_settings(
    "bad-padj.yml", sub('^  padj:.*$', '  padj: 0', lines)
  )),
  "differential.padj"
)
direct_cfg <- read_settings(write_case_settings(
  "direct-kegg.yml", sub('^  proxy_enabled:.*$', '  proxy_enabled: false', lines)
))
stopifnot(!direct_cfg$enrichment$proxy_enabled)
direct_null_cfg <- read_settings(write_case_settings(
  "direct-kegg-null-url.yml",
  sub('^  proxy_url:.*$', '  proxy_url: null',
      sub('^  proxy_enabled:.*$', '  proxy_enabled: false', lines))
))
stopifnot(is.null(direct_null_cfg$enrichment$proxy_url))
expect_error(
  read_settings(write_case_settings(
    "bad-proxy-switch.yml",
    sub('^  proxy_enabled:.*$', '  proxy_enabled: "sometimes"', lines)
  )),
  "enrichment.proxy_enabled"
)
expect_error(
  read_settings(write_case_settings(
    "missing-proxy-url.yml", sub('^  proxy_url:.*$', '  proxy_url: null', lines)
  )),
  "enrichment.proxy_url"
)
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
legacy_cfg <- read_settings(write_case_settings(
  "legacy.yml", lines[!grepl('^  (method|pvalue_type|padj):', lines)]
))
stopifnot(
  identical(legacy_cfg$differential$method, "pairwise"),
  identical(selected_methods(legacy_cfg), "pairwise"),
  identical(get_significance_setting(legacy_cfg), list(metric = "pvalue", cutoff = 0.05)),
  legacy_cfg$differential$padj == legacy_cfg$differential$pvalue
)
dir.create(cfg$paths$quant_dir, recursive = TRUE)
writeLines(c("tx_id,gene_id", "tx1,gene1.1"), cfg$paths$tx2gene)
sheet <- data.frame(sample = sprintf("%02d", 1:6), group = rep(cfg$stages, each = 2), file = "")
sheet$file[1] <- "special.sf"
for (i in 1:6) {
  file <- if (i == 1) file.path(dirname(cfg$paths$samples), "special.sf") else
    file.path(cfg$paths$quant_dir, sheet$sample[i], "quant.sf")
  if (!dir.exists(dirname(file))) dir.create(dirname(file))
  writeLines(c("Name\tLength\tEffectiveLength\tTPM\tNumReads", "tx1\t10\t9\t1\t1"), file)
}
save_sheet <- function(x) write.csv(x, cfg$paths$samples, row.names = FALSE)
save_sheet(sheet)
inputs <- read_inputs(cfg)
pairs <- make_contrasts(cfg$stages)
stopifnot(identical(names(pairs), c("A2_vs_A", "B_vs_A", "B_vs_A2")),
          identical(inputs$samples$name_list, sheet$sample),
          identical(as.character(pair_metadata(inputs$manifest, pairs[[1]])$group),
                    c("control", "control", "treat", "treat")))
save_sheet(transform(sheet, sample = rep("dup", 6)))
expect_error(read_inputs(cfg), "unique sample IDs")
save_sheet(sheet[-1, ])
expect_error(read_inputs(cfg), "min_replicates")
save_sheet(transform(sheet, file = rep("special.sf", 6)))
expect_error(read_inputs(cfg), "same quantification file")
save_sheet(sheet)
stopifnot(identical(display_order(matrix(0, 3, 3)), 1:3),
          all(display_order(rbind(c(1,0,-1), c(1,-1,0), c(-1,0,1), c(-1,1,0))) == c(4,2,3,1)),
          identical(classify_direction(data.frame(pvalue = c(.01,.01,.05,.02),
                    log2FoldChange = c(2,-2,2,1)), 1, .05),
                    c("UP","DOWN","NOT_SIGNIFICANT","NOT_SIGNIFICANT")))

# Raw and adjusted P values choose different genes; NA and exact cutoffs are
# always non-significant for the selected metric.
toy <- data.frame(
  log2FoldChange = c(2, 2, -2, 2, 2, 1, 2),
  pvalue = c(0.01, 0.20, 0.01, NA, 0.01, 0.001, 0.05),
  padj = c(0.01, 0.01, 0.20, 0.01, NA, 0.001, 0.05)
)
raw_direction <- classify_direction(toy, 1, 0.05, metric = "pvalue")
padj_direction <- classify_direction(toy, 1, 0.05, metric = "padj")
stopifnot(
  identical(raw_direction, c("UP", "NOT_SIGNIFICANT", "DOWN", "NOT_SIGNIFICANT",
                             "UP", "NOT_SIGNIFICANT", "NOT_SIGNIFICANT")),
  identical(padj_direction, c("UP", "UP", "NOT_SIGNIFICANT", "UP",
                              "NOT_SIGNIFICANT", "NOT_SIGNIFICANT", "NOT_SIGNIFICANT")),
  !anyNA(raw_direction), !anyNA(padj_direction),
  identical(which(passes_significance(
    toy, 1, 0.05, metric = "padj", direction = "up"
  )), c(1L, 2L, 4L))
)
expect_error(
  classify_direction(toy[, c("log2FoldChange", "pvalue")], 1, .05, "padj"),
  "missing significance column: padj"
)

# LRT selects on one omnibus metric plus a separate maximum absolute pairwise
# effect. Raw and adjusted metrics can select different genes, while NA,
# non-finite effects and exact cutoffs never pass.
lrt_toy <- transform(toy, max_abs_log2FC = c(2, 2, 2, 2, 2, 1, 2))
lrt_raw <- passes_lrt(lrt_toy, 1, 0.05, metric = "pvalue")
lrt_padj <- passes_lrt(lrt_toy, 1, 0.05, metric = "padj")
stopifnot(
  identical(lrt_raw$selected, c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)),
  identical(lrt_padj$selected, c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)),
  identical(lrt_raw$passes_effect, c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE)),
  !anyNA(lrt_raw$selected), !anyNA(lrt_padj$selected)
)
expect_error(
  passes_lrt(lrt_toy[, c("pvalue", "padj")], 1, .05, "pvalue"),
  "missing column: max_abs_log2FC"
)
expect_error(
  passes_lrt(lrt_toy[, c("max_abs_log2FC", "pvalue")], 1, .05, "padj"),
  "missing significance column: padj"
)

# Record calls in place of all four step scripts. Only empty dummy cache files are used.
steps <- c("01_deseq2.R","02_cluster.R","03_figures.R","04_enrich.R")
for (i in seq_along(steps)) {
  stub <- sprintf('cat("%d", file=file.path(out, "calls"), append=TRUE)', i)
  if (i == 1) stub <- c(stub, 'file.create(file.path(out, "de_input.rds"))')
  if (i == 2) stub <- c(stub, 'file.create(file.path(out, "mfuzz_genes.csv"))')
  if (i == 4) stub <- c(stub, 'dir.create(file.path(out, "enrich"))')
  writeLines(stub, file.path(box, steps[i]))
}
launch <- function(mode = character()) {
  mfuzz_args <- c("--config", config_file, mode)
  source(file.path(box, "run_all.R"), local = TRUE)
}
output_root <- cfg$paths$output
old <- .libPaths()
launch("--check")
stopifnot(!file.exists(output_root), identical(.libPaths(), old))
expect_error(launch("--typo"), "Choose at most one mode")
expect_error(launch(c("--plots-only","--de-only")), "Choose at most one mode")
expect_error(launch("--plots-only"), "Missing de_input.rds")
launch("--de-only")
pair_out <- method_output_dir(output_root, "pairwise")
lrt_out <- method_output_dir(output_root, "lrt")
stopifnot(
  identical(list.files(output_root), c("lrt", "pairwise")),
  identical(readLines(file.path(pair_out, "calls"), warn = FALSE), "1"),
  identical(readLines(file.path(lrt_out, "calls"), warn = FALSE), "1"),
  file.exists(file.path(pair_out, "de_input.rds")),
  file.exists(file.path(lrt_out, "de_input.rds"))
)
expect_error(launch("--de-only"), "Existing results protected")
launch("--plots-only")
expect_error(launch("--plots-only"), "Existing results protected")
launch("--enrich-only")
expect_error(launch("--enrich-only"), "Existing results protected")
expect_error(launch(), "Existing results protected")
for (branch in c(pair_out, lrt_out))
  stopifnot(identical(readLines(file.path(branch, "calls"), warn = FALSE), "1234"))

# Each single-method configuration creates only its own complete branch.
for (single in list(
  list(method = "pairwise", dir = "runs/pair-only"),
  list(method = "lrt", dir = "runs/lrt-only")
)) {
  single_lines <- sub('^  method:.*$', paste0('  method: "', single$method, '"'), lines)
  single_lines <- sub('^  output:.*$', paste0('  output: ', single$dir), single_lines)
  config_file <- write_case_settings(paste0("only-", single$method, ".yml"), single_lines)
  launch()
  single_root <- file.path(case, single$dir)
  single_out <- method_output_dir(single_root, single$method)
  stopifnot(
    identical(list.files(single_root), single$method),
    identical(readLines(file.path(single_out, "calls"), warn = FALSE), "1234")
  )
}

# Both targets are checked before the first branch starts.
partial <- file.path(case, "runs/partial")
dir.create(file.path(partial, "pairwise"), recursive = TRUE)
writeLines("existing", file.path(partial, "pairwise", "calls"))
config_file <- write_case_settings(
  "partial.yml",
  sub('^  output:.*$', '  output: runs/partial', lines)
)
expect_error(launch("--de-only"), "Existing results protected")
stopifnot(!dir.exists(file.path(partial, "lrt")))

# Legacy flat output roots are rejected instead of mixing layouts.
legacy_root <- file.path(case, "runs/legacy-layout")
dir.create(legacy_root, recursive = TRUE)
writeLines("legacy", file.path(legacy_root, "contrast_summary.csv"))
config_file <- write_case_settings(
  "legacy-layout.yml",
  sub('^  output:.*$', '  output: runs/legacy-layout', lines)
)
expect_error(launch("--de-only"), "outside method directories")
message("Offline module tests passed.")
