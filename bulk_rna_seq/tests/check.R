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
lines <- sub('  samples: "input/samples.csv"', '  samples: "samples.csv"', lines, fixed = TRUE)
lines <- sub('  quant_dir: "input/quant"', '  quant_dir: "quant"', lines, fixed = TRUE)
lines <- sub('  tx2gene: "input/tx2gene.csv"', '  tx2gene: "tx2gene.csv"', lines, fixed = TRUE)
lines <- sub('  output: "runs/default"', '  output: "runs/default"', lines, fixed = TRUE)
lines <- sub('  control_desc: "normal"', '  control_desc: "ctrl"', lines, fixed = TRUE)
lines <- sub('  treat_desc: "caries"', '  treat_desc: "case"', lines, fixed = TRUE)
writeLines(lines, config_file, useBytes = TRUE)

cfg <- read_config(config_file)
stopifnot(normalizePath(cfg$paths$samples, winslash = "/", mustWork = FALSE) ==
            normalizePath(file.path(case, "samples.csv"), winslash = "/", mustWork = FALSE),
          cfg$groups$control_desc == "ctrl", cfg$groups$treat_desc == "case")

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

message("Offline bulk module tests passed.")
