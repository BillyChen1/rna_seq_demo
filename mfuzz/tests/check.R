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
writeLines(lines, config_file, useBytes = TRUE)
cfg <- read_settings(config_file)
stopifnot(cfg$clustering$centers == 3, identical(cfg$stages, c("A", "A2", "B")))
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
out <- cfg$paths$output
old <- .libPaths()
launch("--check")
stopifnot(!file.exists(out), identical(.libPaths(), old))
expect_error(launch("--typo"), "Choose at most one mode")
expect_error(launch(c("--plots-only","--de-only")), "Choose at most one mode")
expect_error(launch("--plots-only"), "Missing de_input.rds")
launch("--de-only")
expect_error(launch("--de-only"), "Existing results protected")
launch("--plots-only")
expect_error(launch("--plots-only"), "Existing results protected")
launch("--enrich-only")
expect_error(launch("--enrich-only"), "Existing results protected")
expect_error(launch(), "Existing results protected")
stopifnot(readLines(file.path(out, "calls"), warn = FALSE) == "1234")
writeLines(sub("runs/default", "runs/full", lines), config_file, useBytes = TRUE)
launch()
stopifnot(readLines(file.path(case, "runs/full/calls"), warn = FALSE) == "1234")
message("Offline module tests passed.")
