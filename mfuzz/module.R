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
  check(number(d$pvalue, 0, 1) && d$pvalue > 0, "differential.pvalue")
  for (key in c("centers", "seed", "iter_max"))
    check(number(cfg$clustering[[key]], if (key == "seed") 0 else 2, integer = TRUE),
          paste0("clustering.", key))
  for (key in c("dataset", "title"))
    check(string(cfg$plotting[[key]]), paste0("plotting.", key))
  check(number(cfg$plotting$show_categories, 1, integer = TRUE), "plotting.show_categories")
  for (key in c("go_pvalue", "go_qvalue", "kegg_pvalue", "kegg_qvalue"))
    check(number(cfg$enrichment[[key]], 0, 1), paste0("enrichment.", key))
  proxy <- cfg$enrichment$proxy_retry
  check(is.null(proxy) || string(proxy), "enrichment.proxy_retry")
  cfg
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

classify_direction <- function(tab, lfc, alpha) {
  ifelse(tab$pvalue < alpha & abs(tab$log2FoldChange) > lfc,
         ifelse(tab$log2FoldChange > 0, "UP", "DOWN"), "NOT_SIGNIFICANT")
}

# Allow a fresh directory or the next step of a staged run, never replace existing results.
check_destination <- function(out, mode) {
  if (mode == "--plots-only") {
    if (!file.exists(file.path(out, "de_input.rds"))) stop("Missing de_input.rds in ", out)
    files <- list.files(out, all.files = TRUE, no.. = TRUE)
    occupied <- any(grepl("^(venn|cluster_|mfuzz_|enrich|deg_union|union_sample_tpm|excluded_constant|summary[.]csv|plot_session)", files))
  } else if (mode == "--enrich-only") {
    if (!file.exists(file.path(out, "mfuzz_genes.csv"))) stop("Missing mfuzz_genes.csv in ", out)
    occupied <- any(file.exists(file.path(out, c("enrich", "enrich_session.txt"))))
  } else {
    occupied <- file.exists(out) && (!dir.exists(out) ||
                 length(list.files(out, all.files = TRUE, no.. = TRUE)) > 0L)
  }
  if (occupied) stop("Existing results protected. Choose a new paths.output directory: ", out)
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
