#!/usr/bin/env Rscript

### =============================================================================
### Standalone GO GSEA pathway plotter
### =============================================================================
### Reads a differential-expression table (.rds or .csv), builds an Entrez
### ranking from its statistic column, extracts one GO gene set from a local
### OrgDb, runs single-pathway preranked GSEA, and writes matching PDF and PNG
### figures. It does not read bulk_rna_seq configs, caches, or other modules.
###
### Examples (run from the project root):
###   Rscript plot/plot_gsea_pathway.R --go-id GO:0002250 \
###     --deg bulk_rna_seq/runs/pulpitis_vs_caries/deseq2/DEseq2_final_diffRes.csv
###   Rscript plot/plot_gsea_pathway.R --go-id GO:0002250 --deg de_results.rds \
###     --output plot/output/GO0002250.pdf
###   A PNG with the same basename is written alongside the PDF.
###
### Use --help to see all options.
### =============================================================================

stopf <- function(...) {
  stop(paste0(...), call. = FALSE)
}

print_usage <- function() {
  cat(
    paste0(
      "Usage:\n",
      "  Rscript plot/plot_gsea_pathway.R --go-id <GO:...> --deg <file.rds|file.csv> [options]\n\n",
      "Required:\n",
      "  --go-id <GO ID>         Exact GO term ID, e.g. GO:0002250 (alias: --pathway)\n",
      "  --deg <file>            DE result table in .rds or .csv format\n",
      "                          (alias: --deg-file); requires Entrez IDs and a statistic column\n\n",
      "Options:\n",
      "  --orgdb <package>       Local organism annotation package\n",
      "                          Default: org.Mm.eg.db\n",
      "  --gene-col <name>       Entrez ID column; default auto-detects entrez\n",
      "  --stat-col <name>       Ranking statistic column; default auto-detects stat\n",
      "  --duplicate-policy <p>  Collapse duplicate Entrez IDs: max_abs, mean, median\n",
      "                          Default: max_abs\n",
      "  --min-size <n>          Minimum overlap with ranked genes, default 15\n",
      "  --max-size <n>          Maximum overlap with ranked genes, default 500\n",
      "  --gsea-param <value>    fgsea weighting exponent, default 1\n",
      "  --eps <value>           fgsea boundary for adaptive p-value estimation, default 0\n",
      "  --n-perm-simple <n>     Initial permutations, default 1000\n",
      "  --seed <n>              Random seed, default 2026\n",
      "  --output <file.pdf>     Output PDF path; default PNG uses the same basename\n",
      "                          Default: output/gsea_GO_0002250.pdf beside this script\n",
      "  --output-png <file.png> Optional custom PNG path\n",
      "  --title <text>          Override the automatic figure title\n",
      "  --width <inches>        PDF width, default 7.5\n",
      "  --height <inches>       PDF height, default 4.7\n",
      "  --bins <number>         Number of ranked-metric color bins, default 90\n",
      "  -h, --help              Show this help\n"
    )
  )
}

parse_cli <- function(args) {
  opts <- list(
    go_id = NULL,
    deg = NULL,
    orgdb = "org.Mm.eg.db",
    gene_col = NULL,
    stat_col = NULL,
    duplicate_policy = "max_abs",
    min_size = 15L,
    max_size = 500L,
    gsea_param = 1,
    eps = 0,
    n_perm_simple = 1000L,
    seed = 2026L,
    output = NULL,
    title = NULL,
    width = 7.5,
    height = 4.7,
    bins = 90L,
    output_png = NULL,
    help = FALSE
  )
  aliases <- c(go = "go_id", pathway = "go_id", deg_file = "deg", input = "deg")
  allowed <- setdiff(names(opts), "help")
  i <- 1L

  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    }

    if (startsWith(arg, "--")) {
      token <- sub("^--", "", arg)
      if (grepl("=", token, fixed = TRUE)) {
        parts <- strsplit(token, "=", fixed = TRUE)[[1]]
        key <- gsub("-", "_", parts[[1]], fixed = TRUE)
        value <- paste(parts[-1], collapse = "=")
      } else {
        key <- gsub("-", "_", token, fixed = TRUE)
        if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
          stopf("Option --", gsub("_", "-", key, fixed = TRUE), " requires a value.")
        }
        i <- i + 1L
        value <- args[[i]]
      }

      if (!key %in% allowed) {
        if (key %in% names(aliases)) {
          key <- aliases[[key]]
        } else {
          stopf("Unknown option: --", gsub("_", "-", key, fixed = TRUE))
        }
      }
      opts[[key]] <- value
    } else if (is.null(opts$go_id)) {
      opts$go_id <- arg
    } else if (is.null(opts$deg)) {
      opts$deg <- arg
    } else {
      stopf("Unexpected positional argument: ", arg)
    }
    i <- i + 1L
  }
  opts
}

find_script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    script_path <- sub("^--file=", "", file_arg[[1]])
  } else {
    sources <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
    script_path <- if (length(sources)) tail(sources, 1L) else
      file.path(getwd(), "plot_gsea_pathway.R")
  }
  dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
}

clean_pathway_id <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

read_de_table <- function(file) {
  ext <- tolower(tools::file_ext(file))
  obj <- if (ext == "rds") {
    readRDS(file)
  } else if (ext == "csv") {
    read.csv(
      file,
      colClasses = "character",
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM"
    )
  } else if (ext %in% c("rdata", "rda")) {
    env <- new.env(parent = emptyenv())
    loaded <- load(file, envir = env)
    if ("diff_res" %in% loaded) {
      env$diff_res
    } else {
      tables <- loaded[vapply(loaded, function(n) is.data.frame(env[[n]]), logical(1))]
      if (length(tables) != 1L) {
        stopf("Rdata input must contain diff_res or exactly one data.frame.")
      }
      env[[tables[[1L]]]]
    }
  } else {
    stopf("Unsupported --deg file extension '.", ext, "'. Use .rds or .csv.")
  }

  if (inherits(obj, "DataFrame")) obj <- as.data.frame(obj)
  if (is.data.frame(obj)) return(obj)
  if (is.list(obj)) {
    if ("diff_res" %in% names(obj) && is.data.frame(obj$diff_res)) {
      return(obj$diff_res)
    }
    tables <- obj[vapply(obj, is.data.frame, logical(1))]
    if (length(tables) == 1L) return(tables[[1L]])
  }
  stopf("--deg must contain a differential-expression data.frame.")
}

find_column <- function(table, requested, candidates, role) {
  if (!is.null(requested) && nzchar(trimws(requested))) {
    if (!requested %in% colnames(table)) {
      stopf(role, " column '", requested, "' not found in DE table.")
    }
    return(requested)
  }
  found <- candidates[candidates %in% colnames(table)]
  if (!length(found)) {
    stopf(
      "Could not detect a ", role, " column. Expected one of: ",
      paste(candidates, collapse = ", "), "."
    )
  }
  found[[1L]]
}

build_entrez_ranking <- function(table, gene_col, stat_col,
                                 duplicate_policy = "max_abs") {
  entrez <- trimws(as.character(table[[gene_col]]))
  stat <- suppressWarnings(as.numeric(table[[stat_col]]))
  valid <- !is.na(entrez) & nzchar(entrez) & is.finite(stat)
  if (!any(valid)) {
    stopf("No finite ", stat_col, "/", gene_col, " pairs are available for GSEA.")
  }

  split_stat <- split(stat[valid], entrez[valid])
  duplicate_policy <- tolower(trimws(duplicate_policy))
  collapse_stat <- switch(
    duplicate_policy,
    max_abs = function(x) x[which.max(abs(x))],
    mean = function(x) mean(x),
    median = function(x) stats::median(x),
    stopf(
      "Unsupported --duplicate-policy: ", duplicate_policy,
      ". Use max_abs, mean, or median."
    )
  )
  collapsed <- vapply(split_stat, collapse_stat, numeric(1))
  ranked <- stats::setNames(as.numeric(collapsed), names(collapsed))
  ranked[order(ranked, decreasing = TRUE)]
}

load_go_pathway <- function(go_id, orgdb_name, ranked_ids,
                            min_size, max_size) {
  if (!grepl("^GO:[0-9]{7}$", go_id)) {
    stopf("--go-id must be an exact GO term ID such as GO:0002250.")
  }
  if (!requireNamespace("GO.db", quietly = TRUE)) {
    stopf("Package 'GO.db' is required to resolve GO term names and ontologies.")
  }
  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stopf("Package 'AnnotationDbi' is required to query GO annotations.")
  }
  if (!requireNamespace(orgdb_name, quietly = TRUE)) {
    stopf("Organism annotation package is not installed: ", orgdb_name)
  }

  go_db <- getExportedValue("GO.db", "GO.db")
  info <- suppressMessages(AnnotationDbi::select(
    go_db,
    keys = go_id,
    columns = c("TERM", "ONTOLOGY"),
    keytype = "GOID"
  ))
  if (!nrow(info)) stopf("Unknown GO term ID: ", go_id)
  description <- as.character(info$TERM[[1L]])
  ontology <- toupper(trimws(as.character(info$ONTOLOGY[[1L]])))
  if (is.na(description) || !nzchar(description)) description <- go_id

  orgdb <- getExportedValue(orgdb_name, orgdb_name)
  if (!"GOALL" %in% AnnotationDbi::keytypes(orgdb)) {
    stopf(
      "Annotation package ", orgdb_name,
      " does not support GOALL queries required for GO GSEA."
    )
  }
  members <- suppressMessages(AnnotationDbi::select(
    orgdb,
    keys = go_id,
    columns = c("ENTREZID", "ONTOLOGYALL"),
    keytype = "GOALL"
  ))
  keep <- !is.na(members$ONTOLOGYALL) &
    toupper(as.character(members$ONTOLOGYALL)) == ontology & !is.na(members$ENTREZID)
  genes <- unique(as.character(members$ENTREZID[keep]))
  genes <- intersect(genes, ranked_ids)

  if (!length(genes)) {
    stopf("GO term ", go_id, " has no genes in the ranked Entrez universe.")
  }
  if (length(genes) < min_size || length(genes) > max_size) {
    stopf(
      "GO term ", go_id, " has ", length(genes),
      " ranked genes, outside the configured size range [",
      min_size, ", ", max_size, "]."
    )
  }
  list(genes = genes, description = description, ontology = ontology)
}

run_single_pathway_gsea <- function(go_id, genes, ranked_stats, description,
                                    ontology, settings) {
  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stopf("Package 'fgsea' is required for GSEA statistics.")
  }
  pathways <- stats::setNames(list(genes), go_id)
  set.seed(settings$seed)
  fit <- suppressWarnings(fgsea::fgsea(
    pathways = pathways,
    stats = ranked_stats,
    minSize = settings$min_size,
    maxSize = settings$max_size,
    gseaParam = settings$gsea_param,
    eps = settings$eps,
    nPermSimple = settings$n_perm_simple,
    scoreType = "std",
    nproc = 1L
  ))
  fit <- as.data.frame(fit)
  if (!nrow(fit)) stopf("fgsea returned no result for ", go_id, ".")
  data.frame(
    pathway = go_id,
    pval = fit$pval[[1L]],
    padj = fit$padj[[1L]],
    ES = fit$ES[[1L]],
    NES = fit$NES[[1L]],
    size = fit$size[[1L]],
    Description = description,
    Ontology = ontology,
    stringsAsFactors = FALSE
  )
}

compute_running_es <- function(pathway_genes, stats, gsea_param = 1) {
  stats <- stats[order(stats, decreasing = TRUE)]
  hit <- names(stats) %in% as.character(pathway_genes)
  n_total <- length(stats)
  n_hit <- sum(hit)
  n_miss <- n_total - n_hit

  if (n_hit == 0L) {
    stopf("The selected pathway has no genes in the ranked Entrez vector.")
  }
  if (n_miss == 0L) {
    stopf("All ranked genes belong to the selected pathway; cannot calculate ES.")
  }

  hit_weights <- abs(stats) ^ gsea_param
  hit_weights[!hit] <- 0
  weight_sum <- sum(hit_weights)
  if (weight_sum <= 0) {
    stopf("All pathway hit weights are zero; cannot calculate ES.")
  }

  increments <- ifelse(hit, hit_weights / weight_sum, -1 / n_miss)
  running <- cumsum(increments)
  es <- if (max(running) >= abs(min(running))) max(running) else min(running)

  list(
    curve = data.frame(
      rank = seq_len(n_total),
      es = running
    ),
    hit_ranks = which(hit),
    es = es
  )
}

format_p_value <- function(p) {
  if (is.na(p)) {
    return("NA")
  }
  if (p < 1e-3) {
    return(formatC(p, format = "e", digits = 2))
  }
  formatC(p, format = "fg", digits = 4)
}

format_es_ticks <- function(values, range_width) {
  digits <- if (range_width < 0.1) 2L else 1L
  formatC(values, format = "f", digits = digits)
}

make_rank_breaks <- function(n_total, target_intervals = 4L) {
  raw_step <- max(1, n_total) / target_intervals
  magnitude <- 10 ^ floor(log10(raw_step))
  candidates <- c(1, 2, 2.5, 5, 10) * magnitude
  step <- candidates[candidates >= raw_step][[1]]
  breaks <- seq(0, floor(n_total / step) * step, by = step)
  if (length(breaks) < 2L) {
    breaks <- c(0, n_total)
  }
  unique(round(breaks))
}

make_plot_title <- function(chosen_res, override = NULL) {
  if (!is.null(override) && nzchar(trimws(override))) {
    return(trimws(override))
  }

  id <- as.character(chosen_res$pathway)
  description <- if ("Description" %in% colnames(chosen_res)) {
    as.character(chosen_res$Description)
  } else {
    NA_character_
  }
  ontology <- if ("Ontology" %in% colnames(chosen_res)) {
    as.character(chosen_res$Ontology)
  } else {
    NA_character_
  }

  if (!is.na(description) && nzchar(description) &&
      !is.na(ontology) && nzchar(ontology)) {
    return(paste0("GO", ontology, ":", description))
  }
  if (!is.na(description) && nzchar(description)) {
    return(description)
  }
  id
}

draw_gsea_plot <- function(title, stats, running, chosen_res, bins = 90L) {
  # Layout in normalized page coordinates, matched to the reference style.
  x0 <- 0.082
  x1 <- 0.983
  plot_width <- x1 - x0
  main_y0 <- 0.335
  main_y1 <- 0.835
  main_height <- main_y1 - main_y0
  tick_y0 <- 0.212
  tick_y1 <- 0.307
  heat_y0 <- 0.105
  heat_y1 <- 0.181
  x_axis_y <- 0.090
  x_tick_bottom <- 0.077
  x_label_y <- 0.055
  x_title_y <- 0.023

  n_total <- length(stats)
  x_pos <- function(rank) {
    x0 + ((rank - 1) / max(1, n_total - 1)) * plot_width
  }
  x_rank_pos <- function(rank) {
    x0 + (rank / n_total) * plot_width
  }

  curve <- running$curve
  es_values <- c(curve$es, 0)
  es_low <- min(es_values)
  es_high <- max(es_values)
  es_span <- es_high - es_low
  if (es_span <= 0) {
    es_span <- 1
  }
  y_min <- es_low - 0.04 * es_span
  y_max <- es_high + 0.08 * es_span
  if (es_low >= 0) {
    y_min <- min(y_min, -0.02 * es_span)
  }
  y_pos <- function(es) {
    main_y0 + ((es - y_min) / (y_max - y_min)) * main_height
  }

  red_line <- "#C51B1D"
  grid_grey <- "#E9E9E9"
  hit_x <- x_pos(running$hit_ranks)
  x_breaks <- make_rank_breaks(n_total)
  y_breaks <- pretty(c(min(0, es_low), max(0, es_high)), n = 4)
  y_breaks <- y_breaks[y_breaks >= es_low & y_breaks <= es_high]
  y_break_labels <- format_es_ticks(y_breaks, es_high - es_low)

  grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))

  # Figure title
  grid::grid.text(
    label = title,
    x = grid::unit(0.5, "npc"),
    y = grid::unit(0.925, "npc"),
    just = c("center", "center"),
    gp = grid::gpar(fontsize = 15.5, col = "black", fontfamily = "sans")
  )

  # Light major coordinate grid, echoing the original enrichment plot.
  grid::grid.segments(
    x0 = grid::unit(x_rank_pos(x_breaks), "npc"),
    x1 = grid::unit(x_rank_pos(x_breaks), "npc"),
    y0 = grid::unit(main_y0, "npc"),
    y1 = grid::unit(main_y1, "npc"),
    gp = grid::gpar(
      col = grid_grey,
      lwd = 1.05,
      lineend = "butt"
    )
  )
  grid::grid.segments(
    x0 = grid::unit(rep(x0, length(y_breaks)), "npc"),
    x1 = grid::unit(rep(x1, length(y_breaks)), "npc"),
    y0 = grid::unit(y_pos(y_breaks), "npc"),
    y1 = grid::unit(y_pos(y_breaks), "npc"),
    gp = grid::gpar(
      col = grid_grey,
      lwd = 1.05,
      lineend = "butt"
    )
  )

  # Running enrichment score
  grid::grid.lines(
    x = grid::unit(x_pos(curve$rank), "npc"),
    y = grid::unit(y_pos(curve$es), "npc"),
    gp = grid::gpar(
      col = red_line,
      lwd = 2.15,
      lineend = "round",
      linejoin = "round"
    )
  )

  # Left ES axis
  grid::grid.segments(
    x0 = grid::unit(x0, "npc"),
    x1 = grid::unit(x0, "npc"),
    y0 = grid::unit(main_y0, "npc"),
    y1 = grid::unit(main_y1, "npc"),
    gp = grid::gpar(col = "black", lwd = 3.4, lineend = "butt")
  )

  for (j in seq_along(y_breaks)) {
    y_tick <- y_pos(y_breaks[[j]])
    grid::grid.segments(
      x0 = grid::unit(x0 - 0.006, "npc"),
      x1 = grid::unit(x0, "npc"),
      y0 = grid::unit(y_tick, "npc"),
      y1 = grid::unit(y_tick, "npc"),
      gp = grid::gpar(col = "black", lwd = 1.0, lineend = "butt")
    )
    grid::grid.text(
      label = y_break_labels[[j]],
      x = grid::unit(x0 - 0.012, "npc"),
      y = grid::unit(y_tick, "npc"),
      just = c("right", "center"),
      gp = grid::gpar(fontsize = 8.5, col = "black", fontfamily = "sans")
    )
  }

  # Nominal P value and NES
  p_label <- paste0("NOM p-val=", format_p_value(as.numeric(chosen_res$pval)))
  nes_label <- paste0("NES=", sprintf("%.3f", as.numeric(chosen_res$NES)))
  annot_x <- x0 + 0.56 * plot_width
  grid::grid.text(
    label = p_label,
    x = grid::unit(annot_x, "npc"),
    y = grid::unit(main_y0 + 0.77 * main_height, "npc"),
    just = c("left", "center"),
    gp = grid::gpar(fontsize = 13.5, col = "black", fontfamily = "sans")
  )
  grid::grid.text(
    label = nes_label,
    x = grid::unit(annot_x, "npc"),
    y = grid::unit(main_y0 + 0.63 * main_height, "npc"),
    just = c("left", "center"),
    gp = grid::gpar(fontsize = 13.5, col = "black", fontfamily = "sans")
  )

  # Black barcode of pathway hits
  if (length(hit_x) > 0) {
    grid::grid.segments(
      x0 = grid::unit(hit_x, "npc"),
      x1 = grid::unit(hit_x, "npc"),
      y0 = grid::unit(tick_y0, "npc"),
      y1 = grid::unit(tick_y1, "npc"),
      gp = grid::gpar(col = "black", lwd = 0.78, lineend = "butt")
    )
  }

  # Ranked statistic color strip (positive = red, negative = blue)
  bins <- max(2L, min(as.integer(bins), n_total))
  breaks <- unique(round(seq(0, n_total, length.out = bins + 1L)))
  bin_metric <- vapply(
    seq_len(length(breaks) - 1L),
    function(j) {
      idx <- (breaks[[j]] + 1L):breaks[[j + 1L]]
      mean(stats[idx])
    },
    numeric(1)
  )
  color_limits <- stats::quantile(
    stats,
    probs = c(0.02, 0.98),
    names = FALSE,
    type = 7
  )
  color_scale <- max(abs(color_limits))
  if (!is.finite(color_scale) || color_scale <= 0) {
    color_scale <- 1
  }
  scaled_metric <- pmax(pmin(bin_metric / color_scale, 1), -1)
  palette <- grDevices::colorRampPalette(
    c("#2166AC", "#7DB4D1", "#F7F7F7", "#DD6F5A", "#A50026")
  )(257)
  color_index <- floor((scaled_metric + 1) / 2 * (length(palette) - 1)) + 1L
  color_index <- pmax(1L, pmin(length(palette), color_index))
  bin_colors <- palette[color_index]

  bin_width <- diff(breaks) / n_total * plot_width
  bin_centers <- x0 + ((breaks[-1] + breaks[-length(breaks)]) / 2) / n_total * plot_width
  grid::grid.rect(
    x = grid::unit(bin_centers, "npc"),
    y = grid::unit((heat_y0 + heat_y1) / 2, "npc"),
    width = grid::unit(bin_width + 0.0004, "npc"),
    height = grid::unit(heat_y1 - heat_y0, "npc"),
    just = c("center", "center"),
    gp = grid::gpar(fill = bin_colors, col = NA)
  )

  # Shared rank x-axis below the ranked-statistic strip.
  x_break_positions <- x_rank_pos(x_breaks)
  x_break_labels <- format(
    x_breaks,
    scientific = FALSE,
    trim = TRUE,
    big.mark = ""
  )
  grid::grid.segments(
    x0 = grid::unit(x0, "npc"),
    x1 = grid::unit(x1, "npc"),
    y0 = grid::unit(x_axis_y, "npc"),
    y1 = grid::unit(x_axis_y, "npc"),
    gp = grid::gpar(col = "black", lwd = 1.1, lineend = "butt")
  )
  grid::grid.segments(
    x0 = grid::unit(x_break_positions, "npc"),
    x1 = grid::unit(x_break_positions, "npc"),
    y0 = grid::unit(x_axis_y, "npc"),
    y1 = grid::unit(x_tick_bottom, "npc"),
    gp = grid::gpar(col = "black", lwd = 1.0, lineend = "butt")
  )
  grid::grid.text(
    label = x_break_labels,
    x = grid::unit(x_break_positions, "npc"),
    y = grid::unit(x_label_y, "npc"),
    just = c("center", "center"),
    gp = grid::gpar(fontsize = 8.5, col = "black", fontfamily = "sans")
  )
  grid::grid.text(
    label = "Gene rank (high to low DESeq2 Wald statistic)",
    x = grid::unit((x0 + x1) / 2, "npc"),
    y = grid::unit(x_title_y, "npc"),
    just = c("center", "center"),
    gp = grid::gpar(fontsize = 10.5, col = "black", fontfamily = "sans")
  )

  invisible(NULL)
}

render_gsea_pdf <- function(output, title, stats, running, chosen_res,
                            width = 7.5, height = 4.7, bins = 90L) {
  output_dir <- dirname(output)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  if (capabilities("cairo")) {
    grDevices::cairo_pdf(
      filename = output,
      width = width,
      height = height,
      family = "sans",
      bg = "white",
      antialias = "gray"
    )
  } else {
    grDevices::pdf(
      file = output,
      width = width,
      height = height,
      family = "Helvetica",
      bg = "white",
      useDingbats = FALSE
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_gsea_plot(
    title = title,
    stats = stats,
    running = running,
    chosen_res = chosen_res,
    bins = bins
  )
  invisible(output)
}

render_gsea_png <- function(output, title, stats, running, chosen_res,
                            width = 7.5, height = 4.7, bins = 90L,
                            resolution = 300) {
  if (!requireNamespace("ragg", quietly = TRUE)) {
    stopf("Package 'ragg' is required for PNG output.")
  }
  output_dir <- dirname(output)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  ragg::agg_png(
    filename = output,
    width = width,
    height = height,
    units = "in",
    res = resolution,
    background = "white"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_gsea_plot(
    title = title,
    stats = stats,
    running = running,
    chosen_res = chosen_res,
    bins = bins
  )
  invisible(output)
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  if (isTRUE(opts$help)) {
    print_usage()
    return(invisible(NULL))
  }
  if (is.null(opts$go_id) || !nzchar(trimws(opts$go_id))) {
    print_usage()
    stopf("Please provide --go-id.")
  }
  if (is.null(opts$deg) || !nzchar(trimws(opts$deg))) {
    print_usage()
    stopf("Please provide --deg with a .rds or .csv differential-expression table.")
  }

  as_number <- function(value, name, min = -Inf) {
    number <- suppressWarnings(as.numeric(value))
    if (length(number) != 1L || !is.finite(number) || number < min) {
      stopf("--", name, " must be a finite number >= ", min, ".")
    }
    number
  }
  as_integer <- function(value, name, min) {
    number <- suppressWarnings(as.numeric(value))
    if (length(number) != 1L || !is.finite(number) || number < min ||
        number != floor(number)) {
      stopf("--", name, " must be an integer >= ", min, ".")
    }
    as.integer(number)
  }

  go_id <- toupper(trimws(opts$go_id))
  deg_file <- normalizePath(opts$deg, winslash = "/", mustWork = TRUE)
  width <- as_number(opts$width, "width", min = .Machine$double.eps)
  height <- as_number(opts$height, "height", min = .Machine$double.eps)
  bins <- as_integer(opts$bins, "bins", 2L)
  min_size <- as_integer(opts$min_size, "min-size", 1L)
  max_size <- as_integer(opts$max_size, "max-size", 2L)
  if (max_size <= min_size) stopf("--max-size must be greater than --min-size.")
  settings <- list(
    min_size = min_size,
    max_size = max_size,
    gsea_param = as_number(opts$gsea_param, "gsea-param", 0),
    eps = as_number(opts$eps, "eps", 0),
    n_perm_simple = as_integer(opts$n_perm_simple, "n-perm-simple", 1L),
    seed = as_integer(opts$seed, "seed", 0L)
  )

  de_table <- read_de_table(deg_file)
  gene_col <- find_column(
    de_table, opts$gene_col,
    c("entrez", "ENTREZID", "EntrezID", "entrez_id"),
    "Entrez gene ID"
  )
  stat_col <- find_column(
    de_table, opts$stat_col,
    c("stat", "wald_stat", "waldStat", "WaldStat"),
    "GSEA ranking statistic"
  )
  stats <- build_entrez_ranking(
    de_table, gene_col, stat_col, opts$duplicate_policy
  )

  orgdb_name <- trimws(opts$orgdb)
  if (!nzchar(orgdb_name)) stopf("--orgdb must not be empty.")
  pathway <- load_go_pathway(
    go_id, orgdb_name, names(stats), settings$min_size, settings$max_size
  )
  running <- compute_running_es(
    pathway$genes, stats, gsea_param = settings$gsea_param
  )
  chosen_res <- run_single_pathway_gsea(
    go_id, pathway$genes, stats, pathway$description, pathway$ontology, settings
  )

  title <- make_plot_title(chosen_res, opts$title)
  script_dir <- find_script_dir()
  output <- if (is.null(opts$output)) {
    file.path(
      script_dir, "output",
      paste0("gsea_", clean_pathway_id(go_id), ".pdf")
    )
  } else {
    path.expand(opts$output)
  }
  if (!grepl("\\.pdf$", output, ignore.case = TRUE)) {
    stopf("--output must be a .pdf file.")
  }
  png_output <- if (is.null(opts$output_png)) {
    sub("\\.pdf$", ".png", output, ignore.case = TRUE)
  } else {
    path.expand(opts$output_png)
  }
  if (!grepl("\\.png$", png_output, ignore.case = TRUE)) {
    stopf("PNG output path must end in .png.")
  }

  render_gsea_pdf(
    output = output,
    title = title,
    stats = stats,
    running = running,
    chosen_res = chosen_res,
    width = width,
    height = height,
    bins = bins
  )
  render_gsea_png(
    output = png_output,
    title = title,
    stats = stats,
    running = running,
    chosen_res = chosen_res,
    width = width,
    height = height,
    bins = bins
  )

  cat(sprintf(
    paste0(
      "Saved PDF: %s\n",
      "Input DE: %s\n",
      "Pathway: %s\n",
      "Title: %s\n",
      "Ranked Entrez IDs: %d\n",
      "Genes in ranked universe: %d\n",
      "ES: %.6f | NES: %.3f | NOM p-val: %s\n"
    ),
    normalizePath(output, winslash = "/", mustWork = TRUE),
    deg_file,
    go_id,
    title,
    length(stats),
    length(running$hit_ranks),
    running$es,
    as.numeric(chosen_res$NES),
    format_p_value(as.numeric(chosen_res$pval))
  ))
  cat(
    "Saved PNG: ",
    normalizePath(png_output, winslash = "/", mustWork = TRUE),
    "\n",
    sep = ""
  )
  invisible(c(
    pdf = normalizePath(output, winslash = "/", mustWork = TRUE),
    png = normalizePath(png_output, winslash = "/", mustWork = TRUE)
  ))
}

if (sys.nframe() == 0L) {
  main()
}
