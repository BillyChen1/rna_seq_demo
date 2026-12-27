#!/usr/bin/env Rscript

### =============================================================================
### Plot one GSEA pathway as publication-style PNG and vector PDF
### =============================================================================
### Reads the ranked Entrez statistics and GSEA objects saved by 05_gsea.R.
###
### Examples (run from the project root):
###   Rscript bulk_rna_seq/plot_gsea_pathway.R --pathway GO:0002250
###   Rscript bulk_rna_seq/plot_gsea_pathway.R --pathway "adaptive immune response"
###   Rscript bulk_rna_seq/plot_gsea_pathway.R --pathway GO:0002250 --output figures/GO0002250.pdf
###   (a matching GO0002250.png is written alongside the PDF)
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
      "  Rscript bulk_rna_seq/plot_gsea_pathway.R --pathway <GO ID or pathway name> [options]\n\n",
      "Required:\n",
      "  --pathway <value>       Exact GO/pathway ID, exact description, or unique text fragment\n\n",
      "Options:\n",
      "  --gsea-rdata <file>     GSEA Rdata from 05_gsea.R\n",
      "                          Default: output/{project}/gsea/gsea_results.Rdata\n",
      "  --output <file.pdf>     Output PDF path; default PNG uses the same basename\n",
      "                          Default: output/{project}/gsea/gsea_plot_<pathway>.pdf\n",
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
    pathway = NULL,
    gsea_rdata = NULL,
    output = NULL,
    title = NULL,
    width = 7.5,
    height = 4.7,
    bins = 90L,
    output_png = NULL,
    preview_png = NULL,
    help = FALSE
  )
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
        stopf("Unknown option: --", gsub("_", "-", key, fixed = TRUE))
      }
      opts[[key]] <- value
    } else if (is.null(opts$pathway)) {
      opts$pathway <- arg
    } else {
      stopf("Unexpected positional argument: ", arg)
    }
    i <- i + 1L
  }
  opts
}

find_project_root <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    script_path <- sub("^--file=", "", file_arg[[1]])
    script_dir <- dirname(
      normalizePath(script_path, winslash = "/", mustWork = TRUE)
    )
  } else {
    script_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  }

  candidates <- unique(c(dirname(script_dir), script_dir))
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "config", "config.yml"))) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }

  stopf(
    "Project configuration not found. Run this script from the project root ",
    "or via Rscript bulk_rna_seq/plot_gsea_pathway.R."
  )
}

clean_pathway_id <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

normalize_text <- function(x) {
  tolower(trimws(as.character(x)))
}

find_pathway_index <- function(query, gsea_res) {
  query_clean <- normalize_text(query)
  ids <- as.character(gsea_res$pathway)
  descriptions <- if ("Description" %in% colnames(gsea_res)) {
    as.character(gsea_res$Description)
  } else {
    rep(NA_character_, nrow(gsea_res))
  }

  exact_id <- which(normalize_text(ids) == query_clean)
  if (length(exact_id) == 1L) {
    return(exact_id)
  }

  exact_desc <- which(!is.na(descriptions) & normalize_text(descriptions) == query_clean)
  if (length(exact_desc) == 1L) {
    return(exact_desc)
  }
  if (length(exact_desc) > 1L) {
    stopf(
      "Description matches multiple pathways: ",
      paste(ids[exact_desc], collapse = ", "),
      ". Please supply one exact pathway ID."
    )
  }

  searchable <- paste(ids, descriptions)
  partial <- which(grepl(query_clean, normalize_text(searchable), fixed = TRUE))
  if (length(partial) == 1L) {
    return(partial)
  }
  if (length(partial) > 1L) {
    shown <- head(ids[partial], 12L)
    suffix <- if (length(partial) > 12L) ", ..." else ""
    stopf(
      "'", query, "' is ambiguous and matches ", length(partial), " pathways: ",
      paste(shown, collapse = ", "), suffix,
      ". Please use an exact pathway ID."
    )
  }

  stopf(
    "No pathway matched '", query,
    "'. Use an exact pathway ID from gsea_results.csv."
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

render_gsea_png_preview <- function(output, title, stats, running, chosen_res,
                                    width = 7.5, height = 4.7, bins = 90L,
                                    resolution = 300) {
  if (!requireNamespace("ragg", quietly = TRUE)) {
    stopf("Package 'ragg' is required for --preview-png.")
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
  if (is.null(opts$pathway) || !nzchar(trimws(opts$pathway))) {
    print_usage()
    stopf("Please provide --pathway.")
  }

  project_root <- find_project_root()
  config_path <- file.path(project_root, "config", "config.yml")
  if (!file.exists(config_path)) {
    stopf("Project configuration not found: ", config_path)
  }
  config <- yaml::read_yaml(config_path)
  project <- config$project
  project_dir <- file.path(project_root, "output", project)
  gsea_dir <- file.path(project_dir, "gsea")

  gsea_rdata <- if (is.null(opts$gsea_rdata)) {
    file.path(gsea_dir, "gsea_results.Rdata")
  } else {
    opts$gsea_rdata
  }
  if (!file.exists(gsea_rdata)) {
    stopf(
      "GSEA Rdata not found: ", gsea_rdata,
      ". Run 05_gsea.R first or provide --gsea-rdata."
    )
  }

  gsea_env <- new.env(parent = emptyenv())
  load(gsea_rdata, envir = gsea_env)
  required_objects <- c("ranked_stats", "pathways", "gsea_res")
  missing_objects <- required_objects[
    !vapply(required_objects, exists, logical(1), envir = gsea_env, inherits = FALSE)
  ]
  if (length(missing_objects) > 0) {
    stopf(
      "The Rdata file is missing object(s): ",
      paste(missing_objects, collapse = ", ")
    )
  }

  stats <- gsea_env$ranked_stats
  pathways <- gsea_env$pathways
  gsea_res <- as.data.frame(gsea_env$gsea_res)
  if (!is.numeric(stats) || is.null(names(stats))) {
    stopf("ranked_stats must be a named numeric vector.")
  }
  if (anyDuplicated(names(stats))) {
    stopf("ranked_stats contains duplicated gene names.")
  }
  stats <- stats[order(stats, decreasing = TRUE)]

  pathway_index <- find_pathway_index(opts$pathway, gsea_res)
  chosen_res <- gsea_res[pathway_index, , drop = FALSE]
  pathway_id <- as.character(chosen_res$pathway[[1]])
  pathway_genes <- pathways[[pathway_id]]
  if (is.null(pathway_genes)) {
    stopf("Pathway members are not available for ", pathway_id, ".")
  }

  gsea_param <- if (is.null(config$gsea$parameters$gsea_param)) {
    1
  } else {
    as.numeric(config$gsea$parameters$gsea_param)
  }
  running <- compute_running_es(pathway_genes, stats, gsea_param = gsea_param)

  width <- as.numeric(opts$width)
  height <- as.numeric(opts$height)
  bins <- suppressWarnings(as.integer(opts$bins))
  if (!is.finite(width) || width <= 0 ||
      !is.finite(height) || height <= 0) {
    stopf("--width and --height must be positive numbers.")
  }
  if (is.na(bins) || bins < 2L) {
    stopf("--bins must be an integer >= 2.")
  }

  title <- make_plot_title(chosen_res, opts$title)
  output <- if (is.null(opts$output)) {
    file.path(gsea_dir, paste0("gsea_plot_", clean_pathway_id(pathway_id), ".pdf"))
  } else {
    opts$output
  }
  if (!grepl("\\.pdf$", output, ignore.case = TRUE)) {
    stopf("--output must be a .pdf file.")
  }
  if (!is.null(opts$output_png) && !is.null(opts$preview_png)) {
    stopf("Use only one of --output-png or --preview-png.")
  }
  requested_png <- if (!is.null(opts$output_png)) {
    opts$output_png
  } else {
    opts$preview_png
  }
  png_output <- if (is.null(requested_png)) {
    sub("\\.pdf$", ".png", output, ignore.case = TRUE)
  } else {
    requested_png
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
  render_gsea_png_preview(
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
      "Pathway: %s\n",
      "Title: %s\n",
      "Genes in ranked universe: %d\n",
      "ES: %.6f | NES: %.3f | NOM p-val: %s\n"
    ),
    normalizePath(output, winslash = "/", mustWork = TRUE),
    pathway_id,
    title,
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
