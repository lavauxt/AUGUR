# ---------------------------------------------------------------------------
# Shared report helpers + comprehensive PDF report
# ---------------------------------------------------------------------------
#
# The HTML report is now a Quarto document built in report.R. This
# file holds what both reports share (metric tables, cross-caller charts,
# combine_callers normalisation) and the PDF reports:
#   * a static PDF report built via rmarkdown + tectonic (or a native R
#     graphics fallback), embedding the Venn diagrams, genome plots, PR
#     curves, optional VAF scatters and per-caller tables.
#
# Metric tables are horizontal (one column per metric); the "SNV + INDEL"
# view pools both variant types (EXPECTED/FOUND/TP/FN/FP summed, the
# negative class NOT summed: TN = BED length - pooled EXPECTED) and every
# rate is recomputed (pool_variant_stats() in metrics.R).

#' Detect the best available LaTeX engine for rmarkdown PDF rendering
#'
#' Priority: tectonic > xelatex > pdflatex > lualatex. Returns `NULL` if
#' none is found so the caller can skip PDF generation gracefully.
#' @noRd
detect_latex_engine <- function() {
  candidates <- c("tectonic", "xelatex", "pdflatex", "lualatex")
  for (engine in candidates) {
    if (nzchar(Sys.which(engine))) return(engine)
  }
  NULL
}

# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

#' Build the metrics table for one variant type (HORIZONTAL format)
#'
#' One column per metric, a single value row: EXPECTED/FOUND/TP/FN/FP/TN
#' counts plus the full diagnostic panel (sensitivity, specificity, PPV,
#' NPV, FPR, FNR, FDR, FOR), F1, DOR, MCC, balanced accuracy and Jaccard
#' index. Horizontal layout keeps each
#' caller/variant-type subtab compact; DataTables' scrollX keeps all
#' metrics reachable on narrow screens.
#' @noRd
metrics_table <- function(cmp, bed) {
  total <- bed_length(bed)
  st <- concordance_stats(cmp, total_sites = total)
  metrics_table_from_stats(cmp, st)
}

#' Build the concordance statistics table for one variant type
#'
#' Horizontal view of TP/FN/FP + the paired predictive values (PPV / NPV)
#' and the paired rates (TPR / FPR).
#' @noRd
stats_table <- function(cmp, bed = NULL) {
  total <- if (!is.null(bed)) bed_length(bed) else NA_integer_
  st <- concordance_stats(cmp, total_sites = total)
  stats_table_from_stats(st)
}

#' Same as [metrics_table] but takes a precomputed `st` (so the HTML report
#' can reuse the stats already stored in `metrics_for_caller[[vtype]]$stats`
#' without recomputing). Returns the HORIZONTAL table: one column per
#' metric, a single value row.
#' @noRd
metrics_table_from_stats <- function(cmp, st) {
  metric_names <- c(
    "EXPECTED (ref)", "FOUND (sample)", "POSITIVE (TP)",
    "MISSING (FN)", "NOISE (FP)", "TN (proxy)",
    "Sensitivity (TPR)", "Specificity (TNR)",
    "PPV (Precision)", "NPV",
    "FPR (1 - TNR)", "FNR (1 - TPR)",
    "FDR (1 - PPV)", "FOR (1 - NPV)",
    "F1 score", "DOR",
    "MCC", "Balanced accuracy", "Jaccard (CSI)")
  values <- c(
    cmp$expected, cmp$found, cmp$positive, cmp$missing, cmp$noise,
    st$tn,
    paste0(st$recall, "%"),
    paste0(st$specificity, "%"),
    paste0(st$precision, "%"),
    paste0(st$npv, "%"),
    paste0(st$fpr, "%"),
    paste0(st$fnr, "%"),
    paste0(st$fdr, "%"),
    paste0(st$`for`, "%"),
    paste0(st$f1, "%"),
    st$dor,
    st$mcc, paste0(st$balanced_accuracy, "%"), paste0(st$jaccard, "%"))
  tab <- as.data.frame(as.list(values), stringsAsFactors = FALSE,
                       check.names = FALSE)
  names(tab) <- metric_names
  tab
}

#' Same as [stats_table] but takes a precomputed `st`. Returns the
#' HORIZONTAL table: one column per statistic, a single value row.
#' @noRd
stats_table_from_stats <- function(st) {
  stat_names <- c(
    "True positives (TP)", "False negatives (FN)",
    "False positives (FP)", "True negatives (TN, proxy)",
    "PPV (Precision)", "NPV",
    "Sensitivity (TPR)", "Specificity (TNR)",
    "F1 score", "DOR", "MCC")
  values <- c(
    st$tp, st$fn, st$fp, st$tn,
    paste0(st$precision, "%"), paste0(st$npv, "%"),
    paste0(st$recall, "%"), paste0(st$specificity, "%"),
    paste0(st$f1, "%"), st$dor, st$mcc)
  tab <- as.data.frame(as.list(values), stringsAsFactors = FALSE,
                       check.names = FALSE)
  names(tab) <- stat_names
  tab
}

#' Render a data.frame as an interactive DT datatable
#'
#' `table_class` allows horizontal metric tables to opt into the
#' `metrics-wide` class (wrapped header cells + monospace value cells).
#' @noRd
dt_table <- function(tab, col_names = NULL, page_length = 15L, dom = "Bfrtip",
                     table_class = "compact stripe hover order-column") {
  tab <- as.data.frame(tab, stringsAsFactors = FALSE)
  if (is.null(col_names)) col_names <- names(tab)
  if (length(col_names) != ncol(tab)) {
    stop("`col_names` must have one label per table column.", call. = FALSE)
  }
  colnames(tab) <- as.character(col_names)
  page_length <- max(1L, as.integer(page_length)[1L])
  table_dom <- if (nrow(tab) <= page_length) "t" else dom

  DT::datatable(
    tab,
    rownames = FALSE,
    extensions = "Buttons",
    class = table_class,
    options = list(
      pageLength = page_length,
      autoWidth = TRUE,
      scrollX = TRUE,
      deferRender = TRUE,
      dom = table_dom,
      buttons = c("copy", "csv", "print")
    )
  )
}

# ---------------------------------------------------------------------------
# All-callers view (cross-caller, per variant type)
# ---------------------------------------------------------------------------

#' Build the all-callers metrics table for one variant type (HORIZONTAL)
#'
#' Same metrics and column order as [metrics_table_from_stats], but with
#' ONE ROW PER CALLER and a leading "Caller" column, so the "All callers"
#' QC subtab shows every caller side by side in a single table.
#' @noRd
all_callers_metrics_table <- function(caller_results, vtype) {
  metric_names <- c(
    "EXPECTED (ref)", "FOUND (sample)", "POSITIVE (TP)",
    "MISSING (FN)", "NOISE (FP)", "TN (proxy)",
    "Sensitivity (TPR)", "Specificity (TNR)",
    "PPV (Precision)", "NPV",
    "FPR (1 - TNR)", "FNR (1 - TPR)",
    "FDR (1 - PPV)", "FOR (1 - NPV)",
    "F1 score", "DOR",
    "MCC", "Balanced accuracy", "Jaccard (CSI)")
  have <- vapply(caller_results,
                 function(res) vtype %in% names(res$metrics), logical(1L))
  rows <- lapply(caller_results[have], function(res) {
    m <- res$metrics[[vtype]]
    st <- m$stats
    c(res$caller,
      as.character(c(m$cmp$expected, m$cmp$found, m$cmp$positive,
                     m$cmp$missing, m$cmp$noise, st$tn)),
      paste0(st$recall, "%"), paste0(st$specificity, "%"),
      paste0(st$precision, "%"), paste0(st$npv, "%"),
      paste0(st$fpr, "%"), paste0(st$fnr, "%"),
      paste0(st$fdr, "%"), paste0(st$`for`, "%"),
      paste0(st$f1, "%"), as.character(st$dor),
      st$mcc, paste0(st$balanced_accuracy, "%"), paste0(st$jaccard, "%"))
  })
  if (length(rows) == 0L) {
    tab <- as.data.frame(
      as.list(rep(list(character()), length(metric_names) + 1L)),
      stringsAsFactors = FALSE, check.names = FALSE)
    names(tab) <- c("Caller", metric_names)
    return(tab[0L, , drop = FALSE])
  }
  mat <- do.call(rbind, rows)
  tab <- as.data.frame(mat, stringsAsFactors = FALSE)
  names(tab) <- c("Caller", metric_names)
  tab
}

#' Build the all-callers concordance statistics table (HORIZONTAL)
#'
#' Same statistics as [stats_table_from_stats], one row per caller.
#' @noRd
all_callers_stats_table <- function(caller_results, vtype) {
  stat_names <- c(
    "True positives (TP)", "False negatives (FN)",
    "False positives (FP)", "True negatives (TN, proxy)",
    "PPV (Precision)", "NPV",
    "Sensitivity (TPR)", "Specificity (TNR)",
    "F1 score", "DOR", "MCC")
  have <- vapply(caller_results,
                 function(res) vtype %in% names(res$metrics), logical(1L))
  rows <- lapply(caller_results[have], function(res) {
    st <- res$metrics[[vtype]]$stats
    c(res$caller,
      as.character(c(st$tp, st$fn, st$fp, st$tn)),
      paste0(st$precision, "%"), paste0(st$npv, "%"),
      paste0(st$recall, "%"), paste0(st$specificity, "%"),
      paste0(st$f1, "%"), as.character(st$dor), st$mcc)
  })
  if (length(rows) == 0L) {
    tab <- as.data.frame(
      as.list(rep(list(character()), length(stat_names) + 1L)),
      stringsAsFactors = FALSE, check.names = FALSE)
    names(tab) <- c("Caller", stat_names)
    return(tab[0L, , drop = FALSE])
  }
  mat <- do.call(rbind, rows)
  tab <- as.data.frame(mat, stringsAsFactors = FALSE)
  names(tab) <- c("Caller", stat_names)
  tab
}

#' Per-caller diagnostic-rate bar chart for ONE variant type
#'
#' Like plotly_caller_metrics_chart() from graphs.R, but restricted to a
#' single variant type so the "All callers" QC subtabs can compare every
#' caller per SNV / INDEL.
#' @noRd
plotly_caller_metrics_chart_by_type <- function(caller_results, vtype,
                                                  title = NULL) {
  have <- vapply(caller_results,
                 function(res) vtype %in% names(res$metrics), logical(1L))
  rows <- lapply(caller_results[have], function(res) {
    st <- res$metrics[[vtype]]$stats
    list(caller = res$caller,
         ppv = st$precision_num, npv = st$npv_num,
         sens = st$recall_num, spec = st$specificity_num,
         f1 = st$f1_num)
  })
  if (length(rows) == 0L) return(NULL)
  callers <- vapply(rows, `[[`, character(1L), "caller")
  num <- function(key) vapply(rows, function(r) {
    v <- r[[key]]
    if (is.na(v)) 0 else v
  }, numeric(1L))
  vals <- list(PPV = num("ppv"), NPV = num("npv"),
               Sensitivity = num("sens"), Specificity = num("spec"),
               F1 = num("f1"))
  metric_cols <- list(
    PPV = "#b2182b", NPV = "#2166ac",
    Sensitivity = "rgba(10,122,10,1)",
    Specificity = "rgba(176,96,0,1)", F1 = "#4a4a4a")
  p <- plotly::plot_ly(
    type = "bar", x = callers, y = vals$PPV,
    name = "PPV (Precision)",
    marker = list(color = metric_cols$PPV),
    text = sprintf("%.2f%%", vals$PPV), textposition = "outside",
    hoverinfo = "x+y+name"
  )
  for (m in c("NPV", "Sensitivity", "Specificity", "F1")) {
    p <- p %>% plotly::add_trace(
      x = callers, y = vals[[m]], name = m,
      type = "bar", inherit = FALSE,
      marker = list(color = metric_cols[[m]]),
      text = sprintf("%.2f%%", vals[[m]]), textposition = "outside",
      hoverinfo = "x+y+name"
    )
  }
  p %>% plotly::layout(
    title = list(text = title %||%
                   sprintf("All callers %s diagnostic metrics", vtype),
                 font = list(size = 14), x = 0.5, xanchor = "center"),
    xaxis = list(title = "Caller"),
    yaxis = list(title = "Percent", range = c(0, 110), tickformat = ".0f"),
    barmode = "group",
    legend = list(orientation = "h", x = 0, y = 1.12),
    margin = list(l = 50, r = 20, t = 80, b = 50)
  )
}

#' Cross-caller TP / FN / FP stacked bars for ONE variant type
#'
#' Like plotly_caller_tp_fn_fp() from graphs.R, but restricted to a single
#' variant type and keeping the callers in run order.
#' @noRd
plotly_caller_tp_fn_fp_by_type <- function(caller_results, vtype,
                                            title = NULL) {
  have <- vapply(caller_results,
                 function(res) vtype %in% names(res$metrics), logical(1L))
  rows <- lapply(caller_results[have], function(res) {
    st <- res$metrics[[vtype]]$stats
    list(caller = res$caller,
         tp = as.integer(st$tp), fn = as.integer(st$fn),
         fp = as.integer(st$fp))
  })
  if (length(rows) == 0L) return(NULL)
  df <- data.frame(
    caller = vapply(rows, `[[`, character(1L), "caller"),
    TP = vapply(rows, `[[`, integer(1L), "tp"),
    FN = vapply(rows, `[[`, integer(1L), "fn"),
    FP = vapply(rows, `[[`, integer(1L), "fp"),
    stringsAsFactors = FALSE
  )
  plotly::plot_ly(df, y = ~caller, x = ~TP, type = "bar",
                  orientation = "h", name = "TP (Shared)",
                  marker = list(color = "#4a4a4a")) %>%
    plotly::add_trace(x = ~FN, type = "bar", name = "FN (Missing)",
                      marker = list(color = "#2166ac")) %>%
    plotly::add_trace(x = ~FP, type = "bar", name = "FP (Noise)",
                      marker = list(color = "#b2182b")) %>%
    plotly::layout(
      barmode = "stack",
      title = list(text = title %||%
                   sprintf("All callers %s TP / FN / FP", vtype),
                 font = list(size = 14), x = 0.5, xanchor = "center"),
      xaxis = list(title = "Variant count"),
      yaxis = list(title = "Caller"),
      legend = list(orientation = "h", x = 0, y = 1.12),
      margin = list(l = 90, r = 20, t = 75, b = 50)
    )
}

.QUALITY_NOTE <- paste(
  "AUPRC = average precision of the QUAL sweep (NA when some variants have",
  "no QUAL or QUAL is constant). Ti/Tv uses SNVs only (indels / MNPs are",
  "ignored). GT concordance compares genotypes on the shared (TP) variants",
  "where both VCFs carry a GT.")
.VAF_NOTE <- paste(
  "OPTIONAL: shown only because a VAF field was found in BOTH VCFs. Computed",
  "on the shared (TP) variants that have a VAF in both; the field used on",
  "each side is listed. Lin's CCC penalises bias, Pearson r does not.")

#' Normalise the `combine_callers` option into a list of groups
#'
#' Accepts NULL (no groups), a bare character vector (a single group) or a
#' list of groups; each group is a plain character vector of caller names
#' (label = the names joined by " + ") or a list(name = <label>, callers =
#' c(<names>)). Unknown caller names are dropped; a caller may belong to at
#' most one group (the first group wins).
#' @noRd
normalise_combine_groups <- function(spec, caller_names) {
  if (is.null(spec)) return(list())
  if (is.character(spec)) spec <- list(spec)   # a bare vector = one group
  groups <- lapply(spec, function(g) {
    if (is.character(g)) {
      list(name = paste(g, collapse = " + "), callers = g)
    } else if (is.list(g) && !is.null(g$callers)) {
      list(name = as.character(g$name %||% paste(g$callers, collapse = " + ")),
           callers = as.character(g$callers))
    } else {
      NULL
    }
  })
  out <- list(); taken <- character()
  for (g in Filter(Negate(is.null), groups)) {
    members <- setdiff(unique(g$callers[g$callers %in% caller_names]), taken)
    if (length(members) < 1L) next
    taken <- c(taken, members)
    out[[length(out) + 1L]] <- list(name = g$name, callers = members)
  }
  out
}

# ---------------------------------------------------------------------------
# Comprehensive PDF report via rmarkdown + tectonic
# ---------------------------------------------------------------------------

#' Build the comprehensive PDF report
#'
#' Renders an rmarkdown document to PDF via the tectonic engine. The PDF
#' has: cover, run summary, per-caller tables, cross-caller comparison,
#' embedded Venn diagrams and genome plots, methods, run log.
#' @noRd
write_pdf_report <- function(sample, tag, caller_results, run_dir, datefile,
                              defaults, parent_log, cmp_table,
                              results_dir = "results") {
  out_dir <- file.path(results_dir, sample, "AUGUR", tag)
  rmd_path <- file.path(out_dir, sprintf("%s.analysis.%s.report.Rmd",
                                          sample, datefile))
  pdf_path <- sub("\\.Rmd$", ".pdf", rmd_path)

  build <- defaults$genome_build %||% "GRC37"
  release <- defaults$release %||% "AUGUR 1.8.0"
  yaml_path <- defaults$yaml_path %||% ""
  yaml_text <- if (nzchar(yaml_path) && file.exists(yaml_path)) {
    paste(readLines(yaml_path, warn = FALSE), collapse = "\n")
  } else "(YAML registry path not recorded)"
  log_text <- if (!is.null(parent_log) && file.exists(parent_log)) {
    paste(readLines(parent_log, warn = FALSE), collapse = "\n")
  } else "(no run log)"

  # Collect graph PDFs across callers.
  graph_pdfs <- unlist(lapply(caller_results, function(res) {
    gd <- res$graphs_dir
    if (!is.null(gd) && dir.exists(gd))
      list.files(gd, pattern = "\\.pdf$", full.names = TRUE)
    else character()
  }))

  # Build the per-caller metrics blocks as Markdown tables.
  caller_blocks <- character()
  for (res in caller_results) {
    cm <- res$metrics
    for (vtype in names(cm)) {
      m <- cm[[vtype]]
      cmp <- m$cmp
      st  <- m$stats
      md_rows <- metrics_long_df(m, with_raw = TRUE)
      md_table <- paste(c(
        "| Metric | Value |", "|:---|:---|",
        sprintf("| %s | %s |", md_rows$Metric, md_rows$Value)),
        collapse = "\n")
      caller_blocks <- c(caller_blocks,
                         sprintf("\n### %s \u2014 %s\n\n%s\n\n",
                                 res$caller, vtype, md_table))
    }
  }
  caller_blocks <- paste(caller_blocks, collapse = "\n")

  # Cross-caller comparison table.
  cmp_md <- if (nrow(cmp_table) > 0L) {
    rows <- paste(apply(cmp_table, 1, function(r)
      sprintf("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |",
              r["Caller"], r["Expected"], r["Found"], r["TP"],
              r["FN"], r["FP"], r["PPV"], r["NPV"],
              r["Sensitivity"], r["Specificity"], r["F1"], r["MCC"])
    ), collapse = "\n")
    sprintf("\n| Caller | Expected | Found | TP | FN | FP | PPV | NPV | Sensitivity | Specificity | F1 | MCC |\n|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n%s\n",
            rows)
  } else "(no callers)"

  # Graph includes.
  # Sanitise all paths to forward slashes — on Windows, normalizePath()
  # returns "C:\Users\..." and the \U in \Users is parsed as a Unicode
  # escape when knitr evaluates the chunk, breaking the PDF build.
  sanitize_path <- function(p) {
    p <- gsub("\\", "/", p, fixed = TRUE)
    # Escape any single quotes in the path so the R string literal is valid.
    gsub("'", "\\'", p, fixed = TRUE)
  }
  graph_includes <- if (length(graph_pdfs)) {
    chunks <- vapply(graph_pdfs, function(p) {
      rel <- tryCatch(normalizePath(p, mustWork = TRUE,
                                    winslash = "/"), error = function(e) p)
      rel <- sanitize_path(rel)
      sprintf("\n#### %s\n\n```{r, echo=FALSE, fig.align='center', fig.width=7, fig.height=4.5, out.width='90%%'}\nknitr::include_graphics('%s')\n```\n",
              basename(p), rel)
    }, character(1L))
    paste(chunks, collapse = "\n")
  } else "(no graphs produced)"

  # Caller comparison bar chart (regenerate as PDF for inclusion).
  cmp_chart <- file.path(out_dir, sprintf("%s.caller_comparison.pdf", sample))
  ok <- tryCatch({
    draw_caller_comparison(
      lapply(caller_results, `[[`, "metrics"), cmp_chart,
      title = sprintf("%s / %s -- cross-caller concordance", sample, tag)
    )
  }, error = function(e) NULL)
  cmp_chart_md <- if (!is.null(ok) && file.exists(ok)) {
    chart_path <- sanitize_path(normalizePath(cmp_chart, mustWork = TRUE,
                                               winslash = "/"))
    sprintf("\n```{r, echo=FALSE, fig.align='center', fig.width=7.5, fig.height=4.5, out.width='85%%'}\nknitr::include_graphics('%s')\n```\n",
            chart_path)
  } else ""

  # Detect the best available LaTeX engine. Tectonic is preferred (no
  # system TeX Live needed), but if it's not installed we fall back to
  # xelatex / pdflatex / lualatex. If none is available, we skip the PDF
  # with a clear warning rather than crashing the whole run.
  latex_engine <- detect_latex_engine()
  if (is.null(latex_engine)) {
    cqi_log("PDF report skipped — no LaTeX engine found. ",
            "Install tectonic (recommended) or a TeX Live distribution ",
            "with xelatex / pdflatex to enable PDF output.",
            level = "WARN")
    return(NULL)
  }

  rmd <- sprintf("---\ntitle: \"AUGUR report\"\nsubtitle: \"%s — %s\"\ndate: \"%s\"\noutput:\n  pdf_document:\n    latex_engine: %s\n    toc: true\n    toc_depth: 3\n    fig_caption: false\n---\n\n```{r setup, include=FALSE}\nknitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)\n```\n\n# Run summary\n\n| Field | Value |\n|:---|:---|\n| Sample | %s |\n| Tag | %s |\n| Genome build | %s |\n| Callers tested | %d |\n| Reference variants (unique) | %d |\n| Release | %s |\n\n# Per-caller concordance\n\n%s\n\n# Cross-caller comparison\n\n%s\n\n%s\n\n# Concordance graphs\n\n%s\n\n# Methods\n\nYAML registry path: `%s`\n\n```\n%s\n```\n\nResolved defaults:\n\n- Genome build: %s\n- Genome FASTA: %s\n- bcftools: %s\n- Release: %s\n\n# Run log\n\n```\n%s\n```\n",
    sample, tag, format(Sys.time(), "%Y-%m-%d %H:%M"),
    latex_engine,
    sample, tag, build, length(caller_results),
    length(unique(unlist(lapply(lapply(caller_results, `[[`, "metrics"),
                                 function(m) unique(c(m$SNV$ref_keys,
                                                      m$INDEL$ref_keys)))))),
    release,
    caller_blocks,
    cmp_md,
    cmp_chart_md,
    graph_includes,
    yaml_path, yaml_text,
    build, defaults$genome_fasta, defaults$bcftools_path, release,
    log_text
  )

  writeLines(rmd, rmd_path)
  # Convert to absolute paths BEFORE setwd() — rmarkdown::render resolves
  # the input path relative to the *current* working directory, which we
  # change below to the output dir so the .tex/.pdf intermediates land
  # alongside the report.
  rmd_abs <- normalizePath(rmd_path, mustWork = TRUE)
  pdf_abs <- file.path(out_dir, basename(pdf_path))
  # Render to PDF (tectonic engine).
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(out_dir)
  rmarkdown::render(rmd_abs, output_file = basename(pdf_abs),
                    quiet = TRUE)
  pdf_abs
}

# ---------------------------------------------------------------------------
# Native R PDF report — no LaTeX required (fallback for Windows etc.)
# ---------------------------------------------------------------------------
#
# When no LaTeX engine (tectonic / xelatex / pdflatex) is available, the
# PDF is built entirely in R using grDevices::pdf() + base graphics. The
# draw_* functions in graphs.R accept out_file = NULL to draw on the
# current device, so the same graph code produces both the standalone
# per-caller PDFs and the pages of this combined report.

#' Draw a data.frame as a table on the current graphics device page
#' @noRd
native_draw_table <- function(df, col_names = NULL, title = NULL,
                               subtitle = NULL) {
  if (is.null(col_names)) col_names <- names(df)
  nr <- nrow(df); nc <- ncol(df)
  graphics::plot.new()
  old_par <- graphics::par(mar = c(1.5, 2, 3.5, 2) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)
  # Layout: title at top, table fills the rest
  col_w <- rep(1 / nc, nc)
  x0 <- 0; x_pos <- numeric(nc)
  for (j in seq_len(nc)) { x_pos[j] <- x0 + col_w[j] / 2; x0 <- x0 + col_w[j] }
  y_top <- 0.92; y_bot <- 0.05
  row_h <- (y_top - y_bot) / (nr + 1)
  # Header row
  graphics::rect(0, y_top, 1, y_top - row_h, col = "grey88", border = "grey70")
  for (j in seq_len(nc)) {
    graphics::text(x_pos[j], y_top - row_h / 2, labels = col_names[j],
                   cex = 0.85, font = 2, adj = 0.5)
  }
  # Data rows
  for (i in seq_len(nr)) {
    y_row_top <- y_top - row_h * i
    y_row_bot <- y_row_top - row_h
    if (i %% 2 == 0)
      graphics::rect(0, y_row_top, 1, y_row_bot, col = "grey95", border = NA)
    graphics::rect(0, y_row_top, 1, y_row_bot, border = "grey85")
    for (j in seq_len(nc)) {
      val <- as.character(df[i, j])
      graphics::text(x_pos[j], (y_row_top + y_row_bot) / 2, labels = val,
                     cex = 0.8, adj = 0.5)
    }
  }
  if (!is.null(title))
    graphics::title(main = title, cex.main = 1.1, line = 1.5)
  if (!is.null(subtitle))
    graphics::mtext(subtitle, side = 3, line = 0.2, cex = 0.8,
                    col = grDevices::adjustcolor("black", 0.6))
}

#' Draw a text page (methods YAML, run log) on the current device
#'
#' Unicode characters that the PDF device can't encode (em-dash, etc.) are
#' replaced with ASCII equivalents to avoid `mbcsToSbcs` warnings.
#' @noRd
native_draw_text_page <- function(text, title = NULL) {
  graphics::plot.new()
  old_par <- graphics::par(mar = c(1, 2, 3, 2) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)
  # Sanitize Unicode that the PDF device can't encode.
  text <- native_sanitize_text(text)
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  if (length(lines) > 45L) lines <- lines[1:45]
  graphics::text(0.02, 0.95, labels = paste(lines, collapse = "\n"),
                 adj = c(0, 1), family = "mono", cex = 0.62)
  if (!is.null(title))
    graphics::title(main = title, cex.main = 1.1, line = 1.5)
}

#' Replace Unicode characters the PDF device can't encode with ASCII
#' @noRd
native_sanitize_text <- function(text) {
  text <- gsub("\u2014", "--", text, fixed = TRUE)  # em-dash
  text <- gsub("\u2013", "-",  text, fixed = TRUE)  # en-dash
  text <- gsub("\u2018", "'",  text, fixed = TRUE)  # left single quote
  text <- gsub("\u2019", "'",  text, fixed = TRUE)  # right single quote
  text <- gsub("\u201c", "\"", text, fixed = TRUE)  # left double quote
  text <- gsub("\u201d", "\"", text, fixed = TRUE)  # right double quote
  text <- gsub("\u2026", "...", text, fixed = TRUE) # ellipsis
  text <- gsub("\u00a0", " ",  text, fixed = TRUE)  # non-breaking space
  text
}

#' Build a PDF report entirely in R (no LaTeX engine needed)
#'
#' Uses grDevices::pdf() + base graphics. The draw_* functions from
#' graphs.R are called with out_file = NULL so they draw on the current
#' device page.
#' @noRd
write_pdf_report_native <- function(sample, tag, caller_results, run_dir,
                                     datefile, defaults, parent_log,
                                     cmp_table, results_dir = "results") {
  out_dir <- file.path(results_dir, sample, "AUGUR", tag)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(out_dir,
                        sprintf("%s.analysis.%s.report.pdf", sample, datefile))

  build <- defaults$genome_build %||% "GRC37"
  release <- defaults$release %||% "AUGUR 1.8.0"
  yaml_path <- defaults$yaml_path %||% ""
  yaml_text <- if (nzchar(yaml_path) && file.exists(yaml_path))
                 paste(readLines(yaml_path, warn = FALSE), collapse = "\n")
               else "(YAML registry path not recorded)"
  log_text <- if (!is.null(parent_log) && file.exists(parent_log))
                paste(readLines(parent_log, warn = FALSE), collapse = "\n")
              else "(no run log)"

  grDevices::pdf(pdf_path, width = 8.27, height = 11.69, onefile = TRUE,
                 title = sprintf("AUGUR report - %s / %s", sample, tag))
  on.exit(grDevices::dev.off(), add = TRUE)

  # ---- Page 1: Cover -----------------------------------------------------
  graphics::plot.new()
  graphics::par(mar = c(2, 2, 2, 2))
  graphics::rect(0.05, 0.05, 0.95, 0.95, border = NA,
                 col = grDevices::adjustcolor("grey95", 0.5))
  graphics::abline(h = 0.65, col = .REF_BLUE, lwd = 3)
  graphics::text(0.5, 0.85, "AUGUR report", cex = 2.2, font = 2)
  graphics::text(0.5, 0.75, sprintf("Assessment of Unmatched Genomic Units vs Reference"),
                 cex = 0.9, col = grDevices::adjustcolor("black", 0.6))
  graphics::text(0.5, 0.55, sprintf("%s / %s", sample, tag), cex = 1.6, font = 2)
  graphics::text(0.5, 0.45,
                 sprintf("Build: %s   Callers: %d   Generated: %s",
                         build, length(caller_results), datefile),
                 cex = 0.9, col = grDevices::adjustcolor("black", 0.7))
  graphics::text(0.5, 0.35, release, cex = 0.85,
                 col = grDevices::adjustcolor("black", 0.5))
  graphics::text(0.5, 0.15,
                 "Built with native R graphics (no LaTeX engine required)",
                 cex = 0.7, col = grDevices::adjustcolor("black", 0.4))

  # ---- Page 2: Run summary ----------------------------------------------
  n_variants_ref <- length(unique(unlist(lapply(lapply(caller_results, `[[`,
                                                       "metrics"),
                                                function(m) unique(c(m$SNV$ref_keys,
                                                                     m$INDEL$ref_keys))))))
  native_draw_table(
    data.frame(
      Field = c("Sample", "Tag", "Genome build", "Callers tested",
                "Reference variants", "Release"),
      Value = c(sample, tag, build, length(caller_results),
                n_variants_ref, release),
      stringsAsFactors = FALSE
    ),
    col_names = c("Field", "Value"),
    title = "Run summary",
    subtitle = sprintf("Run dir: %s  /  Results dir: %s", run_dir, results_dir)
  )

  # ---- Pages 3+: Per-caller metrics tables -------------------------------
  for (res in caller_results) {
    cm <- res$metrics
    for (vtype in names(cm)) {
      m <- cm[[vtype]]
      st <- m$stats
      cmp <- m$cmp
      native_draw_table(
        metrics_long_df(m),
        col_names = c("Metric", "Value"),
        title = sprintf("%s -- %s  (%s)", res$caller, vtype, tag),
        subtitle = sprintf("Raw REF=%d   Raw SAMPLE=%d   After filter REF=%d   SAMPLE=%d",
                           m$raw_ref_n, m$raw_sam_n,
                           m$filtered_ref_n, m$filtered_sam_n)
      )
    }
  }

  # ---- Cross-caller comparison page --------------------------------------
  if (nrow(cmp_table) > 0L) {
    native_draw_table(cmp_table, names(cmp_table),
                      title = "Cross-caller comparison",
                      subtitle = "Sorted by F1 descending")
  }

  # Cross-caller bar chart on its own page
  graphics::plot.new()
  graphics::par(mar = c(4.5, 4.5, 4, 2))
  draw_caller_comparison(lapply(caller_results, `[[`, "metrics"),
    out_file = NULL,
    title = sprintf("%s / %s -- cross-caller TP/FN/FP", sample, tag))

  # ---- Graph pages (one graph per page) ----------------------------------
  for (res in caller_results) {
    cm <- res$metrics
    for (vtype in c("SNV", "INDEL")) {
      m <- cm[[vtype]]
      cmp <- compare_variant_sets(m$ref_vcf, m$sam_vcf)
      total_sites <- tryCatch(
        bed_length(read_bed(res$bed_path)), error = function(e) NA_integer_)

      # Venn
      graphics::plot.new()
      draw_venn2(
        counts = list(ref_only = cmp$missing, shared = cmp$positive,
                      sam_only = cmp$noise),
        labels = c("Reference VCF", "Sample VCF"),
        out_file = NULL,
        title = sprintf("%s / %s -- %s Venn (%s)", sample, res$caller,
                        vtype, res$caller),
        subtitle = sprintf("TP=%d  FN=%d  FP=%d",
                           cmp$positive, cmp$missing, cmp$noise)
      )

      # Optional PR curve (defaults: pr_curve = FALSE; there is no ROC curve,
      # see pr_sweep() in metrics.R)
      if (isTRUE(defaults$pr_curve) &&
          !is.null(pr_sweep(m$sam_vcf, m$ref_keys))) {
        graphics::plot.new()
        draw_pr_curve(m$sam_vcf, m$ref_keys, out_file = NULL,
                       title = sprintf("%s / %s -- %s PR", sample,
                                       res$caller, vtype))
      }

      # Optional VAF scatter (only when a VAF exists in both VCFs)
      if (isTRUE(m$stats$vaf$available)) {
        graphics::plot.new()
        draw_vaf_scatter(m$stats$vaf, out_file = NULL,
                         title = sprintf("%s / %s -- %s VAF", sample,
                                         res$caller, vtype))
      }

      # QUAL histogram
      qual_ref <- suppressWarnings(as.numeric(m$ref_vcf@fix[, "QUAL"]))
      qual_sam <- suppressWarnings(as.numeric(m$sam_vcf@fix[, "QUAL"]))
      graphics::plot.new()
      draw_histogram(qual_ref, qual_sam, out_file = NULL,
                      x_label = "QUAL score",
                      title = sprintf("%s / %s -- %s QUAL", sample,
                                      res$caller, vtype))
    }

    # Variant length histogram
    len_ref <- rbind_vcf(list(cm$SNV$ref_vcf, cm$INDEL$ref_vcf))
    len_sam <- rbind_vcf(list(cm$SNV$sam_vcf, cm$INDEL$sam_vcf))
    graphics::plot.new()
    draw_length_histogram(len_ref, len_sam, out_file = NULL,
                          title = sprintf("%s / %s -- variant length",
                                          sample, res$caller))

    # DP and AF histograms
    for (field in c("DP", "AF")) {
      ref_vals <- extract_format_field(m$ref_vcf, field)
      sam_vals <- extract_format_field(m$sam_vcf, field)
      if (length(ref_vals) == 0L && length(sam_vals) == 0L) next
      graphics::plot.new()
      draw_histogram(ref_vals, sam_vals, out_file = NULL, x_label = field,
                      title = sprintf("%s / %s -- %s distribution",
                                      sample, res$caller, field))
    }
  }

  # ---- Methods page(s) ---------------------------------------------------
  native_draw_text_page(yaml_text, title = "Methods -- YAML registry")

  # ---- Run log page(s) ---------------------------------------------------
  native_draw_text_page(log_text, title = "Run log")

  pdf_path
}

# ===========================================================================
# HTML report: Quarto document built from a spec tree (was report.R)
# ===========================================================================

# ---------------------------------------------------------------------------
# Quarto HTML report
# ---------------------------------------------------------------------------
#
# The HTML report is a Quarto document, rendered with the Quarto CLI into ONE
# self-contained file (`embed-resources`). The Quarto files (report.qmd, the
# dark-theme CSS and the tab-resize script) are embedded below in this file as
# strings (`.QMD_TEMPLATE`, `.QMD_HEAD`, `.QMD_TABS`) and written to a scratch
# folder at render time, so there is nothing to install besides the R code.
#
# R builds a small *spec tree* of the report (tabsets, Markdown paragraphs,
# htmlwidgets / DT tables / htmltools blocks); `bundle_from_spec()` flattens
# it to Quarto Markdown (`::: {.panel-tabset}` blocks + one R chunk per
# object) and the list of objects, both saved as `bundle.rds`. The .qmd only
# reads the bundle and `knit_child()`s the Markdown, so all the report logic
# stays in testable R functions.
#
# Quarto is required for the HTML report only; without it AUGUR logs a
# warning and still writes the TSV tables and the PDF report.

# ---- spec tree ------------------------------------------------------------

#' Spec node: an object printed by an R chunk (htmlwidget, DT, tag, ...)
#' @noRd
n_obj <- function(x) if (is.null(x)) NULL else list(type = "obj", obj = x)

#' Spec node: Markdown text
#' @noRd
n_md <- function(text) list(type = "md", text = paste(text, collapse = "\n"))

#' Flatten nodes / lists of nodes / NULLs into a plain list of nodes
#' @noRd
as_nodes <- function(x) {
  if (is.null(x)) return(list())
  if (is.list(x) && is.character(x[["type"]]) && length(x[["type"]]) == 1L &&
      x[["type"]] %in% c("obj", "md", "tabset")) {
    return(list(x))
  }
  if (is.list(x)) {
    out <- unlist(lapply(x, as_nodes), recursive = FALSE)
    return(if (is.null(out)) list() else out)
  }
  list()
}

#' One tab of a tabset: a title and its (flattened) child nodes
#' @noRd
n_tab <- function(title, ...) {
  list(title = title, children = as_nodes(list(...)))
}

#' A tabset; tabs without content are dropped; NULL when none is left
#' @noRd
n_tabset <- function(...) {
  tabs <- Filter(function(t) length(t$children) > 0L, list(...))
  if (length(tabs) == 0L) NULL else list(type = "tabset", tabs = tabs)
}

# ---- Interpretation guides (kept very short: 3-4 lines at most) -----------

# One line-or-two guide per kind of table (collapsible, closed by default).
.HELP <- list(
  metrics = c(
    "TP = in both VCFs, FN = comparator only, FP = your VCF only. Sensitivity = TP/(TP+FN) (how much of the comparator you found); PPV = TP/(TP+FP) (how many calls are right); F1 combines both.",
    "Specificity, NPV, MCC and balanced accuracy need a BED (TN is a proxy) and are NA without one. MCC runs from -1 to 1; Jaccard = TP/(TP+FP+FN)."),
  stats = c(
    "Confusion matrix and headline rates, defined as above. Low PPV = over-calling; low sensitivity = under-calling."),
  metrics_all = c(
    "One row per VCF, same columns as above: higher F1 and MCC are better; compare PPV with sensitivity to spot over- or under-calling."),
  stats_all = c(
    "Confusion counts and headline rates per VCF, for a quick ranking. TN-based columns are NA without a BED."),
  quality = c(
    "AUPRC: how well QUAL ranks true calls first (1 = perfect; NA if QUAL is missing or constant).",
    "Ti/Tv of SNVs: about 2.0-2.1 (genome) or 2.8-3.0 (exome) for true calls; FP near 0.5 means random errors. GT concordance: genotypes that agree on shared variants."),
  vaf = c(
    "VAF of the variants found in both VCFs. Pearson / Spearman: correlation; Lin's CCC also penalises an offset (1 = identical); MAE / RMSE: typical gap; bias > 0: your VCF reports higher VAF."),
  compare = c(
    "SNV + INDEL pooled per VCF, best F1 first. Rank with F1 / MCC, then compare PPV with sensitivity."),
  missing = c(
    "Comparator variants absent from your VCF (FN), in VCF layout: filter by chromosome, type or QUAL. INFO is shortened and rows may be capped; the TSV file has everything."),
  found = c(
    "All variants in your VCF: TP = also in the comparator, FP = not. Filter Status = FP to review extra calls. INFO is shortened and rows may be capped; the TSV file has everything."),
  methods_inputs = c(
    "The comparator and each VCF tested in this run."),
  methods_settings = c(
    "Settings actually used (YAML defaults plus augur() arguments). No BED = TN-based metrics are NA.")
)

# One short paragraph per top-level tab, always visible at the top of the tab.
.TAB_HELP <- c(
  overview = "Headline figures of the comparison: VCFs tested, best F1 and the TP / FN / FP bars per VCF. Start here, then open QC & metrics for the details.",
  qc = "Metrics of each VCF against the comparator. 'All callers' puts them side by side; the other tabs are one VCF (or combined group). SNV + INDEL pools both types, SNV and INDEL split them.",
  percaller = "Ranks the VCFs on SNV + INDEL pooled: higher F1 / MCC is better, and PPV versus sensitivity tells whether a VCF over-calls or under-calls.",
  variants = "The variants behind the counts, one tab per VCF: Missing = comparator only (FN); Found = in your VCF (TP confirmed, FP extra). Filter by column; full lists are in the TSV files.",
  graphs = "Visual summaries per VCF and variant type: overlap (Venn), QUAL / depth / length distributions, genome distribution, and a VAF scatter when available.",
  methods = "What was compared and with which settings, to reproduce the run.",
  run = "Run log; warnings (missing BED or FASTA, skipped steps) appear here."
)

#' Collapsible "How to read this table" block (a few short lines)
#' @noRd
help_node <- function(key) {
  lines <- .HELP[[key]]
  if (is.null(lines)) return(NULL)
  n_obj(htmltools::tags$details(
    class = "howto",
    htmltools::tags$summary("How to read this table"),
    htmltools::tags$ul(lapply(lines, htmltools::tags$li))))
}

#' Short always-visible "how to read this tab" paragraph
#' @noRd
tab_help_node <- function(key) {
  txt <- .TAB_HELP[[key]]
  if (is.null(txt)) return(NULL)
  n_obj(htmltools::tags$p(class = "tabhelp", txt))
}

#' Titled table = title + "how to read" + optional note + DT table
#'
#' `tab` is a data.frame (rendered with [dt_table()]) or NULL (nothing).
#' @noRd
table_block <- function(title, tab, help = NULL, note = NULL) {
  if (is.null(tab) || nrow(tab) == 0L) return(NULL)
  as_nodes(list(
    n_md(paste0("**", title, "**")),
    if (!is.null(help)) help_node(help),
    if (!is.null(note)) n_md(paste0("*", note, "*")),
    n_obj(dt_table(tab, table_class = "compact stripe hover order-column metrics-wide"))
  ))
}

#' Back-compatible alias of table_block() (kept for the optional tables)
#' @noRd
dt_nodes <- function(title, tab, note = NULL, help = NULL) {
  table_block(title, tab, help = help, note = note)
}

#' Flatten a spec into Quarto Markdown and its objects
#'
#' Tabs are Markdown headings inside `::: {.panel-tabset}` fences, nested
#' tabsets use deeper heading levels. Every object becomes an unlabelled R
#' chunk `OBJS[[k]]` (auto-printed, so htmlwidget dependencies are collected
#' when the document is knitted).
#' @return `list(md = <character>, objs = <list>)`.
#' @noRd
bundle_from_spec <- function(nodes, level = 2L) {
  objs <- list()
  emit <- function(node, level) {
    switch(node$type,
      md = c("", node$text, ""),
      obj = {
        objs[[length(objs) + 1L]] <<- node$obj
        c("", "```{r}", sprintf("OBJS[[%d]]", length(objs)), "```", "")
      },
      tabset = c(
        "", "::: {.panel-tabset}",
        unlist(lapply(node$tabs, function(t) {
          c("", paste0(strrep("#", level), " ", t$title), "",
            unlist(lapply(t$children, emit, level = level + 1L)))
        })),
        ":::", ""),
      character())
  }
  md <- unlist(lapply(as_nodes(nodes), emit, level = level))
  list(md = md, objs = objs)
}

# ---- Quarto CLI -----------------------------------------------------------

#' Locate the Quarto CLI (QUARTO_PATH, PATH, or the quarto R package)
#' @return Path of the executable, or NULL.
#' @noRd
find_quarto <- function() {
  p <- Sys.getenv("QUARTO_PATH", "")
  if (nzchar(p) && file.exists(p)) return(p)
  p <- unname(Sys.which("quarto"))
  if (nzchar(p)) return(p)
  if (requireNamespace("quarto", quietly = TRUE)) {
    p <- tryCatch(quarto::quarto_path(), error = function(e) NULL)
    if (!is.null(p) && length(p) == 1L && nzchar(p)) return(p)
  }
  NULL
}

#' Write the embedded Quarto template files into `dir`
#' @return The three paths written.
#' @noRd
write_quarto_template <- function(dir) {
  files <- c(report.qmd = .QMD_TEMPLATE, head.html = .QMD_HEAD, tabs.html = .QMD_TABS)
  for (nm in names(files)) writeLines(files[[nm]], file.path(dir, nm), useBytes = TRUE)
  file.path(dir, names(files))
}

#' Render the Quarto report
#'
#' Writes the embedded template to a scratch folder next to the output,
#' saves the bundle, runs `quarto render` and moves the single self-contained
#' HTML to `out_html`.
#' @return `out_html` on success, NULL otherwise (a warning is logged).
#' @noRd
render_quarto_report <- function(bundle, out_html, quarto_bin = find_quarto(),
                                 log_file = NULL) {
  if (is.null(quarto_bin)) {
    cqi_log("HTML report skipped: the Quarto CLI was not found. Install ",
            "Quarto (https://quarto.org) or set QUARTO_PATH; the TSV tables ",
            "and the PDF report are still produced.",
            level = "WARN", log_file = log_file)
    return(NULL)
  }
  work <- file.path(dirname(out_html),
                    paste0(".augur_quarto_", format(Sys.time(), "%H%M%S"),
                           "_", Sys.getpid()))
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  write_quarto_template(work)
  saveRDS(bundle, file.path(work, "bundle.rds"))

  qmd <- normalizePath(file.path(work, "report.qmd"), winslash = "/")
  old_r <- Sys.getenv("QUARTO_R", unset = NA)
  Sys.setenv(QUARTO_R = normalizePath(R.home("bin"), winslash = "/"))
  on.exit(if (is.na(old_r)) Sys.unsetenv("QUARTO_R") else
            Sys.setenv(QUARTO_R = old_r), add = TRUE)

  out <- suppressWarnings(system2(
    quarto_bin, c("render", shQuote(qmd), "--to", "html"),
    stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status") %||% 0L
  built <- file.path(work, "report.html")

  if (status != 0L || !file.exists(built)) {
    cqi_log("Quarto render failed (exit ", status, "); scratch folder kept ",
            "for debugging: ", work, level = "WARN", log_file = log_file)
    cqi_log(paste(utils::tail(out, 15L), collapse = "\n"),
            level = "WARN", log_file = log_file)
    return(NULL)
  }
  dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)
  file.copy(built, out_html, overwrite = TRUE)
  unlink(work, recursive = TRUE)
  out_html
}

# ---- report content --------------------------------------------------------

#' Key-figure tiles of the Overview tab
#' @noRd
kpi_tiles <- function(items) {
  htmltools::tags$div(class = "kpi-grid", lapply(items, function(it) {
    htmltools::tags$div(class = "kpi",
      htmltools::tags$div(class = "kpi-label", it[[1L]]),
      htmltools::tags$div(class = "kpi-value", it[[2L]]))
  }))
}

#' A responsive grid of widgets
#' @noRd
widget_grid <- function(widgets) {
  htmltools::tags$div(class = "graphs-grid", lapply(widgets, function(w) {
    htmltools::tags$div(class = "graph-card", plotly::as_widget(w))
  }))
}

#' Build the HTML report (Quarto) and the PDF report
#'
#' Produces `<results_dir>/<sample>.<tag>.<datefile>.report.html` (one
#' self-contained Quarto HTML file) and the PDF report under
#' `<results_dir>/<sample>/AUGUR/<tag>/`.
#' @noRd
write_report <- function(sample, tag, caller_results, run_dir, datefile,
                         defaults, parent_log = NULL,
                         results_dir = "results", combine_callers = NULL) {
  out_dir <- file.path(results_dir, sample, "AUGUR", tag)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  build <- defaults$genome_build %||% "GRC37"
  release <- defaults$release %||% "AUGUR 1.8.0"
  yaml_path <- defaults$yaml_path %||% ""

  per_caller_metrics <- lapply(caller_results, `[[`, "metrics")
  cmp_table <- caller_comparison_table(per_caller_metrics)

  # ---- Combined-caller groups (the combine_callers option) ---------------
  # Each group pools its members' variant sets per variant type (union
  # semantics, shared variants count once); every metric is recomputed and
  # every graph rebuilt, so the group behaves exactly like one caller.
  all_caller_names <- vapply(caller_results,
                             function(res) res$caller, character(1L))
  combine_groups <- normalise_combine_groups(
    combine_callers %||% defaults$combine_callers, all_caller_names)

  # BED length recovered from the per-type metrics (TN + EXPECTED is the
  # same for every caller and variant type); NA when unknown/inconsistent.
  total_sites_vec <- unique(unlist(lapply(per_caller_metrics, function(m) {
    vapply(m, function(e) as.numeric(e$stats$tn) + as.numeric(e$cmp$expected),
           numeric(1L))
  })))
  total_sites <- if (length(total_sites_vec) == 1L) total_sites_vec else NA_real_

  merge_caller_group <- function(group) {
    members <- caller_results[all_caller_names %in% group$callers]
    metrics <- list()
    ref_full_parts <- list(); sam_full_parts <- list()
    for (vtype in c("SNV", "INDEL")) {
      ref_v <- dedup_vcf_by_keys(rbind_vcf(lapply(members, function(r)
        r$metrics[[vtype]]$ref_vcf)))
      sam_v <- dedup_vcf_by_keys(rbind_vcf(lapply(members, function(r)
        r$metrics[[vtype]]$sam_vcf)))
      # rbind_vcf() returns NULL when every member is empty for this type.
      if (is.null(ref_v)) ref_v <- empty_vcf(members[[1L]]$metrics[[vtype]]$ref_vcf)
      if (is.null(sam_v)) sam_v <- empty_vcf(members[[1L]]$metrics[[vtype]]$sam_vcf)
      cmp_v <- compare_variant_sets(ref_v, sam_v)
      metrics[[vtype]] <- list(
        caller = group$name, cmp = cmp_v,
        stats = concordance_stats_full(
          cmp_v, total_sites = total_sites, ref_vcf = ref_v, sam_vcf = sam_v,
          vaf_opts = vaf_opts_from_defaults(defaults)),
        ref_vcf = ref_v, sam_vcf = sam_v
      )
      ref_full_parts[[length(ref_full_parts) + 1L]] <- ref_v
      sam_full_parts[[length(sam_full_parts) + 1L]] <- sam_v
    }
    pooled <- tryCatch(pool_variant_stats(metrics), error = function(e) NULL)
    pgs <- build_plotly_graphs(
      ref_split = list(SNV = metrics$SNV$ref_vcf, INDEL = metrics$INDEL$ref_vcf),
      sam_split = list(SNV = metrics$SNV$sam_vcf, INDEL = metrics$INDEL$sam_vcf),
      caller = group$name, total_sites = total_sites,
      ref_vcf_full = rbind_vcf(ref_full_parts),
      sam_vcf_full = rbind_vcf(sam_full_parts),
      sample = sample, tag = tag,
      vaf_by_type = list(SNV = metrics$SNV$stats$vaf,
                         INDEL = metrics$INDEL$stats$vaf,
                         `SNV+INDEL` = pooled$stats$vaf),
      pr_curve = defaults$pr_curve
    )
    list(caller = group$name, sample = sample, tag = tag,
         metrics = metrics, plotly_graphs = pgs)
  }
  combined_group_results <- Filter(Negate(is.null), lapply(combine_groups, function(g)
    tryCatch(merge_caller_group(g), error = function(e) {
      cqi_log("Combined view '", g$name, "' skipped: ", conditionMessage(e),
              level = "WARN", log_file = parent_log)
      NULL
    })))

  # "All callers" always aggregates EVERY caller. A caller gets its own view
  # unless it is the legacy "default" fallback caller or already represented
  # by a combined group; merged groups always get one.
  grouped_callers <- unlist(lapply(combine_groups, `[[`, "callers"))
  view_results <- c(
    combined_group_results,
    caller_results[!all_caller_names %in% c("default", grouped_callers)]
  )

  # ---- "SNV + INDEL" pooled metrics per caller ----------------------------
  all_variants_label <- "SNV + INDEL"
  with_combined_variants <- function(res) {
    comb <- pool_variant_stats(res$metrics)
    if (is.null(comb)) return(res)
    res$metrics <- c(stats::setNames(list(comb), all_variants_label), res$metrics)
    res
  }
  caller_results_views <- lapply(caller_results, with_combined_variants)
  view_results_views   <- lapply(view_results,   with_combined_variants)
  plotly_key <- function(vtype)
    if (identical(vtype, all_variants_label)) "SNV+INDEL" else vtype
  vtypes_of <- function(res) {
    v <- names(res$metrics)
    c(intersect(all_variants_label, v), setdiff(v, all_variants_label))
  }
  themed <- function(w) if (is.null(w)) NULL else plotly::as_widget(w)
  # Cross-caller charts get the dark dashboard theme; a failure only drops
  # the chart (the tables remain).
  safe_chart <- function(expr) tryCatch(
    plotly::as_widget(plotly_dashboard_theme(expr)), error = function(e) NULL)

  # ======================= Overview ========================================
  n_callers <- length(caller_results)
  n_variants_ref <- length(unique(unlist(lapply(per_caller_metrics, function(m) {
    unique(c(m$SNV$ref_keys, m$INDEL$ref_keys))
  }))))
  n_variants_sam <- length(unique(unlist(lapply(per_caller_metrics, function(m) {
    unique(c(m$SNV$sam_keys, m$INDEL$sam_keys))
  }))))
  best <- if (nrow(cmp_table) > 0L) cmp_table[1L, ] else NULL
  tiles <- list(
    list("Reference build", build),
    list("VCFs tested", n_callers),
    list("Comparator variants", format(n_variants_ref, big.mark = ",")),
    list("Sample variants (union)", format(n_variants_sam, big.mark = ",")))
  if (!is.null(best)) {
    tiles <- c(tiles, list(
      list("Best F1", paste0(best$F1, "%  (", best$Caller, ")")),
      list("Its PPV / Sensitivity", paste0(best$PPV, "% / ", best$Sensitivity, "%")),
      list("Its MCC", best$MCC)))
  }
  overview_nodes <- as_nodes(list(
    n_obj(kpi_tiles(tiles)),
    if (nrow(cmp_table) > 0L) n_obj(safe_chart(plotly_caller_tp_fn_fp(
      per_caller_metrics,
      title = sprintf("%s / %s -- cross-caller TP / FN / FP", sample, tag))))
  ))

  # ======================= QC & metrics ====================================
  qc_view_tabs <- list()
  qc_view_tabs[[1L]] <- n_tab("All callers", n_tabset_from(
    lapply(unique(unlist(lapply(caller_results_views, vtypes_of))), function(vtype) {
      n_tab(vtype,
        n_obj(safe_chart(plotly_caller_metrics_chart_by_type(
          caller_results_views, vtype,
          title = sprintf("%s / %s -- all callers %s PPV / NPV / Sens / Spec / F1",
                          sample, tag, vtype)))),
        n_obj(safe_chart(plotly_caller_tp_fn_fp_by_type(
          caller_results_views, vtype,
          title = sprintf("%s / %s -- all callers %s TP / FN / FP",
                          sample, tag, vtype)))),
        table_block("Counts and derived metrics -- one row per caller",
                    all_callers_metrics_table(caller_results_views, vtype),
                    help = "metrics_all"),
        table_block("Concordance statistics -- one row per caller",
                    all_callers_stats_table(caller_results_views, vtype),
                    help = "stats_all"),
        table_block("Call quality and genotype",
                    all_callers_quality_table(caller_results_views, vtype),
                    help = "quality", note = .QUALITY_NOTE),
        table_block("VAF concordance",
                    all_callers_vaf_table(caller_results_views, vtype),
                    help = "vaf", note = .VAF_NOTE))
    })))
  for (res in view_results_views) {
    qc_view_tabs[[length(qc_view_tabs) + 1L]] <- n_tab(res$caller, n_tabset_from(
      lapply(vtypes_of(res), function(vtype) {
        m <- res$metrics[[vtype]]; st <- m$stats
        diag <- res$plotly_graphs[[paste0("diagnostic.", plotly_key(vtype))]]
        n_tab(vtype,
          n_obj(themed(diag)),
          table_block("Counts and derived metrics",
                      metrics_table_from_stats(m$cmp, st), help = "metrics"),
          table_block("Concordance statistics",
                      stats_table_from_stats(st), help = "stats"),
          table_block("Call quality and genotype",
                      quality_table_from_stats(st), help = "quality",
                      note = .QUALITY_NOTE),
          table_block("VAF concordance",
                      vaf_table_from_stats(st), help = "vaf", note = .VAF_NOTE))
      })))
  }
  qc_nodes <- n_tabset_from(qc_view_tabs)

  # ======================= Per-caller comparison ===========================
  compare_nodes <- as_nodes(list(
    n_obj(safe_chart(plotly_caller_metrics_chart(
      per_caller_metrics,
      title = sprintf("%s / %s -- per-caller PPV / NPV / Sens / Spec / F1", sample, tag)))),
    n_obj(safe_chart(plotly_caller_tp_fn_fp(
      per_caller_metrics,
      title = sprintf("%s / %s -- caller TP / FN / FP breakdown", sample, tag)))),
    table_block("Comparison table (SNV + INDEL pooled per VCF, sorted by F1)",
                cmp_table[, setdiff(names(cmp_table), "F1_num"), drop = FALSE],
                help = "compare")))

  # ======================= Variants: missing and found ======================
  # One tab per caller (and per combined group): the variants missing from
  # the sample (FN) and every variant found in it (TP + FP), in VCF layout.
  max_rows <- defaults$max_variant_rows %||% 5000
  variant_block <- function(d, help_key, tsv_file) {
    if (is.null(d$table)) return(n_md("*No variant in this list.*"))
    capped <- d$total > d$shown
    note <- c(
      if (capped) sprintf("Showing the first %s of %s variants (sorted by position).",
                          format(d$shown, big.mark = ","), format(d$total, big.mark = ",")),
      if (!is.na(tsv_file) && nzchar(tsv_file))
        sprintf("Complete list with full INFO: %s", tsv_file))
    as_nodes(list(
      help_node(help_key),
      if (length(note) > 0L) n_md(paste0("*", paste(note, collapse = " "), "*")),
      n_obj(dt_variants(d$table))))
  }
  variants_tabs <- lapply(c(combined_group_results, caller_results), function(res) {
    vl <- tryCatch(variant_lists(res$metrics), error = function(e) {
      cqi_log("Variant lists skipped for ", res$caller, ": ", conditionMessage(e),
              level = "WARN", log_file = parent_log)
      NULL
    })
    if (is.null(vl)) return(NULL)
    miss <- variant_display(vl$missing, max_rows)
    fnd  <- variant_display(vl$found, max_rows)
    tsv  <- res$variant_tsv
    tsv_of <- function(k) if (length(tsv) > 0L && !is.null(tsv[[k]])) tsv[[k]] else NA_character_
    n_tab(res$caller, n_tabset_from(list(
      n_tab(sprintf("Missing (FN): %s", format(miss$total, big.mark = ",")),
            variant_block(miss, "missing", tsv_of("missing"))),
      n_tab(sprintf("Found (TP + FP): %s", format(fnd$total, big.mark = ",")),
            variant_block(fnd, "found", tsv_of("found"))))))
  })
  variants_nodes <- n_tabset_from(variants_tabs)

  # ======================= Graphs ==========================================
  group_of <- function(name) {
    if (grepl("\\.SNV\\+INDEL$", name)) "SNV + INDEL"
    else if (grepl("\\.SNV$", name)) "SNV"
    else if (grepl("\\.INDEL$", name)) "INDEL"
    else "Sample overview"
  }
  group_order <- c("SNV + INDEL", "SNV", "INDEL", "Sample overview")
  graph_widgets <- function(res) {
    pgs <- res$plotly_graphs
    pgs <- pgs[!vapply(pgs, is.null, logical(1L))]
    pgs <- pgs[!startsWith(names(pgs), "diagnostic.")]   # shown in QC & metrics
    pgs
  }
  graphs_view_tabs <- list()
  # all callers side by side
  items <- list()
  for (res in caller_results) {
    for (nm in names(graph_widgets(res))) {
      items[[length(items) + 1L]] <- list(group = group_of(nm),
                                          widget = graph_widgets(res)[[nm]])
    }
  }
  if (length(items) > 0L) {
    graphs_view_tabs[[1L]] <- n_tab("All callers", n_md(
      "*Every caller side by side; each chart title names its caller.*"),
      n_tabset_from(lapply(group_order, function(g) {
        sel <- Filter(function(it) identical(it$group, g), items)
        if (length(sel) == 0L) return(NULL)
        n_tab(g, n_obj(widget_grid(lapply(sel, `[[`, "widget"))))
      })))
  }
  for (res in view_results) {
    pgs <- graph_widgets(res)
    if (length(pgs) == 0L) next
    graphs_view_tabs[[length(graphs_view_tabs) + 1L]] <- n_tab(res$caller,
      n_tabset_from(lapply(group_order, function(g) {
        sel <- pgs[vapply(names(pgs), group_of, character(1L)) == g]
        if (length(sel) == 0L) return(NULL)
        n_tab(g, n_obj(widget_grid(unname(sel))))
      })))
  }
  graphs_nodes <- if (length(graphs_view_tabs) > 0L) n_tabset_from(graphs_view_tabs) else
    n_md("*No graphs were produced for this comparison.*")

  # ======================= Methods and run log =============================
  ref_path <- caller_results[[1L]]$ref_vcf_path %||% "(path not recorded)"
  bed_path <- caller_results[[1L]]$bed_path
  inputs_tab <- data.frame(
    Role = c("Comparator (reference)", rep("VCF tested", length(caller_results))),
    Name = c(tag, vapply(caller_results, function(res) res$caller, character(1L))),
    Path = c(ref_path, vapply(caller_results, function(res)
      res$sam_vcf_path %||% "(path not recorded)", character(1L))),
    stringsAsFactors = FALSE)
  settings_tab <- data.frame(
    Setting = c("Genome build", "Genome FASTA", "bcftools", "BED",
                "VAF comparison", "Precision-recall chart",
                "Variant table rows (HTML)", "Config (YAML)", "Release"),
    Value = c(
      build,
      if (nzchar(defaults$genome_fasta %||% "")) defaults$genome_fasta else "(none)",
      defaults$bcftools_path %||% "bcftools",
      if (is.null(bed_path)) "(none: all variants compared, TN-based metrics are NA)" else bed_path,
      if (isFALSE(defaults$compare_vaf)) "disabled" else "automatic (only if a VAF is in both VCFs)",
      if (isTRUE(defaults$pr_curve)) "shown" else "hidden (AUPRC is still reported)",
      if (is.na(max_rows) || max_rows <= 0) "no cap" else format(max_rows, big.mark = ","),
      if (nzchar(yaml_path)) yaml_path else "(none: built-in defaults)",
      release),
    stringsAsFactors = FALSE)
  yaml_text <- if (nzchar(yaml_path) && file.exists(yaml_path)) {
    paste(readLines(yaml_path, warn = FALSE), collapse = "\n")
  } else NULL
  methods_nodes <- as_nodes(list(
    table_block("Inputs", inputs_tab, help = "methods_inputs"),
    table_block("Resolved settings", settings_tab, help = "methods_settings"),
    if (!is.null(yaml_text)) n_md("**YAML config used for defaults**"),
    if (!is.null(yaml_text)) n_obj(htmltools::tags$pre(yaml_text))))

  log_text <- if (!is.null(parent_log) && file.exists(parent_log)) {
    paste(readLines(parent_log, warn = FALSE), collapse = "\n")
  } else "(no run log)"

  # ======================= Compose =========================================
  head_node <- n_obj(htmltools::tags$div(class = "report-head",
    htmltools::tags$div(class = "brand",
      htmltools::tags$span(class = "brand-mark", "A"),
      htmltools::tags$div(
        htmltools::tags$div(class = "brand-title",
                            sprintf("%s  vs  %s", sample, tag)),
        htmltools::tags$div(class = "brand-meta",
          sprintf("%s  -  build %s  -  %s", release, build,
                  format(Sys.time(), "%Y-%m-%d %H:%M"))))),
    htmltools::tags$div(class = "pills",
      htmltools::tags$span(class = "pill", sprintf("%d VCF(s)", n_callers)))))

  spec <- as_nodes(list(
    head_node,
    n_tabset_from(list(
      n_tab("Overview", tab_help_node("overview"), overview_nodes),
      n_tab("QC & metrics", tab_help_node("qc"), qc_nodes),
      n_tab("Per-caller", tab_help_node("percaller"), compare_nodes),
      n_tab("Variants", tab_help_node("variants"), variants_nodes),
      n_tab("Graphs", tab_help_node("graphs"), graphs_nodes),
      n_tab("Methods", tab_help_node("methods"), methods_nodes),
      n_tab("Run", tab_help_node("run"), n_obj(htmltools::tags$pre(log_text)))
    ))))
  bundle <- bundle_from_spec(spec)

  out_html <- file.path(results_dir,
                        sprintf("%s.%s.%s.report.html", sample, tag, datefile))
  html_path <- tryCatch(
    render_quarto_report(bundle, out_html, log_file = parent_log),
    error = function(e) {
      cqi_log("Quarto HTML report failed: ", conditionMessage(e),
              level = "WARN", log_file = parent_log)
      NULL
    })

  # ---- PDF report --------------------------------------------------------
  # Try LaTeX first (nicer output); fall back to native R PDF builder when
  # no LaTeX engine is available (e.g. Windows without tectonic/TeX Live).
  latex_engine <- detect_latex_engine()
  pdf_path <- if (!is.null(latex_engine)) {
    tryCatch(
      write_pdf_report(sample, tag, caller_results, run_dir, datefile,
                       defaults, parent_log, cmp_table,
                       results_dir = results_dir),
      error = function(e) {
        cqi_log("LaTeX PDF failed (", conditionMessage(e),
                ") -- falling back to native R PDF builder.", level = "WARN")
        NULL
      }
    )
  } else NULL

  if (is.null(pdf_path)) {
    pdf_path <- tryCatch(
      write_pdf_report_native(sample, tag, caller_results, run_dir, datefile,
                              defaults, parent_log, cmp_table,
                              results_dir = results_dir),
      error = function(e) {
        cqi_log("Native PDF report failed: ", conditionMessage(e),
                level = "WARN")
        NULL
      }
    )
    if (!is.null(pdf_path)) {
      cqi_log("PDF report built with native R graphics (no LaTeX engine).",
              log_file = parent_log)
    }
  }

  invisible(list(html = html_path, pdf = pdf_path))
}

#' Tabset from a LIST of tabs (n_tabset() takes them as separate arguments)
#' @noRd
n_tabset_from <- function(tabs) do.call(n_tabset, unname(Filter(Negate(is.null), tabs)))

# ---- Embedded Quarto template ---------------------------------------------
# (raw strings: nothing inside needs escaping)

#' Quarto document: reads bundle.rds and knits its Markdown
#' @noRd
.QMD_TEMPLATE <- r"---(---
title: "AUGUR report"
format:
  html:
    theme: default
    embed-resources: true
    page-layout: custom
    toc: false
    code-tools: false
    include-in-header: head.html
    include-after-body: tabs.html
execute:
  echo: false
  warning: false
  message: false
params:
  bundle: "bundle.rds"
---

<!--
  AUGUR report template, embedded in R/report.R and written next to a
  bundle.rds by render_quarto_report(). The report content is prepared in R:
  `md` (Quarto Markdown with ::: {.panel-tabset} blocks and one R chunk per
  object) and `objs` (htmlwidgets, DT tables, htmltools blocks). Fixed width
  (1280 px): see head.html.
-->

```{r}
#| label: load-bundle
bundle <- readRDS(params$bundle)
assign("OBJS", bundle$objs, envir = globalenv())
```

```{r}
#| label: report
#| results: asis
cat(knitr::knit_child(text = bundle$md, envir = globalenv(), quiet = TRUE),
    sep = "\n")
```)---"

#' <head> additions: dark theme, FIXED 1280 px layout, DataTables styling
#' @noRd
.QMD_HEAD <- r"---(<script>document.documentElement.setAttribute('data-bs-theme', 'dark');</script>
<style>
  :root {
    --bg: #090d16; --surface: #0f172a; --surface-2: #151f32; --surface-3: #1e293b;
    --fg: #e2e8f0; --muted: #94a3b8; --accent: #00d2ff; --border: #263449;
    --stripe: rgba(30, 41, 59, .55); --hover: rgba(0, 210, 255, .08);
    --page-width: 1280px;
  }

  /* ---- FIXED width: the page never reflows, a narrow window scrolls ------ */
  html { overflow-x: auto; background: var(--bg) !important; }
  body { background: var(--bg) !important; color: var(--fg);
    min-width: calc(var(--page-width) + 40px);
    font-family: Inter, system-ui, -apple-system, "Segoe UI", sans-serif; }
  #title-block-header { display: none; }
  #quarto-content, main.content, #quarto-document-content {
    width: var(--page-width) !important; min-width: var(--page-width) !important;
    max-width: var(--page-width) !important;
    margin: 0 auto !important; padding: 0 !important; display: block !important; }
  h1, h2, h3, h4, h5 { color: #f1f5f9; border: 0; }
  a { color: var(--accent); }
  p, li { color: var(--fg); }

  /* ---- header ----------------------------------------------------------- */
  .report-head { display: flex; align-items: center; justify-content: space-between;
    gap: 1rem; padding: 1rem 1.25rem; margin: .75rem 0 1rem;
    border: 1px solid var(--border); border-radius: 14px;
    background: linear-gradient(115deg, #111c31 0%, #0f172a 55%, #101d2d 100%); }
  .brand { display: flex; align-items: center; gap: .9rem; }
  .brand-mark { width: 2.6rem; height: 2.6rem; display: grid; place-items: center;
    border-radius: .8rem; color: #04111a; font-weight: 900; font-size: 1.15rem;
    background: linear-gradient(135deg, #00d2ff, #2563eb); }
  .brand-title { font-size: 1.25rem; font-weight: 700; letter-spacing: -.02em; }
  .brand-meta { color: var(--muted); font-size: .8rem; }
  .pill { display: inline-block; border-radius: 999px; padding: .28rem .7rem; margin-left: .4rem;
    border: 1px solid rgba(0,210,255,.25); background: rgba(0,210,255,.1);
    color: var(--accent); font-size: .72rem; font-weight: 700; }

  /* ---- tabs (Quarto .panel-tabset = Bootstrap nav-tabs) ------------------- */
  .panel-tabset .nav-tabs { border-bottom: 1px solid var(--border); flex-wrap: wrap; }
  .panel-tabset .nav-link { color: var(--muted); font-weight: 600; font-size: .85rem; border: 0;
    border-bottom: 2px solid transparent; background: transparent; }
  .panel-tabset .nav-link:hover { color: #fff; }
  .panel-tabset .nav-link.active { color: var(--accent); background: rgba(0,210,255,.06);
    border-bottom-color: var(--accent); }
  .panel-tabset .tab-content { padding: 1rem .25rem; border: 0; }
  .panel-tabset .panel-tabset .nav-tabs { border-bottom: 1px solid var(--border); gap: .35rem; }
  .panel-tabset .panel-tabset .nav-link { border: 1px solid var(--border); border-radius: 999px;
    padding: .25rem .9rem; font-size: .78rem; background: var(--surface-3); }
  .panel-tabset .panel-tabset .nav-link.active { color: #04111a; background: var(--accent);
    border-color: var(--accent); }

  /* ---- key figures: always 4 per row -------------------------------------- */
  .kpi-grid { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: .75rem; }
  .kpi { background: linear-gradient(145deg, rgba(21,31,50,.96), rgba(15,23,42,.98));
    border: 1px solid rgba(51,65,85,.72); border-left: 3px solid var(--accent);
    padding: .85rem 1rem; border-radius: 14px; }
  .kpi-label { font-size: .68rem; color: var(--muted); text-transform: uppercase;
    letter-spacing: .075em; font-weight: 700; }
  .kpi-value { font-family: "JetBrains Mono", ui-monospace, monospace; font-size: 1.2rem;
    font-weight: 700; margin-top: .3rem; color: #f8fafc; line-height: 1.2; }

  /* ---- graphs: always 2 per row -------------------------------------------- */
  .graphs-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 1rem; }
  .graph-card { min-width: 0; padding: .6rem; border: 1px solid var(--border);
    border-radius: 14px; background: rgba(15,23,42,.85); }

  /* ---- "How to read this table" ----------------------------------------------- */
  p.tabhelp { margin: .2rem 0 .9rem; padding: 0 0 0 .7rem; max-width: 1100px;
    font-size: .8rem; line-height: 1.45; color: var(--muted); border-left: 2px solid var(--border); }
  details.howto { margin: .1rem 0 .6rem; font-size: .76rem; color: var(--muted); }
  details.howto > summary { cursor: pointer; color: var(--muted); font-weight: 600; width: fit-content; }
  details.howto > summary:hover { color: var(--accent); }
  details.howto ul { margin: .3rem 0 0 1.1rem; padding: 0; max-width: 1100px; }
  details.howto li { margin-bottom: .15rem; color: var(--muted); }

  /* ---- DataTables: blend into the dark theme ------------------------------------
     DT ships light-theme rules (white rows, dark text, light controls); these
     !important overrides make every table follow the page colours. */
  .dataTables_wrapper { color: var(--fg) !important; font-size: .82rem; }
  .dataTables_wrapper .dataTables_length, .dataTables_wrapper .dataTables_filter,
  .dataTables_wrapper .dataTables_info, .dataTables_wrapper .dataTables_paginate {
    color: var(--muted) !important; }
  table.dataTable, table.dataTable thead th, table.dataTable tbody td,
  table.dataTable tfoot th { color: var(--fg) !important; background-color: transparent !important; }
  table.dataTable { border-collapse: collapse !important; }
  table.dataTable thead th { color: var(--muted) !important; font-size: .74rem;
    text-transform: uppercase; letter-spacing: .04em;
    border-bottom: 1px solid var(--border) !important; }
  table.dataTable tbody td { border-top: 1px solid var(--border) !important; }
  table.dataTable tbody tr { background-color: transparent !important; }
  table.dataTable.stripe > tbody > tr.odd > *,
  table.dataTable.display > tbody > tr.odd > * { background-color: var(--stripe) !important;
    box-shadow: none !important; }
  table.dataTable.order-column > tbody tr > .sorting_1,
  table.dataTable.order-column > tbody tr > .sorting_2,
  table.dataTable.order-column > tbody tr > .sorting_3 { background-color: transparent !important;
    box-shadow: none !important; }
  table.dataTable.hover > tbody > tr:hover > *,
  table.dataTable.display > tbody > tr:hover > * { background-color: var(--hover) !important;
    box-shadow: none !important; }
  table.dataTable td.dataTables_empty { color: var(--muted) !important; }
  div.dataTables_scrollHead, div.dataTables_scrollBody, div.dataTables_scroll,
  div.dataTables_scrollHeadInner { background: transparent !important; border-color: var(--border) !important; }
  div.dataTables_scrollBody { border-bottom: 1px solid var(--border) !important; }
  /* inputs, selects, column filters (also the selectize dropdowns) */
  .dataTables_wrapper input, .dataTables_wrapper select, .dataTables_wrapper .form-control,
  .dataTables_wrapper .selectize-input, .dataTables_wrapper .selectize-dropdown,
  .dataTables_wrapper .selectize-input input {
    background: var(--surface-3) !important; color: var(--fg) !important;
    border: 1px solid var(--border) !important; box-shadow: none !important; }
  .dataTables_wrapper .selectize-dropdown .option:hover,
  .dataTables_wrapper .selectize-dropdown .active { background: var(--hover) !important; color: var(--fg) !important; }
  .dataTables_wrapper .noUi-target { background: var(--surface-3) !important; border-color: var(--border) !important; }
  /* buttons + pagination */
  .dt-buttons .dt-button, .dataTables_wrapper .dt-button {
    background: var(--surface-3) !important; color: var(--fg) !important;
    border: 1px solid var(--border) !important; border-radius: 6px !important;
    background-image: none !important; box-shadow: none !important; }
  .dt-buttons .dt-button:hover { background: var(--hover) !important; }
  .dataTables_wrapper .dataTables_paginate .paginate_button {
    color: var(--fg) !important; border: 1px solid transparent !important; background: transparent !important; }
  .dataTables_wrapper .dataTables_paginate .paginate_button.current,
  .dataTables_wrapper .dataTables_paginate .paginate_button:hover {
    color: #04111a !important; background: var(--accent) !important; border-color: var(--accent) !important; }
  .dataTables_wrapper .dataTables_paginate .paginate_button.disabled { color: var(--muted) !important; opacity: .5; }
  /* sort arrows readable on dark */
  table.dataTable thead .sorting:before, table.dataTable thead .sorting:after,
  table.dataTable thead .sorting_asc:before, table.dataTable thead .sorting_asc:after,
  table.dataTable thead .sorting_desc:before, table.dataTable thead .sorting_desc:after { color: var(--accent) !important; }

  pre { background: var(--surface); color: var(--fg); border: 1px solid var(--border);
        border-radius: 10px; padding: .8rem; max-height: 560px; overflow: auto; }
</style>)---"

#' Redraw Plotly / DataTables widgets when a hidden tab is shown
#' @noRd
.QMD_TABS <- r"---(<script>
// Widgets rendered inside a hidden tab have no width: redraw them when the
// tab is shown (Plotly charts and DataTables).
document.addEventListener('shown.bs.tab', function (ev) {
  var sel = ev.target.getAttribute('data-bs-target') || ev.target.getAttribute('href');
  var pane = sel ? document.querySelector(sel) : null;
  if (!pane) return;
  if (window.Plotly) {
    pane.querySelectorAll('.js-plotly-plot').forEach(function (el) {
      try { Plotly.Plots.resize(el); } catch (e) {}
    });
  }
  if (window.jQuery && jQuery.fn && jQuery.fn.dataTable) {
    jQuery(pane).find('table.dataTable').each(function () {
      try { jQuery(this).DataTable().columns.adjust(); } catch (e) {}
    });
  }
  window.dispatchEvent(new Event('resize'));
});
</script>)---"
