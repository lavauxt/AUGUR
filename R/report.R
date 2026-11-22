# ---------------------------------------------------------------------------
# Shared report helpers + comprehensive PDF report
# ---------------------------------------------------------------------------
#
# The HTML report is now a Quarto document built in report_quarto.R. This
# file holds what both reports share (metric tables, cross-caller charts,
# combine_callers normalisation) and the PDF reports:
#   * a static PDF report built via rmarkdown + tectonic (or a native R
#     graphics fallback), embedding the Venn diagrams, genome plots, PR
#     curves, optional VAF scatters and per-caller tables.
#
# Metric tables are horizontal (one column per metric); the "SNV + INDEL"
# view pools both variant types (EXPECTED/FOUND/TP/FN/FP summed, the
# negative class NOT summed: TN = BED length - pooled EXPECTED) and every
# rate is recomputed (pool_variant_stats() in extra_metrics.R).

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
  release <- defaults$release %||% "AUGUR 1.7.0"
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
  release <- defaults$release %||% "AUGUR 1.7.0"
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
      # see pr_sweep() in extra_metrics.R)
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
