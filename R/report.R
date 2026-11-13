# ---------------------------------------------------------------------------
# ECHO-style HTML report + comprehensive PDF report
# ---------------------------------------------------------------------------
#
# Mirrors the ECHO R package (https://github.com/lavauxt/ECHO):
#   * a self-contained HTML report with tabs (Overview · QC & metrics ·
#     Per-caller · Graphs · Methods · Run); the QC & metrics and Graphs
#     tabs are further organised into per-caller SUBTABS (SNV / INDEL,
#     plus "Sample overview" for the graphs), and the metric tables are
#     rendered in HORIZONTAL format (one column per metric, a single
#     value row, horizontally scrollable)
#   * both tabs additionally lead with an ALL-CALLERS view: QC & metrics
#     opens with a cross-caller block (per-variant-type PPV/NPV/Sens/
#     Spec/F1 and TP/FN/FP charts plus the metric tables with ONE ROW PER
#     CALLER), and Graphs opens with every caller's cards side by side
#     in shared SNV / INDEL / Sample overview subtabs
#   * both tabs lead with a "View" DROP-DOWN MENU -- 'All callers' plus one
#     entry per caller ('Caller: <name>') -- that switches which block is
#     displayed; the aggregated All-callers view is the default selection
#   * every QC & metrics / Graphs view (All callers and each caller) opens
#     with an "SNV + INDEL" subtab that pools BOTH variant types:
#     EXPECTED/FOUND/TP/FN/FP are summed, the negative class is NOT summed
#     (same BED positions -- TN = total_sites - summed EXPECTED) and every
#     rate, F1 and DOR is recomputed; the per-type SNV / INDEL subtabs
#     follow unchanged. Every combined chart (Venn, ROC, PR, QUAL histogram,
#     diagnostic dashboard) is COMPUTED over the pooled variants by
#     build_plotly_graphs() (graphs.R), never shown as a side-by-side of
#     the two variant types
#   * the View menu lists 'All callers' plus one entry per caller EXCEPT
#     the legacy 'default' fallback caller (its results stay in the
#     All-callers aggregate); the `combine_callers` option (a write_report()
#     argument or a `defaults: combine_callers:` YAML entry) merges specific
#     callers into a single combined-caller view computed over the POOLED
#     variant sets (union semantics -- shared variants count once)
#   * a static PDF report built via rmarkdown + tectonic, embedding the
#     Venn diagrams, genome plots and per-caller tables.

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

#' Embed a file as a base64 data URI
#' @noRd
embed_file <- function(path, mime = "application/pdf") {
  if (is.null(path) || !file.exists(path)) return("")
  raw <- readBin(path, "raw", file.size(path))
  paste0("data:", mime, ";base64,", base64enc::base64encode(raw))
}

#' Embed a PDF as a base64 data URI
#' @noRd
embed_pdf <- function(path) embed_file(path, "application/pdf")

#' Embed a PNG as a base64 data URI
#' @noRd
embed_png <- function(path) embed_file(path, "image/png")

# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

#' Build the metrics table for one variant type (HORIZONTAL format)
#'
#' One column per metric, a single value row: EXPECTED/FOUND/TP/FN/FP/TN
#' counts plus the full diagnostic panel (sensitivity, specificity, PPV,
#' NPV, FPR, FNR, FDR, FOR), F1 and DOR. Horizontal layout keeps each
#' caller/variant-type subtab compact; DataTables' scrollX keeps all
#' metrics reachable on narrow screens.
#' @noRd
metrics_table <- function(cmp, bed) {
  total <- bed_length(bed)
  st <- concordance_stats(cmp, total_sites = as.integer(total))
  metrics_table_from_stats(cmp, st)
}

#' Build the concordance statistics table for one variant type
#'
#' Horizontal view of TP/FN/FP + the paired predictive values (PPV / NPV)
#' and the paired rates (TPR / FPR).
#' @noRd
stats_table <- function(cmp, bed = NULL) {
  total <- if (!is.null(bed)) bed_length(bed) else NA_integer_
  st <- concordance_stats(cmp, total_sites = as.integer(total))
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
    "F1 score", "DOR")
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
    st$dor)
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
    "F1 score", "DOR")
  values <- c(
    st$tp, st$fn, st$fp, st$tn,
    paste0(st$precision, "%"), paste0(st$npv, "%"),
    paste0(st$recall, "%"), paste0(st$specificity, "%"),
    paste0(st$f1, "%"), st$dor)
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
    "F1 score", "DOR")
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
      paste0(st$f1, "%"), as.character(st$dor))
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
    "F1 score", "DOR")
  have <- vapply(caller_results,
                 function(res) vtype %in% names(res$metrics), logical(1L))
  rows <- lapply(caller_results[have], function(res) {
    st <- res$metrics[[vtype]]$stats
    c(res$caller,
      as.character(c(st$tp, st$fn, st$fp, st$tn)),
      paste0(st$precision, "%"), paste0(st$npv, "%"),
      paste0(st$recall, "%"), paste0(st$specificity, "%"),
      paste0(st$f1, "%"), as.character(st$dor))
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

# ---------------------------------------------------------------------------
# ECHO-style HTML report
# ---------------------------------------------------------------------------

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

#' Build the ECHO-style HTML report
#'
#' Produces `<sample>.analysis.<datefile>.report.html` next to the per-caller
#' outputs. Single self-contained file with tabs and embedded base64 graphs.
#' @noRd
write_report <- function(sample, tag, caller_results, run_dir, datefile,
                         defaults, parent_log = NULL,
                         results_dir = "results", combine_callers = NULL) {
  out_dir <- file.path(results_dir, sample, "AUGUR", tag)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # The HTML report goes in the results root for easy access; the PDF and
  # per-caller artifacts stay under <sample>/CQI/<tag>/.
  html_out_dir <- results_dir

  build <- defaults$genome_build %||% "GRC37"
  release <- defaults$release %||% "AUGUR 1.4.1"
  yaml_path <- defaults$yaml_path %||% ""

  # Aggregate per-caller metrics for the cross-caller view.
  per_caller_metrics <- lapply(caller_results, `[[`, "metrics")
  cmp_table <- caller_comparison_table(per_caller_metrics)

  # ---- Combined-caller groups (the combine_callers option) ---------------
  # `combine_callers` (explicit argument or `defaults: combine_callers:` in
  # the YAML registry) merges specific callers into a single view: each
  # group is a plain character vector of caller names (label = the names
  # joined by " + ") or a list(name = <label>, callers = c(<names>)). The
  # members' variant sets are POOLED per variant type -- union semantics,
  # shared variants count once -- every metric is recomputed and every
  # graph is rebuilt over the pooled variants, so the group behaves exactly
  # like one caller in the View menu.
  all_caller_names <- vapply(caller_results,
                             function(res) res$caller, character(1L))
  combine_groups <- normalise_combine_groups(
    combine_callers %||% defaults$combine_callers, all_caller_names)

  # BED length recovered from the per-type metrics (TN + EXPECTED is the
  # same for every caller and variant type); NA when inconsistent.
  total_sites_vec <- unique(unlist(lapply(per_caller_metrics, function(m) {
    vapply(m, function(e)
      as.integer(e$stats$tn) + as.integer(e$cmp$expected), integer(1L))
  })))
  total_sites <- if (length(total_sites_vec) == 1L) total_sites_vec else NA_integer_

  merge_caller_group <- function(group) {
    members <- caller_results[all_caller_names %in% group$callers]
    metrics <- list()
    ref_full_parts <- list(); sam_full_parts <- list()
    for (vtype in c("SNV", "INDEL")) {
      ref_v <- dedup_vcf_by_keys(rbind_vcf(lapply(members, function(r)
        r$metrics[[vtype]]$ref_vcf)))
      sam_v <- dedup_vcf_by_keys(rbind_vcf(lapply(members, function(r)
        r$metrics[[vtype]]$sam_vcf)))
      cmp_v <- compare_variant_sets(ref_v, sam_v)
      metrics[[vtype]] <- list(
        caller = group$name, cmp = cmp_v,
        stats = concordance_stats(cmp_v, total_sites = total_sites),
        ref_vcf = ref_v, sam_vcf = sam_v
      )
      ref_full_parts[[length(ref_full_parts) + 1L]] <- ref_v
      sam_full_parts[[length(sam_full_parts) + 1L]] <- sam_v
    }
    # Graphs need total_sites for the ROC / PR negative class; when it
    # cannot be recovered the merged view keeps the metric tables only.
    pgs <- if (!is.na(total_sites)) {
      build_plotly_graphs(
        ref_split = list(SNV = metrics$SNV$ref_vcf,
                         INDEL = metrics$INDEL$ref_vcf),
        sam_split = list(SNV = metrics$SNV$sam_vcf,
                         INDEL = metrics$INDEL$sam_vcf),
        caller = group$name, total_sites = total_sites,
        ref_vcf_full = rbind_vcf(ref_full_parts),
        sam_vcf_full = rbind_vcf(sam_full_parts),
        sample = sample, tag = tag
      )
    } else list()
    list(caller = group$name, sample = sample, tag = tag,
         metrics = metrics, plotly_graphs = pgs)
  }
  combined_group_results <- lapply(combine_groups, merge_caller_group)

  # ---- Which callers get their own View entry -----------------------------
  # "All callers" always aggregates EVERY caller. A caller gets a dedicated
  # view when it is NOT the legacy "default" fallback caller (see
  # discover_callers() in utils.R -- its results stay in the All-callers
  # aggregate) and is not already represented by a combined-caller group;
  # merged groups always get one.
  grouped_callers <- unlist(lapply(combine_groups, `[[`, "callers"))
  view_results <- c(
    combined_group_results,
    caller_results[!all_caller_names %in% c("default", grouped_callers)]
  )

  # ---- Overview key figures ----------------------------------------------
  n_callers <- length(caller_results)
  n_variants_ref <- length(unique(unlist(lapply(per_caller_metrics, function(m) {
    unique(c(m$SNV$ref_keys, m$INDEL$ref_keys))
  }))))
  n_variants_sam <- length(unique(unlist(lapply(per_caller_metrics, function(m) {
    unique(c(m$SNV$sam_keys, m$INDEL$sam_keys))
  }))))

  best_caller <- if (nrow(cmp_table) > 0L) cmp_table[1L, ] else NULL

  overview_cards <- htmltools::tagList(
    htmltools::tags$div(class = "card-grid",
      htmltools::tags$div(class = "card",
        htmltools::tags$div(class = "card-label", "Reference build"),
        htmltools::tags$div(class = "card-value", build)),
      htmltools::tags$div(class = "card",
        htmltools::tags$div(class = "card-label", "Callers tested"),
        htmltools::tags$div(class = "card-value", n_callers)),
      htmltools::tags$div(class = "card",
        htmltools::tags$div(class = "card-label", "Reference variants"),
        htmltools::tags$div(class = "card-value", n_variants_ref)),
      htmltools::tags$div(class = "card",
        htmltools::tags$div(class = "card-label", "Sample variants (max)"),
        htmltools::tags$div(class = "card-value", n_variants_sam)),
      htmltools::tags$div(class = "card",
        htmltools::tags$div(class = "card-label", "Best F1"),
        htmltools::tags$div(class = "card-value",
          if (!is.null(best_caller)) paste0(best_caller$F1, "%") else "NA")),
      htmltools::tags$div(class = "card",
        htmltools::tags$div(class = "card-label", "Best caller"),
        htmltools::tags$div(class = "card-value",
          if (!is.null(best_caller)) best_caller$Caller else "NA")),
      htmltools::tags$div(class = "card card-metric",
        htmltools::tags$div(class = "card-label", "Best PPV"),
        htmltools::tags$div(class = "card-value",
          if (!is.null(best_caller)) paste0(best_caller$PPV, "%") else "NA")),
      htmltools::tags$div(class = "card card-metric",
        htmltools::tags$div(class = "card-label", "Best NPV (PPN)"),
        htmltools::tags$div(class = "card-value",
          if (!is.null(best_caller)) paste0(best_caller$NPV, "%") else "NA")),
      htmltools::tags$div(class = "card card-metric",
        htmltools::tags$div(class = "card-label", "Best Sensitivity"),
        htmltools::tags$div(class = "card-value",
          if (!is.null(best_caller)) paste0(best_caller$Sensitivity, "%") else "NA")),
      htmltools::tags$div(class = "card card-metric",
        htmltools::tags$div(class = "card-label", "Best Specificity"),
        htmltools::tags$div(class = "card-value",
          if (!is.null(best_caller)) paste0(best_caller$Specificity, "%") else "NA"))
    )
  )

  overview_tp_fn_fp <- tryCatch(
    plotly_dashboard_theme(plotly_caller_tp_fn_fp(
      per_caller_metrics,
      title = sprintf("%s / %s -- cross-caller TP / FN / FP", sample, tag)
    )),
    error = function(e) NULL
  )
  overview_html <- htmltools::tagList(
    htmltools::tags$div(class = "overview-layout",
      htmltools::tags$div(class = "overview-kpis", overview_cards),
      if (!is.null(overview_tp_fn_fp)) {
        htmltools::tags$div(class = "plotly-block overview-breakdown",
          htmltools::tags$h3("Cross-caller concordance breakdown"),
          plotly::as_widget(overview_tp_fn_fp))
      } else ""
    ),
    htmltools::tags$p(class = "note",
      sprintf("Run directory: %s · Tag: %s · Sample: %s",
              basename(run_dir), tag, sample))
  )

  # ---- QC & metrics: per-caller SNV / INDEL subtabs ----------------------
  # Each caller gets a pill-button subtab bar (one button per variant type);
  # each subtab holds the diagnostic dashboard graph plus the metric tables
  # in horizontal format. Widgets inside hidden subtab panels are fixed up
  # by showSubTab() -> resizeTabWidgets() when the subtab is shown.
  slugify <- function(s) {
    s <- tolower(s)
    s <- gsub("[^a-z0-9]+", "-", s)
    sub("^-+|-+$", "", s)
  }
  subtab_btn <- function(id, label, active = FALSE) {
    htmltools::tags$button(
      type = "button",
      class = if (active) "active" else NULL,
      `onclick` = sprintf("showSubTab('%s', this)", id),
      label
    )
  }

  # ---- View drop-down (All callers / one entry per caller) ----------------
  # The QC & metrics and Graphs tabs each lead with a 'View:' <select> menu;
  # showCallerView() (inline JS below) shows only the block whose
  # data-caller-view attribute matches the chosen entry. 'all' maps to the
  # aggregated All-callers block (EVERY caller, including 'default'); each
  # other entry comes from `view_results` -- merged combine_callers groups
  # plus the callers that keep their own view (everything except the legacy
  # 'default' fallback caller and group members).
  caller_names <- vapply(view_results,
                         function(res) res$caller, character(1L))
  caller_view_option <- function(value, label, selected = FALSE) {
    htmltools::tags$option(value = value,
                           selected = if (selected) "selected" else NULL,
                           label)
  }
  caller_view_select <- function(id) {
    htmltools::tags$div(class = "caller-view-bar",
      htmltools::tags$label(class = "caller-view-label", `for` = id, "View:"),
      htmltools::tags$select(id = id, class = "caller-view-select",
        `onchange` = "showCallerView(this)",
        caller_view_option("all", "All callers", selected = TRUE),
        lapply(caller_names, function(cl)
          caller_view_option(slugify(cl), sprintf("Caller: %s", cl)))
      )
    )
  }

  # ---- All-variants (SNV + INDEL) combined metrics -----------------------
  # Pools the per-variant-type metrics of one caller: EXPECTED / FOUND /
  # TP / FN / FP are summed, the negative class is NOT summed (it is the
  # same BED positions) -- TN = total_sites - summed EXPECTED -- and every
  # rate, F1 and DOR is recomputed from the pooled counts by
  # concordance_stats() (metrics.R), keeping the report's own formatting.
  all_variants_label <- "SNV + INDEL"
  combine_variant_metrics <- function(metrics) {
    if (length(metrics) < 2L) return(NULL)
    get_int <- function(field) vapply(
      metrics, function(m) as.integer(m$cmp[[field]]), integer(1L))
    cmp <- list(expected = sum(get_int("expected")),
                found = sum(get_int("found")),
                positive = sum(get_int("positive")),
                missing = sum(get_int("missing")),
                noise = sum(get_int("noise")))
    total_sites <- unique(vapply(metrics, function(m) {
      as.integer(m$stats$tn) + as.integer(m$cmp$expected)
    }, integer(1L)))
    if (length(total_sites) != 1L) return(NULL)
    list(cmp = cmp, stats = concordance_stats(cmp, total_sites = total_sites))
  }
  # The QC & metrics blocks and the Graphs groups below are built from
  # extended copies of the caller results whose per-caller metrics lead
  # with a "SNV + INDEL" entry (so it becomes the first, default subtab).
  # Two copies: `caller_results_views` covers EVERY caller (the
  # All-callers aggregate) and `view_results_views` covers the View menu
  # entries (merged groups + callers with their own view). Everything else
  # (Per-caller tab, Overview, PDF) keeps using the original caller_results.
  with_combined_variants <- function(results) {
    lapply(results, function(res) {
      combined <- tryCatch(combine_variant_metrics(res$metrics),
                           error = function(e) NULL)
      if (is.null(combined)) return(res)
      out <- res
      out$metrics <- c(stats::setNames(list(combined), all_variants_label),
                       res$metrics)
      out
    })
  }
  caller_results_views <- with_combined_variants(caller_results)
  view_results_views <- with_combined_variants(view_results)

  # ---- QC & metrics: all-callers view (per variant type) -----------------
  # Mirrors the per-caller blocks but with every caller side by side:
  # combined all-variants and per-variant-type cross-caller charts plus the
  # metric tables in horizontal format with ONE ROW PER CALLER (leading
  # "Caller" column).
  qc_all_types <- unique(unlist(lapply(caller_results_views,
                                       function(res) names(res$metrics))))
  qc_all_panels <- lapply(seq_along(qc_all_types), function(i) {
    vtype <- qc_all_types[i]
    rates_chart <- tryCatch(
      plotly_dashboard_theme(plotly_caller_metrics_chart_by_type(
        caller_results_views, vtype,
        title = sprintf("%s / %s -- all callers %s PPV / NPV / Sens / Spec / F1",
                        sample, tag, vtype))),
      error = function(e) NULL
    )
    counts_chart <- tryCatch(
      plotly_dashboard_theme(plotly_caller_tp_fn_fp_by_type(
        caller_results_views, vtype,
        title = sprintf("%s / %s -- all callers %s TP / FN / FP",
                        sample, tag, vtype))),
      error = function(e) NULL
    )
    htmltools::tags$div(
      class = if (i == 1L) "subtab-panel active" else "subtab-panel",
      id = paste0("qc-all-callers-", slugify(vtype)),
      if (!is.null(rates_chart)) {
        htmltools::tags$div(class = "plotly-block diagnostic-block",
          plotly::as_widget(rates_chart))
      } else "",
      if (!is.null(counts_chart)) {
        htmltools::tags$div(class = "plotly-block diagnostic-block",
          plotly::as_widget(counts_chart))
      } else "",
      htmltools::tags$h5(if (identical(vtype, all_variants_label))
        "Counts and derived metrics -- all callers, all variants"
        else "Counts and derived metrics -- all callers"),
      dt_table(all_callers_metrics_table(caller_results_views, vtype),
               table_class = "compact stripe hover order-column metrics-wide"),
      htmltools::tags$h5(if (identical(vtype, all_variants_label))
        "Concordance statistics -- all callers, all variants"
        else "Concordance statistics -- all callers"),
      dt_table(all_callers_stats_table(caller_results_views, vtype),
               table_class = "compact stripe hover order-column metrics-wide")
    )
  })
  all_callers_qc_block <- htmltools::tags$div(class = "caller-block",
    `data-caller-view` = "all",
    htmltools::tags$h3("All callers"),
    htmltools::tags$p(class = "note",
      "Cross-caller view -- all variants (SNV + INDEL) or per variant ",
      "type, every caller in one chart and one table. Pick a caller from ",
      "the View menu above to open its detail."),
    htmltools::tags$div(class = "subtab-group",
      htmltools::tags$div(class = "subtab-bar",
        lapply(seq_along(qc_all_types), function(i)
          subtab_btn(paste0("qc-all-callers-", slugify(qc_all_types[i])),
                     qc_all_types[i], active = (i == 1L)))),
      qc_all_panels
    )
  )

  metrics_panels <- lapply(view_results_views, function(res) {
    cm <- res$metrics
    prefix <- paste0("qc-", slugify(res$caller))
    vtypes <- names(cm)
    subtab_panels <- lapply(seq_along(vtypes), function(i) {
      vtype <- vtypes[i]
      m <- cm[[vtype]]
      # Use the precomputed stats (already includes TN proxy from bed_length).
      st <- m$stats
      # The combined "SNV + INDEL" subtab shows the diagnostic dashboard
      # COMPUTED over the pooled variants (diagnostic.SNV+INDEL, built by
      # build_plotly_graphs); a single-type subtab shows its own.
      diag_names <- if (identical(vtype, all_variants_label))
        "diagnostic.SNV+INDEL"
      else paste0("diagnostic.", vtype)
      diag_blocks <- lapply(diag_names, function(nm) {
        w <- res$plotly_graphs[[nm]]
        if (is.null(w)) return(NULL)
        htmltools::tags$div(class = "plotly-block diagnostic-block",
          plotly::as_widget(w))
      })
      htmltools::tags$div(
        class = if (i == 1L) "subtab-panel active" else "subtab-panel",
        id = paste0(prefix, "-", slugify(vtype)),
        diag_blocks,
        htmltools::tags$h5(if (identical(vtype, all_variants_label))
          "Counts and derived metrics -- all variants (SNV + INDEL)"
          else "Counts and derived metrics"),
        dt_table(metrics_table_from_stats(m$cmp, st),
                 table_class = "compact stripe hover order-column metrics-wide"),
        htmltools::tags$h5(if (identical(vtype, all_variants_label))
          "Concordance statistics -- all variants (SNV + INDEL)"
          else "Concordance statistics"),
        dt_table(stats_table_from_stats(st),
                 table_class = "compact stripe hover order-column metrics-wide")
      )
    })
    htmltools::tags$div(class = "caller-block",
      `data-caller-view` = slugify(res$caller),
      htmltools::tags$h3(sprintf("Caller: %s", res$caller)),
      htmltools::tags$div(class = "subtab-group",
        htmltools::tags$div(class = "subtab-bar",
          lapply(seq_along(vtypes), function(i)
            subtab_btn(paste0(prefix, "-", slugify(vtypes[i])), vtypes[i],
                       active = (i == 1L)))),
        subtab_panels
      )
    )
  })

  # ---- Per-caller comparison ---------------------------------------------
  # Build the Plotly bar chart of PPV/NPV/Sens/Spec/F1 per caller so the
  # predictive values are immediately visible at the top of the tab.
  per_caller_metrics_for_plotly <- lapply(caller_results, `[[`, "metrics")
  metrics_chart <- tryCatch(
    plotly_dashboard_theme(plotly_caller_metrics_chart(
      per_caller_metrics_for_plotly,
      title = sprintf("%s / %s -- per-caller PPV / NPV / Sens / Spec / F1",
                      sample, tag))),
    error = function(e) NULL
  )

  caller_counts_chart <- tryCatch(
    plotly_dashboard_theme(plotly_caller_tp_fn_fp(
      per_caller_metrics_for_plotly,
      title = sprintf("%s / %s -- caller TP / FN / FP breakdown", sample, tag)
    )),
    error = function(e) NULL
  )
  per_caller_panel <- htmltools::tagList(
    htmltools::tags$h3("Cross-caller concordance"),
    if (!is.null(metrics_chart)) {
      htmltools::tags$div(class = "plotly-block",
        htmltools::h4("PPV / NPV / Sensitivity / Specificity / F1"),
        plotly::as_widget(metrics_chart))
    } else "",
    if (!is.null(caller_counts_chart)) {
      htmltools::tags$div(class = "plotly-block",
        htmltools::tags$h4("TP / FN / FP by caller"),
        plotly::as_widget(caller_counts_chart))
    } else "",
    htmltools::tags$h4("Detailed comparison table"),
    dt_table(cmp_table, names(cmp_table)),
    htmltools::tags$p(class = "note",
      "Sorted by F1 score descending. TP = shared with reference, ",
      "FN = missing from sample, FP = sample-only noise. ",
      "PPV = Positive Predictive Value, NPV = Negative Predictive Value.")
  )

  # ---- Graphs: per-view Plotly widgets in subtabs ------------------------
  # The HTML report uses interactive Plotly widgets (hover, zoom, legend
  # toggle). The PDF report keeps the static PDF versions from write_graphs().
  # Each view's widgets are grouped into subtabs: "SNV + INDEL" (charts
  # COMPUTED over the pooled variants -- the *.SNV+INDEL widgets), SNV,
  # INDEL and "Sample overview" (length / DP / AF histograms + genome
  # plot). Built over `view_results`: merged combine_callers groups and
  # the callers with their own view (never the legacy 'default' caller
  # standing alone).
  graphs_html <- htmltools::tagList()
  for (res in view_results) {
    pgs <- res$plotly_graphs %||% list()
    pgs <- pgs[!grepl("^diagnostic\\.", names(pgs))]
    if (length(pgs) == 0L) next
    graph_groups <- list(
      "SNV + INDEL"     = pgs[grepl("\\.SNV\\+INDEL$", names(pgs))],
      "SNV"             = pgs[grepl("\\.SNV$", names(pgs))],
      "INDEL"           = pgs[grepl("\\.INDEL$", names(pgs))],
      "Sample overview" = pgs[!grepl("\\.(SNV\\+INDEL|SNV|INDEL)$", names(pgs))]
    )
    graph_groups <- graph_groups[
      vapply(graph_groups, length, integer(1L)) > 0L]
    glabels <- names(graph_groups)
    gprefix <- paste0("graphs-", slugify(res$caller))
    graph_panels <- lapply(seq_along(graph_groups), function(i) {
      gwidgets <- graph_groups[[i]]
      graph_cards <- lapply(names(gwidgets), function(nm) {
        w <- gwidgets[[nm]]
        if (is.null(w)) return(NULL)
        htmltools::tags$div(class = "plotly-block graph-card",
          plotly::as_widget(w))
      })
      htmltools::tags$div(
        class = if (i == 1L) "subtab-panel active" else "subtab-panel",
        id = paste0(gprefix, "-", slugify(glabels[i])),
        htmltools::tags$div(class = "graphs-grid", graph_cards)
      )
    })
    graphs_html <- htmltools::tagAppendChildren(graphs_html,
      htmltools::tags$div(class = "caller-graphs",
        `data-caller-view` = slugify(res$caller),
        htmltools::tags$h3(sprintf("Caller: %s", res$caller)),
        htmltools::tags$div(class = "subtab-group",
          htmltools::tags$div(class = "subtab-bar",
            lapply(seq_along(glabels), function(i)
              subtab_btn(paste0(gprefix, "-", slugify(glabels[i])), glabels[i],
                         active = (i == 1L)))),
          graph_panels
        )
      )
    )
  }
  # Genome distribution is included as the interactive `genome.plot` widget.
  # ---- Graphs: all-callers view (every caller side by side) --------------
  # The same Plotly widgets as the per-view blocks, re-serialised with
  # fresh widget ids (each as_widget() render gets its own id), so all
  # callers' charts for a group can be compared in one grid. Every widget
  # appears exactly ONCE: the *.SNV+INDEL widgets (computed over the pooled
  # variants) in the combined group, the per-type widgets in their own
  # variant-type group, the rest under "Sample overview". Every caller is
  # included -- 'default' too, since this is the All-callers aggregate.
  all_graph_widgets <- list()
  for (res in caller_results) {
    pgs <- res$plotly_graphs %||% list()
    pgs <- pgs[!grepl("^diagnostic\\.", names(pgs))]
    for (nm in names(pgs)) {
      w <- pgs[[nm]]
      if (is.null(w)) next
      groups <- if (grepl("\\.SNV\\+INDEL$", nm)) all_variants_label
                else if (grepl("\\.SNV$", nm)) "SNV"
                else if (grepl("\\.INDEL$", nm)) "INDEL"
                else "Sample overview"
      for (g in groups) {
        all_graph_widgets[[length(all_graph_widgets) + 1L]] <-
          list(caller = res$caller, group = g, widget = w)
      }
    }
  }
  all_groups <- unique(vapply(all_graph_widgets, `[[`, character(1L), "group"))
  all_groups <- intersect(c(all_variants_label, "SNV", "INDEL", "Sample overview"),
                          all_groups)
  graphs_allcallers_block <- NULL
  if (length(all_groups) > 0L) {
    graphs_all_panels <- lapply(seq_along(all_groups), function(i) {
      g <- all_groups[i]
      cards <- lapply(all_graph_widgets, function(item) {
        if (!identical(item$group, g)) return(NULL)
        htmltools::tags$div(class = "plotly-block graph-card",
          plotly::as_widget(item$widget))
      })
      htmltools::tags$div(
        class = if (i == 1L) "subtab-panel active" else "subtab-panel",
        id = paste0("graphs-all-callers-", slugify(g)),
        htmltools::tags$div(class = "graphs-grid", cards)
      )
    })
    graphs_allcallers_block <- htmltools::tags$div(class = "caller-graphs",
      `data-caller-view` = "all",
      htmltools::tags$h3("All callers"),
      htmltools::tags$p(class = "note",
        "Every caller side by side -- each chart title names its caller. ",
        "Pick a caller from the View menu above for its own graph tabs."),
      htmltools::tags$div(class = "subtab-group",
        htmltools::tags$div(class = "subtab-bar",
          lapply(seq_along(all_groups), function(i)
            subtab_btn(paste0("graphs-all-callers-", slugify(all_groups[i])),
                       all_groups[i], active = (i == 1L)))),
        graphs_all_panels
      )
    )
  }

  # Diagnostic dashboards are already displayed in the QC & metrics tab.
  if (length(graphs_html$children) == 0L) {
    graphs_html <- htmltools::p(class = "note",
                                "No graphs were produced for this tag.")
  }

  # ---- Methods: echo the YAML config ------------------------------------
  yaml_text <- if (nzchar(yaml_path) && file.exists(yaml_path)) {
    paste(readLines(yaml_path, warn = FALSE), collapse = "\n")
  } else "(YAML registry path not recorded)"
  methods_html <- htmltools::tags$div(
    htmltools::tags$h3("YAML registry"),
    htmltools::tags$pre(yaml_text),
    htmltools::tags$h3("Resolved defaults"),
    htmltools::tags$ul(
      htmltools::tags$li(sprintf("Genome build: %s", build)),
      htmltools::tags$li(sprintf("Genome FASTA: %s", defaults$genome_fasta)),
      htmltools::tags$li(sprintf("bcftools: %s", defaults$bcftools_path)),
      htmltools::tags$li(sprintf("Release: %s", release))
    )
  )

  # ---- Run log -----------------------------------------------------------
  log_text <- if (!is.null(parent_log) && file.exists(parent_log)) {
    paste(readLines(parent_log, warn = FALSE), collapse = "\n")
  } else "(no run log)"
  run_html <- htmltools::tags$pre(log_text)

  # ---- Compose the page --------------------------------------------------
  css <- "
    :root {
      color-scheme: dark;
      --bg: #090d16; --surface: #0f172a; --surface-2: #151f32;
      --surface-3: #1e293b; --fg: #e2e8f0; --muted: #94a3b8;
      --accent: #00d2ff; --accent-soft: rgba(0,210,255,.12);
      --green: #10b981; --purple: #a855f7; --border: #263449;
      --danger: #f43f5e; --warning: #f59e0b;
    }
    * { box-sizing: border-box; }
    html { background: var(--bg); }
    body { font-family: Inter, system-ui, -apple-system, 'Segoe UI', sans-serif;
           margin: 0; color: var(--fg); background: var(--bg); line-height: 1.55; }
    header { background: linear-gradient(115deg, #111c31 0%, #0f172a 55%, #101d2d 100%);
             color: #fff; padding: 1.35rem clamp(1rem, 3vw, 2.5rem);
             border-bottom: 1px solid var(--border); }
    header h1 { margin: 0; font-size: clamp(1.2rem, 2vw, 1.65rem);
                font-weight: 700; letter-spacing: -.025em; }
    header .meta { color: #9fb0c5; font-size: .82rem; margin-top: .35rem; }
    .header-row { display: flex; align-items: center; justify-content: space-between;
                  gap: 1rem; flex-wrap: wrap; max-width: 1700px; margin: auto; }
    .brand { display: flex; align-items: center; gap: .9rem; }
    .brand-mark { width: 2.8rem; height: 2.8rem; display: grid; place-items: center;
                  border-radius: .85rem; color: #04111a; font-weight: 900; font-size: 1.2rem;
                  background: linear-gradient(135deg, #00d2ff, #2563eb);
                  box-shadow: 0 0 24px rgba(0,210,255,.16); }
    .header-pills { display: flex; align-items: center; gap: .55rem; flex-wrap: wrap; }
    .pill { display: inline-flex; align-items: center; gap: .4rem; border-radius: 999px;
            padding: .3rem .7rem; border: 1px solid rgba(0,210,255,.22);
            background: var(--accent-soft); color: var(--accent); font-size: .72rem;
            font-weight: 700; white-space: nowrap; }
    nav { position: sticky; top: 0; z-index: 20; background: rgba(15,23,42,.94);
          backdrop-filter: blur(14px); border-bottom: 1px solid var(--border);
          display: flex; padding: 0 clamp(.5rem, 2vw, 1.5rem); overflow-x: auto;
          box-shadow: 0 8px 24px rgba(0,0,0,.15); }
    nav button { background: transparent; border: 0; border-bottom: 2px solid transparent;
                 padding: .9rem 1rem; color: var(--muted); cursor: pointer;
                 font: inherit; font-size: .82rem; font-weight: 600; white-space: nowrap; }
    nav button.active { color: var(--accent); border-bottom-color: var(--accent);
                        background: rgba(0,210,255,.055); }
    nav button:hover { color: #fff; }
    main { padding: clamp(1rem, 2.5vw, 2rem); max-width: 1700px; margin: 0 auto; }
    .tab-panel { display: none; }
    .tab-panel.active { display: block; animation: fade-in .18s ease-out; }
    @keyframes fade-in { from { opacity: .65; transform: translateY(3px); }
                         to { opacity: 1; transform: translateY(0); } }
    h2 { font-size: 1.22rem; margin: .25rem 0 1.1rem; font-weight: 700;
         letter-spacing: -.015em; }
    h3 { font-size: 1rem; margin: .25rem 0 .65rem; color: #f1f5f9; font-weight: 650; }
    h4 { font-size: .85rem; margin: .8rem 0 .55rem; color: #cbd5e1;
         text-transform: uppercase; letter-spacing: .055em; font-weight: 700; }
    h5 { font-size: .82rem; margin: .4rem 0 .5rem; color: var(--muted); font-weight: 650; }
    .note { color: var(--muted); font-size: .82rem; }
    .overview-layout { display: grid; grid-template-columns: minmax(0, 1.12fr) minmax(360px, .88fr);
                       gap: 1rem; align-items: stretch; }
    .overview-kpis { min-width: 0; }
    .card-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr));
                 gap: .75rem; margin: 0; }
    .card { position: relative; overflow: hidden; min-height: 96px;
            background: linear-gradient(145deg, rgba(21,31,50,.96), rgba(15,23,42,.98));
            border: 1px solid rgba(51,65,85,.72); padding: .85rem 1rem;
            border-radius: 14px; box-shadow: 0 8px 24px rgba(0,0,0,.12); }
    .card::after { content: ''; position: absolute; width: 90px; height: 90px;
                   right: -48px; bottom: -55px; border-radius: 50%;
                   background: radial-gradient(circle, rgba(0,210,255,.12), transparent 70%); }
    .card-metric { border-left: 3px solid var(--accent); }
    .card-label { font-size: .68rem; color: var(--muted); text-transform: uppercase;
                  letter-spacing: .075em; font-weight: 700; }
    .card-value { font-family: 'JetBrains Mono', ui-monospace, monospace;
                  font-size: clamp(1.15rem, 1.65vw, 1.55rem); font-weight: 700;
                  margin-top: .35rem; color: #f8fafc; line-height: 1.2; }
    .plotly-block { min-width: 0; margin: .85rem 0; padding: .9rem 1rem;
                    border-radius: 14px; border: 1px solid var(--border);
                    background: linear-gradient(145deg, rgba(15,23,42,.98), rgba(17,28,49,.96));
                    box-shadow: 0 10px 28px rgba(0,0,0,.14); }
    .plotly-block h3 { margin-bottom: .15rem; }
    .plotly-block h4 { margin-top: 0; }
    .overview-breakdown { margin: 0; min-height: 100%; display: flex; flex-direction: column; }
    .overview-breakdown .plotly { flex: 1; min-height: 380px; }
    .plotly-block .plotly { min-height: 340px; width: 100%; }
    .diagnostic-block .plotly { min-height: 370px; }
    .caller-block { background: rgba(15,23,42,.76); border: 1px solid var(--border);
                    padding: 1rem 1.1rem; margin-bottom: 1rem; border-radius: 15px; }
    .caller-block > h3 { color: var(--accent); border-bottom: 1px solid var(--border);
                         padding-bottom: .65rem; }
    .type-block { margin: .8rem 0 1.25rem; }
    .type-block > h4 { color: #e2e8f0; font-size: .92rem; }
    .row { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 1rem; }
    .col { min-width: 0; background: rgba(9,13,22,.42); border: 1px solid rgba(38,52,73,.75);
           border-radius: 12px; padding: .75rem; }
    .caller-graphs { margin-top: 1.6rem; border-top: 1px solid var(--border); padding-top: .8rem; }
    .caller-graphs > h3 { color: var(--accent); }
    .graphs-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 1rem; }
    .graphs-grid .plotly-block { margin: 0; }
    .subtab-group { margin: .25rem 0 .2rem; }
    .subtab-bar { display: flex; flex-wrap: wrap; gap: .45rem; margin: .2rem 0 1rem;
                   padding-bottom: .6rem; border-bottom: 1px solid var(--border); }
    .subtab-bar button { background: var(--surface-3); color: var(--muted);
                          border: 1px solid var(--border); border-radius: 999px;
                          padding: .34rem .95rem; font: inherit; font-size: .78rem;
                          font-weight: 650; cursor: pointer; transition: all .15s ease; }
    .subtab-bar button:hover { color: #fff; border-color: var(--accent); }
    .subtab-bar button.active { color: #04111a; background: var(--accent);
                                 border-color: var(--accent); font-weight: 700; }
    .subtab-panel { display: none; }
    .subtab-panel.active { display: block; animation: fade-in .18s ease-out; }
    .subtab-panel > h5 { margin: 1rem 0 .45rem; }
    .caller-view-bar { display: flex; flex-wrap: wrap; align-items: center;
                        gap: .55rem; margin: .35rem 0 1.1rem; }
    .caller-view-label { color: var(--muted); font-size: .8rem; font-weight: 650;
                         letter-spacing: .02em; }
    .caller-view-select { background: var(--surface-3); color: var(--fg);
                          border: 1px solid var(--border); border-radius: 999px;
                          padding: .38rem 1rem; font: inherit; font-size: .8rem;
                          font-weight: 650; cursor: pointer; outline: none;
                          transition: border-color .15s ease; }
    .caller-view-select:hover, .caller-view-select:focus {
      border-color: var(--accent); color: #fff; }
    .caller-view-select option { background: #0b1220; color: var(--fg); }
    table.dataTable.metrics-wide thead th { white-space: normal; }
    table.dataTable.metrics-wide tbody td { font-family: 'JetBrains Mono', ui-monospace, monospace;
                                             white-space: nowrap; }
    .dataTables_wrapper { color: var(--muted); font-size: .78rem; width: 100%; }
    .dataTables_wrapper .dataTables_filter,
    .dataTables_wrapper .dataTables_length { color: var(--muted); margin-bottom: .55rem; }
    .dataTables_wrapper input, .dataTables_wrapper select {
      color: var(--fg) !important; background: #090d16 !important;
      border: 1px solid #334155 !important; border-radius: 7px !important;
      padding: .32rem .5rem !important; outline: none; }
    .dataTables_wrapper .dataTables_info { padding-top: .7rem; color: var(--muted) !important; }
    .dataTables_wrapper .dataTables_paginate { padding-top: .55rem; }
    .dataTables_wrapper .dataTables_paginate .paginate_button {
      color: #cbd5e1 !important; border: 1px solid transparent !important;
      border-radius: 7px !important; padding: .25rem .55rem !important; }
    .dataTables_wrapper .dataTables_paginate .paginate_button.current,
    .dataTables_wrapper .dataTables_paginate .paginate_button:hover {
      color: #06121a !important; background: var(--accent) !important;
      border-color: var(--accent) !important; }
    table.dataTable { width: 100% !important; border-collapse: collapse !important;
                      border: 1px solid var(--border) !important; color: var(--fg) !important;
                      background: var(--surface) !important; font-size: .78rem; }
    table.dataTable thead th { background: #111c31 !important; color: #9fb0c5 !important;
                               border-bottom: 1px solid var(--border) !important;
                               border-top: 0 !important; padding: .65rem .7rem !important; }
    table.dataTable tbody td { background: #0f172a !important; color: #dbe4ef !important;
                               border-top: 1px solid rgba(38,52,73,.65) !important;
                               padding: .55rem .7rem !important; }
    table.dataTable.stripe tbody tr.odd td { background: #111c31 !important; }
    table.dataTable.hover tbody tr:hover td { background: #1b2a40 !important; }
    .dt-button { color: #cbd5e1 !important; background: #1e293b !important;
                 border: 1px solid #334155 !important; border-radius: 7px !important;
                 padding: .3rem .65rem !important; margin-right: .25rem !important; }
    .dt-button:hover { color: #06121a !important; background: var(--accent) !important; }
    pre { background: #0b1220; color: #cbd5e1; border: 1px solid var(--border);
          padding: .9rem; overflow: auto; font-size: .8rem; border-radius: 10px;
          white-space: pre-wrap; }
    ul { padding-left: 1.2rem; }
    @media (max-width: 1050px) {
      .overview-layout { grid-template-columns: 1fr; }
      .overview-breakdown .plotly { min-height: 340px; }
    }
    @media (max-width: 720px) {
      .row, .graphs-grid { grid-template-columns: 1fr; }
      main { padding: 1rem .75rem; }
      .card-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
      .caller-block { padding: .75rem; }
      nav button { padding: .8rem .75rem; }
    }
  "

  js <- "
    function resizeTabWidgets(panel) {
      if (!panel) return;
      if (window.Plotly) {
        panel.querySelectorAll('.js-plotly-plot').forEach(function(el) {
          try { Plotly.Plots.resize(el); } catch (e) {}
        });
      }
      if (window.jQuery && jQuery.fn && jQuery.fn.dataTable) {
        jQuery(panel).find('table.dataTable').each(function() {
          try { jQuery(this).DataTable().columns.adjust(); } catch (e) {}
        });
        // DataTables that were inside a hidden tab panel at page load
        // deferred their render (DT binding lazyRender: offsetWidth === 0).
        // htmlwidgets re-invokes binding.resize() on a window resize event,
        // which triggers the deferred renderValue(). The re-entrancy guard
        // is required: this script's own resize listener runs BEFORE
        // htmlwidgets' handlers (it is registered earlier), so without the
        // guard the dispatch would re-enter this function until stack
        // overflow before any widget gets rendered.
        var pending = jQuery(panel).find('.datatables.html-widget')
          .filter(function() { return jQuery(this).find('table').length === 0; });
        if (pending.length && !window.__kickDispatching) {
          window.__kickDispatching = true;
          try { window.dispatchEvent(new Event('resize')); } catch (e) {}
          window.__kickDispatching = false;
        }
      }
    }
    function showSubTab(id, btn) {
      const panel = document.getElementById(id);
      if (!panel) return;
      const group = panel.closest('.subtab-group');
      if (!group) return;
      group.querySelectorAll('.subtab-panel').forEach(p => p.classList.remove('active'));
      group.querySelectorAll('.subtab-bar button').forEach(b => b.classList.remove('active'));
      panel.classList.add('active');
      if (btn) btn.classList.add('active');
      window.requestAnimationFrame(function() { resizeTabWidgets(panel); });
    }
    function showTab(id) {
      document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
      document.querySelectorAll('nav button').forEach(b => b.classList.remove('active'));
      const panel = document.getElementById(id);
      const btn = document.querySelector('nav button[data-tab=\"' + id + '\"]');
      if (panel) panel.classList.add('active');
      if (btn) btn.classList.add('active');
      window.requestAnimationFrame(function() { resizeTabWidgets(panel); });
    }
    function showCallerView(sel) {
      const tab = sel.closest('.tab-panel');
      if (!tab) return;
      const val = sel.value;
      tab.querySelectorAll('[data-caller-view]').forEach(b => {
        b.style.display = (b.getAttribute('data-caller-view') === val) ? '' : 'none';
      });
      const shown = tab.querySelector('[data-caller-view=\"' + val + '\"]');
      if (shown) window.requestAnimationFrame(function() { resizeTabWidgets(shown); });
    }
    document.addEventListener('DOMContentLoaded', () => showTab('overview'));
    document.addEventListener('DOMContentLoaded', () => {
      document.querySelectorAll('.caller-view-select').forEach(s => showCallerView(s));
    });
    window.addEventListener('resize', function() {
      resizeTabWidgets(document.querySelector('.tab-panel.active'));
    });
  "

  tab_btn <- function(id, label) {
    htmltools::tags$button(`data-tab` = id, onclick = paste0("showTab('", id, "')"),
                           label)
  }

  page <- htmltools::tagList(
    htmltools::tags$head(
      htmltools::tags$meta(charset = "utf-8"),
      htmltools::tags$meta(name = "viewport",
                           content = "width=device-width, initial-scale=1"),
      htmltools::tags$meta(name = "color-scheme", content = "dark"),
      htmltools::tags$title(sprintf("AUGUR — %s / %s", sample, tag)),
      htmltools::tags$style(htmltools::HTML(css))
    ),
    htmltools::tags$header(
      htmltools::tags$div(class = "header-row",
        htmltools::tags$div(class = "brand",
          htmltools::tags$div(class = "brand-mark", "A"),
          htmltools::tags$div(
            htmltools::h1(sprintf("AUGUR Genomic QC — %s", sample)),
            htmltools::tags$div(class = "meta",
              sprintf("%s · %s · Build: %s · %d caller(s) · Generated: %s",
                      tag, release, build, n_callers, datefile))
          )
        ),
        htmltools::tags$div(class = "header-pills",
          htmltools::tags$span(class = "pill", "Interactive report"),
          htmltools::tags$span(class = "pill", sprintf("%d caller(s)", n_callers))
        )
      )
    ),
    htmltools::tags$nav(
      tab_btn("overview",  "Overview"),
      tab_btn("qc",        "QC & metrics"),
      tab_btn("callers",   "Per-caller"),
      tab_btn("graphs",    "Graphs"),
      tab_btn("methods",   "Methods"),
      tab_btn("run",       "Run")
    ),
    htmltools::tags$main(
      htmltools::tags$div(id = "overview", class = "tab-panel",
        htmltools::h2("Overview & concordance"),
        overview_html
      ),
      htmltools::tags$div(id = "qc", class = "tab-panel",
        htmltools::h2("QC & metrics"),
        caller_view_select("qc-view-select"),
        all_callers_qc_block,
        metrics_panels
      ),
      htmltools::tags$div(id = "callers", class = "tab-panel",
        htmltools::h2("Per-caller comparison"),
        per_caller_panel
      ),
      htmltools::tags$div(id = "graphs", class = "tab-panel",
        htmltools::h2("Concordance graphs"),
        caller_view_select("graphs-view-select"),
        graphs_allcallers_block,
        graphs_html
      ),
      htmltools::tags$div(id = "methods", class = "tab-panel",
        htmltools::h2("Methods"),
        methods_html
      ),
      htmltools::tags$div(id = "run", class = "tab-panel",
        htmltools::h2("Run log"),
        run_html
      )
    ),
    htmltools::tags$script(htmltools::HTML(js))
  )

  out_html <- file.path(html_out_dir,
                        sprintf("%s.%s.%s.report.html", sample, tag, datefile))
  save_html_selfcontained(page, out_html)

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
                ") — falling back to native R PDF builder.", level = "WARN")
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

  invisible(list(html = out_html, pdf = pdf_path))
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
  release <- defaults$release %||% "AUGUR 1.4.1"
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
      total <- bed_length(read_bed(res$bed_path))
      caller_blocks <- c(caller_blocks, sprintf(
"\n### %s — %s

| Metric               | Value                |
|:---------------------|:---------------------|
| Raw REF              | %d                   |
| Raw SAMPLE           | %d                   |
| After filter REF     | %d                   |
| After filter SAMPLE  | %d                   |
| EXPECTED             | %d                   |
| FOUND                | %d                   |
| POSITIVE (TP)        | %d                   |
| MISSING (FN)         | %d                   |
| NOISE (FP)           | %d                   |
| TN (proxy)           | %s                   |
| Sensitivity (TPR)    | %s%%                 |
| Specificity (TNR)    | %s%%                 |
| PPV (Precision)      | %s%%                 |
| NPV                  | %s%%                 |
| FPR (1 - TNR)        | %s%%                 |
| FNR (1 - TPR)        | %s%%                 |
| FDR (1 - PPV)        | %s%%                 |
| FOR (1 - NPV)        | %s%%                 |
| F1 score             | %s%%                 |
| DOR                  | %s                   |

",
        res$caller, vtype,
        m$raw_ref_n, m$raw_sam_n, m$filtered_ref_n, m$filtered_sam_n,
        cmp$expected, cmp$found, cmp$positive, cmp$missing, cmp$noise,
        st$tn,
        st$recall, st$specificity, st$precision, st$npv,
        st$fpr, st$fnr, st$fdr, st$`for`,
        st$f1, st$dor
      ))
    }
  }
  caller_blocks <- paste(caller_blocks, collapse = "\n")

  # Cross-caller comparison table.
  cmp_md <- if (nrow(cmp_table) > 0L) {
    rows <- paste(apply(cmp_table, 1, function(r)
      sprintf("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |",
              r["Caller"], r["Expected"], r["Found"], r["TP"],
              r["FN"], r["FP"], r["PPV"], r["NPV"],
              r["Sensitivity"], r["Specificity"], r["F1"])
    ), collapse = "\n")
    sprintf("\n| Caller | Expected | Found | TP | FN | FP | PPV | NPV | Sensitivity | Specificity | F1 |\n|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n%s\n",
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
  release <- defaults$release %||% "AUGUR 1.4.1"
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
        data.frame(
          Metric = c("EXPECTED (ref)", "FOUND (sample)", "POSITIVE (TP)",
                     "MISSING (FN)", "NOISE (FP)", "TN (proxy)",
                     "Sensitivity (TPR)", "Specificity (TNR)",
                     "PPV (Precision)", "NPV",
                     "FPR", "FNR", "FDR", "FOR",
                     "F1 score", "DOR"),
          Value = c(cmp$expected, cmp$found, cmp$positive, cmp$missing,
                    cmp$noise, st$tn,
                    paste0(st$recall, "%"),
                    paste0(st$specificity, "%"),
                    paste0(st$precision, "%"),
                    paste0(st$npv, "%"),
                    paste0(st$fpr, "%"),
                    paste0(st$fnr, "%"),
                    paste0(st$fdr, "%"),
                    paste0(st$`for`, "%"),
                    paste0(st$f1, "%"),
                    st$dor),
          stringsAsFactors = FALSE
        ),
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

      # ROC
      graphics::plot.new()
      draw_roc_curve(m$sam_vcf, m$ref_keys,
                      total_sites = as.integer(total_sites),
                      out_file = NULL,
                      title = sprintf("%s / %s -- %s ROC", sample,
                                      res$caller, vtype))

      # PR
      graphics::plot.new()
      draw_pr_curve(m$sam_vcf, m$ref_keys,
                     total_sites = as.integer(total_sites),
                     out_file = NULL,
                     title = sprintf("%s / %s -- %s PR", sample,
                                     res$caller, vtype))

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

# ---------------------------------------------------------------------------
# Self-contained HTML: inline all JS/CSS dependencies into a single file
# ---------------------------------------------------------------------------
#
# htmltools::save_html() writes plotly/jquery/crosstalk JS to a lib/ folder
# next to the HTML. This helper inlines every <script src="lib/..."> and
# <link href="lib/..."> reference as <script>...</script> / <style>...</style>
# tags, producing a single self-contained HTML file that works on any OS
# without a lib/ folder.

#' Save an htmltools page as a single self-contained HTML file
#'
#' Inlines all `<script src="lib/...">` and `<link href="lib/...">`
#' references as inline `<script>` / `<style>` tags using R-only code
#' (no Python dependency). The output file has zero external dependencies
#' and works on any OS without a `lib/` folder.
#'
#' The R inliner protects `<script type="application/json">` widget data
#' blocks (which contain plotly JSON with `<script src="lib/..."` strings)
#' by extracting them as placeholders before inlining, then restoring
#' them afterwards.
#' @noRd
save_html_selfcontained <- function(page, out_html) {
  dir.create(dirname(out_html), showWarnings = FALSE, recursive = TRUE)
  tmp_dir <- tempfile("AUGUR_html")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  tmp_html <- file.path(tmp_dir, "report.html")
  htmltools::save_html(page, tmp_html,
                       libdir = file.path(tmp_dir, "lib"))

  html_text <- paste(readLines(tmp_html, warn = FALSE), collapse = "\n")
  # Inline CSS links first (they're simple self-closing tags in the head),
  # then scripts. Doing links first avoids the links regex matching inside
  # inlined JS content.
  html_text <- inline_lib_links(html_text, tmp_dir)
  html_text <- inline_lib_scripts(html_text, tmp_dir)

  # Verify the inliner preserved the page body and inlined all script tags.
  # Note: `src="lib/` may appear inside inlined JS as a string literal —
  # we check for `<script src="lib/` (the actual tag pattern) instead.
  if (grepl("<body", html_text) && !grepl('<script[^>]*src="lib/', html_text)) {
    writeLines(html_text, out_html)
  } else {
    cqi_log("R HTML inliner produced unexpected output — falling back ",
            "to HTML + lib/ folder mode.", level = "WARN")
    file.copy(tmp_html, out_html, overwrite = TRUE)
    lib_dir <- file.path(dirname(out_html), "lib")
    dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)
    if (dir.exists(file.path(tmp_dir, "lib"))) {
      file.copy(list.files(file.path(tmp_dir, "lib"), full.names = TRUE),
                lib_dir, recursive = TRUE, overwrite = TRUE)
    }
  }
  invisible(out_html)
}

#' Read a library file verbatim (binary-safe)
#'
#' readLines() is a TEXT reader: on Windows it treats a raw Ctrl-Z (0x1A)
#' byte as end-of-input within a line, and the plotly.js bundle shipped
#' with the plotly R package contains such a byte (inside a PNG-signature
#' string). Reading it line-wise silently dropped a chunk of the file and
#' produced a report whose Plotly bundle failed to parse. Reading raw bytes
#' with readBin() is immune to any text-mode translation.
#' @noRd
read_lib_file <- function(path) {
  content <- rawToChar(readBin(path, "raw", file.info(path)$size))
  Encoding(content) <- "UTF-8"
  content
}

#' Replace all `<script src="lib/...">` tags with inline `<script>...</script>`
#'
#' Three-step process:
#'  1. Extract `<script type="application/json">...</script>` widget data
#'     blocks as placeholders (protects plotly JSON which contains
#'     `<script src="lib/..."` strings).
#'  2. Repeatedly find the FIRST remaining `<script src="lib/...">` tag
#'     with `regexpr()`, read the JS file, escape every `</` to `<\/`
#'     (so the HTML parser doesn't break the inline block AND so future
#'     searches don't match inside the inlined content), and replace.
#'  3. Restore the JSON blocks.
#' @noRd
inline_lib_scripts <- function(html_text, base_dir) {
  # ---- Step 1: protect JSON data blocks ----------------------------------
  json_blocks <- character()
  json_pat <- '<script\\s+type="application/json"[^>]*>[\\s\\S]*?</script>'
  jm <- gregexpr(json_pat, html_text, perl = TRUE)[[1]]
  if (jm[1] != -1) {
    jstart <- as.numeric(jm)
    jlen   <- attr(jm, "match.length")
    for (i in rev(seq_along(jstart))) {
      s <- jstart[i]; e <- s + jlen[i] - 1L
      block <- substring(html_text, s, e)
      ph <- sprintf("@@JSON_BLOCK_%d@@", i)
      json_blocks[ph] <- block
      html_text <- paste0(substring(html_text, 1L, s - 1L),
                          ph,
                          substring(html_text, e + 1L))
    }
  }

  # ---- Step 2: inline one script at a time -------------------------------
  # Using regexpr (first match only) + substring replacement.
  #
  # NOTE (fix): library JS must be read with a BINARY-SAFE read and escaped
  # with a MINIMAL, semantics-preserving rule:
  #
  #   * readLines() is a text-mode reader. On Windows it honors Ctrl-Z
  #     (0x1A) as an end-of-input marker inside a line, and the plotly.js
  #     bundle shipped with the plotly R package contains a raw 0x1A byte
  #     (inside a PNG-signature string of its bundled pngjs module). The
  #     old readLines(paste(collapse)) read silently DROPPED a 303-byte
  #     chunk of plotly.js, leaving an unterminated string literal that
  #     made the whole bundle fail to parse ("Plotly is not defined",
  #     every interactive chart blank).
  #   * The old blanket escaping gsub("</", "<\\/") is only safe inside
  #     STRING literals ('\\/' === '/'), but it corrupts REGEX literals:
  #     DataTables' /</g became /<\/g, so the regex no longer closed where
  #     intended, swallowed following code and died with a fatal
  #     "Invalid regular expression" SyntaxError, leaving
  #     $.fn.dataTable undefined (every table blank).
  #   * '</script' (case-insensitive) is the ONLY sequence that can
  #     terminate an inline <script> block, and in JS source it can only
  #     occur inside string/regex literals, where '<\\/script' is exactly
  #     equivalent — so escaping ONLY that sequence is 100% safe.
  pattern <- '<script([^>]*?)src="(lib/[^"]+)"([^>]*?)>\\s*</script>'
  repeat {
    m <- regexpr(pattern, html_text, perl = TRUE)
    if (m == -1) break
    ml <- attr(m, "match.length")
    match_text <- substring(html_text, m, m + ml - 1L)
    src_m <- regmatches(match_text, regexec('src="(lib/[^"]+)"',
                                             match_text))[[1]]
    if (length(src_m) < 2L) break
    path <- file.path(base_dir, src_m[2])
    if (!file.exists(path)) break
    content <- read_lib_file(path)
    content <- gsub("(?i)</script", "<\\/script", content, perl = TRUE)
    replacement <- sprintf('<script>\n%s\n</script>', content)
    html_text <- paste0(substring(html_text, 1L, m - 1L),
                        replacement,
                        substring(html_text, m + ml))
  }

  # ---- Step 3: restore JSON blocks --------------------------------------
  for (ph in names(json_blocks)) {
    html_text <- sub(ph, json_blocks[ph], html_text, fixed = TRUE)
  }

  html_text
}

#' Replace all `<link href="lib/..." rel="stylesheet">` with inline `<style>`
#'
#' Same one-at-a-time approach as [inline_lib_scripts].
#' @noRd
inline_lib_links <- function(html_text, base_dir) {
  pattern <- '<link([^>]*?)href="(lib/[^"]+)"([^>]*?)>'
  repeat {
    m <- regexpr(pattern, html_text, perl = TRUE)
    if (m == -1) break
    ml <- attr(m, "match.length")
    match_text <- substring(html_text, m, m + ml - 1L)
    href_m <- regmatches(match_text, regexec('href="(lib/[^"]+)"',
                                              match_text))[[1]]
    if (length(href_m) < 2L) break
    path <- file.path(base_dir, href_m[2])
    if (!file.exists(path)) break
    content <- read_lib_file(path)
    replacement <- sprintf('<style>\n%s\n</style>', content)
    html_text <- paste0(substring(html_text, 1L, m - 1L),
                        replacement,
                        substring(html_text, m + ml))
  }
  html_text
}
