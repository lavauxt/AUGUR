# ---------------------------------------------------------------------------
# Quarto HTML report
# ---------------------------------------------------------------------------
#
# The HTML report is a Quarto document (inst/quarto/report.qmd), rendered
# with the Quarto CLI into ONE self-contained file (`embed-resources`).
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

# ---- "How to read this table" -------------------------------------------

# One short guide per kind of table; shown as a collapsible block under the
# table title. Keep each entry to a few bullets.
.HELP <- list(
  metrics = c(
    "One row = the comparison of one VCF (caller) with the comparator, for one variant type.",
    "EXPECTED = comparator variants in the intervals. FOUND = variants in your VCF. POSITIVE (TP) = in both. MISSING (FN) = only in the comparator. NOISE (FP) = only in your VCF.",
    "Sensitivity (recall, TPR) = TP / (TP + FN): the share of the comparator you found. PPV (precision) = TP / (TP + FP): the share of your calls that are in the comparator. F1 is their harmonic mean; FNR = 1 - sensitivity; FDR = 1 - PPV.",
    "TN is only a proxy (BED length minus EXPECTED), so specificity, NPV, FPR, FOR, balanced accuracy and MCC depend on the BED and are NA without one. MCC goes from -1 to 1 (1 = perfect, 0 = no better than chance). Jaccard = TP / (TP + FP + FN) needs no TN. DOR = odds of a correct call versus a wrong one.",
    "The comparator is treated as the truth: an FP can be a real variant the comparator lacks."),
  stats = c(
    "The confusion matrix (TP, FN, FP, TN) with the headline rates; definitions are the same as in the table above.",
    "Read PPV and sensitivity together: low PPV means over-calling (many FP), low sensitivity means under-calling (many FN)."),
  metrics_all = c(
    "One row per caller: compare callers on the same variant type. Higher F1 and MCC are better.",
    "PPV < sensitivity: the caller over-calls (extra variants). Sensitivity < PPV: it under-calls (missed variants).",
    "Columns are defined as in the single-caller table (TP / FN / FP against the comparator; TN is a BED-based proxy)."),
  stats_all = c(
    "Confusion-matrix counts and headline rates, one row per caller; use it to rank callers at a glance.",
    "TN and the rates that need it (specificity, NPV) are NA without a BED."),
  quality = c(
    "AUPRC: area under the precision-recall curve obtained by ranking your calls by QUAL. 1 = true variants always have the highest QUAL; low values mean QUAL does not separate true from false calls. NA when QUAL is missing or constant.",
    "Ti/Tv: transition / transversion ratio of SNVs. True human calls are about 2.0-2.1 (genome) or 2.8-3.0 (exome). Ti/Tv of the FP calls close to 0.5 points to random errors.",
    "GT concordance: share of shared variants whose genotype agrees (phase ignored). GT error rate = 100 - concordance; GT compared = number of shared variants with a genotype in both VCFs."),
  vaf = c(
    "Compares the allele fraction (VAF) of the variants found in both VCFs; the VAF field read on each side is listed.",
    "Pearson r and Spearman rho: correlation (1 = perfect). Lin's CCC also penalises a systematic offset (1 = identical values).",
    "MAE and RMSE: typical gap between the two VAFs (in VAF units, 0 to 1). Mean bias = sample - reference: positive means your VCF reports higher VAFs."),
  compare = c(
    "One row per VCF, SNV and INDEL pooled, sorted by F1 (best first).",
    "Use F1 and MCC for the overall ranking, then PPV versus sensitivity to see whether a caller over- or under-calls."),
  missing = c(
    "Variants present in the comparator but absent from your VCF (false negatives), after BED filtering and INDEL normalisation.",
    "Columns follow the VCF layout; Type is SNV or INDEL. Use the column filters to focus on a chromosome, a type or a low QUAL.",
    "Long INFO strings are shortened and the list may be capped; the complete list is in the TSV file."),
  found = c(
    "Every variant called in your VCF. Status TP = also in the comparator; FP = not in the comparator (a noise call, or a variant the comparator lacks).",
    "Columns follow the VCF layout; filter Status to FP to review the extra calls, or to TP to review the confirmed ones.",
    "Long INFO strings are shortened and the list may be capped; the complete list is in the TSV file."),
  methods_inputs = c(
    "The files compared in this run: the comparator and each VCF tested (one VCF = one caller)."),
  methods_settings = c(
    "The settings actually used (after merging the YAML defaults and the arguments given to augur()).",
    "No BED means all variants are compared and TN-based metrics are NA.")
)

#' Collapsible "How to read this table" block
#' @noRd
help_node <- function(key) {
  lines <- .HELP[[key]]
  if (is.null(lines)) return(NULL)
  n_obj(htmltools::tags$details(
    class = "howto",
    htmltools::tags$summary("How to read this table"),
    htmltools::tags$ul(lapply(lines, htmltools::tags$li))))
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

#' Render the Quarto report
#'
#' Copies the template (`inst/quarto`) to a scratch folder next to the
#' output (the installed package may be read-only), saves the bundle, runs
#' `quarto render` and moves the single self-contained HTML to `out_html`.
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
  src <- system.file("quarto", package = "AUGUR")
  if (!nzchar(src) || !file.exists(file.path(src, "report.qmd"))) {
    cqi_log("HTML report skipped: inst/quarto/report.qmd not found.",
            level = "WARN", log_file = log_file)
    return(NULL)
  }

  work <- file.path(dirname(out_html),
                    paste0(".augur_quarto_", format(Sys.time(), "%H%M%S"),
                           "_", Sys.getpid()))
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(src, full.names = TRUE), work, overwrite = TRUE)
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
  release <- defaults$release %||% "AUGUR 1.7.0"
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
      n_tab("Overview", overview_nodes),
      n_tab("QC & metrics", qc_nodes),
      n_tab("Per-caller", compare_nodes),
      n_tab("Variants", variants_nodes),
      n_tab("Graphs", graphs_nodes),
      n_tab("Methods", methods_nodes),
      n_tab("Run", n_obj(htmltools::tags$pre(log_text)))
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
