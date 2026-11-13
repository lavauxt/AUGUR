# ---------------------------------------------------------------------------
# Top-level AUGUR entry point
# ---------------------------------------------------------------------------
#
# The simplest way to run the pipeline:
#
#   devtools::load_all()
#   augur(config_path = "config.yaml")
#
# The YAML config holds every default (genome build, FASTA, bcftools),
# the per-tag reference VCFs, the per-caller sample VCF patterns, and
# optionally `run_dir` + `genes` under `defaults:` so a single call is
# enough. `combine_callers` (argument or `defaults:combine_callers:` in
# the YAML) merges specific callers into one computed report view.
# See `inst/extdata/REF.yaml` for the schema.

#' Launch the AUGUR pipeline from a YAML config
#'
#' Top-level entry point for the AUGUR package. Reads the YAML config at
#' `config_path`, resolves the run directory and genes BED from the config
#' (or from the explicit arguments), and runs the full CQI pipeline:
#'
#'  1. Walk every sample sub-folder in `run_dir`.
#'  2. For each (sample, tag, caller) triple, filter the sample VCF and the
#'     reference VCF to the target intervals, split by SNV / INDEL,
#'     normalise INDELs with `bcftools norm`, and compute the full
#'     diagnostic panel (TP/FN/FP/TN, sensitivity, specificity, PPV, NPV,
#'     FPR, FNR, FDR, FOR, F1, DOR).
#'  3. Produce the ECHO-style tabbed HTML report (with interactive Plotly
#'     Venn / ROC / PR / histogram widgets) and the comprehensive PDF
#'     report via `rmarkdown` + `tectonic`.
#'
#' @param config_path Path to the YAML config file. Defaults to
#'   `"config.yaml"` in the current directory. Paths inside the YAML are
#'   resolved relative to the current working directory.
#' @param run_dir Run directory (one sub-folder per sample). If `NULL`,
#'   read from `defaults$run_dir` in the YAML; if absent there, defaults
#'   to `"."` (current directory).
#' @param genes Optional BED file path (or comma-separated list). If
#'   `NULL`, read from `defaults$genes` in the YAML; if absent there,
#'   auto-discovered per sample from `<sample>.*.genes` or
#'   `<sample>.bed`.
#' @param build Optional genome build override (`"GRC37"` = hg19 or
#'   `"GRC38"` = hg38). Overrides `defaults$genome_build` in the YAML.
#' @param combine_callers Optional: merge specific callers into ONE
#'   computed view in the report. A bare character vector of caller names
#'   (e.g. `c("default", "gatk")`) builds a single group labelled
#'   `"default + gatk"`; a list builds several groups, each either a
#'   character vector or `list(name = <label>, callers = c(<names>))`.
#'   Falls back to `defaults$combine_callers` from the YAML. The members'
#'   variant sets are pooled per variant type (union semantics, shared
#'   variants count once) and every metric / chart / table is recomputed
#'   over the pooled variants, so the group behaves exactly like one
#'   caller in the report's View menu.
#' @return Invisibly an `augur_result` list with `n_completed` and
#'   `results`. The list has a `print` method that summarises the run.
#' @export
#' @examples
#' \dontrun{
#' devtools::load_all()
#' augur(config_path = "config.yaml")
#' # combine two callers into a single computed view:
#' augur(config_path = "config.yaml",
#'       combine_callers = list(c("default", "gatk")))
#' }
augur <- function(config_path = "config.yaml", run_dir = NULL,
                  genes = NULL, build = NULL, combine_callers = NULL) {
  if (!file.exists(config_path)) {
    stop("Config file not found: ", config_path, call. = FALSE)
  }

  cfg <- read_registry(config_path)

  # Resolve run_dir: explicit arg > YAML defaults$run_dir > "."
  if (is.null(run_dir)) {
    run_dir <- cfg$defaults$run_dir %||% "."
  }

  # Resolve genes: explicit arg > YAML defaults$genes > NULL (auto-discover)
  if (is.null(genes)) {
    genes <- cfg$defaults$genes
    if (!is.null(genes) && !file.exists(genes)) {
      warning("defaults$genes in YAML not found: ", genes,
              " — falling back to per-sample auto-discovery.",
              call. = FALSE)
      genes <- NULL
    }
  }

  # results_dir comes from the YAML defaults via run_cqi -> resolve_defaults,
  # but we also accept it as an attribute on the cfg for the explicit-arg path.
  if (!is.null(cfg$defaults$results_dir)) {
    attr(cfg, "results_dir") <- cfg$defaults$results_dir
  }

  res <- run_cqi(
    run_dir = run_dir,
    genes   = genes,
    json    = config_path,
    genome  = NULL,   # genome_fasta comes from the YAML defaults
    build   = build,
    combine_callers = combine_callers
  )

  # Tag the result so our print method is used.
  class(res) <- c("augur_result", class(res))
  res
}

#' Print method for augur results
#'
#' @param x An `augur_result` object returned by [augur()].
#' @param ... Unused; for S3 compatibility.
#' @export
print.augur_result <- function(x, ...) {
  cat("<AUGUR result>\n")
  cat(sprintf("  (sample, tag, caller) tuples processed: %d\n", x$n_completed))
  if (length(x$results) > 0L) {
    cat("  samples:\n")
    for (r in x$results) {
      callers <- vapply(r$callers, `[[`, character(1L), "caller")
      cat(sprintf("    %s  tag=%s  callers=[%s]\n",
                  r$sample, r$tag,
                  paste(callers, collapse = ", ")))
    }
  }
  invisible(x)
}
