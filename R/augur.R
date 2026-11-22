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

#' Launch the AUGUR pipeline
#'
#' Two ways to run it, and **no YAML is required**:
#'
#' 1. **A list of VCFs against one comparator** (direct mode):
#'    `augur(vcfs = c(deepvariant = "dv.vcf.gz", gatk = "gatk.vcf.gz"),
#'    reference = "truth.vcf.gz")`. Every VCF is compared to the same
#'    comparator; each one becomes a "caller" of the report.
#' 2. **A run directory driven by a YAML config** (one sub-folder per sample,
#'    several references and callers):
#'    `augur(config_path = "config.yaml")`.
#'
#' In both modes the optional `config_path` YAML only supplies defaults
#' (genome build, FASTA, bcftools, `compare_vaf`, ...), and every explicit
#' argument below overrides the YAML. The BED is optional too: without it
#' all variants are compared and the TN-based metrics (specificity, NPV,
#' MCC, balanced accuracy) are NA.
#'
#' Per (sample, reference, caller) the pipeline filters both VCFs to the
#' BED (if any), splits SNV / INDEL, normalises INDELs with `bcftools norm`
#' (if a FASTA and bcftools are available), computes the diagnostic panel
#' (TP/FN/FP/TN, sensitivity, specificity, PPV, NPV, FPR, FNR, FDR, FOR, F1,
#' DOR, MCC, balanced accuracy, Jaccard), the VCF-derived metrics (AUPRC,
#' Ti/Tv, genotype concordance) and, only when a VAF field exists in BOTH
#' VCFs, the VAF agreement. The results are written as a Quarto HTML report
#' (requires the Quarto CLI), a PDF report and TSV tables. There is no ROC
#' curve: it has no meaning when one VCF is compared to one reference.
#'
#' @param vcfs Sample VCFs to compare (direct mode): a character vector or
#'   list; names are used as caller names, wildcards are expanded, and
#'   unnamed files are named after their file name.
#' @param reference The comparator (truth / reference) VCF (direct mode).
#' @param config_path Optional YAML config. `augur(config_path = "config.yaml")`
#'   (or just `augur()`) uses `./config.yaml` when it exists and otherwise the
#'   default config shipped with the package, `inst/config.yaml`. In direct
#'   mode no YAML is read unless this is given.
#' @param run_dir Run directory (YAML/directory mode): one sub-folder per
#'   sample. Read from `defaults$run_dir` in the YAML when `NULL`.
#' @param genes Optional BED file path(s) (several: vector or comma-separated).
#' @param sample Label of the run in direct mode (default `"comparison"`).
#' @param tag Label of the comparator in direct mode (default: file name).
#' @param build Optional genome build (`"GRC37"` = hg19 or `"GRC38"` = hg38).
#' @param fasta Optional reference FASTA (indexed) used by `bcftools norm`.
#' @param bcftools Optional path of the bcftools binary.
#' @param results_dir Optional output folder (default `"results"`).
#' @param compare_vaf `FALSE` disables the optional VAF comparison.
#' @param vaf_field `"auto"` (default), a field name, or
#'   `list(sample = "AF", reference = "VAF")`.
#' @param pr_curve `TRUE` adds the precision-recall chart to the graphs
#'   (off by default; the AUPRC metric is always reported).
#' @param max_variant_rows Cap of rows of each missing / found variant table
#'   in the HTML report (default 5000, `0` = no cap); the full lists are
#'   always written to TSV.
#' @param combine_callers Optional: merge specific callers into ONE computed
#'   view in the report. A bare character vector of caller names
#'   (e.g. `c("default", "gatk")`) builds a single group labelled
#'   `"default + gatk"`; a list builds several groups, each either a
#'   character vector or `list(name = <label>, callers = c(<names>))`.
#' @return Invisibly an `augur_result` list with `n_completed` and
#'   `results`. The list has a `print` method that summarises the run.
#' @export
#' @examples
#' \dontrun{
#' # no YAML: two callers against one truth set
#' augur(vcfs = c(dv = "dv.vcf.gz", gatk = "gatk.vcf.gz"),
#'       reference = "truth.vcf.gz", genes = "targets.bed")
#'
#' # a whole folder of VCFs
#' augur(vcfs = "calls/*.vcf.gz", reference = "truth.vcf.gz")
#'
#' # YAML / run-directory mode (unchanged)
#' augur(config_path = "config.yaml")
#' }
augur <- function(vcfs = NULL, reference = NULL, config_path = NULL,
                  run_dir = NULL, genes = NULL, sample = NULL, tag = NULL,
                  build = NULL, fasta = NULL, bcftools = NULL,
                  results_dir = NULL, compare_vaf = NULL, vaf_field = NULL,
                  combine_callers = NULL, pr_curve = NULL,
                  max_variant_rows = NULL) {
  # Backward compatibility: augur("config.yaml") passed the YAML first.
  if (is.character(vcfs) && length(vcfs) == 1L && is.null(reference) &&
      is.null(config_path) && grepl("\\.ya?ml$", vcfs, ignore.case = TRUE)) {
    config_path <- vcfs; vcfs <- NULL
  }

  direct <- !is.null(vcfs) || !is.null(reference)
  if (direct && (is.null(vcfs) || is.null(reference))) {
    stop("Direct mode needs BOTH `vcfs` and `reference` (the comparator).",
         call. = FALSE)
  }

  # ---- config -----------------------------------------------------------------
  # Directory mode always has a YAML: the given one, else ./config.yaml, else
  # the packaged default (inst/config.yaml). Direct mode reads a YAML only
  # when one is given.
  if (!direct || !is.null(config_path)) {
    config_path <- resolve_config_path(config_path)
  }
  cfg <- if (is.null(config_path)) default_registry() else read_registry(config_path)
  cfg <- apply_overrides(cfg, build = build, fasta = fasta, bcftools = bcftools,
                         results_dir = results_dir, compare_vaf = compare_vaf,
                         vaf_field = vaf_field, combine_callers = combine_callers,
                         pr_curve = pr_curve, max_variant_rows = max_variant_rows)

  if (direct) {
    if (is.null(genes)) {
      g <- cfg$defaults$genes
      if (!is.null(g) && all(file.exists(strsplit(g, ",", fixed = TRUE)[[1L]]))) genes <- g
    }
    res <- run_vcf_list(vcfs, reference, cfg, sample = sample, tag = tag,
                        genes = genes, combine_callers = combine_callers,
                        config_path = config_path)
    class(res) <- c("augur_result", class(res))
    return(res)
  }

  # ---- directory mode: the YAML declares references and callers -------------
  if (is.null(run_dir)) run_dir <- cfg$defaults$run_dir %||% "."
  if (is.null(genes)) {
    genes <- cfg$defaults$genes
    if (!is.null(genes) && !all(file.exists(strsplit(genes, ",")[[1L]]))) {
      warning("defaults$genes in YAML not found: ", genes,
              " -- falling back to per-sample auto-discovery.", call. = FALSE)
      genes <- NULL
    }
  }

  res <- run_cqi(run_dir = run_dir, genes = genes, json = config_path,
                 genome = fasta, build = build, results_dir = results_dir,
                 combine_callers = combine_callers, cfg_overrides = cfg$defaults)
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
  if (!is.null(x$report)) {
    if (!is.null(x$report$html)) cat("  HTML report:", x$report$html, "\n")
    if (!is.null(x$report$pdf))  cat("  PDF report: ", x$report$pdf, "\n")
  }
  invisible(x)
}
