# ---------------------------------------------------------------------------
# Main CQI logic
# ---------------------------------------------------------------------------
#
# The previous `DEFAULT_GENOME` and `DEFAULT_JSON` constants are gone — both
# are now read from the top-level `defaults:` block of the YAML registry
# (mirroring the ECHO R package, which is also driven by a single YAML
# config). See inst/extdata/REF.yaml for the schema.
#
# The per-sample loop is now `for sample in samples: for tag in tags:
# for caller in callers:`, so a single run can validate several VCFs (e.g.
# from different variant callers) against the same reference, and the report
# has a per-caller view.

#' Process one (sample, tag, caller) triple
#'
#' Outputs land under `results_dir/<sample>/CQI/<tag>/<caller>/` so input
#' data (under `run_dir`) and results never mix.
#' @noRd
process_caller <- function(run_dir, sample, tag, caller, sam_vcf_path,
                            ref_vcf_path, ref_build, genes_arg,
                            defaults, datefile, parent_log = NULL,
                            results_dir = "results") {
  sample_dir <- file.path(run_dir, sample)
  if (!file.exists(sam_vcf_path)) {
    stop("INPUT VCF not found: ", sam_vcf_path, call. = FALSE)
  }
  if (!file.exists(ref_vcf_path)) {
    stop("REF VCF not found: ", ref_vcf_path, call. = FALSE)
  }

  cqi_dir <- file.path(results_dir, sample, "AUGUR", tag, caller)
  dir.create(cqi_dir, recursive = TRUE, showWarnings = FALSE)
  report_log <- file.path(cqi_dir,
                          sprintf("%s.analysis.%s.report.log", sample, datefile))
  report_tsv <- file.path(cqi_dir,
                          sprintf("%s.analysis.%s.report.tsv", sample, datefile))
  file.create(report_log, report_tsv)

  cqi_log(sprintf("SAMPLE=%s TAG=%s CALLER=%s BUILD=%s", sample, tag, caller, ref_build),
          log_file = report_log)
  cqi_log(sprintf("REF VCF:  %s", ref_vcf_path), log_file = report_log)
  cqi_log(sprintf("SAMPLE VCF: %s", sam_vcf_path), log_file = report_log)
  if (!is.null(parent_log)) {
    cat(sprintf("[%s] %s / %s / %s\n", Sys.time(), sample, tag, caller),
        file = parent_log, append = TRUE)
  }

  # The BED is OPTIONAL: without it every variant is compared and the
  # TN-based metrics (specificity, NPV, MCC, ...) are NA.
  genes <- prepare_intervals(sample, genes_arg, run_dir, cqi_dir, datefile)
  bed <- if (is.null(genes)) NULL else read_bed(genes)
  total_sites <- if (is.null(bed)) NA_real_ else bed_length(bed)
  if (is.null(bed)) {
    cqi_log("No BED given: comparing all variants; specificity, NPV, MCC and ",
            "balanced accuracy need a BED (negative class) and will be NA.",
            level = "WARN", log_file = report_log)
  } else {
    cqi_log(sprintf("Filter interval on: %s", genes), log_file = report_log)
  }

  # ---- raw counts before interval filtering --------------------------------
  ref_full <- read_vcf(ref_vcf_path)
  sam_full <- read_vcf(sam_vcf_path)
  raw_ref_n <- vcf_count(ref_full)
  raw_sam_n <- vcf_count(sam_full)
  cqi_log(sprintf("Raw REF=%d   Raw SAMPLE=%d", raw_ref_n, raw_sam_n),
          log_file = report_log)

  # ---- interval filtering --------------------------------------------------
  ref_f <- if (is.null(bed)) ref_full else filter_vcf_to_intervals(ref_full, bed)
  sam_f <- if (is.null(bed)) sam_full else filter_vcf_to_intervals(sam_full, bed)

  # ---- split by type + native graphs + concordance statistics --------------
  ref_split <- split_by_type(ref_f)
  sam_split <- split_by_type(sam_f)
  metrics_for_caller <- list()

  graphs_dir <- file.path(cqi_dir, "graphs")

  # Optional VAF comparison (compare_vaf / vaf_field in the YAML defaults):
  # only runs when a VAF-like field exists in BOTH the sample and the
  # reference VCF.
  vaf_opts <- vaf_opts_from_defaults(defaults)

  # ---- per-type metrics ---------------------------------------------------
  for (vtype in c("SNV", "INDEL")) {
    type_dir <- file.path(cqi_dir, vtype)
    dir.create(type_dir, showWarnings = FALSE, recursive = TRUE)

    ref_t <- ref_split[[vtype]]
    sam_t <- sam_split[[vtype]]

    if (vtype == "INDEL") {
      ref_tmp <- file.path(type_dir, "CQI_VCF.vcf.gz")
      sam_tmp <- file.path(type_dir, "SAMPLE_VCF.vcf.gz")
      write_vcf_safe(ref_t, ref_tmp)
      write_vcf_safe(sam_t, sam_tmp)

      norm_ref <- try_norm(ref_tmp,
                           file.path(type_dir, "CQI_norm.vcf.gz"),
                           defaults$genome_fasta,
                           bcftools_path = defaults$bcftools_path)
      norm_sam <- try_norm(sam_tmp,
                           file.path(type_dir, "SAMPLE_norm.vcf.gz"),
                           defaults$genome_fasta,
                           bcftools_path = defaults$bcftools_path)
      if (!identical(norm_ref, ref_tmp)) ref_t <- read_vcf(norm_ref)
      if (!identical(norm_sam, sam_tmp)) sam_t <- read_vcf(norm_sam)
    }

    cmp <- compare_variant_sets(ref_t, sam_t)
    st <- concordance_stats_full(
      cmp, total_sites = total_sites,
      ref_vcf = ref_t, sam_vcf = sam_t, vaf_opts = vaf_opts
    )
    calculate_metrics(
      vtype, ref_t, sam_t, bed, genes, raw_ref_n, raw_sam_n, report_tsv,
      caller = caller, st = st
    )
    metrics_for_caller[[vtype]] <- list(
      caller           = caller,
      cmp              = cmp,
      stats            = st,
      raw_ref_n        = raw_ref_n,
      raw_sam_n        = raw_sam_n,
      filtered_ref_n   = vcf_count(ref_t),
      filtered_sam_n   = vcf_count(sam_t),
      ref_keys         = variant_keys(ref_t),
      sam_keys         = variant_keys(sam_t),
      ref_vcf          = ref_t,
      sam_vcf          = sam_t
    )

    # SNV missing VCF (per caller)
    if (vtype == "SNV") {
      missing_keys <- setdiff(variant_keys(ref_split$SNV), variant_keys(sam_split$SNV))
      missing_vcf  <- subset_vcf_by_keys(ref_split$SNV, missing_keys)
      write_vcf_safe(
        missing_vcf,
        file.path(cqi_dir,
                  sprintf("%s.SNV.missing.%s.%s.vcf.gz",
                          sample, caller, datefile))
      )
    }
  }

  # ---- complete missing / found variant lists (TSV) ----------------------
  # The HTML report shows capped, truncated versions of the same tables.
  variant_tsv <- tryCatch({
    vl <- variant_lists(metrics_for_caller)
    write_variant_tsv(vl, cqi_dir, caller)
  }, error = function(e) {
    cqi_log("Variant lists skipped: ", conditionMessage(e), level = "WARN",
            log_file = report_log)
    character()
  })

  # ---- VAF comparison status (one log line per caller) -------------------
  if (isTRUE(vaf_opts$enabled)) {
    vaf_msgs <- vapply(c("SNV", "INDEL"), function(v) {
      x <- metrics_for_caller[[v]]$stats$vaf
      if (isTRUE(x$available)) {
        sprintf("%s: %s (sample) vs %s (reference), %d shared variants",
                v, x$sam_source, x$ref_source, x$n)
      } else {
        sprintf("%s: skipped (%s)", v, x$reason %||% "not available")
      }
    }, character(1L))
    cqi_log("VAF comparison -- ", paste(vaf_msgs, collapse = "; "),
            log_file = report_log)
  } else {
    cqi_log("VAF comparison disabled (compare_vaf: false)",
            log_file = report_log)
  }
  pooled <- tryCatch(pool_variant_stats(metrics_for_caller),
                     error = function(e) NULL)
  vaf_by_type <- list(
    SNV         = metrics_for_caller$SNV$stats$vaf,
    INDEL       = metrics_for_caller$INDEL$stats$vaf,
    `SNV+INDEL` = pooled$stats$vaf
  )

  # ---- Static graphs (PDF) ------------------------------------------------
  write_graphs(ref_split, sam_split, graphs_dir, sample, tag, caller,
               total_sites = total_sites,
               ref_vcf_full = ref_f, sam_vcf_full = sam_f,
               vaf_by_type = vaf_by_type, pr_curve = defaults$pr_curve)

  # ---- Plotly widgets for the HTML report --------------------------------
  # Built from the post-norm per-type VCFs (same data shown in the metrics
  # tables) so the interactive graphs agree with the static PDFs.
  norm_ref_split <- list(
    SNV   = metrics_for_caller$SNV$ref_vcf   %||% ref_split$SNV,
    INDEL = metrics_for_caller$INDEL$ref_vcf %||% ref_split$INDEL
  )
  norm_sam_split <- list(
    SNV   = metrics_for_caller$SNV$sam_vcf   %||% sam_split$SNV,
    INDEL = metrics_for_caller$INDEL$sam_vcf %||% sam_split$INDEL
  )
  plotly_graphs <- build_plotly_graphs(
    ref_split = norm_ref_split, sam_split = norm_sam_split,
    caller = caller, total_sites = total_sites,
    ref_vcf_full = ref_f, sam_vcf_full = sam_f,
    sample = sample, tag = tag, vaf_by_type = vaf_by_type,
    pr_curve = defaults$pr_curve
  )

  list(
    caller         = caller,
    sample         = sample,
    tag            = tag,
    build          = ref_build,
    cqi_dir        = cqi_dir,
    report_tsv     = report_tsv,
    report_log     = report_log,
    graphs_dir     = graphs_dir,
    bed_path       = genes,
    sam_vcf_path   = sam_vcf_path,
    ref_vcf_path   = ref_vcf_path,
    variant_tsv    = variant_tsv,
    metrics        = metrics_for_caller,
    plotly_graphs  = plotly_graphs
  )
}

#' Process one (sample, tag) pair, looping over every declared caller VCF
#' @noRd
process_tag <- function(run_dir, sample, tag, ref_data, defaults,
                        genes_arg, datefile, parent_log = NULL,
                        results_dir = "results") {
  sample_dir <- file.path(run_dir, sample)

  ref_vcf_path <- reference_vcf(ref_data, tag, defaults)
  ref_build    <- attr(ref_vcf_path, "build") %||% defaults$genome_build

  caller_df <- discover_callers(sample_dir, sample, ref_data,
                                log_file = parent_log)
  if (nrow(caller_df) == 0L) {
    # Not a sample folder (e.g. ref/ or other non-sample dir) — skip
    # gracefully rather than crashing the whole run.
    cqi_log(sprintf("No caller VCFs found for '%s' — skipping.", sample),
            level = "INFO", log_file = parent_log)
    return(list())
  }

  lapply(seq_len(nrow(caller_df)), function(i) {
    process_caller(
      run_dir       = run_dir,
      sample        = sample,
      tag            = tag,
      caller        = caller_df$caller[i],
      sam_vcf_path  = caller_df$path[i],
      ref_vcf_path  = ref_vcf_path,
      ref_build     = ref_build,
      genes_arg     = genes_arg,
      defaults      = defaults,
      datefile      = datefile,
      parent_log    = parent_log,
      results_dir   = results_dir
    )
  })
}

#' Run the CQI analysis over a run directory
#'
#' @param run_dir Run directory (one sub-folder per sample) — INPUT only.
#' @param genes Optional BED file (or comma-separated list of BED files).
#' @param json YAML registry of references and callers. Path defaults to
#'   `inst/extdata/REF.yaml` inside the package; this replaces both the
#'   previous hard-coded `DEFAULT_JSON` and `DEFAULT_GENOME` constants —
#'   those now live under the `defaults:` block of the YAML itself.
#' @param genome Optional genome FASTA path. Overrides `defaults$genome_fasta`.
#' @param build Optional genome build override (`GRC37` or `GRC38`).
#' @param results_dir Output directory for all results. Defaults to
#'   `defaults$results_dir` from the YAML, or `"results"` if absent.
#'   All outputs (per-caller TSVs, graphs, HTML + PDF reports, run log)
#'   land under `<results_dir>/<sample>/CQI/<tag>/<caller>/`.
#' @param combine_callers Optional: merge specific callers into ONE
#'   computed view in the report. A bare character vector of caller names
#'   (e.g. `c("default", "gatk")`) builds a single group labelled
#'   `"default + gatk"`; a list builds several groups, each either a
#'   character vector or `list(name = <label>, callers = c(<names>))`.
#'   Falls back to `defaults$combine_callers` from the YAML. The members'
#'   variant sets are pooled per variant type (union semantics) and every
#'   metric / chart / table is recomputed over the pooled variants.
#' @param cfg_overrides Optional list of `defaults:` entries that replace the
#'   YAML's own (used by [augur()] to apply its explicit arguments).
#' @return Invisibly a list with `n_completed`, `results` (per caller).
#' @export
run_cqi <- function(run_dir, genes = NULL, json = NULL, genome = NULL,
                    build = NULL, results_dir = NULL,
                    combine_callers = NULL, cfg_overrides = NULL) {
  datefile <- format(Sys.time(), "%Y%m%d-%H%M%S")

  # A bare "config.yaml" that is not in the working directory resolves to the
  # packaged default (inst/config.yaml), as in augur().
  if (identical(json, "config.yaml") && !file.exists(json)) {
    json <- resolve_config_path(json)
  }

  # YAML registry path — defaults to the in-package extdata file.
  json_path <- json %||% system.file("extdata", "REF.yaml",
                                     package = "AUGUR", mustWork = FALSE)
  if (!nzchar(json_path) || !file.exists(json_path)) {
    stop("No YAML registry found. Pass `json=` or install inst/extdata/REF.yaml.",
         call. = FALSE)
  }

  if (!dir.exists(run_dir)) {
    stop("Run directory not found: ", run_dir, call. = FALSE)
  }

  ref_data  <- read_registry(json_path)
  if (!is.null(cfg_overrides)) {
    ref_data$defaults <- utils::modifyList(ref_data$defaults %||% list(),
                                           cfg_overrides)
  }
  defaults  <- resolve_defaults(ref_data, build_override = build)
  defaults$yaml_path <- json_path
  if (!is.null(genome) && nzchar(genome)) {
    defaults$genome_fasta <- genome
  }
  # results_dir: explicit arg > YAML defaults$results_dir > "results"
  if (is.null(results_dir)) {
    results_dir <- defaults$results_dir %||% "results"
  }
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

  # combine_callers: explicit arg > YAML defaults$combine_callers. Resolved
  # here so the console log shows the active groups; write_report() also
  # falls back to defaults$combine_callers when called directly.
  if (is.null(combine_callers)) {
    combine_callers <- defaults$combine_callers
  }
  if (!is.null(combine_callers)) {
    labels <- combine_group_labels(combine_callers)
    cqi_log(sprintf("Combine callers: %s",
                    paste(labels[nzchar(labels)], collapse = ", ")))
  }

  # Run-level header (printed to console only — per-sample logs go into
  # the sample's results folder).
  cqi_log(sprintf("YAML registry: %s", json_path))
  cqi_log(sprintf("Genome build:  %s", defaults$genome_build))
  cqi_log(sprintf("Genome FASTA:  %s", defaults$genome_fasta))
  cqi_log(sprintf("bcftools:      %s", defaults$bcftools_path))
  cqi_log(sprintf("Run dir:       %s", run_dir))
  cqi_log(sprintf("Results dir:   %s", results_dir))

  samples <- sort(list.dirs(run_dir, full.names = FALSE, recursive = FALSE))
  samples <- samples[!startsWith(samples, ".")]

  # Every sample is validated against ALL references declared in the YAML.
  all_tags <- vapply(ref_data$references %||% list(),
                     function(r) as.character(r$name %||% ""),
                     character(1L))
  all_tags <- all_tags[nzchar(all_tags)]
  if (length(all_tags) == 0L) {
    stop("No references declared in YAML `references:` block.", call. = FALSE)
  }

  results <- list()
  completed <- 0L
  for (sample in samples) {
    # Quick check: does this sample have any caller VCFs at all?
    # If not, skip without creating a log (e.g. data/REF/ folder).
    # Wrapped in suppressMessages to avoid cluttering the console with
    # "Caller VCF not found" warnings for non-sample folders.
    sample_dir <- file.path(run_dir, sample)
    has_callers <- FALSE
    for (tag in all_tags) {
      callers <- suppressMessages(
        discover_callers(sample_dir, sample, ref_data, log_file = NULL)
      )
      if (nrow(callers) > 0L) { has_callers <- TRUE; break }
    }
    if (!has_callers) {
      cqi_log(sprintf("No caller VCFs found for '%s' — skipping.", sample))
      next
    }

    # Per-sample run log inside the sample's results folder.
    sample_log_dir <- file.path(results_dir, sample, "log")
    dir.create(sample_log_dir, recursive = TRUE, showWarnings = FALSE)
    parent_log <- file.path(sample_log_dir,
                            sprintf("AUGUR.%s.log", datefile))
    file.create(parent_log)
    cqi_log(sprintf("YAML registry: %s", json_path), log_file = parent_log)
    cqi_log(sprintf("Genome build:  %s", defaults$genome_build), log_file = parent_log)
    cqi_log(sprintf("Genome FASTA:  %s", defaults$genome_fasta), log_file = parent_log)
    cqi_log(sprintf("bcftools:      %s", defaults$bcftools_path), log_file = parent_log)
    cqi_log(sprintf("Run dir:       %s", run_dir), log_file = parent_log)
    cqi_log(sprintf("Results dir:   %s", results_dir), log_file = parent_log)

    for (tag in all_tags) {
      per_caller <- process_tag(run_dir, sample, tag, ref_data, defaults,
                                genes, datefile, parent_log,
                                results_dir = results_dir)
      if (length(per_caller) == 0L) next
      results[[length(results) + 1L]] <- list(
        sample = sample, tag = tag, callers = per_caller
      )
      completed <- completed + length(per_caller)
    }
  }

  if (completed == 0L) {
    stop("No samples were processed. Check that ", run_dir,
         " contains sample sub-folders with caller VCFs.",
         call. = FALSE)
  }

  # Build the ECHO-style HTML + PDF reports for each (sample, tag) pair.
  for (res in results) {
    write_report(res$sample, res$tag, res$callers, run_dir, datefile,
                 defaults, parent_log, results_dir = results_dir,
                 combine_callers = combine_callers)
  }

  invisible(list(n_completed = completed, results = results))
}

#' Command-line entry point (for `Rscript -e 'AUGUR::cqi_cli()'`)
#' @param args Character vector of arguments.
#' @export
cqi_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- list(run = NULL, genes = NULL, json = NULL, genome = NULL,
               build = NULL, combine = NULL, release = FALSE, help = FALSE,
               vcf = NULL, ref = NULL, out = NULL, sample = NULL,
               no_vaf = FALSE)

  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help"))      { opts$help <- TRUE;    i <- i + 1L; next }
    if (a %in% c("-n", "--release"))   { opts$release <- TRUE; i <- i + 1L; next }
    if (a %in% c("-r", "--run"))       { opts$run <- args[i + 1L];    i <- i + 2L; next }
    if (a %in% c("-g", "--genes", "--bed")) { opts$genes <- args[i + 1L];  i <- i + 2L; next }
    if (a %in% c("-j", "--json", "--config")) { opts$json <- args[i + 1L]; i <- i + 2L; next }
    if (a %in% c("-v", "--vcf"))       { opts$vcf <- c(opts$vcf, strsplit(args[i + 1L], ",", fixed = TRUE)[[1L]]); i <- i + 2L; next }
    if (a %in% c("-R", "--ref", "--reference")) { opts$ref <- args[i + 1L]; i <- i + 2L; next }
    if (a %in% c("-O", "--out"))       { opts$out <- args[i + 1L];    i <- i + 2L; next }
    if (a == "--sample")                 { opts$sample <- args[i + 1L]; i <- i + 2L; next }
    if (a == "--no-vaf")                 { opts$no_vaf <- TRUE;         i <- i + 1L; next }
    if (a %in% c("-o", "--genome"))    { opts$genome <- args[i + 1L]; i <- i + 2L; next }
    if (a %in% c("-b", "--build"))     { opts$build <- args[i + 1L];  i <- i + 2L; next }
    if (a %in% c("-c", "--combine"))   {
      # comma-separated caller names -> ONE combined-caller group
      opts$combine <- strsplit(args[i + 1L], ",", fixed = TRUE)[[1L]]
      opts$combine <- trimws(opts$combine[nzchar(opts$combine)])
      i <- i + 2L; next
    }
    if (a %in% c("-a", "--archives"))  { i <- i + 2L; next }  # accepted, unused
    i <- i + 1L
  }

  if (opts$help) {
    cat("AUGUR 1.7.0 — Assessment of Unmatched Genomic Units vs Reference\n",
        "Usage: Rscript -e 'AUGUR::cqi_cli()' -- [options]\n",
        "Direct mode (no YAML needed): a list of VCFs vs ONE comparator\n",
        "  -v, --vcf     Sample VCF(s), comma-separated; `name=path` names a caller;\n",
        "                the option can be repeated\n",
        "  -R, --ref     Comparator (truth / reference) VCF\n",
        "  -O, --out     Output folder (default: results)\n",
        "      --sample  Run label (default: comparison)\n",
        "      --no-vaf  Disable the optional VAF comparison\n",
        "Directory mode (YAML describes references and callers)\n",
        "  -r, --run     Run directory\n",
        "  -j, --json    YAML registry / defaults (.yaml/.yml; alias --config)\n",
        "Both modes\n",
        "  -g, --genes   BED/genes file (OPTIONAL; several files: comma-separated)\n",
        "  -o, --genome  Reference genome FASTA (with .fai) — overrides defaults$genome_fasta\n",
        "  -b, --build   Genome build override (GRC37=hg19, GRC38=hg38)\n",
        "  -c, --combine Combine callers into ONE view (comma-separated names;\n",
        "                several groups: use defaults:combine_callers: in the YAML)\n",
        "  -n, --release Release notes\n",
        "  -h, --help    This help\n",
        sep = "")
    return(invisible(0L))
  }

  if (opts$release) {
    cat("# AUGUR 1.7.0: Assessment of Unmatched Genomic Units vs Reference\n",
        "# YAML-driven config (ECHO-style) · GRC37/GRC38 build-aware · multi-caller\n",
        "# Native R graphics and concordance statistics - no external tools required\n")
    return(invisible(0L))
  }

  if (!is.null(opts$vcf) || !is.null(opts$ref)) {
    # direct mode: list of VCFs vs one comparator, YAML optional
    vcfs <- opts$vcf
    named <- grepl("^[^=/\\\\]+=.+$", vcfs)
    nm <- ifelse(named, sub("=.*$", "", vcfs), "")
    vcfs <- ifelse(named, sub("^[^=]*=", "", vcfs), vcfs)
    names(vcfs) <- nm
    res <- augur(vcfs = vcfs, reference = opts$ref, config_path = opts$json,
                 genes = opts$genes, sample = opts$sample, build = opts$build,
                 fasta = opts$genome, results_dir = opts$out,
                 compare_vaf = if (opts$no_vaf) FALSE else NULL,
                 combine_callers = opts$combine)
    return(invisible(res))
  }

  if (is.null(opts$run)) {
    stop("No run directory (--run) and no VCFs (--vcf / --ref) specified",
         call. = FALSE)
  }

  res <- run_cqi(opts$run, genes = opts$genes, json = opts$json,
                 genome = opts$genome, build = opts$build,
                 results_dir = opts$out, combine_callers = opts$combine)
  invisible(res)
}
