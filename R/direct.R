# ---------------------------------------------------------------------------
# Direct mode: a list of VCFs compared to ONE comparator, no YAML needed
# ---------------------------------------------------------------------------
#
#   augur(vcfs = c(deepvariant = "dv.vcf.gz", gatk = "gatk.vcf.gz"),
#         reference = "truth.vcf.gz")
#
# Every VCF in `vcfs` is a "caller" compared to the same comparator
# (`reference`). Everything else (BED, genome build, FASTA, bcftools, VAF
# options, output folder) is optional and falls back to sensible defaults;
# a YAML file, when given, only supplies defaults.

#' Minimal registry used when no YAML is given
#' @noRd
default_registry <- function() {
  list(
    defaults = list(
      genome_build  = "GRC37",
      bcftools_path = "bcftools",
      release       = "AUGUR 1.7.0",
      results_dir   = "results"
    ),
    genomes = list(), references = list(), callers = list()
  )
}

#' Strip directory and VCF extensions: "dir/a.b.vcf.gz" -> "a.b"
#' @noRd
vcf_stem <- function(path) {
  sub("\\.(vcf|bcf)(\\.gz)?$", "", basename(path), ignore.case = TRUE)
}

#' Expand, name and validate the list of VCFs
#'
#' Each element may be a path, a glob pattern (`calls/*.vcf.gz`) or a
#' `name = path` pair (names of the vector are used as caller names).
#' Unnamed files are named after their file name without extension;
#' duplicate names are made unique.
#'
#' @return Named character vector (names = callers, values = paths).
#' @noRd
resolve_vcf_list <- function(vcfs) {
  if (is.null(vcfs) || length(vcfs) == 0L) {
    stop("`vcfs` is empty: give at least one VCF to compare.", call. = FALSE)
  }
  vcfs <- unlist(vcfs, use.names = TRUE)
  nms  <- names(vcfs) %||% rep("", length(vcfs))
  nms[is.na(nms)] <- ""
  paths <- character(); names_out <- character()
  for (i in seq_along(vcfs)) {
    p <- as.character(vcfs[[i]])
    hits <- if (grepl("[*?\\[]", p)) sort(Sys.glob(p)) else p
    if (length(hits) == 0L) {
      stop("No file matches the VCF pattern: ", p, call. = FALSE)
    }
    nm <- if (nzchar(nms[i]) && length(hits) == 1L) nms[i] else vcf_stem(hits)
    paths <- c(paths, hits); names_out <- c(names_out, nm)
  }
  absent <- paths[!file.exists(paths)]
  if (length(absent) > 0L) {
    stop("VCF not found: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  names(paths) <- make.unique(names_out, sep = "_")
  paths
}

#' Merge explicit arguments over the YAML (or built-in) defaults
#'
#' Only non-NULL arguments override. Returns the registry `cfg` with its
#' `defaults` block updated.
#' @noRd
apply_overrides <- function(cfg, build = NULL, fasta = NULL, bcftools = NULL,
                            results_dir = NULL, compare_vaf = NULL,
                            vaf_field = NULL, combine_callers = NULL,
                            pr_curve = NULL, max_variant_rows = NULL) {
  d <- cfg$defaults %||% list()
  if (!is.null(build))           d$genome_build    <- build
  if (!is.null(fasta))           d$genome_fasta_override <- fasta
  if (!is.null(bcftools))        d$bcftools_path   <- bcftools
  if (!is.null(results_dir))     d$results_dir     <- results_dir
  if (!is.null(compare_vaf))     d$compare_vaf     <- compare_vaf
  if (!is.null(vaf_field))       d$vaf_field       <- vaf_field
  if (!is.null(combine_callers)) d$combine_callers <- combine_callers
  if (!is.null(pr_curve))        d$pr_curve        <- pr_curve
  if (!is.null(max_variant_rows)) d$max_variant_rows <- max_variant_rows
  cfg$defaults <- d
  cfg
}

#' Compare a list of VCFs to one comparator
#'
#' @param vcfs Named character vector / list of sample VCFs (see
#'   [resolve_vcf_list()]).
#' @param reference Path of the comparator (truth / reference) VCF.
#' @param cfg Registry list (from a YAML file or [default_registry()]).
#' @param sample Label of the run (folder and report name).
#' @param tag Label of the comparator (default: its file name).
#' @param genes Optional BED file(s).
#' @noRd
run_vcf_list <- function(vcfs, reference, cfg, sample = NULL, tag = NULL,
                         genes = NULL, combine_callers = NULL,
                         config_path = NULL) {
  datefile <- format(Sys.time(), "%Y%m%d-%H%M%S")
  vcfs <- resolve_vcf_list(vcfs)
  if (length(reference) != 1L || is.na(reference) || !nzchar(reference)) {
    stop("`reference` must be ONE comparator VCF.", call. = FALSE)
  }
  if (!file.exists(reference)) {
    stop("Reference VCF not found: ", reference, call. = FALSE)
  }
  tag    <- tag    %||% vcf_stem(reference)
  sample <- sample %||% "comparison"

  defaults <- resolve_defaults(cfg)
  defaults$yaml_path <- config_path %||% ""
  results_dir <- defaults$results_dir %||% "results"
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

  if (is.null(combine_callers)) combine_callers <- defaults$combine_callers
  if (!is.null(combine_callers)) {
    combine_callers <- normalise_combine_groups(combine_callers, names(vcfs))
    if (length(combine_callers) == 0L) combine_callers <- NULL
  }

  log_dir <- file.path(results_dir, sample, "log")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  parent_log <- file.path(log_dir, sprintf("AUGUR.%s.log", datefile))
  file.create(parent_log)
  for (line in c(
    sprintf("Mode:          list of VCFs vs one comparator (%s)",
            if (is.null(config_path)) "no YAML" else "YAML defaults"),
    sprintf("Comparator:    %s", reference),
    sprintf("VCFs:          %s", paste0(names(vcfs), "=", vcfs, collapse = ", ")),
    sprintf("Genome build:  %s", defaults$genome_build),
    sprintf("Genome FASTA:  %s",
            if (nzchar(defaults$genome_fasta)) defaults$genome_fasta else "(none)"),
    sprintf("BED:           %s", paste(genes %||% "(none)", collapse = ", ")),
    sprintf("Results dir:   %s", results_dir))) {
    cqi_log(line, log_file = parent_log)
  }

  ref_build <- defaults$genome_build
  per_caller <- lapply(seq_along(vcfs), function(i) {
    process_caller(
      run_dir = ".", sample = sample, tag = tag, caller = names(vcfs)[i],
      sam_vcf_path = unname(vcfs[i]), ref_vcf_path = reference,
      ref_build = ref_build, genes_arg = genes, defaults = defaults,
      datefile = datefile, parent_log = parent_log, results_dir = results_dir
    )
  })

  rep_out <- write_report(sample, tag, per_caller, run_dir = ".", datefile,
                          defaults, parent_log, results_dir = results_dir,
                          combine_callers = combine_callers)
  invisible(list(n_completed = length(per_caller),
                 results = list(list(sample = sample, tag = tag,
                                     callers = per_caller)),
                 report = rep_out))
}
