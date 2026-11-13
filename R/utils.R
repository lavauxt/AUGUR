# ---------------------------------------------------------------------------
# Small helpers shared by every module
# ---------------------------------------------------------------------------

# Silence R CMD check NOTEs about data.table column references that appear
# only as data.table column names inside foverlaps() calls (never as R
# variables in this package).
utils::globalVariables(c("chr", "start", "end"))

`%||%` <- function(a, b) {
  # Be S4-safe: is.na() warns on S4 objects (e.g. vcfR::vcfR), so we skip
  # the NA check for S4 inputs and just rely on is.null / length.
  if (is.null(a) || length(a) == 0L) return(b)
  if (!isS4(a) && !is.list(a) && all(is.na(a))) return(b)
  a
}

#' Percentage with two decimals, using the legacy CQI truncation rule
#'
#' The Python script truncated the ratio to 4 decimals before formatting it
#' to 2 decimals. This reproduces that behaviour exactly.
#' @noRd
pct <- function(num, den) {
  if (is.na(den) || den == 0) return("0.00")
  ratio <- trunc((num / den) * 10000) / 10000
  if (ratio == 0) return("0.00")
  sprintf("%.2f", ratio * 100)
}

#' Total length of a BED file (sum of end - start)
#' @noRd
bed_length <- function(bed) {
  if (is.null(bed) || nrow(bed) == 0L) return(0)
  sum(as.numeric(bed$end) - as.numeric(bed$start), na.rm = TRUE)
}

#' Normalise chromosome names to a reference style
#' @noRd
normalize_chr <- function(x, reference = NULL) {
  x <- as.character(x)
  x <- sub("^chr", "", x, ignore.case = TRUE)
  if (!is.null(reference) && any(grepl("^chr", reference, ignore.case = TRUE))) {
    x <- paste0("chr", x)
  }
  x
}

#' Structured logging (console + report log)
#' @noRd
cqi_log <- function(..., level = "INFO", log_file = NULL) {
  msg <- paste0("[", level, "] ", paste0(..., collapse = ""))
  message(msg)
  if (!is.null(log_file) && nzchar(log_file)) {
    cat(msg, "\n", file = log_file, append = TRUE, sep = "")
  }
  invisible(msg)
}

# ---------------------------------------------------------------------------
# Tag parsing and reference lookup
# ---------------------------------------------------------------------------

#' Parse CQI tags from a `.tag` file
#'
#' Mirrors the Python parser: on each line containing `CQI`, take what follows
#' the last `CQI#`, cut at the first `!`, split on `#`, drop empty elements.
#' @noRd
parse_tags <- function(tag_file_text) {
  tags <- character()
  for (line in strsplit(tag_file_text, "\n", fixed = TRUE)[[1]]) {
    if (!grepl("CQI", line, fixed = TRUE)) next
    positions <- gregexpr("CQI#", line, fixed = TRUE)[[1]]
    if (positions[1] == -1L) next
    pos  <- max(positions)
    rest <- substring(line, pos + 4L)
    rest <- strsplit(rest, "!", fixed = TRUE)[[1]][1]
    parts <- strsplit(rest, "#", fixed = TRUE)[[1]]
    tags <- c(tags, parts[nzchar(parts)])
  }
  unique(tags)
}

# ---------------------------------------------------------------------------
# YAML registry — single config holding defaults, references and callers
# ---------------------------------------------------------------------------

#' Read the AUGUR YAML registry
#'
#' Single YAML file holding every default the CQI pipeline used to hard-code:
#'
#' \preformatted{
#' defaults:
#'   genome_build: GRC37            # GRC37 = hg19, GRC38 = hg38
#'   genome_fasta: /data/REF/hg19.fa
#'   bcftools_path: bcftools
#'   release: AUGUR 1.4.1
#'
#' genomes:
#'   GRC37: { label: "GRCh37 / hg19", fasta: /data/REF/hg19.fa }
#'   GRC38: { label: "GRCh38 / hg38", fasta: /data/REF/hg38.fa }
#'
#' references:
#'   - name: SNV_high_stringency
#'     VCF:  /data/REF/SNV_high_stringency.vcf.gz
#'     build: GRC37
#'
#' callers:
#'   - name: default
#'     pattern: "{sample}.final.vcf"
#'   - name: gatk
#'     pattern: "{sample}.gatk.vcf"
#' }
#'
#' JSON is no longer accepted — mirroring the ECHO R package which is also
#' driven by a single YAML config. The previous JSON branch was dropped to
#' keep the schema strict and self-documenting.
#'
#' @param path Path to a `.yaml` / `.yml` file.
#' @return A list with elements `defaults`, `genomes`, `references`,
#'   `callers` (all possibly empty lists). Each reference keeps its
#'   `description`, `build`, etc. fields if present.
#' @noRd
read_registry <- function(path) {
  if (!file.exists(path)) {
    stop("YAML registry not found: ", path, call. = FALSE)
  }
  ext <- tolower(tools::file_ext(path))
  if (!ext %in% c("yaml", "yml")) {
    stop("Registry must be a YAML file (.yaml/.yml); JSON is no longer supported: ",
         path, call. = FALSE)
  }
  cfg <- yaml::read_yaml(path)

  cfg$defaults  <- cfg$defaults  %||% list()
  cfg$genomes   <- cfg$genomes   %||% list()
  cfg$references <- cfg$references %||% list()
  cfg$callers   <- cfg$callers   %||% list()

  # Backward-compat: if a legacy `CQI:` block is present (old JSON shape),
  # treat it as the references list with a warning so existing sites keep
  # working until they migrate.
  if (!is.null(cfg$CQI) && length(cfg$CQI) > 0L && length(cfg$references) == 0L) {
    warning("Legacy `CQI:` block found in YAML. Please migrate to the new ",
            "`references:` schema (see inst/extdata/REF.yaml).",
            call. = FALSE)
    cfg$references <- cfg$CQI
  }

  cfg
}

#' Resolve run defaults from the YAML config
#'
#' Returns a list with `genome_build`, `genome_fasta`, `bcftools_path`,
#' `release`, `results_dir` and `combine_callers`. The `genome_fasta` is
#' resolved from `genomes[[build]]$fasta` when the per-build map is
#' populated, otherwise from `defaults$genome_fasta`.
#' GRC37 == hg19, GRC38 == hg38 — the tool is build-aware so a single install
#' can validate against either reference.
#'
#' `combine_callers` is passed through unchanged (NULL, a bare character
#' vector = one group, or a list of groups) so the YAML
#' `defaults: combine_callers:` entry reaches `write_report()`; it is
#' validated against the discovered callers by `normalise_combine_groups()`.
#'
#' @param cfg Parsed YAML config (from [read_registry]).
#' @param build_override Optional build override from the CLI (`--build`).
#' @noRd
resolve_defaults <- function(cfg, build_override = NULL) {
  build <- build_override %||% cfg$defaults$genome_build %||% "GRC37"

  genome_map <- cfg$genomes[[build]]
  fasta <- NULL
  if (!is.null(genome_map) && !is.null(genome_map$fasta)) {
    fasta <- as.character(genome_map$fasta)
  }
  fasta <- fasta %||% cfg$defaults$genome_fasta

  list(
    genome_build  = as.character(build),
    genome_fasta  = as.character(fasta %||% ""),
    bcftools_path = as.character(cfg$defaults$bcftools_path %||% "bcftools"),
    release       = as.character(cfg$defaults$release %||% "AUGUR 1.4.1"),
    results_dir   = as.character(cfg$defaults$results_dir %||% "results"),
    yaml_path     = attr(cfg, "yaml_path") %||% "",
    combine_callers = cfg$defaults$combine_callers
  )
}

#' Human-readable labels of the `combine_callers` groups (for logging)
#' @noRd
combine_group_labels <- function(spec) {
  if (is.null(spec)) return(character())
  if (is.character(spec)) return(paste(spec, collapse = " + "))
  vapply(spec, function(g) {
    if (is.character(g)) paste(g, collapse = " + ")
    else if (is.list(g) && !is.null(g$callers))
      paste(as.character(g$callers), collapse = " + ")
    else ""
  }, character(1L))
}

#' Look up the reference VCF path of a tag
#'
#' Reads the new `references:` list (or a legacy `CQI:` list). Each entry must
#' have a `name` and a `VCF`. Optionally a `build` overrides the run default.
#' Leading `/STARK` prefixes are stripped to support legacy absolute paths.
#' @noRd
reference_vcf <- function(ref_data, tag, defaults = NULL) {
  items <- ref_data$references %||% ref_data$CQI %||% list()
  for (item in items) {
    if (identical(item$name, tag) && !is.null(item$VCF)) {
      vcf <- as.character(item$VCF)
      if (startsWith(vcf, "/STARK")) vcf <- substring(vcf, 7L)
      attr(vcf, "build") <- item$build %||% defaults$genome_build
      attr(vcf, "description") <- item$description %||% ""
      return(vcf)
    }
  }
  stop(sprintf("%s not in list EXIT", tag), call. = FALSE)
}

#' Discover the caller VCFs for a sample
#'
#' Walks the YAML `callers:` list, expands `{sample}` in each `pattern`, and
#' returns the callers whose VCF actually exists on disk. If a caller's VCF is
#' missing it is silently skipped (with a log line). When the YAML has no
#' `callers:` block at all, fall back to the legacy `<sample>.final.vcf(.gz)`
#' lookup.
#'
#' Returns a data.frame with columns `caller`, `path`.
#' @noRd
discover_callers <- function(sample_dir, sample, ref_data, log_file = NULL) {
  callers <- ref_data$callers
  out <- character()
  paths <- character()

  if (length(callers) == 0L) {
    # Legacy fallback: only `<sample>.final.vcf.gz`.
    p <- find_sample_vcf(sample_dir, sample)
    if (!is.null(p)) {
      out   <- "default"
      paths <- p
    }
  } else {
    for (cl in callers) {
      nm <- as.character(cl$name %||% "caller")
      pat <- as.character(cl$pattern %||% "{sample}.final.vcf.gz")
      fname <- gsub("{sample}", sample, pat, fixed = TRUE)
      # Try plain and .gz / .vcf.gz variants so users can mix compressed
      # and uncompressed VCFs without declaring both in YAML.
      candidates <- unique(c(
        fname,
        if (!endsWith(fname, ".gz")) paste0(fname, ".gz") else sub("\\.gz$", "", fname),
        if (!endsWith(fname, ".vcf.gz")) sub("\\.(vcf|vcf\\.gz)$", ".vcf.gz", fname) else NA_character_
      ))
      candidates <- candidates[!is.na(candidates)]
      hit <- NULL
      for (cand in candidates) {
        full <- file.path(sample_dir, cand)
        if (file.exists(full)) { hit <- full; break }
      }
      if (!is.null(hit)) {
        out   <- c(out, nm)
        paths <- c(paths, hit)
      } else {
        cqi_log(sprintf("Caller VCF not found, skipping: %s / %s", nm, fname),
                level = "WARN", log_file = log_file)
      }
    }
  }

  if (length(out) == 0L) {
    # Return empty data frame so the caller (process_tag) can skip
    # gracefully — e.g. when the folder is not a sample (data/REF/ etc.)
    return(data.frame(caller = character(), path = character(),
                      stringsAsFactors = FALSE))
  }
  data.frame(caller = out, path = paths, stringsAsFactors = FALSE)
}

#' Find `<sample>.final.vcf.gz` anywhere under the sample folder (legacy)
#' @noRd
find_sample_vcf <- function(sample_dir, sample) {
  patterns <- c(
    paste0("^", sample, "\\.final\\.vcf\\.gz$"),
    paste0("^", sample, "\\.final\\.vcf$")
  )
  for (pat in patterns) {
    hits <- list.files(sample_dir, pattern = pat,
                       recursive = TRUE, full.names = TRUE)
    if (length(hits)) return(hits[1])
  }
  NULL
}

# ---------------------------------------------------------------------------
# Interval preparation
# ---------------------------------------------------------------------------

#' Read a BED file (first three columns)
#' @noRd
read_bed <- function(path) {
  bed <- data.table::fread(path, header = FALSE, sep = "\t",
                           select = 1:3,
                           col.names = c("chr", "start", "end"),
                           data.table = FALSE)
  bed$chr   <- as.character(bed$chr)
  bed$start <- as.integer(bed$start)
  bed$end   <- as.integer(bed$end)
  bed
}

#' Merge several BED files and merge overlapping intervals
#' @noRd
merge_bed_files <- function(paths) {
  beds <- lapply(paths, read_bed)
  bed  <- do.call(rbind, beds)
  bed  <- bed[order(bed$chr, bed$start, bed$end), , drop = FALSE]

  merged <- do.call(rbind, lapply(split(bed, bed$chr), function(d) {
    d <- d[order(d$start, d$end), , drop = FALSE]
    if (nrow(d) == 0L) return(d)
    out <- d[1L, , drop = FALSE]
    for (i in seq_len(nrow(d))[-1L]) {
      if (d$start[i] <= out$end[nrow(out)]) {
        out$end[nrow(out)] <- max(out$end[nrow(out)], d$end[i])
      } else {
        out <- rbind(out, d[i, , drop = FALSE])
      }
    }
    out
  }))
  rownames(merged) <- NULL
  merged
}

#' Resolve the intervals used for a sample/tag
#'
#' Three cases, in order:
#'  * `--genes a.bed,b.bed` : merge and sort several BED files;
#'  * `--genes a.bed`       : use that single BED file;
#'  * no `--genes`           : look for `<sample>.*.genes` or `<sample>.bed`
#'                             anywhere under the sample folder.
#' @noRd
prepare_intervals <- function(sample, bed_arg, run_dir, out_dir, datefile) {
  if (!is.null(bed_arg) && nzchar(bed_arg)) {
    if (grepl(",", bed_arg, fixed = TRUE)) {
      files <- strsplit(bed_arg, ",", fixed = TRUE)[[1]]
      files <- files[nzchar(files)]
      out   <- file.path(out_dir, sprintf("AUGUR.%s.intervals.genes.bed", datefile))
      merged <- merge_bed_files(files)
      if (nrow(merged) == 0L) stop("Gene file empty: ", out, call. = FALSE)
      data.table::fwrite(merged, out, sep = "\t", col.names = FALSE)
      return(out)
    }
    if (!file.exists(bed_arg)) stop("BED file not found: ", bed_arg, call. = FALSE)
    return(bed_arg)
  }

  sample_dir <- file.path(run_dir, sample)
  patterns <- c(paste0("^", sample, "\\..*\\.genes$"), paste0("^", sample, "\\.bed$"))
  for (pat in patterns) {
    hits <- list.files(sample_dir, pattern = pat, recursive = TRUE, full.names = TRUE)
    hits <- hits[!grepl("list", basename(hits), ignore.case = TRUE)]
    if (length(hits)) return(hits[1])
  }
  stop("No BED or GENES file found", call. = FALSE)
}
