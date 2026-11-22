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
  chr <- as.character(bed$chr)
  s <- as.numeric(bed$start); e <- as.numeric(bed$end)
  if (is.null(bed$chr)) return(sum(e - s, na.rm = TRUE))
  ok <- !is.na(s) & !is.na(e) & e > s
  chr <- chr[ok]; s <- s[ok]; e <- e[ok]
  if (length(s) == 0L) return(0)
  # Union length: overlapping intervals are counted once. After sorting, an
  # interval only adds the part lying beyond the furthest end seen so far
  # on the same chromosome.
  o <- order(chr, s, e)
  chr <- chr[o]; s <- s[o]; e <- e[o]
  prev_end <- stats::ave(e, chr, FUN = function(v) c(-Inf, utils::head(cummax(v), -1L)))
  sum(pmax(0, e - pmax(s, prev_end)))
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
#'   release: AUGUR 1.8.0
#'   compare_vaf: true              # optional VAF comparison (needs a VAF in both VCFs)
#'   vaf_field: auto                # or AF / FORMAT:VAF / {sample: AF, reference: VAF}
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
#' `pr_curve` (default FALSE) adds the precision-recall chart to the graphs;
#' `max_variant_rows` (default 5000) caps the rows of the missing / found
#' variant tables of the HTML report (full lists always go to TSV).
#' `compare_vaf` (default TRUE) and `vaf_field` (default "auto") control the
#' OPTIONAL VAF comparison (see metrics.R): it only runs when a
#' VAF-like field exists in both the sample and the reference VCF, and
#' `compare_vaf: false` switches it off entirely. `vaf_field` may be a
#' field name (`AF`, `FORMAT:VAF`, `INFO:AF`, ...), a list of candidates, or
#' a map `{sample: AF, reference: VAF}` when the two VCFs name it differently.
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
  # An explicit `fasta` argument (see apply_overrides()) beats the YAML map.
  fasta <- cfg$defaults$genome_fasta_override %||% fasta

  list(
    genome_build  = as.character(build),
    genome_fasta  = as.character(fasta %||% ""),
    bcftools_path = as.character(cfg$defaults$bcftools_path %||% "bcftools"),
    release       = as.character(cfg$defaults$release %||% "AUGUR 1.8.0"),
    results_dir   = as.character(cfg$defaults$results_dir %||% "results"),
    yaml_path     = attr(cfg, "yaml_path") %||% "",
    combine_callers = cfg$defaults$combine_callers,
    compare_vaf   = !isFALSE(cfg$defaults$compare_vaf),
    vaf_field     = cfg$defaults$vaf_field %||% "auto",
    # Precision-recall chart: off by default (the AUPRC metric is always
    # computed; only the curve itself is optional).
    pr_curve      = isTRUE(cfg$defaults$pr_curve),
    # Cap of rows per missing / found variant table in the HTML report
    # (the full lists are always written to TSV); <= 0 means no cap.
    max_variant_rows = suppressWarnings(
      as.numeric(cfg$defaults$max_variant_rows %||% 5000))
  )
}

#' Locate the YAML config
#'
#' An existing path is used as is. A bare `"config.yaml"` that does not exist
#' in the working directory falls back to the default config shipped with
#' the package (`inst/config.yaml`), so `augur(config_path = "config.yaml")`
#' works from anywhere. Any other missing path is an error.
#' @noRd
resolve_config_path <- function(path = NULL) {
  if (is.null(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    path <- "config.yaml"
  }
  if (file.exists(path)) return(path)
  if (identical(path, "config.yaml")) {
    cand <- c(system.file("config.yaml", package = "AUGUR"),
              file.path("inst", "config.yaml"))
    cand <- cand[nzchar(cand) & file.exists(cand)]
    if (length(cand) > 0L) {
      cqi_log("No ./config.yaml here: using the packaged default config ",
              cand[1L])
      return(cand[1L])
    }
  }
  stop("Config file not found: ", path, call. = FALSE)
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
  # Exact file names (sample names may contain regex metacharacters such as
  # "." or "+", so no pattern is built from them).
  wanted <- paste0(sample, c(".final.vcf.gz", ".final.vcf"))
  all_files <- list.files(sample_dir, recursive = TRUE, full.names = TRUE)
  for (w in wanted) {
    hits <- all_files[basename(all_files) == w]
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
#' Four cases, in order:
#'  * several BED files (a vector, or `a.bed,b.bed`): merged and sorted;
#'  * one BED file: used as is;
#'  * no BED given: look for `<sample>.*.genes` or `<sample>.bed` under the
#'    sample folder (directory mode only);
#'  * nothing found: returns `NULL` -- the BED is OPTIONAL. All variants are
#'    then compared, and the TN-based metrics (specificity, NPV, MCC, ...)
#'    are reported as NA since no negative class can be defined.
#' @noRd
prepare_intervals <- function(sample, bed_arg, run_dir, out_dir, datefile) {
  bed_arg <- bed_arg[!is.na(bed_arg) & nzchar(bed_arg)]
  if (length(bed_arg) > 1L) bed_arg <- paste(bed_arg, collapse = ",")
  if (length(bed_arg) == 1L) {
    if (grepl(",", bed_arg, fixed = TRUE)) {
      files <- strsplit(bed_arg, ",", fixed = TRUE)[[1]]
      files <- trimws(files[nzchar(files)])
      missing <- files[!file.exists(files)]
      if (length(missing)) stop("BED file not found: ", missing[1L], call. = FALSE)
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
  if (dir.exists(sample_dir)) {
    all_files <- list.files(sample_dir, recursive = TRUE, full.names = TRUE)
    b <- basename(all_files)
    is_genes <- startsWith(b, paste0(sample, ".")) & endsWith(b, ".genes")
    is_bed   <- b == paste0(sample, ".bed")
    for (hits in list(all_files[is_genes], all_files[is_bed])) {
      hits <- hits[!grepl("list", basename(hits), ignore.case = TRUE)]
      if (length(hits)) return(hits[1])
    }
  }
  NULL
}

# ===========================================================================
# VCF reading, filtering and writing (was utils.R)
# ===========================================================================

# ---------------------------------------------------------------------------
# VCF reading, filtering and writing with vcfR
# ---------------------------------------------------------------------------

#' Read a VCF / VCF.gz with vcfR
#' @noRd
read_vcf <- function(path) {
  vcfR::read.vcfR(path, verbose = FALSE)
}

#' Number of variant records
#' @noRd
vcf_count <- function(vcf) {
  if (is.null(vcf)) 0L else nrow(vcf@fix)
}

#' Variant identity keys (CHROM:POS:REF:ALT)
#' @noRd
variant_keys <- function(vcf) {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) return(character())
  fix <- vcf@fix
  paste(fix[, "CHROM"], fix[, "POS"], fix[, "REF"], fix[, "ALT"], sep = ":")
}

#' Variant positions as a data.frame (for cross-caller overlap plots)
#' @noRd
variant_df <- function(vcf, origin = "sample") {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) {
    return(data.frame(chr = character(), pos = integer(),
                      ref = character(), alt = character(),
                      key = character(), origin = character(),
                      stringsAsFactors = FALSE))
  }
  fix <- vcf@fix
  data.frame(
    chr    = as.character(fix[, "CHROM"]),
    pos    = as.integer(fix[, "POS"]),
    ref    = as.character(fix[, "REF"]),
    alt    = as.character(fix[, "ALT"]),
    key    = paste(fix[, "CHROM"], fix[, "POS"], fix[, "REF"], fix[, "ALT"], sep = ":"),
    origin = origin,
    stringsAsFactors = FALSE
  )
}

#' Keep the rows of a vcfR object whose indices are given
#' @noRd
subset_vcf_rows <- function(vcf, idx) {
  if (length(idx) == 0L) return(empty_vcf(vcf))
  out <- vcf
  out@fix <- vcf@fix[idx, , drop = FALSE]
  if (nrow(vcf@gt) > 0L) out@gt <- vcf@gt[idx, , drop = FALSE]
  out
}

#' Empty a vcfR object while keeping its header
#' @noRd
empty_vcf <- function(vcf) {
  out <- vcf
  out@fix <- vcf@fix[0L, , drop = FALSE]
  if (nrow(vcf@gt) > 0L) out@gt <- vcf@gt[0L, , drop = FALSE]
  out
}

#' Restrict a VCF to BED intervals
#'
#' BED is 0-based half-open; VCF POS is 1-based, so the 1-based interval is
#' `start + 1` to `end`. `data.table::foverlaps` handles this efficiently.
#' @noRd
filter_vcf_to_intervals <- function(vcf, bed) {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) return(vcf)

  fix_df <- as.data.frame(vcf@fix, stringsAsFactors = FALSE)
  fix_df$idx     <- seq_len(nrow(fix_df))
  fix_df$CHROM   <- normalize_chr(fix_df$CHROM, bed$chr)
  fix_df$POS     <- as.integer(fix_df$POS)
  fix_df$pos_end <- fix_df$POS   # point match: a variant at POS overlaps a
                                 # BED interval if [POS, POS] lies inside it
  fix_dt <- data.table::as.data.table(fix_df)

  bed_dt <- data.table::as.data.table(bed)
  bed_dt$chr   <- normalize_chr(bed_dt$chr, fix_df$CHROM)
  bed_dt$start <- bed_dt$start + 1L          # 1-based inclusive
  data.table::setkey(bed_dt, chr, start, end)

  res <- data.table::foverlaps(
    fix_dt, bed_dt,
    by.x = c("CHROM", "POS", "pos_end"),
    by.y = c("chr", "start", "end"),
    nomatch = 0L
  )
  keep <- sort(unique(res$idx))
  subset_vcf_rows(vcf, keep)
}

#' Test whether each variant in a vcfR object is a pure SNP
#'
#' A variant is a pure SNP when REF is a single base AND every ALT allele is
#' also a single base. This correctly classifies MNPs (e.g. `AT>GC`) as
#' non-SNPs, unlike `vcfR::is.indel` which would call them SNVs.
#' @noRd
is_pure_snp <- function(vcf) {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) return(logical(0L))
  ref <- vcf@fix[, "REF"]
  alt <- vcf@fix[, "ALT"]
  ref_len <- nchar(ref)
  # ALT may be multi-allelic ("A,G,T"); every allele must be length 1.
  alt_ok <- vapply(alt, function(a) {
    if (is.na(a) || !nzchar(a)) return(FALSE)
    alleles <- strsplit(a, ",", fixed = TRUE)[[1L]]
    all(nchar(alleles) == 1L)
  }, logical(1L), USE.NAMES = FALSE)
  ref_len == 1L & alt_ok
}

#' Split a vcfR object into pure SNPs and everything else (indels, MNPs, ...)
#' @noRd
split_by_type <- function(vcf) {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) {
    return(list(SNV = vcf, INDEL = vcf))
  }
  snp <- is_pure_snp(vcf)
  list(
    SNV   = subset_vcf_rows(vcf, which(snp)),
    INDEL = subset_vcf_rows(vcf, which(!snp))
  )
}

#' Keep only the variants whose key is in `keys`
#' @noRd
subset_vcf_by_keys <- function(vcf, keys) {
  if (length(keys) == 0L) return(empty_vcf(vcf))
  subset_vcf_rows(vcf, which(variant_keys(vcf) %in% keys))
}

#' Drop duplicated variants (same CHROM:POS:REF:ALT key keeps the first row)
#'
#' Used when pooling the variant sets of several callers into one combined
#' caller view (the `combine_callers` report option): variants shared by
#' multiple callers count once (union semantics), so every pooled chart --
#' PR sweep, histograms, Venn counts -- is computed over the union.
#' @noRd
dedup_vcf_by_keys <- function(vcf) {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) return(vcf)
  subset_vcf_rows(vcf, !duplicated(variant_keys(vcf)))
}

#' Write a VCF, including a valid header-only file for zero variants
#' @noRd
write_vcf_safe <- function(vcf, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  vcfR::write.vcf(vcf, path)
  invisible(path)
}

#' Index a VCF with bcftools index (was: Rsamtools::indexTabix)
#'
#' Rsamtools was an optional dependency that proved flaky to install on
#' minimal conda envs; `bcftools index --tbi` is universally available
#' alongside `bcftools norm`. Both produce the standard `.tbi` index.
#' @noRd
index_vcf <- function(path, bcftools_path = "bcftools") {
  if (file.exists(paste0(path, ".tbi"))) return(invisible(path))
  bcftools <- Sys.which(bcftools_path)
  if (!nzchar(bcftools)) bcftools <- Sys.which("bcftools")
  if (!nzchar(bcftools)) return(invisible(path))
  tryCatch(
    suppressWarnings(system2(bcftools, c("index", "--tbi", path),
                             stdout = TRUE, stderr = TRUE)),
    error = function(e) invisible(NULL)
  )
  invisible(path)
}

#' Normalise a VCF with bcftools norm, if available
#'
#' Returns the normalised path on success, otherwise the original path.
#' If the genome FASTA is missing or unreadable, bcftools fails fast and we
#' fall back to the un-normalised input — the rest of the pipeline still
#' runs, normalisation is purely cosmetic for already-minimal indels.
#' @noRd
try_norm <- function(in_path, out_path, genome, bcftools_path = "bcftools") {
  bcftools <- Sys.which(bcftools_path)
  if (!nzchar(bcftools)) bcftools <- Sys.which("bcftools")
  if (!nzchar(bcftools)) return(in_path)
  if (!nzchar(genome) || !file.exists(genome)) {
    cqi_log("Skipping bcftools norm — FASTA not found: ", genome,
            level = "WARN")
    return(in_path)
  }

  suppressWarnings(system2(
    bcftools,
    c("norm", "-f", genome, in_path, "-O", "z", "-o", out_path),
    stdout = TRUE, stderr = TRUE
  ))
  if (file.exists(out_path) && file.size(out_path) > 0L) {
    index_vcf(out_path, bcftools_path = bcftools_path)
    return(out_path)
  }
  in_path
}

#' Detect the variant caller name from a VCF header
#'
#' Reads the `##source=`, `##programmix=` or `##caller=` header lines from
#' the `@meta` slot and returns the first match (lower-cased). Falls back to
#' `NA` when no caller information is present, so the YAML-declared caller
#' name is used.
#'
#' @noRd
detect_caller_from_header <- function(vcf) {
  if (is.null(vcf)) return(NA_character_)
  meta <- vcf@meta
  for (key in c("source", "programmix", "caller")) {
    pat <- sprintf("##%s=", key)
    hits <- meta[startsWith(meta, pat)]
    if (length(hits) == 0L) next
    s <- hits[1L]
    m <- regmatches(s, regexec("ID=([^,>]+)", s))[[1L]]
    if (length(m) >= 2L && nzchar(m[2L])) return(tolower(m[2L]))
    # Fall back to a sanitised version of the whole string.
    s <- sub("^<", "", sub(">$", "", s))
    s <- sub(pat, "", s)
    return(tolower(strsplit(s, ",", fixed = TRUE)[[1L]][1L]))
  }
  NA_character_
}
