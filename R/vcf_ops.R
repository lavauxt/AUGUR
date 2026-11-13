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
#' ROC / PR sweep, histograms, Venn counts -- is computed over the union.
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
