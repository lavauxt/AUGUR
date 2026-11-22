# ---------------------------------------------------------------------------
# Variant lists: missing (FN) and found (TP + FP), in VCF layout
# ---------------------------------------------------------------------------
#
# For one caller (or one combined group of callers):
#   * MISSING = variants of the comparator absent from the sample VCF (FN),
#     read from the comparator VCF;
#   * FOUND   = every variant of the sample VCF, with Status TP (also in the
#     comparator) or FP (not in the comparator), read from the sample VCF.
#
# Columns follow the VCF layout (CHROM POS ID REF ALT QUAL FILTER INFO, plus
# FORMAT and the first sample column when the VCF has genotypes) with a Type
# column (SNV / INDEL). They are the post-BED, post-normalisation records
# AUGUR actually compared. The HTML tables cap the rows and truncate long INFO
# strings; the complete lists are written to TSV by write_variant_tsv().

#' Natural contig order key: 1..22, X, Y, M, then everything else
#' @noRd
chrom_rank <- function(chr) {
  x <- toupper(sub("^chr", "", as.character(chr), ignore.case = TRUE))
  num <- suppressWarnings(as.integer(x))
  rank <- rep(2000L, length(x))
  rank[!is.na(num)] <- num[!is.na(num)]
  rank[x == "X"] <- 1000L
  rank[x == "Y"] <- 1001L
  rank[x %in% c("M", "MT")] <- 1002L
  rank
}

#' VCF-layout data.frame of the selected rows of a vcfR object
#'
#' @param rows Row indices into the VCF.
#' @param status Optional status per selected row (TP / FP).
#' @return data.frame, or NULL when no row is selected.
#' @noRd
vcf_rows_df <- function(vcf, rows, type, status = NULL) {
  if (is.null(vcf) || length(rows) == 0L || nrow(vcf@fix) == 0L) return(NULL)
  fix <- vcf@fix[rows, , drop = FALSE]
  df <- data.frame(
    Type   = type,
    CHROM  = as.character(fix[, "CHROM"]),
    POS    = suppressWarnings(as.integer(fix[, "POS"])),
    ID     = as.character(fix[, "ID"]),
    REF    = as.character(fix[, "REF"]),
    ALT    = as.character(fix[, "ALT"]),
    QUAL   = as.character(fix[, "QUAL"]),
    FILTER = as.character(fix[, "FILTER"]),
    INFO   = as.character(fix[, "INFO"]),
    stringsAsFactors = FALSE
  )
  if (!is.null(status)) df <- cbind(data.frame(Status = status,
                                               stringsAsFactors = FALSE), df)
  if (nrow(vcf@gt) == nrow(vcf@fix) && ncol(vcf@gt) >= 2L) {
    df$FORMAT <- as.character(vcf@gt[rows, 1L])
    df$SAMPLE <- as.character(vcf@gt[rows, 2L])
  }
  df
}

#' Sort variants by contig (natural order) then position
#' @noRd
sort_variants <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  df <- df[order(chrom_rank(df$CHROM), df$CHROM, df$POS), , drop = FALSE]
  rownames(df) <- NULL
  df
}

#' Stack the per-type data.frames (columns can differ only by FORMAT/SAMPLE)
#' @noRd
bind_variant_dfs <- function(parts) {
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0L) return(NULL)
  cols <- unique(unlist(lapply(parts, names)))
  parts <- lapply(parts, function(p) {
    for (cn in setdiff(cols, names(p))) p[[cn]] <- NA_character_
    p[, cols, drop = FALSE]
  })
  sort_variants(do.call(rbind, parts))
}

#' Missing and found variant lists of one caller
#'
#' @param metrics Named list with `SNV` / `INDEL` entries, each holding the
#'   compared `ref_vcf` and `sam_vcf`.
#' @return `list(missing = <data.frame|NULL>, found = <data.frame|NULL>)`.
#' @noRd
variant_lists <- function(metrics) {
  miss <- list(); found <- list()
  for (vt in intersect(c("SNV", "INDEL"), names(metrics))) {
    ref <- metrics[[vt]]$ref_vcf
    sam <- metrics[[vt]]$sam_vcf
    rk <- variant_keys(ref)
    sk <- variant_keys(sam)
    miss_rows  <- which(!(rk %in% sk) & !duplicated(rk))
    found_rows <- which(!duplicated(sk))
    status <- ifelse(sk[found_rows] %in% rk, "TP", "FP")
    miss[[vt]]  <- vcf_rows_df(ref, miss_rows, vt)
    found[[vt]] <- vcf_rows_df(sam, found_rows, vt, status = status)
  }
  list(missing = bind_variant_dfs(miss), found = bind_variant_dfs(found))
}

#' Shorten long strings (INFO / SAMPLE) for display
#' @noRd
trunc_chr <- function(x, n = 200L) {
  x <- as.character(x)
  long <- !is.na(x) & nchar(x) > n
  x[long] <- paste0(substr(x[long], 1L, n - 1L), "\u2026")
  x
}

#' Display version of a variant list: capped rows, truncated INFO
#'
#' @param max_rows Row cap (`<= 0`, NA or Inf = no cap).
#' @return `list(table, total, shown)`; `table` is NULL when `df` is empty.
#' @noRd
variant_display <- function(df, max_rows = 5000, info_max = 200L) {
  if (is.null(df) || nrow(df) == 0L) {
    return(list(table = NULL, total = 0L, shown = 0L))
  }
  total <- nrow(df)
  cap <- if (is.null(max_rows) || is.na(max_rows) || max_rows <= 0) Inf else max_rows
  if (total > cap) df <- df[seq_len(cap), , drop = FALSE]
  df$INFO <- trunc_chr(df$INFO, info_max)
  if ("SAMPLE" %in% names(df)) df$SAMPLE <- trunc_chr(df$SAMPLE, info_max)
  # factors give dropdown filters in the DT column filters
  for (cn in intersect(c("Status", "Type", "CHROM", "FILTER"), names(df))) {
    df[[cn]] <- factor(df[[cn]])
  }
  list(table = df, total = total, shown = nrow(df))
}

#' DT table of variants (column filters, CSV / copy buttons)
#' @noRd
dt_variants <- function(df) {
  DT::datatable(
    df,
    rownames = FALSE,
    filter = "top",
    extensions = "Buttons",
    class = "compact stripe hover order-column variants-table",
    options = list(
      pageLength = 15,
      lengthMenu = c(10, 15, 50, 100),
      autoWidth = FALSE,
      scrollX = TRUE,
      deferRender = TRUE,
      dom = "Blfrtip",
      buttons = c("copy", "csv")
    )
  )
}

#' Write the complete missing / found lists of one caller to TSV
#'
#' `missing_variants.<caller>.tsv` and `found_variants.<caller>.tsv` in
#' `out_dir`, with the full (untruncated) INFO.
#' @return Named character vector of the files written.
#' @noRd
write_variant_tsv <- function(lists, out_dir, caller) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- character()
  for (what in c("missing", "found")) {
    df <- lists[[what]]
    f <- file.path(out_dir, sprintf("%s_variants.%s.tsv", what, caller))
    if (is.null(df)) df <- data.frame(CHROM = character(), POS = integer(),
                                      ID = character(), REF = character(),
                                      ALT = character(), QUAL = character(),
                                      FILTER = character(), INFO = character())
    data.table::fwrite(df, f, sep = "\t", quote = FALSE, na = "")
    out[[what]] <- f
  }
  out
}
