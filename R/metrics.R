# ---------------------------------------------------------------------------
# Concordance metrics
# ---------------------------------------------------------------------------

#' Compare two variant sets by their CHROM:POS:REF:ALT keys
#' @noRd
compare_variant_sets <- function(ref_vcf, sam_vcf) {
  ref_keys <- variant_keys(ref_vcf)
  sam_keys <- variant_keys(sam_vcf)
  shared   <- intersect(ref_keys, sam_keys)
  list(
    expected = length(ref_keys),
    found    = length(sam_keys),
    positive = length(shared),
    missing  = length(setdiff(ref_keys, sam_keys)),
    noise    = length(setdiff(sam_keys, ref_keys))
  )
}

#' Standard Concordance statistics
#'
#' Pure-R computation on variant keys:
#' TP = shared keys (positive)
#' FN = reference keys absent from sample (missing)
#' FP = sample keys absent from reference (noise)
#' Precision (PPV) = TP / (TP + FP)
#' Recall (Sensitivity, TPR) = TP / (TP + FN)
#' F1 = 2 * (Precision * Recall) / (Precision + Recall)
#'
#' When `total_sites` (the BED length in bp) is supplied, the negative class
#' is approximated as `total_sites - expected` (positions where the reference
#' has no variant) and the following diagnostic metrics are also computed:
#'
#' Specificity (TNR) = TN / (TN + FP)   where TN = total_sites - expected
#' NPV               = TN / (TN + FN)   (Negative Predictive Value, paired with PPV)
#' FPR (1 - TNR)     = FP / (FP + TN)
#' FNR (1 - TPR)     = FN / (FN + TP)
#' FDR (1 - PPV)     = FP / (TP + FP)
#' FOR (1 - NPV)     = FN / (FN + TN)
#' DOR               = (TP * TN) / (FP * FN)   (Diagnostic Odds Ratio)
#'
#' @param cmp Result of [compare_variant_sets()].
#' @param total_sites Optional total bp in the target intervals (BED length);
#'   when `NA`, only the basic stats are populated and the extended ones are
#'   returned as `NA`.
#' @noRd
concordance_stats <- function(cmp, total_sites = NA_integer_) {
  tp <- as.integer(cmp$positive)
  fn <- as.integer(cmp$missing)
  fp <- as.integer(cmp$noise)
  expected <- as.integer(cmp$expected)

  precision <- if (tp + fp > 0L) 100 * tp / (tp + fp) else NA_real_
  recall    <- if (tp + fn > 0L) 100 * tp / (tp + fn) else NA_real_

  f1 <- if (!is.na(precision) && !is.na(recall) && (precision + recall > 0)) {
    2 * (precision * recall) / (precision + recall)
  } else if (fn > 0L || fp > 0L) {
    0.0
  } else {
    NA_real_
  }

  # Negative class approximation: TN = total_sites - expected (positions where
  # the reference says "no variant" and the sample correctly omits).
  tn <- if (!is.na(total_sites) && total_sites > expected)
          as.integer(total_sites - expected) else NA_integer_

  specificity <- if (!is.na(tn) && (tn + fp) > 0L) 100 * tn / (tn + fp) else NA_real_
  npv         <- if (!is.na(tn) && (tn + fn) > 0L) 100 * tn / (tn + fn) else NA_real_
  fpr         <- if (!is.na(tn) && (tn + fp) > 0L) 100 * fp / (tn + fp) else NA_real_
  fnr         <- if ((fn + tp) > 0L)                100 * fn / (fn + tp) else NA_real_
  fdr         <- if ((fp + tp) > 0L)                100 * fp / (fp + tp) else NA_real_
  for_rate    <- if (!is.na(tn) && (tn + fn) > 0L) 100 * fn / (tn + fn) else NA_real_
  dor <- if (!is.na(tn) && fp > 0L && fn > 0L)
           (as.numeric(tp) * as.numeric(tn)) / (as.numeric(fp) * as.numeric(fn))
         else NA_real_

  fmt <- function(x) if (is.na(x)) "NA" else sprintf("%.2f", x)
  fmt_dor <- function(x) if (is.na(x)) "NA" else sprintf("%.1f", x)

  list(
    tp = tp, fn = fn, fp = fp, tn = tn,
    precision = fmt(precision), recall = fmt(recall), f1 = fmt(f1),
    specificity = fmt(specificity), npv = fmt(npv),
    fpr = fmt(fpr), fnr = fmt(fnr), fdr = fmt(fdr),
    `for` = fmt(for_rate), dor = fmt_dor(dor),
    precision_num = precision, recall_num = recall, f1_num = f1,
    specificity_num = specificity, npv_num = npv,
    fpr_num = fpr, fnr_num = fnr, fdr_num = fdr, for_num = for_rate, dor_num = dor
  )
}

#' Write the CQI metrics block for one variant type and one caller
#'
#' Each block is now prefixed with `### CALLER: <name>` so a single TSV can
#' hold the metrics for every (sample, tag, type, caller) tuple produced by
#' the multi-caller loop.
#' @noRd
calculate_metrics <- function(type, ref_vcf, sam_vcf, bed, bed_label,
                              raw_ref_n, raw_sam_n, out_tsv,
                              caller = "default") {
  ref_n <- vcf_count(ref_vcf)
  sam_n <- vcf_count(sam_vcf)
  cmp   <- compare_variant_sets(ref_vcf, sam_vcf)
  total <- bed_length(bed)
  st    <- concordance_stats(cmp, total_sites = as.integer(total))

  lines <- c(
    sprintf("### CALLER: %s", caller),
    sprintf("Number of variants VCF REF: %d", raw_ref_n),
    sprintf("Number of variants VCF INPUT: %d", raw_sam_n),
    "",
    sprintf("Number of variants after filtering on %s VCF REF: %d", basename(bed_label), ref_n),
    sprintf("Number of variants after filtering on %s VCF INPUT: %d", basename(bed_label), sam_n),
    "",
    "#################",
    sprintf("###  Metrics  (%s / %s)", type, caller),
    "#################",
    "",
    sprintf("# TYPES:       %s", type),
    sprintf("# EXPECTED:    %d", cmp$expected),
    "#              ALL ",
    sprintf("# FOUND:       %d", cmp$found),
    sprintf("# POSITIVE:    %d   (TP)", cmp$positive),
    sprintf("# MISSING:     %d   (FN)", cmp$missing),
    sprintf("# NOISE:       %d   (FP)", cmp$noise),
    sprintf("# TN (proxy):  %s   (total_sites - expected)", st$tn),
    "",
    sprintf("# SENSITIVITY: %s%%   TPR = TP / (TP + FN)", st$recall),
    sprintf("# SPECIFICITY: %s%%   TNR = TN / (TN + FP)", st$specificity),
    sprintf("# PPV:         %s%%   Precision = TP / (TP + FP)", st$precision),
    sprintf("# NPV:         %s%%   Negative Predictive Value = TN / (TN + FN)", st$npv),
    sprintf("# FPR:         %s%%   FP / (FP + TN) = 1 - TNR", st$fpr),
    sprintf("# FNR:         %s%%   FN / (FN + TP) = 1 - TPR", st$fnr),
    sprintf("# FDR:         %s%%   FP / (TP + FP) = 1 - PPV", st$fdr),
    sprintf("# FOR:         %s%%   FN / (FN + TN) = 1 - NPV", st$`for`),
    sprintf("# F1 SCORE:    %s%%   Harmonic mean of PPV and TPR", st$f1),
    sprintf("# DOR:         %s    Diagnostic Odds Ratio = (TP*TN)/(FP*FN)", st$dor),
    "#"
  )
  cat(lines, file = out_tsv, sep = "\n", append = TRUE)
  invisible(cmp)
}

#' Aggregate concordance across SNV + INDEL for one caller
#'
#' Used by the report's per-caller summary block and by the cross-caller
#' comparison table. Returns a list with TP/FN/FP/Precision/Recall/F1 plus
#' raw counts.
#' @noRd
aggregate_metrics <- function(metrics_for_caller) {
  tp <- 0L; fn <- 0L; fp <- 0L; tn <- 0L
  expected <- 0L; found <- 0L; positive <- 0L
  missing <- 0L; noise <- 0L
  raw_ref <- 0L; raw_sam <- 0L
  filtered_ref <- 0L; filtered_sam <- 0L
  for (vtype in names(metrics_for_caller)) {
    m <- metrics_for_caller[[vtype]]
    cmp <- m$cmp
    st  <- m$stats
    tp <- tp + as.integer(st$tp)
    fn <- fn + as.integer(st$fn)
    fp <- fp + as.integer(st$fp)
    # Sum TN across types (only set when total_sites was supplied).
    if (!is.na(st$tn)) tn <- tn + as.integer(st$tn)
    expected <- expected + as.integer(cmp$expected)
    found    <- found    + as.integer(cmp$found)
    positive <- positive + as.integer(cmp$positive)
    missing  <- missing  + as.integer(cmp$missing)
    noise    <- noise    + as.integer(cmp$noise)
    raw_ref <- raw_ref + as.integer(m$raw_ref_n)
    raw_sam <- raw_sam + as.integer(m$raw_sam_n)
    filtered_ref <- filtered_ref + as.integer(m$filtered_ref_n)
    filtered_sam <- filtered_sam + as.integer(m$filtered_sam_n)
  }

  precision <- if (tp + fp > 0L) 100 * tp / (tp + fp) else NA_real_
  recall    <- if (tp + fn > 0L) 100 * tp / (tp + fn) else NA_real_
  f1 <- if (!is.na(precision) && !is.na(recall) && (precision + recall > 0)) {
    2 * (precision * recall) / (precision + recall)
  } else if (fn > 0L || fp > 0L) {
    0.0
  } else {
    NA_real_
  }

  specificity <- if (tn > 0L && (tn + fp) > 0L) 100 * tn / (tn + fp) else NA_real_
  npv         <- if (tn > 0L && (tn + fn) > 0L) 100 * tn / (tn + fn) else NA_real_
  fpr         <- if (tn > 0L && (tn + fp) > 0L) 100 * fp / (tn + fp) else NA_real_
  fnr         <- if ((fn + tp) > 0L)             100 * fn / (fn + tp) else NA_real_
  fdr         <- if ((fp + tp) > 0L)             100 * fp / (fp + tp) else NA_real_
  for_rate    <- if (tn > 0L && (tn + fn) > 0L) 100 * fn / (tn + fn) else NA_real_
  dor <- if (tn > 0L && fp > 0L && fn > 0L)
           (as.numeric(tp) * as.numeric(tn)) / (as.numeric(fp) * as.numeric(fn))
         else NA_real_

  fmt <- function(x) if (is.na(x)) "NA" else sprintf("%.2f", x)
  fmt_dor <- function(x) if (is.na(x)) "NA" else sprintf("%.1f", x)

  list(
    caller = metrics_for_caller[[1L]]$caller %||% "default",
    raw_ref_n = raw_ref, raw_sam_n = raw_sam,
    filtered_ref_n = filtered_ref, filtered_sam_n = filtered_sam,
    expected = expected, found = found,
    positive = positive, missing = missing, noise = noise,
    tp = tp, fn = fn, fp = fp, tn = tn,
    precision = fmt(precision), recall = fmt(recall), f1 = fmt(f1),
    specificity = fmt(specificity), npv = fmt(npv),
    fpr = fmt(fpr), fnr = fmt(fnr), fdr = fmt(fdr),
    `for` = fmt(for_rate), dor = fmt_dor(dor),
    precision_num = precision, recall_num = recall, f1_num = f1,
    specificity_num = specificity, npv_num = npv,
    fpr_num = fpr, fnr_num = fnr, fdr_num = fdr, for_num = for_rate,
    dor_num = dor
  )
}

#' Build a cross-caller comparison data.frame
#'
#' One row per caller, sorted by F1 descending. Used by the report's
#' "Per-caller comparison" table. Now includes PPV/NPV/FPR/FNR columns
#' so cross-caller ranking is visible at a glance.
#' @noRd
caller_comparison_table <- function(per_caller_metrics) {
  if (length(per_caller_metrics) == 0L) {
    return(data.frame(
      Caller = character(), Expected = integer(),
      Found = integer(), TP = integer(), FN = integer(), FP = integer(),
      PPV = character(), NPV = character(),
      Sensitivity = character(), Specificity = character(),
      F1 = character(),
      stringsAsFactors = FALSE))
  }
  rows <- lapply(per_caller_metrics, aggregate_metrics)
  df <- data.frame(
    Caller       = vapply(rows, `[[`, character(1L), "caller"),
    Expected     = vapply(rows, `[[`, integer(1L),   "expected"),
    Found        = vapply(rows, `[[`, integer(1L),   "found"),
    TP           = vapply(rows, `[[`, integer(1L),   "tp"),
    FN           = vapply(rows, `[[`, integer(1L),   "fn"),
    FP           = vapply(rows, `[[`, integer(1L),   "fp"),
    PPV          = vapply(rows, `[[`, character(1L), "precision"),
    NPV          = vapply(rows, `[[`, character(1L), "npv"),
    Sensitivity  = vapply(rows, `[[`, character(1L), "recall"),
    Specificity  = vapply(rows, `[[`, character(1L), "specificity"),
    F1           = vapply(rows, `[[`, character(1L), "f1"),
    F1_num       = vapply(rows, function(r) ifelse(is.na(r$f1_num), -1, r$f1_num), numeric(1L)),
    stringsAsFactors = FALSE
  )
  df <- df[order(-df$F1_num), , drop = FALSE]
  df$F1_num <- NULL
  rownames(df) <- NULL
  df
}

#' Helper to print the BED file name in metrics
#' @noRd
bed_path_or_self <- function(bed) {
  if (is.character(bed) && length(bed) == 1L) bed
  else "intervals.bed"
}
