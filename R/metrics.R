# ---------------------------------------------------------------------------
# Concordance metrics
# ---------------------------------------------------------------------------

#' Compare two variant sets by their CHROM:POS:REF:ALT keys
#' @noRd
compare_variant_sets <- function(ref_vcf, sam_vcf) {
  # Unique keys: a VCF listing the same CHROM:POS:REF:ALT twice must not
  # inflate EXPECTED / FOUND (TP, FN and FP are already set-based).
  ref_keys <- unique(variant_keys(ref_vcf))
  sam_keys <- unique(variant_keys(sam_vcf))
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
#' MCC               = (TP*TN - FP*FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN))
#' Balanced accuracy = (TPR + TNR) / 2
#' Jaccard (CSI)     = TP / (TP + FP + FN)   (needs no negative class)
#'
#' The metrics derived from the VCF content itself (AUPRC, Ti/Tv, genotype
#' concordance, VAF agreement) are added by [concordance_stats_full()] /
#' [attach_extras()] (see metrics.R).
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
  total_sites <- if (length(total_sites) == 0L) NA_real_ else as.numeric(total_sites)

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
          as.numeric(total_sites) - as.numeric(expected) else NA_real_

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
  xr <- extra_rates(tp, fn, fp, tn)

  list(
    tp = tp, fn = fn, fp = fp, tn = tn,
    precision = fmt(precision), recall = fmt(recall), f1 = fmt(f1),
    specificity = fmt(specificity), npv = fmt(npv),
    fpr = fmt(fpr), fnr = fmt(fnr), fdr = fmt(fdr),
    `for` = fmt(for_rate), dor = fmt_dor(dor),
    mcc = fmt_num(xr$mcc, 4L), balanced_accuracy = fmt(xr$balanced_accuracy),
    jaccard = fmt(xr$jaccard),
    precision_num = precision, recall_num = recall, f1_num = f1,
    specificity_num = specificity, npv_num = npv,
    fpr_num = fpr, fnr_num = fnr, fdr_num = fdr, for_num = for_rate, dor_num = dor,
    mcc_num = xr$mcc, balanced_accuracy_num = xr$balanced_accuracy,
    jaccard_num = xr$jaccard
  )
}

#' Write the CQI metrics block for one variant type and one caller
#'
#' Each block is now prefixed with `### CALLER: <name>` so a single TSV can
#' hold the metrics for every (sample, tag, type, caller) tuple produced by
#' the multi-caller loop.
#'
#' @param st Optional precomputed [concordance_stats_full()] result for this
#'   (type, caller); computed here (with `vaf_opts`) when NULL. Passing it
#'   avoids parsing the VCFs twice.
#' @noRd
calculate_metrics <- function(type, ref_vcf, sam_vcf, bed, bed_label,
                              raw_ref_n, raw_sam_n, out_tsv,
                              caller = "default", st = NULL, vaf_opts = NULL) {
  ref_n <- vcf_count(ref_vcf)
  sam_n <- vcf_count(sam_vcf)
  cmp   <- compare_variant_sets(ref_vcf, sam_vcf)
  total <- if (is.null(bed)) NA_real_ else bed_length(bed)
  bed_label_name <- if (length(bed_label) == 0L || is.na(bed_label[1L])) "(no BED)"
                    else basename(as.character(bed_label[1L]))
  if (is.null(st)) {
    st <- concordance_stats_full(cmp, total_sites = total,
                                 ref_vcf = ref_vcf, sam_vcf = sam_vcf,
                                 vaf_opts = vaf_opts)
  }

  lines <- c(
    sprintf("### CALLER: %s", caller),
    sprintf("Number of variants VCF REF: %d", raw_ref_n),
    sprintf("Number of variants VCF INPUT: %d", raw_sam_n),
    "",
    sprintf("Number of variants after filtering on %s VCF REF: %d", bed_label_name, ref_n),
    sprintf("Number of variants after filtering on %s VCF INPUT: %d", bed_label_name, sam_n),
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
    sprintf("# MCC:         %s    Matthews correlation coefficient (-1..1)", st$mcc),
    sprintf("# BAL. ACC.:   %s%%   (TPR + TNR) / 2", st$balanced_accuracy),
    sprintf("# JACCARD:     %s%%   TP / (TP + FP + FN)", st$jaccard),
    extra_metric_lines(st),
    "#"
  )
  cat(lines, file = out_tsv, sep = "\n", append = TRUE)
  invisible(cmp)
}

#' TSV lines for the VCF-derived metrics (AUPRC, Ti/Tv, GT, VAF)
#'
#' Rows whose value is NA are skipped, and the whole VAF block is omitted
#' when the VAF comparison is unavailable.
#' @noRd
extra_metric_lines <- function(st) {
  out <- character()
  add <- function(label, value, note = "") {
    if (!is.null(value) && !identical(value, "NA"))
      out <<- c(out, sprintf("# %-12s %s%s", paste0(label, ":"), value, note))
  }
  add("AUPRC", st$auprc, "    Area under the precision-recall curve (QUAL sweep)")
  add("TI/TV SAMPLE", st$titv_sample)
  add("TI/TV REF", st$titv_reference)
  add("TI/TV TP", st$titv_tp)
  add("TI/TV FP", st$titv_fp)
  if (!is.null(st$gt_n) && st$gt_n > 0L) {
    add("GT CONCORD.", paste0(st$gt_concordance, "%"),
        sprintf("   genotype agreement on %d shared variants", st$gt_n))
    add("GT ERROR", paste0(st$gt_error, "%"))
  }
  v <- st$vaf
  if (!is.null(v) && isTRUE(v$available)) {
    out <- c(out,
      sprintf("# VAF (%s sample vs %s reference), %d shared variants:",
              v$sam_source, v$ref_source, v$n),
      sprintf("#   Pearson r=%s  Spearman rho=%s  Lin's CCC=%s",
              fmt_num(v$pearson, 4L), fmt_num(v$spearman, 4L),
              fmt_num(v$ccc, 4L)),
      sprintf("#   MAE=%s  RMSE=%s  mean bias (sample - ref)=%s",
              fmt_num(v$mae, 4L), fmt_num(v$rmse, 4L), fmt_num(v$bias, 4L)))
  }
  out
}

#' Aggregate concordance across SNV + INDEL for one caller
#'
#' Used by the report's per-caller summary block and by the cross-caller
#' comparison table. Returns a list with TP/FN/FP/Precision/Recall/F1 plus
#' raw counts.
#' @noRd
aggregate_metrics <- function(metrics_for_caller) {
  tp <- 0L; fn <- 0L; fp <- 0L; tn <- 0L
  sites_seen <- numeric()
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
    # The negative class is the SAME BED positions for every variant type, so
    # it is not summed: the BED length is recovered from each type
    # (TN + EXPECTED) and TN is rebuilt once after the loop.
    if (!is.na(st$tn)) sites_seen <- c(sites_seen, as.numeric(st$tn) +
                                         as.numeric(cmp$expected))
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

  # TN = BED length - pooled EXPECTED (same definition as the combined
  # "SNV + INDEL" view); 0 / NA when the BED length is unknown or inconsistent.
  total_sites <- unique(sites_seen)
  tn <- if (length(total_sites) == 1L && total_sites > expected)
          as.numeric(total_sites) - as.numeric(expected) else 0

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
  xr <- extra_rates(tp, fn, fp, if (tn > 0L) tn else NA_real_)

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
    mcc = fmt_num(xr$mcc, 4L), balanced_accuracy = fmt(xr$balanced_accuracy),
    jaccard = fmt(xr$jaccard),
    precision_num = precision, recall_num = recall, f1_num = f1,
    specificity_num = specificity, npv_num = npv,
    fpr_num = fpr, fnr_num = fnr, fdr_num = fdr, for_num = for_rate,
    dor_num = dor, mcc_num = xr$mcc,
    balanced_accuracy_num = xr$balanced_accuracy, jaccard_num = xr$jaccard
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
      F1 = character(), MCC = character(),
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
    MCC          = vapply(rows, `[[`, character(1L), "mcc"),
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

# ===========================================================================
# Extra metrics: MCC, AUPRC, Ti/Tv, genotype, optional VAF (was metrics.R)
# ===========================================================================

# ---------------------------------------------------------------------------
# Extra concordance metrics
# ---------------------------------------------------------------------------
#
# Two families live here:
#
# 1. Count-derived metrics (MCC, balanced accuracy, Jaccard / CSI). They only
#    need TP / FN / FP / TN and are computed by `extra_rates()`, called from
#    `concordance_stats()` and `aggregate_metrics()` in metrics.R.
#
# 2. VCF-derived metrics, computed by `vcf_extras()` from the two VCFs:
#      * AUPRC            area under the precision-recall curve (QUAL sweep)
#      * Ti/Tv            transition / transversion ratio (sample, reference,
#                         TP and FP calls)
#      * GT concordance   genotype agreement on the shared (TP) variants
#      * VAF comparison   OPTIONAL -- only when a VAF-like field exists in
#                         BOTH the sample and the reference VCF
#
#    `attach_extras()` formats them onto a `concordance_stats()` result and
#    `pool_extras()` pools them for the combined "SNV + INDEL" view WITHOUT
#    re-parsing the VCFs.
#
# The Mendelian violation rate is deliberately absent: it needs a trio
# (mother / father / child), which a one-VCF-vs-one-reference comparison
# does not have.

#' Format a number (NA-safe)
#' @noRd
fmt_num <- function(x, digits = 2L) {
  if (length(x) == 0L || is.na(x) || !is.finite(x)) return("NA")
  sprintf(paste0("%.", digits, "f"), x)
}

#' Append "%" to a formatted value unless it is "NA"
#' @noRd
pct_label <- function(x) {
  if (is.null(x) || length(x) == 0L || is.na(x) || identical(x, "NA")) "NA"
  else paste0(x, "%")
}

# ---------------------------------------------------------------------------
# 1. Count-derived metrics
# ---------------------------------------------------------------------------

#' MCC, balanced accuracy and Jaccard index from a confusion matrix
#'
#' MCC = (TP*TN - FP*FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN))   in [-1, 1]
#' Balanced accuracy = (TPR + TNR) / 2                           in percent
#' Jaccard (critical success index) = TP / (TP + FP + FN)        in percent
#'
#' MCC and balanced accuracy need the negative class (TN); the Jaccard index
#' does not, which makes it the most robust single number when TN is only a
#' proxy (positions of the BED not carrying a reference variant). `tn` may
#' be NA, in which case MCC and balanced accuracy are NA.
#' @noRd
extra_rates <- function(tp, fn, fp, tn = NA_real_) {
  tp <- as.numeric(tp); fn <- as.numeric(fn); fp <- as.numeric(fp)
  tn <- if (length(tn) == 0L || is.na(tn)) NA_real_ else as.numeric(tn)

  jaccard <- if ((tp + fp + fn) > 0) 100 * tp / (tp + fp + fn) else NA_real_

  mcc <- NA_real_
  balanced <- NA_real_
  if (!is.na(tn)) {
    denom <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if (is.finite(denom) && denom > 0) mcc <- (tp * tn - fp * fn) / denom
    tpr <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    tnr <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
    if (!is.na(tpr) && !is.na(tnr)) balanced <- 100 * (tpr + tnr) / 2
  }
  list(mcc = mcc, balanced_accuracy = balanced, jaccard = jaccard)
}

# ---------------------------------------------------------------------------
# 2. Low-level field extraction
# ---------------------------------------------------------------------------

#' Raw string of a FORMAT field for the first sample column
#'
#' @param rows Row indices to read (default: every row).
#' @return Character vector aligned to `rows`, `NA` where the field is absent.
#' @noRd
format_field_raw <- function(vcf, field, rows = NULL) {
  n <- if (is.null(vcf)) 0L else nrow(vcf@fix)
  if (is.null(rows)) rows <- seq_len(n)
  out <- rep(NA_character_, length(rows))
  if (n == 0L || length(rows) == 0L) return(out)
  if (nrow(vcf@gt) != n || ncol(vcf@gt) < 2L) return(out)

  fmt  <- vcf@gt[rows, 1L]
  samp <- vcf@gt[rows, 2L]
  keys <- strsplit(fmt,  ":", fixed = TRUE)
  vals <- strsplit(samp, ":", fixed = TRUE)
  vapply(seq_along(rows), function(i) {
    idx <- match(field, keys[[i]])
    v <- vals[[i]]
    if (is.na(idx) || idx > length(v)) NA_character_ else v[idx]
  }, character(1L))
}

#' Raw string of an INFO key (`KEY=value`) for the given rows
#' @noRd
info_field_raw <- function(vcf, name, rows = NULL) {
  n <- if (is.null(vcf)) 0L else nrow(vcf@fix)
  if (is.null(rows)) rows <- seq_len(n)
  if (n == 0L || length(rows) == 0L) return(rep(NA_character_, length(rows)))
  info <- as.character(vcf@fix[rows, "INFO"])
  prefix <- paste0(name, "=")
  vapply(strsplit(info, ";", fixed = TRUE), function(tok) {
    hit <- tok[which(startsWith(tok, prefix))]
    if (length(hit) > 0L) substring(hit[1L], nchar(prefix) + 1L)
    else NA_character_
  }, character(1L))
}

# ---------------------------------------------------------------------------
# 3. Ti/Tv
# ---------------------------------------------------------------------------

#' Transition / transversion counts of the SNVs of a vcfR object
#'
#' Every single-base ALT allele of a single-base REF counts once (so a
#' multi-allelic SNV `A>G,T` adds one transition and one transversion).
#' Indels and MNPs are ignored.
#'
#' @param keep Optional logical vector (one per row) restricting the rows.
#' @return Named vector `c(ti = , tv = )`.
#' @noRd
titv_counts <- function(vcf, keep = NULL) {
  zero <- c(ti = 0L, tv = 0L)
  if (is.null(vcf) || nrow(vcf@fix) == 0L) return(zero)
  ref <- toupper(as.character(vcf@fix[, "REF"]))
  alt <- toupper(as.character(vcf@fix[, "ALT"]))
  if (!is.null(keep)) { ref <- ref[keep]; alt <- alt[keep] }
  bases <- c("A", "C", "G", "T")
  snv <- !is.na(ref) & nchar(ref) == 1L & ref %in% bases
  ref <- ref[snv]; alt <- alt[snv]
  if (length(ref) == 0L) return(zero)

  alts <- strsplit(alt, ",", fixed = TRUE)
  r <- rep(ref, lengths(alts))
  a <- unlist(alts, use.names = FALSE)
  ok <- !is.na(a) & nchar(a) == 1L & a %in% bases & a != r
  r <- r[ok]; a <- a[ok]
  is_ti <- (r == "A" & a == "G") | (r == "G" & a == "A") |
           (r == "C" & a == "T") | (r == "T" & a == "C")
  c(ti = sum(is_ti), tv = sum(!is_ti))
}

#' Ti/Tv ratio from counts (NA when there is no transversion)
#' @noRd
titv_ratio <- function(cnt) {
  if (is.null(cnt) || is.na(cnt[["tv"]]) || cnt[["tv"]] <= 0) return(NA_real_)
  as.numeric(cnt[["ti"]]) / as.numeric(cnt[["tv"]])
}

# ---------------------------------------------------------------------------
# 4. Genotype concordance
# ---------------------------------------------------------------------------

#' Normalise genotype strings: unphased and allele-sorted ("1|0" -> "0/1")
#'
#' Genotypes with a missing allele ("./.", "0/.") become NA.
#' @noRd
normalise_gt <- function(gt) {
  vapply(gt, function(g) {
    if (is.na(g) || !nzchar(g)) return(NA_character_)
    alleles <- strsplit(g, "[/|]")[[1L]]
    if (length(alleles) == 0L || any(alleles == ".")) return(NA_character_)
    num <- suppressWarnings(as.integer(alleles))
    if (anyNA(num)) return(NA_character_)
    paste(sort(num), collapse = "/")
  }, character(1L), USE.NAMES = FALSE)
}

#' Genotype agreement on the shared (TP) variants
#'
#' Only variants whose genotype is present in BOTH VCFs are compared.
#' @return `list(n = <compared>, concordant = <identical GT>)`.
#' @noRd
gt_concordance_counts <- function(ref_vcf, sam_vcf, rk = variant_keys(ref_vcf),
                                  sk = variant_keys(sam_vcf)) {
  none <- list(n = 0L, concordant = 0L)
  common <- intersect(rk, sk)
  if (length(common) == 0L) return(none)
  rg <- normalise_gt(format_field_raw(ref_vcf, "GT", match(common, rk)))
  sg <- normalise_gt(format_field_raw(sam_vcf, "GT", match(common, sk)))
  ok <- !is.na(rg) & !is.na(sg)
  if (!any(ok)) return(none)
  list(n = sum(ok), concordant = sum(rg[ok] == sg[ok]))
}

# ---------------------------------------------------------------------------
# 5. Precision-recall sweep and AUPRC
# ---------------------------------------------------------------------------

#' Precision-recall sweep over the sample QUAL scores
#'
#' Sample variants are ranked by decreasing QUAL; for each distinct QUAL
#' threshold t, variants with QUAL >= t are "called" (ties are never split).
#' Recall is relative to ALL reference variants, so reference variants the
#' sample never reports (FN) cap the curve below recall = 1.
#'
#' AUPRC is the average precision, sum_k (R_k - R_{k-1}) * P_k, a step
#' integral without the optimistic linear interpolation of the trapezoid
#' rule. ROC is intentionally NOT provided: a one-VCF-vs-one-reference
#' comparison has no well-defined negative class.
#'
#' @return NULL when no sample variant has a numeric QUAL, otherwise a list:
#'   `threshold`, `recall`, `precision`, `auprc`, `ref_total`, `n_scored`
#'   and `complete` (TRUE when EVERY sample variant carries a QUAL).
#' @noRd
pr_sweep <- function(sam_vcf, ref_keys) {
  if (is.null(sam_vcf) || nrow(sam_vcf@fix) == 0L) return(NULL)
  qual_all <- suppressWarnings(as.numeric(sam_vcf@fix[, "QUAL"]))
  keys_all <- variant_keys(sam_vcf)
  n_unique <- length(unique(keys_all))

  ok <- !is.na(qual_all)
  qual <- qual_all[ok]; keys <- keys_all[ok]
  if (length(qual) == 0L) return(NULL)

  ord <- order(qual, decreasing = TRUE)
  qual <- qual[ord]; keys <- keys[ord]
  keep <- !duplicated(keys)            # a key listed twice keeps its best QUAL
  qual <- qual[keep]; keys <- keys[keep]

  ref_keys <- unique(ref_keys)
  ref_total <- length(ref_keys)
  is_tp <- keys %in% ref_keys
  cum_tp <- cumsum(is_tp)
  cum_fp <- cumsum(!is_tp)

  last <- !duplicated(qual, fromLast = TRUE)     # end of each tie block
  thr <- qual[last]; ctp <- cum_tp[last]; cfp <- cum_fp[last]
  recall <- if (ref_total > 0L) ctp / ref_total else rep(0, length(ctp))
  precision <- ctp / (ctp + cfp)
  prev <- c(0, recall[-length(recall)])
  auprc <- if (ref_total > 0L) sum((recall - prev) * precision) else NA_real_

  list(threshold = thr, recall = recall, precision = precision,
       auprc = auprc, ref_total = ref_total, n_scored = length(keys),
       complete = (length(keys) == n_unique))
}

#' AUPRC value, or NA when it would be misleading
#'
#' NA when some sample variants have no QUAL (partial curve) or when QUAL
#' takes fewer than two distinct values (the "sweep" is a single point).
#' @noRd
auprc_value <- function(sam_vcf, ref_keys) {
  pr <- pr_sweep(sam_vcf, ref_keys)
  if (is.null(pr) || !isTRUE(pr$complete) || length(pr$threshold) < 2L)
    return(NA_real_)
  pr$auprc
}

# ---------------------------------------------------------------------------
# 6. Optional VAF comparison
# ---------------------------------------------------------------------------

# Auto-detection order. FORMAT fields are per-sample and therefore preferred;
# INFO:AF is a last resort because in cohort / multi-sample VCFs it can be a
# population allele frequency rather than the sample's VAF. The field that
# was actually used is always reported next to the numbers.
.VAF_AUTO <- c("FORMAT:VAF", "FORMAT:AF", "FORMAT:FREQ", "INFO:VAF",
               "FORMAT:AD", "INFO:AF")

#' Resolve the `vaf_field` option into candidates for sample and reference
#'
#' Accepts "auto" (default), one field name / several candidate names (used
#' for both VCFs), or a map with `sample:` and `reference:` entries when the
#' two VCFs name the field differently. A name may carry a `FORMAT:` or
#' `INFO:` prefix; without prefix FORMAT is searched first, then INFO. The
#' special FORMAT name `AD` is converted to alt / (ref + alt).
#' @noRd
resolve_vaf_spec <- function(field = "auto") {
  norm <- function(x) {
    if (is.null(x)) return(.VAF_AUTO)
    x <- trimws(as.character(unlist(x)))
    x <- x[nzchar(x)]
    if (length(x) == 0L || any(tolower(x) == "auto")) .VAF_AUTO else x
  }
  if (is.list(field) &&
      (!is.null(field$sample) || !is.null(field$reference))) {
    list(sample = norm(field$sample), reference = norm(field$reference))
  } else {
    v <- norm(field)
    list(sample = v, reference = v)
  }
}

#' Resolve the VAF options from the run defaults
#' @noRd
vaf_opts_from_defaults <- function(defaults) {
  list(enabled = !isFALSE(defaults$compare_vaf),
       field   = defaults$vaf_field %||% "auto")
}

#' Parse fraction-like strings ("0.45", "45%", "0.45,0.10") into [0, 1]
#'
#' Only the first comma-separated value is used. Values written as a
#' percentage (a "%" sign, or a maximum between 1 and 100) are divided by 100;
#' anything still outside [0, 1] becomes NA.
#' @noRd
parse_fraction <- function(raw) {
  x <- sub(",.*$", "", raw)
  pct <- grepl("%", x, fixed = TRUE)
  x <- sub("%", "", x, fixed = TRUE)
  v <- suppressWarnings(as.numeric(x))
  v[!is.finite(v)] <- NA_real_
  mx <- if (any(!is.na(v))) max(v, na.rm = TRUE) else NA_real_
  if (any(pct) || (!is.na(mx) && mx > 1 && mx <= 100)) v <- v / 100
  v[!is.na(v) & (v < 0 | v > 1)] <- NA_real_
  v
}

#' FORMAT:AD ("ref,alt1,alt2") to the VAF of the first ALT allele
#' @noRd
ad_to_vaf <- function(raw) {
  vapply(raw, function(s) {
    if (is.na(s)) return(NA_real_)
    p <- suppressWarnings(as.numeric(strsplit(s, ",", fixed = TRUE)[[1L]]))
    if (length(p) < 2L || anyNA(p[1:2])) return(NA_real_)
    tot <- sum(p, na.rm = TRUE)
    if (tot <= 0) NA_real_ else p[2L] / tot
  }, numeric(1L), USE.NAMES = FALSE)
}

#' Try one VAF candidate on the given rows
#' @return NULL if the field is absent or empty, else `list(values, source)`.
#' @noRd
vaf_from_candidate <- function(vcf, cand, rows) {
  cand <- trimws(cand)
  parts <- strsplit(cand, ":", fixed = TRUE)[[1L]]
  where <- NA_character_
  name <- cand
  if (length(parts) == 2L && toupper(parts[1L]) %in% c("FORMAT", "INFO")) {
    where <- toupper(parts[1L]); name <- parts[2L]
  }
  places <- if (is.na(where)) c("FORMAT", "INFO") else where
  for (pl in places) {
    raw <- if (pl == "FORMAT") format_field_raw(vcf, name, rows)
           else info_field_raw(vcf, name, rows)
    if (all(is.na(raw))) next
    vals <- if (pl == "FORMAT" && name == "AD") ad_to_vaf(raw)
            else parse_fraction(raw)
    if (all(is.na(vals))) next
    return(list(values = vals, source = paste0(pl, ":", name)))
  }
  NULL
}

#' First usable VAF candidate on the given rows (NULL if none)
#' @noRd
extract_vaf <- function(vcf, candidates, rows) {
  for (cand in candidates) {
    r <- vaf_from_candidate(vcf, cand, rows)
    if (!is.null(r)) return(r)
  }
  NULL
}

#' Paired reference / sample VAFs for the shared (TP) variants
#'
#' OPTIONAL by design: when the sample or the reference carries no usable
#' VAF field, the result is `list(available = FALSE, reason = ...)` and the
#' report simply omits the VAF section.
#' @noRd
vaf_pairs <- function(ref_vcf, sam_vcf, field = "auto",
                      rk = variant_keys(ref_vcf), sk = variant_keys(sam_vcf)) {
  nope <- function(why) list(available = FALSE, reason = why)
  spec <- resolve_vaf_spec(field)
  common <- intersect(rk, sk)
  if (length(common) == 0L) return(nope("no shared variants"))
  ri <- match(common, rk); si <- match(common, sk)
  rv <- extract_vaf(ref_vcf, spec$reference, ri)
  sv <- extract_vaf(sam_vcf, spec$sample, si)
  if (is.null(rv) && is.null(sv))
    return(nope("no VAF field in the reference nor in the sample VCF"))
  if (is.null(rv)) return(nope("no VAF field in the reference VCF"))
  if (is.null(sv)) return(nope("no VAF field in the sample VCF"))
  ok <- !is.na(rv$values) & !is.na(sv$values)
  if (!any(ok)) return(nope("no shared variant has a VAF in both VCFs"))
  list(available = TRUE,
       x = rv$values[ok], y = sv$values[ok], keys = common[ok],
       ref_source = rv$source, sam_source = sv$source)
}

#' Agreement statistics between paired VAFs (x = reference, y = sample)
#'
#' Pearson r, Spearman rho, Lin's concordance correlation coefficient (which
#' penalises bias, unlike r), mean absolute error, RMSE and mean signed
#' difference (sample - reference). The paired vectors are kept for plotting.
#' @noRd
vaf_stats <- function(v) {
  if (is.null(v) || !isTRUE(v$available)) {
    return(list(available = FALSE, n = 0L,
                reason = v$reason %||% "not computed"))
  }
  x <- v$x; y <- v$y
  n <- length(x)
  d <- y - x
  mx <- mean(x); my <- mean(y)
  vx <- mean((x - mx)^2); vy <- mean((y - my)^2)
  sxy <- mean((x - mx) * (y - my))
  ccc_den <- vx + vy + (mx - my)^2
  varies <- n >= 3L && stats::sd(x) > 0 && stats::sd(y) > 0
  list(
    available = TRUE, n = n,
    ref_source = v$ref_source, sam_source = v$sam_source,
    pearson  = if (varies) stats::cor(x, y) else NA_real_,
    spearman = if (varies) stats::cor(x, y, method = "spearman") else NA_real_,
    ccc      = if (ccc_den > 0) 2 * sxy / ccc_den else NA_real_,
    mae      = mean(abs(d)),
    rmse     = sqrt(mean(d^2)),
    bias     = mean(d),
    x = x, y = y, keys = v$keys
  )
}

# ---------------------------------------------------------------------------
# 7. Assemble, attach and pool
# ---------------------------------------------------------------------------

#' Compute every VCF-derived metric for one (reference, sample) pair
#'
#' @param vaf_opts `list(enabled = TRUE/FALSE, field = "auto" | names)`;
#'   see [resolve_vaf_spec()]. NULL means enabled with auto-detection.
#' @return A list of raw components, to be formatted by [attach_extras()]
#'   and poolable by [pool_extras()].
#' @noRd
vcf_extras <- function(ref_vcf, sam_vcf, vaf_opts = NULL) {
  rk <- variant_keys(ref_vcf)
  sk <- variant_keys(sam_vcf)
  in_ref <- sk %in% rk
  list(
    titv = list(
      sample    = titv_counts(sam_vcf),
      reference = titv_counts(ref_vcf),
      tp        = titv_counts(sam_vcf, in_ref),
      fp        = titv_counts(sam_vcf, !in_ref)
    ),
    gt    = gt_concordance_counts(ref_vcf, sam_vcf, rk, sk),
    auprc = auprc_value(sam_vcf, rk),
    vaf   = if (isFALSE(vaf_opts$enabled)) {
              list(available = FALSE, reason = "disabled (compare_vaf: false)")
            } else {
              vaf_pairs(ref_vcf, sam_vcf, vaf_opts$field %||% "auto", rk, sk)
            }
  )
}

#' Pool the extras of several variant types (SNV + INDEL) of one caller
#'
#' Ti/Tv and GT counts are summed and VAF pairs concatenated (the variant
#' types never share a key); AUPRC needs one sweep over the pooled calls, so
#' the pooled VCFs are passed in. No VCF field is re-parsed.
#' @noRd
pool_extras <- function(ex_list, ref_vcf = NULL, sam_vcf = NULL) {
  ex_list <- Filter(Negate(is.null), ex_list)
  if (length(ex_list) == 0L) return(NULL)
  add_counts <- function(field) {
    Reduce(`+`, lapply(ex_list, function(e) e$titv[[field]]))
  }
  vafs <- Filter(function(v) isTRUE(v$available), lapply(ex_list, `[[`, "vaf"))
  vaf <- if (length(vafs) > 0L) {
    list(available = TRUE,
         x = unlist(lapply(vafs, `[[`, "x"), use.names = FALSE),
         y = unlist(lapply(vafs, `[[`, "y"), use.names = FALSE),
         keys = unlist(lapply(vafs, `[[`, "keys"), use.names = FALSE),
         ref_source = paste(unique(vapply(vafs, `[[`, character(1L),
                                          "ref_source")), collapse = "/"),
         sam_source = paste(unique(vapply(vafs, `[[`, character(1L),
                                          "sam_source")), collapse = "/"))
  } else {
    list(available = FALSE,
         reason = ex_list[[1L]]$vaf$reason %||% "not available")
  }
  list(
    titv = list(sample = add_counts("sample"), reference = add_counts("reference"),
                tp = add_counts("tp"), fp = add_counts("fp")),
    gt = list(
      n = sum(vapply(ex_list, function(e) as.integer(e$gt$n), integer(1L))),
      concordant = sum(vapply(ex_list, function(e) as.integer(e$gt$concordant),
                              integer(1L)))),
    auprc = if (!is.null(sam_vcf)) auprc_value(sam_vcf, variant_keys(ref_vcf))
            else NA_real_,
    vaf = vaf
  )
}

#' Format the extras onto a `concordance_stats()` result
#'
#' Adds `auprc`, `titv_sample` / `titv_reference` / `titv_tp` / `titv_fp`,
#' `gt_n`, `gt_concordance`, `gt_error` (each with a `_num` twin) and a
#' `vaf` list, and keeps the raw components in `st$extras` for pooling.
#' With `ex = NULL` every field is set to NA, so downstream tables never
#' need NULL checks.
#' @noRd
attach_extras <- function(st, ex) {
  if (is.null(ex)) {
    zero <- c(ti = 0L, tv = 0L)
    ex <- list(titv = list(sample = zero, reference = zero, tp = zero, fp = zero),
               gt = list(n = 0L, concordant = 0L), auprc = NA_real_,
               vaf = list(available = FALSE, reason = "not computed"))
  }
  gt_n <- as.integer(ex$gt$n %||% 0L)
  gt_conc <- if (gt_n > 0L) 100 * ex$gt$concordant / gt_n else NA_real_
  gt_err  <- if (!is.na(gt_conc)) 100 - gt_conc else NA_real_

  st$auprc_num          <- ex$auprc
  st$auprc              <- fmt_num(ex$auprc, 4L)
  st$titv_sample_num    <- titv_ratio(ex$titv$sample)
  st$titv_reference_num <- titv_ratio(ex$titv$reference)
  st$titv_tp_num        <- titv_ratio(ex$titv$tp)
  st$titv_fp_num        <- titv_ratio(ex$titv$fp)
  st$titv_sample        <- fmt_num(st$titv_sample_num, 3L)
  st$titv_reference     <- fmt_num(st$titv_reference_num, 3L)
  st$titv_tp            <- fmt_num(st$titv_tp_num, 3L)
  st$titv_fp            <- fmt_num(st$titv_fp_num, 3L)
  st$gt_n               <- gt_n
  st$gt_concordance_num <- gt_conc
  st$gt_error_num       <- gt_err
  st$gt_concordance     <- fmt_num(gt_conc, 2L)
  st$gt_error           <- fmt_num(gt_err, 2L)
  st$vaf                <- vaf_stats(ex$vaf)
  st$extras             <- ex
  st
}

#' Pooled "SNV + INDEL" statistics of one caller
#'
#' EXPECTED / FOUND / TP / FN / FP are summed; the negative class is NOT
#' summed (same BED positions for both types: TN = BED length - pooled
#' EXPECTED). Every rate is recomputed from the pooled counts, and the
#' VCF-derived extras are pooled with [pool_extras()] (no VCF re-parsing
#' except one QUAL sweep for the pooled AUPRC).
#'
#' @param metrics Named list (one entry per variant type) whose elements
#'   hold `cmp`, `stats` (with `extras`), `ref_vcf` and `sam_vcf`.
#' @return `list(cmp, stats)`, or NULL when fewer than two types are given or
#'   when the BED length is inconsistent between them.
#' @noRd
pool_variant_stats <- function(metrics) {
  if (length(metrics) < 2L) return(NULL)
  get_int <- function(field) vapply(
    metrics, function(m) as.integer(m$cmp[[field]]), integer(1L))
  cmp <- list(expected = sum(get_int("expected")),
              found    = sum(get_int("found")),
              positive = sum(get_int("positive")),
              missing  = sum(get_int("missing")),
              noise    = sum(get_int("noise")))
  total_sites <- unique(vapply(metrics, function(m) {
    as.numeric(m$stats$tn) + as.numeric(m$cmp$expected)
  }, numeric(1L)))
  if (length(total_sites) != 1L) return(NULL)

  st <- concordance_stats(cmp, total_sites = total_sites)
  ex <- tryCatch(
    pool_extras(
      lapply(metrics, function(m) m$stats$extras),
      ref_vcf = rbind_vcf(lapply(metrics, function(m) m$ref_vcf)),
      sam_vcf = rbind_vcf(lapply(metrics, function(m) m$sam_vcf))),
    error = function(e) NULL)
  list(cmp = cmp, stats = attach_extras(st, ex))
}

#' `concordance_stats()` plus every VCF-derived metric
#'
#' Extras are best-effort: a failure while parsing an exotic VCF logs a
#' warning and leaves them NA instead of aborting the run.
#' @noRd
concordance_stats_full <- function(cmp, total_sites = NA_integer_,
                                   ref_vcf = NULL, sam_vcf = NULL,
                                   vaf_opts = NULL) {
  st <- concordance_stats(cmp, total_sites = total_sites)
  ex <- tryCatch(
    vcf_extras(ref_vcf, sam_vcf, vaf_opts),
    error = function(e) {
      cqi_log("Extra metrics skipped: ", conditionMessage(e), level = "WARN")
      NULL
    })
  attach_extras(st, ex)
}

# ---------------------------------------------------------------------------
# 8. Report tables (HTML + PDF)
# ---------------------------------------------------------------------------

#' Drop the columns whose values are all "NA"
#' @noRd
drop_na_columns <- function(tab, keep = character()) {
  if (nrow(tab) == 0L || ncol(tab) == 0L) return(tab)
  all_na <- vapply(tab, function(col) all(col %in% c("NA", "NA%")), logical(1L))
  all_na[names(tab) %in% keep] <- FALSE
  tab[, !all_na, drop = FALSE]
}

#' Named vector of the call-quality / genotype values of one `st`
#' @noRd
quality_values <- function(st) {
  gt_n <- st$gt_n %||% 0L
  c("AUPRC"             = st$auprc %||% "NA",
    "Ti/Tv (sample)"    = st$titv_sample %||% "NA",
    "Ti/Tv (reference)" = st$titv_reference %||% "NA",
    "Ti/Tv (TP)"        = st$titv_tp %||% "NA",
    "Ti/Tv (FP)"        = st$titv_fp %||% "NA",
    "GT compared (TP)"  = if (gt_n > 0L) as.character(gt_n) else "NA",
    "GT concordance"    = pct_label(st$gt_concordance),
    "GT error rate"     = pct_label(st$gt_error))
}

#' Named vector of the VAF agreement values of one `st` (NULL if unavailable)
#' @noRd
vaf_values <- function(st) {
  v <- st$vaf
  if (is.null(v) || !isTRUE(v$available)) return(NULL)
  c("Sample VAF field"        = v$sam_source,
    "Reference VAF field"     = v$ref_source,
    "Pairs (TP)"              = as.character(v$n),
    "Pearson r"               = fmt_num(v$pearson, 4L),
    "Spearman rho"            = fmt_num(v$spearman, 4L),
    "Lin's CCC"               = fmt_num(v$ccc, 4L),
    "MAE"                     = fmt_num(v$mae, 4L),
    "RMSE"                    = fmt_num(v$rmse, 4L),
    "Mean bias (sample - ref)" = fmt_num(v$bias, 4L))
}

#' One-row call-quality table (NULL when every value is NA)
#' @noRd
quality_table_from_stats <- function(st) {
  tab <- as.data.frame(as.list(quality_values(st)), stringsAsFactors = FALSE,
                       check.names = FALSE)
  names(tab) <- names(quality_values(st))
  tab <- drop_na_columns(tab)
  if (ncol(tab) == 0L) NULL else tab
}

#' One-row VAF table (NULL when VAF is unavailable)
#' @noRd
vaf_table_from_stats <- function(st) {
  vals <- vaf_values(st)
  if (is.null(vals)) return(NULL)
  tab <- as.data.frame(as.list(vals), stringsAsFactors = FALSE,
                       check.names = FALSE)
  names(tab) <- names(vals)
  tab
}

#' One-row-per-caller table built from a values function (shared helper)
#' @noRd
all_callers_values_table <- function(caller_results, vtype, values_fn) {
  have <- vapply(caller_results,
                 function(res) vtype %in% names(res$metrics), logical(1L))
  rows <- lapply(caller_results[have], function(res) {
    vals <- values_fn(res$metrics[[vtype]]$stats)
    if (is.null(vals)) NULL else c(Caller = res$caller, vals)
  })
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(NULL)
  mat <- do.call(rbind, rows)
  tab <- as.data.frame(mat, stringsAsFactors = FALSE)
  names(tab) <- colnames(mat)
  rownames(tab) <- NULL
  tab
}

#' Cross-caller call-quality table (NULL when every value is NA)
#' @noRd
all_callers_quality_table <- function(caller_results, vtype) {
  tab <- all_callers_values_table(caller_results, vtype, quality_values)
  if (is.null(tab)) return(NULL)
  tab <- drop_na_columns(tab, keep = "Caller")
  if (ncol(tab) <= 1L) NULL else tab
}

#' Cross-caller VAF table (NULL when no caller has a VAF comparison)
#' @noRd
all_callers_vaf_table <- function(caller_results, vtype) {
  all_callers_values_table(caller_results, vtype, vaf_values)
}

#' Metric / value data.frame of one (caller, variant type) block
#'
#' Single source of truth for the two PDF reports. Optional blocks
#' (call quality, VAF) only appear when they carry data.
#' @noRd
metrics_long_df <- function(m, with_raw = FALSE) {
  st <- m$stats; cmp <- m$cmp
  rows <- list()
  add <- function(name, value) {
    value <- as.character(value)
    if (length(value) == 0L || is.na(value)) value <- "NA"
    rows[[length(rows) + 1L]] <<- c(Metric = name, Value = value)
  }
  if (with_raw) {
    add("Raw REF", m$raw_ref_n); add("Raw SAMPLE", m$raw_sam_n)
    add("After filter REF", m$filtered_ref_n)
    add("After filter SAMPLE", m$filtered_sam_n)
  }
  add("EXPECTED (ref)", cmp$expected); add("FOUND (sample)", cmp$found)
  add("POSITIVE (TP)", cmp$positive); add("MISSING (FN)", cmp$missing)
  add("NOISE (FP)", cmp$noise); add("TN (proxy)", st$tn)
  add("Sensitivity (TPR)", pct_label(st$recall))
  add("Specificity (TNR)", pct_label(st$specificity))
  add("PPV (Precision)", pct_label(st$precision))
  add("NPV", pct_label(st$npv))
  add("FPR (1 - TNR)", pct_label(st$fpr))
  add("FNR (1 - TPR)", pct_label(st$fnr))
  add("FDR (1 - PPV)", pct_label(st$fdr))
  add("FOR (1 - NPV)", pct_label(st$`for`))
  add("F1 score", pct_label(st$f1))
  add("MCC", st$mcc %||% "NA")
  add("Balanced accuracy", pct_label(st$balanced_accuracy))
  add("Jaccard (CSI)", pct_label(st$jaccard))
  add("DOR", st$dor)
  q <- quality_values(st)
  q <- q[!q %in% c("NA", "NA%")]
  for (nm in names(q)) add(nm, q[[nm]])
  vv <- vaf_values(st)
  if (!is.null(vv)) for (nm in names(vv)) add(paste("VAF:", nm), vv[[nm]])
  as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
}

# ===========================================================================
# Missing / found variant lists (was metrics.R)
# ===========================================================================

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
