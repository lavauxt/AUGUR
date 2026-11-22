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
