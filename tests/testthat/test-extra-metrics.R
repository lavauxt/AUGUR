library(testthat)

# Build a vcfR object from rows of c(chrom, pos, ref, alt, qual, gt_format,
# gt_value). A sample column is added only when `with_sample = TRUE`.
mk_vcf <- function(rows, with_sample = FALSE, info = NULL) {
  hdr <- c("##fileformat=VCFv4.2",
           paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                  if (with_sample) "\tFORMAT\tS1" else ""))
  body <- vapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    inf <- if (is.null(info)) "." else info[[i]]
    line <- sprintf("%s\t%s\t.\t%s\t%s\t%s\tPASS\t%s",
                    r[1], r[2], r[3], r[4], r[5], inf)
    if (with_sample) line <- paste0(line, "\t", r[6], "\t", r[7])
    line
  }, character(1L))
  f <- tempfile(fileext = ".vcf")
  writeLines(c(hdr, body), f)
  vcfR::read.vcfR(f, verbose = FALSE)
}

test_that("extra_rates computes MCC, balanced accuracy and Jaccard", {
  xr <- AUGUR:::extra_rates(tp = 2, fn = 1, fp = 1, tn = 96)
  expect_equal(xr$mcc, (2 * 96 - 1 * 1) / sqrt(3 * 3 * 97 * 97))
  expect_equal(xr$jaccard, 50)
  expect_equal(xr$balanced_accuracy, 100 * (2 / 3 + 96 / 97) / 2)
})

test_that("extra_rates degrades gracefully without TN or without calls", {
  xr <- AUGUR:::extra_rates(tp = 2, fn = 1, fp = 1, tn = NA)
  expect_true(is.na(xr$mcc))
  expect_true(is.na(xr$balanced_accuracy))
  expect_equal(xr$jaccard, 50)
  xr0 <- AUGUR:::extra_rates(0, 0, 0, 10)
  expect_true(is.na(xr0$mcc))
  expect_true(is.na(xr0$jaccard))
})

test_that("concordance_stats exposes the new count-derived metrics", {
  cmp <- list(expected = 3L, found = 3L, positive = 2L, missing = 1L, noise = 1L)
  st <- AUGUR:::concordance_stats(cmp, total_sites = 100L)
  expect_equal(st$tn, 97L)
  expect_equal(st$jaccard, "50.00")
  expect_equal(st$mcc, sprintf("%.4f", st$mcc_num))
  expect_false(is.na(st$mcc_num))
  st_no_bed <- AUGUR:::concordance_stats(cmp)
  expect_equal(st_no_bed$mcc, "NA")
  expect_equal(st_no_bed$jaccard, "50.00")
})

test_that("titv_counts counts transitions and transversions of SNVs only", {
  v <- mk_vcf(list(
    c("chr1", 1, "A", "G", "."),    # Ti
    c("chr1", 2, "A", "C", "."),    # Tv
    c("chr1", 3, "C", "T", "."),    # Ti
    c("chr1", 4, "G", "T", "."),    # Tv
    c("chr1", 5, "A", "AT", "."),   # indel: ignored
    c("chr1", 6, "A", "G,T", ".")   # multi-allelic: 1 Ti + 1 Tv
  ))
  cnt <- AUGUR:::titv_counts(v)
  expect_equal(unname(cnt[["ti"]]), 3)
  expect_equal(unname(cnt[["tv"]]), 3)
  expect_equal(AUGUR:::titv_ratio(cnt), 1)
  expect_true(is.na(AUGUR:::titv_ratio(c(ti = 4L, tv = 0L))))
})

test_that("pr_sweep gives the step-wise average precision", {
  ref <- c("chr1:1:A:G", "chr1:3:A:G", "chr1:4:A:G")
  sam <- mk_vcf(list(
    c("chr1", 1, "A", "G", 50),     # TP
    c("chr1", 2, "A", "G", 40),     # FP
    c("chr1", 3, "A", "G", 30)      # TP
  ))
  pr <- AUGUR:::pr_sweep(sam, ref)
  expect_equal(pr$threshold, c(50, 40, 30))
  expect_equal(pr$recall, c(1 / 3, 1 / 3, 2 / 3))
  expect_equal(pr$precision, c(1, 1 / 2, 2 / 3))
  expect_equal(pr$auprc, 1 / 3 * 1 + 0 + 1 / 3 * 2 / 3)
  expect_true(pr$complete)
  expect_equal(AUGUR:::auprc_value(sam, ref), pr$auprc)
})

test_that("pr_sweep never splits tied QUAL values", {
  ref <- c("chr1:1:A:G")
  sam <- mk_vcf(list(
    c("chr1", 1, "A", "G", 30),
    c("chr1", 2, "A", "G", 30),
    c("chr1", 3, "A", "G", 10)
  ))
  pr <- AUGUR:::pr_sweep(sam, ref)
  expect_equal(pr$threshold, c(30, 10))
  expect_equal(pr$precision, c(1 / 2, 1 / 3))
})

test_that("AUPRC is NA when QUAL is missing or constant", {
  ref <- c("chr1:1:A:G")
  no_qual <- mk_vcf(list(c("chr1", 1, "A", "G", ".")))
  expect_null(AUGUR:::pr_sweep(no_qual, ref))
  expect_true(is.na(AUGUR:::auprc_value(no_qual, ref)))
  const <- mk_vcf(list(c("chr1", 1, "A", "G", 20), c("chr1", 2, "A", "G", 20)))
  expect_true(is.na(AUGUR:::auprc_value(const, ref)))
  partial <- mk_vcf(list(c("chr1", 1, "A", "G", 20), c("chr1", 2, "A", "G", ".")))
  expect_false(AUGUR:::pr_sweep(partial, ref)$complete)
  expect_true(is.na(AUGUR:::auprc_value(partial, ref)))
})

test_that("normalise_gt ignores phase and allele order", {
  expect_equal(AUGUR:::normalise_gt(c("0|1", "1|0", "0/1", "1/1", "1")),
               c("0/1", "0/1", "0/1", "1/1", "1"))
  expect_true(is.na(AUGUR:::normalise_gt("./.")))
  expect_true(is.na(AUGUR:::normalise_gt(NA_character_)))
})

test_that("gt_concordance_counts compares genotypes on shared variants", {
  ref <- mk_vcf(list(
    c("chr1", 1, "A", "G", ".", "GT", "0/1"),
    c("chr1", 2, "A", "G", ".", "GT", "1/1"),
    c("chr1", 3, "A", "G", ".", "GT", "0/1")), with_sample = TRUE)
  sam <- mk_vcf(list(
    c("chr1", 1, "A", "G", ".", "GT", "1|0"),   # same genotype, phased
    c("chr1", 2, "A", "G", ".", "GT", "0/1"),   # het called as ... discordant
    c("chr1", 9, "A", "G", ".", "GT", "0/1")),  # not shared
    with_sample = TRUE)
  gt <- AUGUR:::gt_concordance_counts(ref, sam)
  expect_equal(gt$n, 2L)
  expect_equal(gt$concordant, 1L)
})

test_that("gt_concordance_counts returns n = 0 without genotype columns", {
  ref <- mk_vcf(list(c("chr1", 1, "A", "G", ".")))
  sam <- mk_vcf(list(c("chr1", 1, "A", "G", ".")))
  expect_equal(AUGUR:::gt_concordance_counts(ref, sam)$n, 0L)
})

test_that("VAF comparison runs when both VCFs have a VAF (different fields)", {
  ref <- mk_vcf(list(
    c("chr1", 1, "A", "G", ".", "GT:AF", "0/1:0.5"),
    c("chr1", 2, "A", "G", ".", "GT:AF", "0/1:0.25"),
    c("chr1", 3, "A", "G", ".", "GT:AF", "1/1:1.0")), with_sample = TRUE)
  sam <- mk_vcf(list(
    c("chr1", 1, "A", "G", ".", "GT:AD", "0/1:50,50"),
    c("chr1", 2, "A", "G", ".", "GT:AD", "0/1:70,30"),
    c("chr1", 3, "A", "G", ".", "GT:AD", "1/1:0,10")), with_sample = TRUE)
  v <- AUGUR:::vaf_stats(AUGUR:::vaf_pairs(ref, sam, "auto"))
  expect_true(v$available)
  expect_equal(v$n, 3L)
  expect_equal(v$ref_source, "FORMAT:AF")
  expect_equal(v$sam_source, "FORMAT:AD")
  expect_equal(v$mae, 0.05 / 3, tolerance = 1e-8)
  expect_equal(v$bias, 0.05 / 3, tolerance = 1e-8)
  expect_gt(v$pearson, 0.99)
  expect_gt(v$ccc, 0.95)
})

test_that("VAF comparison is skipped when one side has no VAF", {
  ref <- mk_vcf(list(c("chr1", 1, "A", "G", ".")))
  sam <- mk_vcf(list(c("chr1", 1, "A", "G", ".", "GT:AF", "0/1:0.5")),
                with_sample = TRUE)
  p <- AUGUR:::vaf_pairs(ref, sam, "auto")
  expect_false(p$available)
  expect_match(p$reason, "reference")
  expect_false(AUGUR:::vaf_stats(p)$available)
  expect_null(AUGUR:::vaf_values(list(vaf = AUGUR:::vaf_stats(p))))
})

test_that("VAF comparison honours explicit fields, INFO fields and percentages", {
  ref <- mk_vcf(list(c("chr1", 1, "A", "G", ".")), info = list("VAF=0.40;DP=30"))
  sam <- mk_vcf(list(c("chr1", 1, "A", "G", ".", "GT:FREQ", "0/1:45%")),
                with_sample = TRUE)
  p <- AUGUR:::vaf_pairs(ref, sam, "auto")
  expect_true(p$available)
  expect_equal(p$ref_source, "INFO:VAF")
  expect_equal(p$sam_source, "FORMAT:FREQ")
  expect_equal(p$y, 0.45)
  # per-VCF explicit names
  p2 <- AUGUR:::vaf_pairs(ref, sam, list(sample = "FORMAT:FREQ", reference = "INFO:VAF"))
  expect_true(p2$available)
  # a wrong explicit name means "not available", not an error
  p3 <- AUGUR:::vaf_pairs(ref, sam, "NOPE")
  expect_false(p3$available)
})

test_that("vcf_extras honours compare_vaf = FALSE", {
  ref <- mk_vcf(list(c("chr1", 1, "A", "G", ".", "GT:AF", "0/1:0.5")),
                with_sample = TRUE)
  sam <- mk_vcf(list(c("chr1", 1, "A", "G", ".", "GT:AF", "0/1:0.5")),
                with_sample = TRUE)
  on  <- AUGUR:::vcf_extras(ref, sam, list(enabled = TRUE, field = "auto"))
  off <- AUGUR:::vcf_extras(ref, sam, list(enabled = FALSE, field = "auto"))
  expect_true(on$vaf$available)
  expect_false(off$vaf$available)
})

test_that("resolve_defaults carries compare_vaf and vaf_field", {
  d <- AUGUR:::resolve_defaults(list(defaults = list()))
  expect_true(d$compare_vaf)
  expect_equal(d$vaf_field, "auto")
  d2 <- AUGUR:::resolve_defaults(list(defaults = list(compare_vaf = FALSE,
                                                      vaf_field = "AF")))
  expect_false(d2$compare_vaf)
  expect_equal(d2$vaf_field, "AF")
  expect_false(AUGUR:::vaf_opts_from_defaults(d2)$enabled)
})

test_that("pool_variant_stats pools counts once and sums the extras", {
  ref_snv <- mk_vcf(list(c("chr1", 1, "A", "G", "."), c("chr1", 2, "A", "C", ".")))
  sam_snv <- mk_vcf(list(c("chr1", 1, "A", "G", 50), c("chr1", 5, "C", "T", 10)))
  ref_ind <- mk_vcf(list(c("chr1", 10, "A", "AT", ".")))
  sam_ind <- mk_vcf(list(c("chr1", 10, "A", "AT", 40)))
  mk_m <- function(r, s) {
    cmp <- AUGUR:::compare_variant_sets(r, s)
    list(cmp = cmp, ref_vcf = r, sam_vcf = s,
         stats = AUGUR:::concordance_stats_full(cmp, total_sites = 1000L,
                                                ref_vcf = r, sam_vcf = s))
  }
  pooled <- AUGUR:::pool_variant_stats(list(SNV = mk_m(ref_snv, sam_snv),
                                            INDEL = mk_m(ref_ind, sam_ind)))
  expect_equal(pooled$cmp$expected, 3L)
  expect_equal(pooled$cmp$positive, 2L)
  # TN = BED length - pooled EXPECTED (not summed across types)
  expect_equal(pooled$stats$tn, 997L)
  # Ti/Tv pooled over the SNV records only: sample = A>G (Ti) + C>T (Ti)
  expect_equal(unname(pooled$stats$extras$titv$sample[["ti"]]), 2)
})

test_that("aggregate_metrics does not double count the negative class", {
  mk_entry <- function(expected, tp, fn, fp) {
    cmp <- list(expected = expected, found = tp + fp, positive = tp,
                missing = fn, noise = fp)
    list(caller = "c", cmp = cmp,
         stats = AUGUR:::concordance_stats(cmp, total_sites = 1000L),
         raw_ref_n = expected, raw_sam_n = tp + fp,
         filtered_ref_n = expected, filtered_sam_n = tp + fp)
  }
  agg <- AUGUR:::aggregate_metrics(list(SNV = mk_entry(3L, 2L, 1L, 1L),
                                        INDEL = mk_entry(2L, 2L, 0L, 0L)))
  expect_equal(agg$expected, 5L)
  expect_equal(agg$tn, 995L)
  expect_false(is.na(agg$mcc_num))
})

test_that("calculate_metrics writes the new metric lines", {
  ref <- mk_vcf(list(c("chr1", 100, "A", "G", 30)))
  sam <- mk_vcf(list(c("chr1", 100, "A", "G", 30), c("chr1", 150, "C", "A", 20)))
  bed <- data.frame(chr = "chr1", start = 50L, end = 1000L, stringsAsFactors = FALSE)
  tsv <- tempfile(fileext = ".tsv"); file.create(tsv)
  AUGUR:::calculate_metrics("SNV", ref, sam, bed, "x.bed", 1L, 2L, tsv)
  out <- readLines(tsv)
  expect_true(any(grepl("# MCC:", out, fixed = TRUE)))
  expect_true(any(grepl("# JACCARD:", out, fixed = TRUE)))
  expect_true(any(grepl("# BAL. ACC.:", out, fixed = TRUE)))
  expect_true(any(grepl("TI/TV SAMPLE", out, fixed = TRUE)))
  expect_false(any(grepl("VAF", out, fixed = TRUE)))   # optional: absent here
})

test_that("quality and VAF tables are optional", {
  cmp <- list(expected = 1L, found = 1L, positive = 1L, missing = 0L, noise = 0L)
  st <- AUGUR:::attach_extras(AUGUR:::concordance_stats(cmp, 100L), NULL)
  expect_null(AUGUR:::quality_table_from_stats(st))
  expect_null(AUGUR:::vaf_table_from_stats(st))
})

test_that("ROC code is gone, PR and VAF drawers exist", {
  ns <- asNamespace("AUGUR")
  expect_false(exists("draw_roc_curve", envir = ns, inherits = FALSE))
  expect_false(exists("plotly_roc_curve", envir = ns, inherits = FALSE))
  expect_true(exists("draw_pr_curve", envir = ns, inherits = FALSE))
  expect_true(exists("draw_vaf_scatter", envir = ns, inherits = FALSE))
})

test_that("draw_pr_curve and draw_vaf_scatter write PDFs", {
  ref <- c("chr1:1:A:G", "chr1:3:A:G")
  sam <- mk_vcf(list(c("chr1", 1, "A", "G", 50), c("chr1", 2, "A", "G", 40)))
  out <- tempfile(fileext = ".pdf")
  AUGUR:::draw_pr_curve(sam, ref, out_file = out, title = "t")
  expect_gt(file.size(out), 500)

  vaf <- list(available = TRUE, x = c(0.1, 0.5), y = c(0.12, 0.48),
              keys = c("a", "b"), n = 2L, ref_source = "FORMAT:AF",
              sam_source = "FORMAT:AF", pearson = 1, ccc = 0.99, mae = 0.02)
  out2 <- tempfile(fileext = ".pdf")
  AUGUR:::draw_vaf_scatter(vaf, out_file = out2)
  expect_gt(file.size(out2), 500)
  expect_null(AUGUR:::draw_vaf_scatter(list(available = FALSE)))
})
