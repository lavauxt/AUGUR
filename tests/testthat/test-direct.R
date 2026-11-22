library(testthat)

write_vcf <- function(rows, path = tempfile(fileext = ".vcf")) {
  writeLines(c("##fileformat=VCFv4.2",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", rows), path)
  path
}

test_that("resolve_vcf_list names, expands and validates", {
  a <- write_vcf("chr1\t100\t.\tA\tG\t50\tPASS\t.", file.path(tempdir(), "calls_a.vcf"))
  b <- write_vcf("chr1\t100\t.\tA\tG\t50\tPASS\t.", file.path(tempdir(), "calls_b.vcf"))
  # unnamed -> file name without extension
  r <- AUGUR:::resolve_vcf_list(c(a, b))
  expect_equal(names(r), c("calls_a", "calls_b"))
  # named -> kept
  r <- AUGUR:::resolve_vcf_list(c(dv = a, gatk = b))
  expect_equal(names(r), c("dv", "gatk"))
  expect_equal(unname(r), c(a, b))
  # glob pattern
  r <- AUGUR:::resolve_vcf_list(file.path(tempdir(), "calls_*.vcf"))
  expect_equal(sort(names(r)), c("calls_a", "calls_b"))
  # duplicated names are made unique
  r <- AUGUR:::resolve_vcf_list(c(x = a, x = b))
  expect_equal(anyDuplicated(names(r)), 0L)
  # list input is accepted
  r <- AUGUR:::resolve_vcf_list(list(dv = a))
  expect_equal(names(r), "dv")
})

test_that("resolve_vcf_list reports clear errors", {
  expect_error(AUGUR:::resolve_vcf_list(NULL), "empty")
  expect_error(AUGUR:::resolve_vcf_list(character()), "empty")
  expect_error(AUGUR:::resolve_vcf_list("/no/such/file.vcf"), "not found")
  expect_error(AUGUR:::resolve_vcf_list("/no/such/dir/*.vcf"), "No file matches")
})

test_that("vcf_stem strips VCF extensions", {
  expect_equal(AUGUR:::vcf_stem("dir/a.b.vcf.gz"), "a.b")
  expect_equal(AUGUR:::vcf_stem("x.VCF"), "x")
  expect_equal(AUGUR:::vcf_stem("x.bcf"), "x")
})

test_that("apply_overrides only replaces explicit values", {
  cfg <- AUGUR:::default_registry()
  out <- AUGUR:::apply_overrides(cfg, build = "GRC38", compare_vaf = FALSE)
  expect_equal(out$defaults$genome_build, "GRC38")
  expect_false(out$defaults$compare_vaf)
  expect_equal(out$defaults$bcftools_path, "bcftools")   # untouched
  d <- AUGUR:::resolve_defaults(out)
  expect_false(d$compare_vaf)
  expect_equal(d$genome_build, "GRC38")
})

test_that("a registry-free default config resolves", {
  d <- AUGUR:::resolve_defaults(AUGUR:::default_registry())
  expect_false(d$pr_curve)                       # PR chart is opt-in
  expect_equal(d$max_variant_rows, 5000)
  expect_equal(d$genome_build, "GRC37")
  expect_true(d$compare_vaf)
  expect_equal(d$vaf_field, "auto")
  expect_equal(d$bcftools_path, "bcftools")
})

test_that("augur() explains what is missing", {
  expect_error(augur(vcfs = "a.vcf"), "BOTH")
  expect_error(augur(reference = "r.vcf"), "BOTH")
  tmp <- tempfile(); dir.create(tmp)
  old <- setwd(tmp); on.exit(setwd(old), add = TRUE)
  expect_error(augur(config_path = "some/other/missing.yaml"), "Config file not found")
})

test_that("resolve_config_path falls back to the packaged inst/config.yaml", {
  packaged <- system.file("config.yaml", package = "AUGUR")
  expect_true(nzchar(packaged))
  tmp <- tempfile(); dir.create(tmp)
  old <- setwd(tmp); on.exit(setwd(old), add = TRUE)
  # nothing in the working directory -> the packaged default
  expect_message(p <- AUGUR:::resolve_config_path("config.yaml"), "packaged default")
  expect_equal(normalizePath(p), normalizePath(packaged))
  expect_equal(normalizePath(suppressMessages(AUGUR:::resolve_config_path(NULL))),
               normalizePath(packaged))
  # a ./config.yaml in the working directory wins
  writeLines("defaults: {}", "config.yaml")
  expect_equal(AUGUR:::resolve_config_path("config.yaml"), "config.yaml")
  # an explicit path that does not exist is an error (no silent fallback)
  expect_error(AUGUR:::resolve_config_path("elsewhere/config.yaml"), "not found")
  expect_error(AUGUR:::resolve_config_path("nope.yaml"), "not found")
})

test_that("augur(config_path = 'config.yaml') runs the packaged config from any directory", {
  tmp <- tempfile(); dir.create(tmp)
  old <- setwd(tmp); on.exit(setwd(old), add = TRUE)
  # the packaged config points at ./data, which does not exist here: the run
  # must get as far as looking for it (config found, no 'file not found')
  err <- tryCatch(suppressWarnings(suppressMessages(
    augur(config_path = "config.yaml"))), error = function(e) conditionMessage(e))
  expect_match(err, "Run directory not found")
})

test_that("augur() direct mode runs without YAML and without BED", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("DT")
  testthat::local_mocked_bindings(
    find_quarto = function() NULL,
    detect_latex_engine = function() NULL,
    .package = "AUGUR")
  ref <- write_vcf(c("chr1\t100\t.\tA\tG\t.\tPASS\t.",
                     "chr1\t200\t.\tC\tT\t.\tPASS\t.",
                     "chr1\t300\t.\tA\tAT\t.\tPASS\t."))
  v1 <- write_vcf(c("chr1\t100\t.\tA\tG\t60\tPASS\t.",
                    "chr1\t200\t.\tC\tT\t40\tPASS\t.",
                    "chr1\t900\t.\tG\tA\t10\tPASS\t."))
  v2 <- write_vcf(c("chr1\t100\t.\tA\tG\t55\tPASS\t.",
                    "chr1\t300\t.\tA\tAT\t35\tPASS\t."))
  out <- tempfile()
  res <- suppressMessages(suppressWarnings(
    augur(vcfs = c(callerA = v1, callerB = v2), reference = ref,
          results_dir = out, sample = "S1")))
  expect_s3_class(res, "augur_result")
  expect_equal(res$n_completed, 2L)
  callers <- res$results[[1L]]$callers
  expect_equal(vapply(callers, `[[`, "", "caller"), c("callerA", "callerB"))
  # no BED -> TN-based metrics are NA, the others are computed
  st <- callers[[1L]]$metrics$SNV$stats
  expect_equal(st$tp, 2L)
  expect_equal(st$fp, 1L)
  expect_equal(st$specificity, "NA")
  expect_equal(st$mcc, "NA")
  expect_equal(st$jaccard, sprintf("%.2f", 100 * 2 / 3))
  expect_true(file.exists(callers[[1L]]$report_tsv))
  expect_equal(callers[[1L]]$ref_vcf_path, ref)
  # complete missing / found lists are written next to the metrics
  tsv <- callers[[1L]]$variant_tsv
  miss <- utils::read.delim(tsv[["missing"]], stringsAsFactors = FALSE)
  found <- utils::read.delim(tsv[["found"]], stringsAsFactors = FALSE)
  expect_equal(miss$POS, 300L)                        # the INDEL the caller missed
  expect_equal(miss$Type, "INDEL")
  expect_equal(sort(found$POS), c(100L, 200L, 900L))
  expect_equal(found$Status[match(c(100L, 200L, 900L), found$POS)],
               c("TP", "TP", "FP"))
  # Quarto is mocked away: no HTML, but the run still completes
  expect_null(res$report$html)
})

test_that("prepare_intervals: BED is optional", {
  d <- tempfile(); dir.create(d)
  # nothing given, nothing found -> NULL (no error)
  expect_null(AUGUR:::prepare_intervals("S1", NULL, d, d, "x"))
  expect_null(AUGUR:::prepare_intervals("S1", "", d, d, "x"))
  # an explicit BED is returned as is
  f <- tempfile(fileext = ".bed"); writeLines("chr1\t1\t10", f)
  expect_equal(AUGUR:::prepare_intervals("S1", f, d, d, "x"), f)
  # a missing explicit BED is an error
  expect_error(AUGUR:::prepare_intervals("S1", "/no/such.bed", d, d, "x"), "not found")
  # a vector of BEDs is merged
  g <- tempfile(fileext = ".bed"); writeLines("chr1\t5\t30", g)
  out <- AUGUR:::prepare_intervals("S1", c(f, g), d, d, "x")
  expect_equal(AUGUR:::read_bed(out)$end, 30L)
  # per-sample auto-discovery still works
  dir.create(file.path(d, "S2"))
  writeLines("chr1\t1\t10", file.path(d, "S2", "S2.targets.genes"))
  expect_match(AUGUR:::prepare_intervals("S2", NULL, d, d, "x"), "S2.targets.genes$")
})

test_that("find_sample_vcf is safe with regex characters in sample names", {
  d <- tempfile(); dir.create(d)
  writeLines("x", file.path(d, "S.1+x.final.vcf"))
  writeLines("x", file.path(d, "SA1xx.final.vcf"))
  hit <- AUGUR:::find_sample_vcf(d, "S.1+x")
  expect_equal(basename(hit), "S.1+x.final.vcf")
  expect_null(AUGUR:::find_sample_vcf(d, "S.2"))
})

test_that("calculate_metrics works without a BED", {
  ref <- AUGUR:::empty_vcf(vcfR::read.vcfR(
    write_vcf("chr1\t100\t.\tA\tG\t.\tPASS\t."), verbose = FALSE))
  sam <- vcfR::read.vcfR(write_vcf("chr1\t100\t.\tA\tG\t.\tPASS\t."), verbose = FALSE)
  tsv <- tempfile(fileext = ".tsv"); file.create(tsv)
  AUGUR:::calculate_metrics("SNV", ref, sam, NULL, NULL, 0L, 1L, tsv)
  out <- readLines(tsv)
  expect_true(any(grepl("(no BED)", out, fixed = TRUE)))
  expect_true(any(grepl("# SPECIFICITY: NA%", out, fixed = TRUE)))
})

test_that("TN is not lost on genome-scale BEDs (no integer overflow)", {
  cmp <- list(expected = 3L, found = 3L, positive = 2L, missing = 1L, noise = 1L)
  st <- AUGUR:::concordance_stats(cmp, total_sites = 3.1e9)
  expect_equal(st$tn, 3.1e9 - 3)
  expect_false(is.na(st$specificity))
  expect_false(is.na(st$mcc_num))
})

test_that("cqi_cli direct mode forwards named VCFs, comparator and options", {
  got <- NULL
  testthat::local_mocked_bindings(
    augur = function(...) { got <<- list(...); invisible(NULL) },
    .package = "AUGUR")
  cqi_cli(c("--vcf", "a=x.vcf,y.vcf", "--ref", "truth.vcf", "--bed", "t.bed",
            "--out", "o", "--no-vaf", "--sample", "S9"))
  expect_equal(got$genes, "t.bed")
  expect_equal(unname(got$vcfs), c("x.vcf", "y.vcf"))
  expect_equal(names(got$vcfs), c("a", ""))
  expect_equal(got$reference, "truth.vcf")
  expect_equal(got$results_dir, "o")
  expect_false(got$compare_vaf)
  expect_equal(got$sample, "S9")
})
