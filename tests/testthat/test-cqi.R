library(testthat)
library(AUGUR)

test_that("parse_tags reproduces the Python parser", {
  txt <- paste(
    "some line",
    "ID=CQI#TAG1#TAG2!extra",
    "other CQI#TAG3",
    sep = "\n"
  )
  expect_equal(AUGUR:::parse_tags(txt), c("TAG1", "TAG2", "TAG3"))
})

test_that("pct truncates like the legacy bc/awk pipeline", {
  expect_equal(AUGUR:::pct(1, 3), "33.33")
  expect_equal(AUGUR:::pct(2, 3), "66.66")
  expect_equal(AUGUR:::pct(0, 10), "0.00")
  expect_equal(AUGUR:::pct(5, 0), "0.00")
})

test_that("merge_bed_files merges overlapping intervals", {
  f1 <- tempfile(fileext = ".bed")
  f2 <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t100\t200", "chr1\t300\t400"), f1)
  writeLines(c("chr1\t150\t250"), f2)
  merged <- AUGUR:::merge_bed_files(c(f1, f2))
  expect_equal(nrow(merged), 2L)
  expect_equal(merged$start, c(100L, 300L))
  expect_equal(merged$end,   c(250L, 400L))
})

test_that("variant key comparison finds shared / missing / noise", {
  # Build two tiny vcfR objects from text
  ref_txt <- tempfile(fileext = ".vcf")
  sam_txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",
    "chr1\t200\t.\tA\tAT\t.\tPASS\t."
  ), ref_txt)
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",
    "chr1\t300\t.\tC\tT\t.\tPASS\t."
  ), sam_txt)

  ref <- vcfR::read.vcfR(ref_txt, verbose = FALSE)
  sam <- vcfR::read.vcfR(sam_txt, verbose = FALSE)
  cmp <- AUGUR:::compare_variant_sets(ref, sam)

  expect_equal(cmp$expected, 2L)
  expect_equal(cmp$found,    2L)
  expect_equal(cmp$positive, 1L)
  expect_equal(cmp$missing,  1L)
  expect_equal(cmp$noise,    1L)
})

test_that("reference_vcf resolves /STARK prefix correctly", {
  ref_data <- list(CQI = list(
    list(name = "A", VCF = "/STARK/db/A.vcf.gz"),
    list(name = "B", VCF = "/db/B.vcf.gz")
  ))
  expect_equal(AUGUR:::reference_vcf(ref_data, "A"), "/db/A.vcf.gz")
  expect_equal(AUGUR:::reference_vcf(ref_data, "B"), "/db/B.vcf.gz")
  expect_error(AUGUR:::reference_vcf(ref_data, "MISSING"), "not in list EXIT")
})

test_that("read_registry loads YAML registry", {
  y <- tempfile(fileext = ".yaml")
  writeLines(c(
    "CQI:",
    "  - name: A",
    "    VCF:  /STARK/db/A.vcf.gz",
    "  - name: B",
    "    VCF:  /db/B.vcf.gz"
  ), y)
  data <- AUGUR:::read_registry(y)
  expect_true("CQI" %in% names(data))
  expect_equal(length(data$CQI), 2L)
  expect_equal(data$CQI[[1]]$name, "A")
  expect_equal(AUGUR:::reference_vcf(data, "A"), "/db/A.vcf.gz")
})

test_that("read_registry rejects JSON (YAML only)", {
  j <- tempfile(fileext = ".json")
  writeLines(
    '{"CQI":[{"name":"A","VCF":"/db/A.vcf.gz"}]}',
    j
  )
  expect_error(AUGUR:::read_registry(j), "JSON is no longer supported")
})

test_that("read_registry errors on missing file", {
  expect_error(AUGUR:::read_registry("/nonexistent/path/REF.yaml"),
               "YAML registry not found")
})

test_that("bed_length sums end - start", {
  bed <- data.frame(chr = c("chr1", "chr1"),
                    start = c(100L, 300L),
                    end   = c(200L, 450L),
                    stringsAsFactors = FALSE)
  expect_equal(AUGUR:::bed_length(bed), 250)
  expect_equal(AUGUR:::bed_length(NULL), 0)
  expect_equal(AUGUR:::bed_length(data.frame()), 0)
})

test_that("normalize_chr handles chr prefix consistently", {
  expect_equal(AUGUR:::normalize_chr("chr1"), "1")
  expect_equal(AUGUR:::normalize_chr("CHR1"), "1")
  expect_equal(AUGUR:::normalize_chr("1", reference = "chr1"), "chr1")
  expect_equal(AUGUR:::normalize_chr("1", reference = "1"), "1")
})

test_that("is_pure_snp correctly classifies SNVs vs indels/MNPs", {
  txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",            # SNP -> TRUE
    "chr1\t200\t.\tA\tAT\t.\tPASS\t.",            # ins -> FALSE
    "chr1\t300\t.\tAT\tA\t.\tPASS\t.",            # del -> FALSE
    "chr1\t400\t.\tAT\tGC\t.\tPASS\t.",           # MNP -> FALSE
    "chr1\t500\t.\tA\tG,T\t.\tPASS\t."            # multi-allelic SNP -> TRUE
  ), txt)
  v <- vcfR::read.vcfR(txt, verbose = FALSE)
  expect_equal(AUGUR:::is_pure_snp(v), c(TRUE, FALSE, FALSE, FALSE, TRUE))
})

test_that("split_by_type separates SNVs from indels/MNPs", {
  txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",            # SNV
    "chr1\t200\t.\tA\tAT\t.\tPASS\t.",            # ins
    "chr1\t300\t.\tAT\tA\t.\tPASS\t.",            # del
    "chr1\t400\t.\tAT\tGC\t.\tPASS\t."            # MNP -> INDEL bucket
  ), txt)
  v <- vcfR::read.vcfR(txt, verbose = FALSE)
  s <- AUGUR:::split_by_type(v)
  expect_equal(AUGUR:::vcf_count(s$SNV), 1L)
  expect_equal(AUGUR:::vcf_count(s$INDEL), 3L)
})

test_that("filter_vcf_to_intervals restricts variants to BED regions", {
  txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",
    "chr1\t500\t.\tC\tT\t.\tPASS\t.",
    "chr1\t900\t.\tG\tA\t.\tPASS\t."
  ), txt)
  v <- vcfR::read.vcfR(txt, verbose = FALSE)
  bed <- data.frame(chr = "chr1", start = 50L, end = 200L,
                    stringsAsFactors = FALSE)
  f <- AUGUR:::filter_vcf_to_intervals(v, bed)
  expect_equal(AUGUR:::vcf_count(f), 1L)
  expect_equal(AUGUR:::variant_keys(f), "chr1:100:A:G")
})

test_that("filter_vcf_to_intervals is chr-prefix agnostic", {
  txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t100\t.\tA\tG\t.\tPASS\t.",
    "1\t500\t.\tC\tT\t.\tPASS\t."
  ), txt)
  v <- vcfR::read.vcfR(txt, verbose = FALSE)
  bed_chr <- data.frame(chr = "chr1", start = 50L, end = 200L,
                        stringsAsFactors = FALSE)
  f <- AUGUR:::filter_vcf_to_intervals(v, bed_chr)
  expect_equal(AUGUR:::vcf_count(f), 1L)
})

test_that("calculate_metrics writes expected lines and returns comparison", {
  ref_txt <- tempfile(fileext = ".vcf")
  sam_txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t."
  ), ref_txt)
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",
    "chr1\t150\t.\tC\tT\t.\tPASS\t."
  ), sam_txt)
  ref <- vcfR::read.vcfR(ref_txt, verbose = FALSE)
  sam <- vcfR::read.vcfR(sam_txt, verbose = FALSE)
  bed <- data.frame(chr = "chr1", start = 50L, end = 1000L,
                    stringsAsFactors = FALSE)
  tsv <- tempfile(fileext = ".tsv")
  file.create(tsv)
  cmp <- AUGUR:::calculate_metrics("SNV", ref, sam, bed, 1L, 2L, tsv)
  out <- readLines(tsv)
  expect_true(any(grepl("Number of variants VCF REF: 1", out, fixed = TRUE)))
  expect_true(any(grepl("Number of variants VCF INPUT: 2", out, fixed = TRUE)))
  expect_true(any(grepl("# TYPES:       SNV", out, fixed = TRUE)))
  expect_true(any(grepl("# POSITIVE:    1", out, fixed = TRUE)))
  expect_true(any(grepl("# NOISE:       1", out, fixed = TRUE)))
  expect_true(any(grepl("# SENSITIVITY: 100.00%", out, fixed = TRUE)))
  expect_equal(cmp$positive, 1L)
  expect_equal(cmp$noise, 1L)
})

test_that("subset_vcf_by_keys keeps only listed variants", {
  txt <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\t.",
    "chr1\t200\t.\tC\tT\t.\tPASS\t.",
    "chr1\t300\t.\tG\tA\t.\tPASS\t."
  ), txt)
  v <- vcfR::read.vcfR(txt, verbose = FALSE)
  sub <- AUGUR:::subset_vcf_by_keys(v, c("chr1:200:C:T"))
  expect_equal(AUGUR:::vcf_count(sub), 1L)
  empty <- AUGUR:::subset_vcf_by_keys(v, character(0L))
  expect_equal(AUGUR:::vcf_count(empty), 0L)
})

test_that("cqi_cli prints help and release note", {
  expect_output(cqi_cli(c("--help")), "AUGUR 1.4.1")
  expect_output(cqi_cli(c("--release")), "AUGUR 1.4.1")
  expect_error(cqi_cli(c()), "No run directory specified")
})

test_that("run_cqi errors on missing registry and missing run dir", {
  # nonexistent registry path -> registry error fires first
  expect_error(run_cqi(tempdir(), json = tempfile(fileext = ".yaml")),
               "No YAML registry found")
  # With a valid (existing) registry arg, the missing run_dir check fires
  ex_yaml <- system.file("extdata", "config.yaml", package = "AUGUR")
  expect_error(run_cqi(tempfile(), json = ex_yaml), "Run directory not found")
})

test_that("config.yaml ships with the package", {
  ex <- system.file("extdata", "config.yaml", package = "AUGUR")
  expect_true(nzchar(ex))
  expect_true(file.exists(ex))
  data <- AUGUR:::read_registry(ex)
  expect_true("references" %in% names(data))
  expect_gt(length(data$references), 0L)
})

test_that("normalise_combine_groups builds caller groups", {
  callers <- c("default", "gatk", "deepvariant")
  # NULL -> no groups
  expect_equal(AUGUR:::normalise_combine_groups(NULL, callers), list())
  # bare character vector = one group, label = names joined by " + "
  g <- AUGUR:::normalise_combine_groups(c("default", "gatk"), callers)
  expect_equal(length(g), 1L)
  expect_equal(g[[1]]$name, "default + gatk")
  expect_equal(g[[1]]$callers, c("default", "gatk"))
  # named list group; unknown callers dropped; members claimed by an
  # earlier group are not repeated (the leftover member still groups)
  g2 <- AUGUR:::normalise_combine_groups(
    list(list(name = "DV+GATK", callers = c("deepvariant", "gatk", "nosuch")),
         c("gatk", "default")), callers)
  expect_equal(length(g2), 2L)
  expect_equal(g2[[1]]$name, "DV+GATK")
  expect_equal(g2[[1]]$callers, c("deepvariant", "gatk"))
  expect_equal(g2[[2]]$callers, "default")
  # a group whose callers are all unknown / taken disappears
  g3 <- AUGUR:::normalise_combine_groups(
    list(c("nosuch"), c("default")), callers)
  expect_equal(length(g3), 1L)
  expect_equal(g3[[1]]$callers, "default")
})

test_that("resolve_defaults passes combine_callers through", {
  cfg <- list(defaults = list(
    genome_build = "GRC37",
    combine_callers = list(c("default", "gatk"))
  ))
  d <- AUGUR:::resolve_defaults(cfg)
  expect_equal(d$combine_callers, list(c("default", "gatk")))
  expect_null(AUGUR:::resolve_defaults(list(defaults = list()))$combine_callers)
})

test_that("concordance_stats computes TP/FN/FP, precision, recall, F1", {
  cmp <- list(expected = 3L, found = 3L, positive = 2L,
              missing = 1L, noise = 1L)
  st <- AUGUR:::concordance_stats(cmp)
  expect_equal(st$tp, 2L)
  expect_equal(st$fn, 1L)
  expect_equal(st$fp, 1L)
  expect_equal(st$precision, "66.67")
  expect_equal(st$recall, "66.67")
  expect_equal(st$f1, "66.67")
})

test_that("concordance_stats handles zero denominators", {
  cmp <- list(expected = 0L, found = 0L, positive = 0L,
              missing = 0L, noise = 0L)
  st <- AUGUR:::concordance_stats(cmp)
  expect_equal(st$precision, "NA")
  expect_equal(st$recall, "NA")
  expect_equal(st$f1, "NA")
})

test_that("draw_venn2 writes a non-empty PDF", {
  out <- tempfile(fileext = ".pdf")
  res <- AUGUR:::draw_venn2(
    counts = list(ref_only = 3, shared = 5, sam_only = 2),
    labels = c("Reference VCF", "Sample VCF"),
    out_file = out, title = "test venn"
  )
  expect_equal(normalizePath(res), normalizePath(out))
  expect_true(file.exists(out))
  expect_gt(file.size(out), 500)
})

test_that("draw_genome_plot writes a non-empty PDF", {
  out <- tempfile(fileext = ".pdf")
  res <- AUGUR:::draw_genome_plot(
    ref_keys = c("chr1:100:A:G", "chr2:500:CA:C"),
    sam_keys = c("chr1:100:A:G", "chr1:900:T:A"),
    out_file = out, title = "test genome plot"
  )
  expect_equal(normalizePath(res), normalizePath(out))
  expect_true(file.exists(out))
  expect_gt(file.size(out), 500)
})

test_that("draw_genome_plot handles empty input gracefully", {
  out <- tempfile(fileext = ".pdf")
  res <- AUGUR:::draw_genome_plot(character(), character(), out)
  expect_true(file.exists(out))
  expect_gt(file.size(out), 300)
})

test_that("write_graphs produces Venn PDFs, genome plot and summary", {
  mk <- function(pos, ref, alt) {
    txt <- tempfile(fileext = ".vcf")
    writeLines(c(
      "##fileformat=VCFv4.2",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
      sprintf("chr1\t%d\t.\t%s\t%s\t.\tPASS\t.", pos, ref, alt)
    ), txt)
    vcfR::read.vcfR(txt, verbose = FALSE)
  }
  ref_split <- list(
    SNV   = mk(100, "A", "G"),
    INDEL = mk(200, "A", "AT")
  )
  sam_split <- list(
    SNV   = mk(100, "A", "G"),
    INDEL = mk(300, "AT", "A")
  )
  out_dir <- tempfile()
  dir.create(out_dir)
  made <- AUGUR:::write_graphs(ref_split, sam_split, out_dir, "S1", "TAG1")

  expect_true(file.exists(file.path(out_dir, "venn.SNV.pdf")))
  expect_true(file.exists(file.path(out_dir, "venn.INDEL.pdf")))
  expect_true(file.exists(file.path(out_dir, "genome_plot.pdf")))
  expect_true(file.exists(file.path(out_dir, "compare_summary.txt")))
  expect_equal(sort(basename(made)),
               sort(c("venn.SNV.pdf", "venn.INDEL.pdf", "genome_plot.pdf")))

  lines <- readLines(file.path(out_dir, "compare_summary.txt"))
  # SNV block: TP=1 FN=0 FP=0 -> P/R/F1 = 100.00
  expect_true(any(grepl("True positives:  1", lines, fixed = TRUE)))
  expect_true(any(grepl("Precision:       100.00", lines, fixed = TRUE)))
  expect_true(any(grepl("Recall:          100.00", lines, fixed = TRUE)))
  expect_true(any(grepl("F1 score:        100.00", lines, fixed = TRUE)))
  # INDEL block: TP=0 FN=1 FP=1 -> P/R/F1 = 0.00
  expect_true(any(grepl("True positives:  0", lines, fixed = TRUE)))
  expect_true(any(grepl("False negatives: 1", lines, fixed = TRUE)))
  expect_true(any(grepl("False positives: 1", lines, fixed = TRUE)))
  expect_true(any(grepl("Precision:       0.00", lines, fixed = TRUE)))
  expect_true(any(grepl("F1 score:        0.00", lines, fixed = TRUE)))
})

test_that("no vcftoolz symbols remain in the package", {
  ns <- readLines(system.file("NAMESPACE", package = "AUGUR"))
  expect_false(any(grepl("vcftoolz", ns)))
  expect_false("vcftoolz_available" %in% getNamespaceExports("AUGUR"))
})
