library(testthat)

write_vcf <- function(rows, with_sample = FALSE) {
  hdr <- paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                if (with_sample) "\tFORMAT\tS1" else "")
  f <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2", hdr, rows), f)
  vcfR::read.vcfR(f, verbose = FALSE)
}

test_that("chrom_rank sorts contigs naturally", {
  chr <- c("chr10", "chr2", "chrX", "chr1", "chrM", "chrUn_1", "chrY", "chr22")
  ord <- chr[order(AUGUR:::chrom_rank(chr), chr)]
  expect_equal(ord, c("chr1", "chr2", "chr10", "chr22", "chrX", "chrY", "chrM", "chrUn_1"))
  expect_equal(AUGUR:::chrom_rank(c("1", "chr1")), c(1L, 1L))
})

mk_metrics <- function() {
  # rows carry FORMAT + sample columns, so FORMAT / SAMPLE are exercised too
  g <- "\tGT\t0/1"
  ref_snv <- write_vcf(paste0(c("chr1\t100\t.\tA\tG\t50\tPASS\tDP=10",
                               "chr1\t200\t.\tC\tT\t40\tPASS\tDP=20",
                               "chr2\t50\t.\tG\tA\t30\tPASS\tDP=30"), g),
                       with_sample = TRUE)
  sam_snv <- write_vcf(paste0(c("chr1\t100\t.\tA\tG\t60\tPASS\tDP=11",
                               "chr1\t900\t.\tT\tC\t10\tLowQual\tDP=2"), g),
                       with_sample = TRUE)
  ref_ind <- write_vcf(paste0("chr1\t300\t.\tA\tAT\t45\tPASS\t.", g),
                       with_sample = TRUE)
  list(SNV = list(ref_vcf = ref_snv, sam_vcf = sam_snv),
       INDEL = list(ref_vcf = ref_ind, sam_vcf = AUGUR:::empty_vcf(ref_ind)))
}

test_that("variant_lists returns the missing (FN) and found (TP + FP) variants", {
  m <- mk_metrics()
  vl <- AUGUR:::variant_lists(m)

  miss <- vl$missing
  # reference-only: chr1:200 (SNV), chr1:300 (INDEL), chr2:50 (SNV), natural order
  expect_equal(paste0(miss$CHROM, ":", miss$POS), c("chr1:200", "chr1:300", "chr2:50"))
  expect_equal(miss$Type, c("SNV", "INDEL", "SNV"))
  expect_true(all(c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO") %in% names(miss)))
  expect_false("Status" %in% names(miss))
  expect_equal(miss$INFO[1L], "DP=20")

  found <- vl$found
  expect_equal(found$POS, c(100L, 900L))
  expect_equal(found$Status, c("TP", "FP"))
  expect_equal(found$FILTER, c("PASS", "LowQual"))
  expect_equal(names(found)[1:2], c("Status", "Type"))
  # genotype columns are carried over from the VCF
  expect_equal(found$FORMAT, c("GT", "GT"))
  expect_equal(found$SAMPLE, c("0/1", "0/1"))
})

test_that("variant_lists is NULL-safe when a list is empty", {
  v <- write_vcf("chr1\t1\t.\tA\tG\t.\tPASS\t.")
  m <- list(SNV = list(ref_vcf = v, sam_vcf = v),
            INDEL = list(ref_vcf = AUGUR:::empty_vcf(v), sam_vcf = AUGUR:::empty_vcf(v)))
  vl <- AUGUR:::variant_lists(m)
  expect_null(vl$missing)                       # everything was found
  expect_equal(nrow(vl$found), 1L)
  expect_equal(AUGUR:::variant_display(NULL)$total, 0L)
  expect_null(AUGUR:::variant_display(NULL)$table)
})

test_that("variant_display caps rows, shortens INFO and builds filter factors", {
  df <- data.frame(Status = rep(c("TP", "FP"), 3), Type = "SNV",
                   CHROM = "chr1", POS = 1:6, ID = ".", REF = "A", ALT = "G",
                   QUAL = "50", FILTER = "PASS",
                   INFO = strrep("x", 500), stringsAsFactors = FALSE)
  d <- AUGUR:::variant_display(df, max_rows = 4L, info_max = 50L)
  expect_equal(d$total, 6L)
  expect_equal(d$shown, 4L)
  expect_equal(nrow(d$table), 4L)
  expect_equal(nchar(d$table$INFO[1L]), 50L)
  expect_true(is.factor(d$table$Status))
  # 0 / NA / Inf mean "no cap"
  expect_equal(AUGUR:::variant_display(df, 0)$shown, 6L)
  expect_equal(AUGUR:::variant_display(df, NA)$shown, 6L)
  expect_equal(AUGUR:::variant_display(df, Inf)$shown, 6L)
})

test_that("write_variant_tsv keeps the complete, untruncated lists", {
  m <- mk_metrics()
  vl <- AUGUR:::variant_lists(m)
  out <- tempfile()
  files <- AUGUR:::write_variant_tsv(vl, out, "callerX")
  expect_named(files, c("missing", "found"))
  expect_true(all(file.exists(files)))
  expect_match(basename(files[["missing"]]), "^missing_variants\\.callerX\\.tsv$")
  miss <- utils::read.delim(files[["missing"]], stringsAsFactors = FALSE)
  expect_equal(nrow(miss), 3L)
  # an empty list still gives a valid file with the VCF header
  v <- write_vcf("chr1\t1\t.\tA\tG\t.\tPASS\t.")
  empty <- AUGUR:::write_variant_tsv(
    AUGUR:::variant_lists(list(SNV = list(ref_vcf = v, sam_vcf = v))), tempfile(), "c")
  hdr <- readLines(empty[["missing"]], n = 1L)
  expect_match(hdr, "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", fixed = TRUE)
})

test_that("dt_variants builds a filterable DT table", {
  skip_if_not_installed("DT")
  df <- AUGUR:::variant_display(AUGUR:::variant_lists(mk_metrics())$found)$table
  w <- AUGUR:::dt_variants(df)
  expect_s3_class(w, "datatables")
  expect_equal(w$x$filter, "top")
})

test_that("every table has a 'how to read' guide", {
  keys <- c("metrics", "stats", "metrics_all", "stats_all", "quality", "vaf",
            "compare", "missing", "found", "methods_inputs", "methods_settings")
  expect_true(all(keys %in% names(AUGUR:::.HELP)))
  for (k in keys) {
    expect_gt(length(AUGUR:::.HELP[[k]]), 0L)
    node <- AUGUR:::help_node(k)
    expect_equal(node$type, "obj")
    expect_match(as.character(node$obj), "How to read this table", fixed = TRUE)
  }
  expect_null(AUGUR:::help_node("unknown-key"))
})

test_that("table_block gives title + help + note + DT, or nothing", {
  skip_if_not_installed("DT")
  tab <- data.frame(A = "1", B = "2")
  nodes <- AUGUR:::table_block("Title", tab, help = "metrics", note = "n")
  expect_equal(vapply(nodes, `[[`, "", "type"), c("md", "obj", "md", "obj"))
  expect_match(nodes[[1L]]$text, "**Title**", fixed = TRUE)
  expect_equal(length(AUGUR:::table_block("T", tab)), 2L)   # title + DT
  expect_equal(length(AUGUR:::table_block("T", NULL, help = "metrics")), 0L)
  expect_equal(length(AUGUR:::table_block("T", tab[0, ], help = "metrics")), 0L)
})

test_that("the precision-recall chart is opt-in", {
  mk <- function(rows) write_vcf(rows)
  ref <- list(SNV = mk(c("chr1\t100\t.\tA\tG\t.\tPASS\t.", "chr1\t200\t.\tC\tT\t.\tPASS\t.")),
              INDEL = mk("chr1\t300\t.\tA\tAT\t.\tPASS\t."))
  sam <- list(SNV = mk(c("chr1\t100\t.\tA\tG\t60\tPASS\t.", "chr1\t900\t.\tT\tC\t10\tPASS\t.")),
              INDEL = mk("chr1\t300\t.\tA\tAT\t40\tPASS\t."))
  off <- tempfile(); on <- tempfile()
  AUGUR:::write_graphs(ref, sam, off, "S", "T")
  AUGUR:::write_graphs(ref, sam, on, "S", "T", pr_curve = TRUE)
  expect_false(any(grepl("^pr\\.", list.files(off))))
  expect_true(file.exists(file.path(on, "pr.SNV.default.pdf")))
})

test_that("the HTML layout is fixed-width (no responsive reflow)", {
  css <- AUGUR:::.QMD_HEAD
  expect_match(css, "--page-width: 1280px", fixed = TRUE)
  expect_false(grepl("@media", css, fixed = TRUE))
  expect_false(grepl("auto-fit", css, fixed = TRUE))
  expect_match(AUGUR:::.QMD_TEMPLATE, "page-layout: custom", fixed = TRUE)
})

test_that("DataTables and guides are styled for the dark theme", {
  css <- AUGUR:::.QMD_HEAD
  for (sel in c("table.dataTable", ".dataTables_wrapper", ".dt-button",
                "paginate_button", "details.howto", "p.tabhelp")) {
    expect_match(css, sel, fixed = TRUE, info = sel)
  }
})

test_that("every top-level tab has a very short guide (3-4 lines at most)", {
  tabs <- c("overview", "qc", "percaller", "variants", "graphs", "methods", "run")
  expect_setequal(names(AUGUR:::.TAB_HELP), tabs)
  for (k in tabs) {
    txt <- AUGUR:::.TAB_HELP[[k]]
    expect_lte(nchar(txt), 260L)               # ~ 2 lines at the 1100 px guide width
    node <- AUGUR:::tab_help_node(k)
    expect_equal(node$type, "obj")
    expect_match(as.character(node$obj), 'class="tabhelp"', fixed = TRUE)
  }
  expect_null(AUGUR:::tab_help_node("nope"))
})

test_that("table guides stay short too", {
  for (k in names(AUGUR:::.HELP)) {
    h <- AUGUR:::.HELP[[k]]
    expect_lte(length(h), 3L, label = k)
    expect_lte(sum(nchar(h)), 400L, label = k)  # about 3-4 lines
  }
})
