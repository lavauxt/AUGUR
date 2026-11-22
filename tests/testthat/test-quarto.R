library(testthat)

test_that("as_nodes flattens nodes, lists of nodes and NULLs", {
  a <- AUGUR:::n_md("x")
  b <- AUGUR:::n_obj(htmltools::tags$p("y"))
  expect_equal(length(AUGUR:::as_nodes(NULL)), 0L)
  expect_equal(length(AUGUR:::as_nodes(a)), 1L)
  expect_equal(length(AUGUR:::as_nodes(list(a, NULL, list(b, list(a))))), 3L)
  expect_null(AUGUR:::n_obj(NULL))
  expect_equal(length(AUGUR:::as_nodes(list())), 0L)
})

test_that("n_tabset drops empty tabs and returns NULL when nothing is left", {
  full  <- AUGUR:::n_tab("A", AUGUR:::n_md("hello"))
  empty <- AUGUR:::n_tab("B", NULL)
  ts <- AUGUR:::n_tabset(full, empty)
  expect_equal(length(ts$tabs), 1L)
  expect_equal(ts$tabs[[1L]]$title, "A")
  expect_null(AUGUR:::n_tabset(empty))
  expect_null(AUGUR:::n_tabset_from(list(NULL, empty)))
})

test_that("bundle_from_spec emits nested panel-tabsets and one chunk per object", {
  w1 <- htmltools::tags$p("one")
  w2 <- htmltools::tags$p("two")
  spec <- list(
    AUGUR:::n_obj(w1),
    AUGUR:::n_tabset_from(list(
      AUGUR:::n_tab("Outer 1",
        AUGUR:::n_md("**bold**"),
        AUGUR:::n_tabset_from(list(
          AUGUR:::n_tab("Inner a", AUGUR:::n_obj(w2)),
          AUGUR:::n_tab("Inner b", AUGUR:::n_md("text"))))),
      AUGUR:::n_tab("Outer 2", AUGUR:::n_md("two")))))
  b <- AUGUR:::bundle_from_spec(spec)
  expect_equal(length(b$objs), 2L)
  expect_identical(b$objs[[1L]], w1)
  expect_identical(b$objs[[2L]], w2)
  md <- b$md
  expect_equal(sum(md == "::: {.panel-tabset}"), 2L)
  expect_equal(sum(md == ":::"), 2L)
  expect_true("## Outer 1" %in% md)
  expect_true("## Outer 2" %in% md)
  expect_true("### Inner a" %in% md)        # nested tabs are one level deeper
  expect_true("OBJS[[1]]" %in% md && "OBJS[[2]]" %in% md)
  expect_equal(sum(md == "```{r}"), 2L)
  # the chunk of w2 sits inside "Inner a", before "Inner b"
  expect_lt(which(md == "OBJS[[2]]"), which(md == "### Inner b"))
})

test_that("find_quarto honours QUARTO_PATH", {
  fake <- tempfile(); writeLines("#!/bin/sh", fake)
  old <- Sys.getenv("QUARTO_PATH", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("QUARTO_PATH") else Sys.setenv(QUARTO_PATH = old))
  Sys.setenv(QUARTO_PATH = fake)
  expect_equal(AUGUR:::find_quarto(), fake)
})

test_that("render_quarto_report degrades gracefully without Quarto", {
  expect_message(
    res <- AUGUR:::render_quarto_report(list(md = character(), objs = list()),
                                        tempfile(fileext = ".html"),
                                        quarto_bin = NULL),
    "Quarto CLI was not found")
  expect_null(res)
})

test_that("the Quarto template is embedded in the R code and written on demand", {
  # no inst/quarto folder: the three files are R strings
  expect_true(is.character(AUGUR:::.QMD_TEMPLATE) && nzchar(AUGUR:::.QMD_TEMPLATE))
  expect_true(is.character(AUGUR:::.QMD_HEAD) && nzchar(AUGUR:::.QMD_HEAD))
  expect_true(is.character(AUGUR:::.QMD_TABS) && nzchar(AUGUR:::.QMD_TABS))
  expect_equal(system.file("quarto", package = "AUGUR"), "")

  d <- tempfile(); dir.create(d)
  files <- AUGUR:::write_quarto_template(d)
  expect_equal(basename(files), c("report.qmd", "head.html", "tabs.html"))
  expect_true(all(file.exists(files)))

  qmd <- readLines(file.path(d, "report.qmd"))
  expect_equal(qmd[1L], "---")                    # YAML front matter first
  expect_true(any(grepl("embed-resources: true", qmd, fixed = TRUE)))
  expect_true(any(grepl("include-in-header: head.html", qmd, fixed = TRUE)))
  expect_true(any(grepl("include-after-body: tabs.html", qmd, fixed = TRUE)))
  expect_true(any(grepl("knit_child", qmd, fixed = TRUE)))
  expect_true(any(grepl("bundle.rds", qmd, fixed = TRUE)))
  expect_match(paste(readLines(file.path(d, "head.html")), collapse = "\n"),
               "<style>", fixed = TRUE)
  expect_match(paste(readLines(file.path(d, "tabs.html")), collapse = "\n"),
               "shown.bs.tab", fixed = TRUE)
})

test_that("a bundle renders to a self-contained HTML report (needs Quarto)", {
  qbin <- AUGUR:::find_quarto()
  skip_if(is.null(qbin), "Quarto CLI not available")
  skip_if_not_installed("DT")
  tab <- data.frame(Metric = c("PPV", "Recall"), Value = c("99.0%", "98.0%"))
  spec <- list(
    AUGUR:::n_tabset_from(list(
      AUGUR:::n_tab("Metrics", AUGUR:::n_obj(AUGUR:::dt_table(tab))),
      AUGUR:::n_tab("Notes", AUGUR:::n_md("hello from AUGUR")))))
  out <- file.path(tempfile(), "report.html")
  res <- AUGUR:::render_quarto_report(AUGUR:::bundle_from_spec(spec), out,
                                      quarto_bin = qbin)
  expect_equal(res, out)
  html <- paste(readLines(out, warn = FALSE), collapse = "\n")
  expect_match(html, "hello from AUGUR", fixed = TRUE)
  expect_match(html, "panel-tabset", fixed = TRUE)
})

test_that("the report no longer contains ROC code or hand-made JS", {
  ns <- asNamespace("AUGUR")
  for (f in c("draw_roc_curve", "plotly_roc_curve", "save_html_selfcontained",
              "inline_lib_scripts", "optional_dt_block")) {
    expect_false(exists(f, envir = ns, inherits = FALSE), info = f)
  }
  expect_true(exists("write_report", envir = ns, inherits = FALSE))
  expect_true(exists("render_quarto_report", envir = ns, inherits = FALSE))
})
