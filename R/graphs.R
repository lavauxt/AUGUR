# ---------------------------------------------------------------------------
# Native concordance graphs: Venn diagrams and genome plots
# ---------------------------------------------------------------------------

.VENN_R      <- 1.5
.VENN_DX     <- 1.0
.VENN_COLORS <- c(reference = "#2166ac", sample = "#b2182b")

#' Draw a two-set Venn diagram (reference vs sample variants) to a PDF
#' @noRd
draw_venn2 <- function(counts, labels, out_file = NULL, title = NULL,
                       subtitle = NULL) {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)

  n_ref_only <- as.numeric(counts$ref_only %||% 0)
  n_shared   <- as.numeric(counts$shared %||% 0)
  n_sam_only <- as.numeric(counts$sam_only %||% 0)

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 7.2, height = 5.6, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  old_par <- graphics::par(mar = c(1, 1, if (is.null(subtitle)) 3 else 4, 1) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)

  graphics::plot(
    NA, type = "n", asp = 1, axes = FALSE, ann = FALSE,
    xlim = c(-.VENN_DX - .VENN_R, .VENN_DX + .VENN_R),
    ylim = c(-.VENN_R, .VENN_R + 1.4)
  )

  fill <- function(hex) grDevices::adjustcolor(hex, alpha.f = 0.45)

  graphics::symbols(
    x = -.VENN_DX, y = 0, circles = .VENN_R, inches = FALSE,
    add = TRUE, bg = fill(.VENN_COLORS[["reference"]]),
    fg = .VENN_COLORS[["reference"]], lwd = 2
  )
  graphics::symbols(
    x = .VENN_DX, y = 0, circles = .VENN_R, inches = FALSE,
    add = TRUE, bg = fill(.VENN_COLORS[["sample"]]),
    fg = .VENN_COLORS[["sample"]], lwd = 2
  )

  lab <- function(x, n, col, cex = 1.5) {
    graphics::text(x, 0.25, labels = format(n, big.mark = " "),
                   cex = cex, col = col, font = 2)
    graphics::text(x, -0.30, labels = .venn_region_name(x),
                   cex = 0.85, col = grDevices::adjustcolor(col, 0.75))
  }
  lab(-.VENN_DX - .VENN_R * 0.45, n_ref_only, .VENN_COLORS[["reference"]])
  lab(0,                          n_shared,   "#333333")
  lab(.VENN_DX + .VENN_R * 0.45, n_sam_only, .VENN_COLORS[["sample"]])

  graphics::text(-.VENN_DX, .VENN_R + 0.45, labels = labels[1],
                 cex = 1.05, font = 2, col = .VENN_COLORS[["reference"]])
  graphics::text(.VENN_DX,  .VENN_R + 0.45, labels = labels[2],
                 cex = 1.05, font = 2, col = .VENN_COLORS[["sample"]])

  if (!is.null(title)) {
    graphics::title(main = title, cex.main = 1.15, line = 2.0)
  }
  if (!is.null(subtitle)) {
    graphics::mtext(subtitle, side = 3, line = 0.4, cex = 0.85,
                   col = grDevices::adjustcolor("black", 0.6))
  }
  graphics::box(col = "white")
  out_file %||% invisible(TRUE)
}

#' Helper region labels
#' @noRd
.venn_region_name <- function(x) {
  if (x < -.VENN_DX) "reference only"
  else if (x > .VENN_DX) "sample only"
  else "shared"
}

#' Draw variant distribution along chromosomes
#' @noRd
draw_genome_plot <- function(ref_keys, sam_keys, out_file = NULL,
                             title = NULL, subtitle = NULL) {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)

  parse_df <- function(keys, origin) {
    if (length(keys) == 0L) {
      return(data.frame(chr = character(), pos = integer(),
                        key = character(), origin = character(),
                        stringsAsFactors = FALSE))
    }
    parts <- strsplit(keys, ":", fixed = TRUE)
    data.frame(
      chr    = vapply(parts, `[`, character(1), 1L),
      pos    = suppressWarnings(as.integer(vapply(parts, `[`, character(1), 2L))),
      key    = keys,
      origin = origin,
      stringsAsFactors = FALSE
    )
  }
  df <- rbind(parse_df(ref_keys, "reference"), parse_df(sam_keys, "sample"))
  if (nrow(df) == 0L || all(is.na(df$pos))) {
    if (!is.null(out_file)) {
      grDevices::pdf(out_file, width = 9, height = 5, onefile = TRUE)
      on.exit(grDevices::dev.off(), add = TRUE)
    }
    graphics::plot.new()
    graphics::title(main = title %||% "Genome plot",
                    sub = "no variants in the target intervals")
    return(out_file %||% invisible(TRUE))
  }
  df <- df[!is.na(df$pos) & nzchar(df$chr), , drop = FALSE]

  df$class <- ifelse(df$origin == "reference",
                     ifelse(df$key %in% sam_keys, "shared", "reference only"),
                     ifelse(df$key %in% ref_keys, "shared", "sample only"))
  df$chr <- factor(df$chr, levels = unique(df$chr))

  chrs    <- levels(df$chr)
  n_chr   <- length(chrs)
  max_pos <- vapply(split(df$pos, df$chr), max, numeric(1L), USE.NAMES = FALSE)

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 9, height = max(4, 0.55 * n_chr + 1.6),
                   onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  old_mar <- graphics::par(mar = c(3.4, 5.5,
                                    if (is.null(subtitle)) 3 else 4, 0.8) + 0.1)
  on.exit(graphics::par(old_mar), add = TRUE)

  ys <- seq_len(n_chr)
  graphics::plot(
    NA, type = "n", axes = FALSE, ann = FALSE,
    xlim = c(0, 1), ylim = c(0.3, n_chr + 0.7)
  )
  for (i in seq_along(ys)) {
    if (i %% 2L == 0L) {
      graphics::rect(0, ys[i] - 0.5, 1, ys[i] + 0.5,
                     col = grDevices::adjustcolor("grey88", alpha.f = 0.55),
                     border = NA)
    }
  }
  class_col <- c("shared" = "#4a4a4a", "reference only" = "#2166ac",
                 "sample only" = "#b2182b")
  for (i in seq_along(ys)) {
    sub <- df[df$chr == chrs[i], , drop = FALSE]
    if (nrow(sub) == 0L) next
    x <- sub$pos / max_pos[i]
    graphics::points(x, rep(ys[i], nrow(sub)),
                     pch = 16, cex = 0.65,
                     col = grDevices::adjustcolor(class_col[sub$class], 0.85))
  }
  graphics::axis(1, at = c(0, 0.25, 0.5, 0.75, 1),
                 labels = c("start", "25%", "50%", "75%", "end"),
                 cex.axis = 0.8)
  graphics::mtext("Position along chromosome (normalised)", side = 1,
                  line = 2, cex = 0.85)
  graphics::mtext(chrs, side = 2, at = ys, las = 1, cex = 0.8)
  graphics::legend(
    "bottomright", bty = "n", cex = 0.8, pch = 16, pt.cex = 1.1,
    col = class_col[c("shared", "reference only", "sample only")],
    legend = c("shared", "reference only", "sample only")
  )
  if (!is.null(title)) graphics::title(main = title, cex.main = 1.1, line = 2.0)
  if (!is.null(subtitle)) graphics::mtext(subtitle, side = 3, line = 0.4,
                                          cex = 0.85,
                                          col = grDevices::adjustcolor("black", 0.6))
  out_file %||% invisible(TRUE)
}

#' Draw a cross-caller concordance bar chart
#'
#' One panel per caller, bars = TP/FN/FP, coloured by class.
#' @noRd
draw_caller_comparison <- function(per_caller_metrics, out_file = NULL,
                                      title = NULL) {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)
  rows <- lapply(per_caller_metrics, aggregate_metrics)
  if (length(rows) == 0L) return(NULL)
  df <- data.frame(
    caller = vapply(rows, `[[`, character(1L), "caller"),
    TP = vapply(rows, `[[`, integer(1L), "tp"),
    FN = vapply(rows, `[[`, integer(1L), "fn"),
    FP = vapply(rows, `[[`, integer(1L), "fp"),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$caller), , drop = FALSE]

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 7.5, height = 4.5, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  old_mar <- graphics::par(mar = c(4.1, 4.5, 3.5, 1.5) + 0.1)
  on.exit(graphics::par(old_mar), add = TRUE)

  n <- nrow(df)
  xlim <- c(0, max(rowSums(df[, c("TP", "FN", "FP")])) + 1)
  plot(NA, xlim = xlim, ylim = c(0.5, n + 0.5), axes = FALSE, ann = FALSE,
       xpd = NA)
  cols <- c(TP = "#4a4a4a", FN = "#2166ac", FP = "#b2182b")
  for (i in seq_len(n)) {
    tp <- df$TP[i]; fn <- df$FN[i]; fp <- df$FP[i]
    y  <- n - i + 1
    graphics::rect(0,        y - 0.3, tp,        y + 0.3, col = cols["TP"], border = NA)
    graphics::rect(tp,       y - 0.3, tp + fn,   y + 0.3, col = cols["FN"], border = NA)
    graphics::rect(tp + fn,  y - 0.3, tp + fn + fp, y + 0.3, col = cols["FP"], border = NA)
    graphics::text(-0.5, y, labels = df$caller[i], cex = 0.95, adj = 1, font = 2)
  }
  graphics::axis(1, cex.axis = 0.85)
  graphics::mtext("variants", side = 1, line = 2.2, cex = 0.9)
  graphics::legend("topright", bty = "n", cex = 0.85, pch = 15, pt.cex = 1.4,
                   col = cols[c("TP", "FN", "FP")],
                   legend = c("TP (shared)", "FN (missing)",
                              "FP (noise)"))
  if (!is.null(title)) graphics::title(main = title, cex.main = 1.1)
  out_file %||% invisible(TRUE)
}

#' Draw a ROC curve from sample VCF QUAL scores
#'
#' For each QUAL threshold t (descending), treats sample variants with
#' QUAL >= t as "called". TPR = cum_TP / ref_total, FPR = cum_FP /
#' (total_sites - ref_total) where total_sites is the BED length (bp) and
#' the negative class is approximated as positions where the reference has
#' no variant. Points are connected left-to-right; the diagonal reference
#' line is drawn for context.
#'
#' @param sam_vcf vcfR object for the sample (must have a QUAL column).
#' @param ref_keys Character vector of CHROM:POS:REF:ALT keys from the
#'   reference VCF (already restricted to the target intervals and type).
#' @param total_sites Total bp in the target intervals (BED length). Used as
#'   the negative-class proxy.
#' @param out_file PDF path.
#' @param title Optional plot title.
#' @noRd
draw_roc_curve <- function(sam_vcf, ref_keys, total_sites, out_file = NULL,
                            title = NULL) {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)
  if (is.null(sam_vcf) || nrow(sam_vcf@fix) == 0L) return(NULL)

  qual <- suppressWarnings(as.numeric(sam_vcf@fix[, "QUAL"]))
  keys <- variant_keys(sam_vcf)
  ok <- !is.na(qual) & nzchar(keys)
  qual <- qual[ok]; keys <- keys[ok]
  if (length(qual) == 0L) return(NULL)

  is_tp <- keys %in% ref_keys
  ord <- order(qual, decreasing = TRUE)
  qual <- qual[ord]; is_tp <- is_tp[ord]

  cum_tp <- cumsum(is_tp)
  cum_fp <- cumsum(!is_tp)
  ref_total <- length(unique(ref_keys))
  neg_total <- max(0L, as.integer(total_sites) - ref_total)

  tpr <- if (ref_total > 0L) cum_tp / ref_total else rep(0, length(cum_tp))
  fpr <- if (neg_total > 0L) cum_fp / neg_total else rep(0, length(cum_fp))

  # Prepend (0,0) — the "call nothing" point.
  tpr <- c(0, tpr); fpr <- c(0, fpr)
  auc <- if (length(fpr) >= 2L) sum((fpr[-1L] - fpr[-length(fpr)]) *
                                     (tpr[-1L] + tpr[-length(tpr)]) / 2)
         else NA_real_

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 5.6, height = 5.2, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  old_par <- graphics::par(mar = c(4.1, 4.4, 3.4, 1.4) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)

  graphics::plot(fpr, tpr, type = "n", xlim = c(0, 1), ylim = c(0, 1),
                 axes = FALSE, ann = FALSE, asp = 1)
  graphics::rect(0, 0, 1, 1, col = grDevices::adjustcolor("grey92", 0.6),
                 border = NA)
  graphics::abline(0, 1, col = grDevices::adjustcolor("grey50", 0.6), lty = 2)
  graphics::lines(fpr, tpr, col = "#2166ac", lwd = 2)
  graphics::points(fpr, tpr, pch = 16, cex = 0.7,
                   col = grDevices::adjustcolor("#2166ac", 0.85))
  graphics::axis(1, cex.axis = 0.85); graphics::axis(2, las = 1, cex.axis = 0.85)
  graphics::box()
  graphics::mtext("False positive rate (FPR)", side = 1, line = 2.5, cex = 0.9)
  graphics::mtext("True positive rate (TPR = recall)", side = 2, line = 3, cex = 0.9)
  graphics::title(main = title %||% "ROC curve", cex.main = 1.05, line = 2.0)
  graphics::mtext(sprintf("AUC = %.3f   n=%d variants   ref=%d",
                          ifelse(is.na(auc), 0, auc), length(qual), ref_total),
                 side = 3, line = 0.3, cex = 0.8,
                 col = grDevices::adjustcolor("black", 0.6))
  out_file %||% invisible(TRUE)
}

#' Draw a precision-recall curve from sample VCF QUAL scores
#'
#' Same threshold sweep as [draw_roc_curve]; precision = cum_TP / (cum_TP +
#' cum_FP), recall = cum_TP / ref_total.
#' @noRd
draw_pr_curve <- function(sam_vcf, ref_keys, total_sites, out_file = NULL,
                           title = NULL) {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)
  if (is.null(sam_vcf) || nrow(sam_vcf@fix) == 0L) return(NULL)

  qual <- suppressWarnings(as.numeric(sam_vcf@fix[, "QUAL"]))
  keys <- variant_keys(sam_vcf)
  ok <- !is.na(qual) & nzchar(keys)
  qual <- qual[ok]; keys <- keys[ok]
  if (length(qual) == 0L) return(NULL)

  is_tp <- keys %in% ref_keys
  ord <- order(qual, decreasing = TRUE)
  qual <- qual[ord]; is_tp <- is_tp[ord]

  cum_tp <- cumsum(is_tp)
  cum_fp <- cumsum(!is_tp)
  ref_total <- length(unique(ref_keys))

  recall <- if (ref_total > 0L) cum_tp / ref_total else rep(0, length(cum_tp))
  denom  <- cum_tp + cum_fp
  precision <- ifelse(denom > 0L, cum_tp / denom, 0)

  # Prepend the "call nothing" point — precision is undefined there, so use
  # the next value (or 1 if there are no variants).
  start_prec <- if (length(precision)) precision[1L] else 1
  recall <- c(0, recall); precision <- c(start_prec, precision)

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 5.6, height = 5.2, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  old_par <- graphics::par(mar = c(4.1, 4.4, 3.4, 1.4) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)

  graphics::plot(recall, precision, type = "n", xlim = c(0, 1), ylim = c(0, 1),
                 axes = FALSE, ann = FALSE, asp = 1)
  graphics::rect(0, 0, 1, 1, col = grDevices::adjustcolor("grey92", 0.6),
                 border = NA)
  graphics::lines(recall, precision, col = "#b2182b", lwd = 2)
  graphics::points(recall, precision, pch = 16, cex = 0.7,
                   col = grDevices::adjustcolor("#b2182b", 0.85))
  graphics::axis(1, cex.axis = 0.85); graphics::axis(2, las = 1, cex.axis = 0.85)
  graphics::box()
  graphics::mtext("Recall (TPR)", side = 1, line = 2.5, cex = 0.9)
  graphics::mtext("Precision (PPV)", side = 2, line = 3, cex = 0.9)
  graphics::title(main = title %||% "Precision-Recall curve",
                  cex.main = 1.05, line = 2.0)
  graphics::mtext(sprintf("n=%d variants   ref=%d", length(qual), ref_total),
                 side = 3, line = 0.3, cex = 0.8,
                 col = grDevices::adjustcolor("black", 0.6))
  out_file %||% invisible(TRUE)
}

#' Draw a histogram of a numeric field, ref vs sample overlay
#'
#' @param ref_values,sam_values Numeric vectors (e.g. QUAL scores, DP, AF).
#' @param out_file PDF path.
#' @param x_label Axis label.
#' @param title Plot title.
#' @param breaks Optional breaks passed to `hist()` (default: Sturges).
#' @noRd
draw_histogram <- function(ref_values, sam_values, out_file = NULL,
                            x_label, title = NULL, breaks = "Sturges") {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)
  ref_values <- ref_values[!is.na(ref_values)]
  sam_values <- sam_values[!is.na(sam_values)]
  if (length(ref_values) == 0L && length(sam_values) == 0L) return(NULL)

  rng <- range(c(ref_values, sam_values), na.rm = TRUE)
  if (!all(is.finite(rng)) || rng[1L] == rng[2L]) {
    rng <- c(rng[1L] - 0.5, rng[2L] + 0.5)
  }
  all_breaks <- seq(rng[1L], rng[2L] + 0.001,
                    length.out = max(8L, ceiling(rng[2L] - rng[1L]) + 1L))

  h_ref <- graphics::hist(ref_values, breaks = all_breaks, plot = FALSE)
  h_sam <- graphics::hist(sam_values, breaks = all_breaks, plot = FALSE)
  ymax <- max(c(h_ref$counts, h_sam$counts), 1L)

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 6.5, height = 4.4, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  old_par <- graphics::par(mar = c(4.2, 4.4, 3.4, 1.2) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)

  plot(h_ref, col = grDevices::adjustcolor("#2166ac", 0.45),
       border = "#2166ac", freq = TRUE, ylim = c(0, ymax),
       main = title %||% x_label, xlab = x_label, cex.lab = 0.9,
       cex.main = 1.0, cex.axis = 0.85, axes = FALSE)
  plot(h_sam, col = grDevices::adjustcolor("#b2182b", 0.45),
       border = "#b2182b", freq = TRUE, add = TRUE)
  graphics::axis(1, cex.axis = 0.85); graphics::axis(2, las = 1, cex.axis = 0.85)
  graphics::box()
  graphics::legend("topright", bty = "n", cex = 0.85, pch = 15, pt.cex = 1.4,
                   col = c(grDevices::adjustcolor("#2166ac", 0.6),
                           grDevices::adjustcolor("#b2182b", 0.6)),
                   legend = c(sprintf("Reference (n=%d)", length(ref_values)),
                              sprintf("Sample (n=%d)", length(sam_values))))
  out_file %||% invisible(TRUE)
}

#' Draw a variant-length histogram (ref_len - alt_len)
#'
#' SNVs have length 0; deletions are negative, insertions are positive.
#' @noRd
draw_length_histogram <- function(ref_vcf, sam_vcf, out_file = NULL,
                                    title = NULL) {
  if (!requireNamespace("grDevices", quietly = TRUE)) return(NULL)
  vlen <- function(vcf) {
    if (is.null(vcf) || nrow(vcf@fix) == 0L) return(integer(0L))
    ref <- vcf@fix[, "REF"]
    alt <- vcf@fix[, "ALT"]
    # Use the first ALT allele for length.
    alt1 <- vapply(alt, function(a) strsplit(a, ",", fixed = TRUE)[[1L]][1L],
                   character(1L), USE.NAMES = FALSE)
    as.integer(nchar(ref) - nchar(alt1))
  }
  ref_lens <- vlen(ref_vcf)
  sam_lens <- vlen(sam_vcf)
  if (length(ref_lens) == 0L && length(sam_lens) == 0L) return(NULL)

  rng <- range(c(ref_lens, sam_lens), na.rm = TRUE)
  if (!all(is.finite(rng))) rng <- c(-2, 2)
  if (rng[1L] == rng[2L]) rng <- c(rng[1L] - 1, rng[2L] + 1)
  all_breaks <- seq(rng[1L] - 0.5, rng[2L] + 0.5, by = 1L)

  h_ref <- graphics::hist(ref_lens, breaks = all_breaks, plot = FALSE)
  h_sam <- graphics::hist(sam_lens, breaks = all_breaks, plot = FALSE)
  ymax <- max(c(h_ref$counts, h_sam$counts), 1L)

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    grDevices::pdf(out_file, width = 6.5, height = 4.4, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  old_par <- graphics::par(mar = c(4.2, 4.4, 3.4, 1.2) + 0.1)
  on.exit(graphics::par(old_par), add = TRUE)

  plot(h_ref, col = grDevices::adjustcolor("#2166ac", 0.45),
       border = "#2166ac", freq = TRUE, ylim = c(0, ymax),
       main = title %||% "Variant length distribution",
       xlab = "Variant length (REF_len - ALT_len, bp)",
       cex.lab = 0.9, cex.main = 1.0, cex.axis = 0.85, axes = FALSE)
  plot(h_sam, col = grDevices::adjustcolor("#b2182b", 0.45),
       border = "#b2182b", freq = TRUE, add = TRUE)
  graphics::axis(1, at = all_breaks[-length(all_breaks)] + 0.5,
                 labels = all_breaks[-length(all_breaks)], cex.axis = 0.85)
  graphics::axis(2, las = 1, cex.axis = 0.85); graphics::box()
  graphics::abline(v = 0, lty = 2, col = grDevices::adjustcolor("grey40", 0.6))
  graphics::legend("topright", bty = "n", cex = 0.85, pch = 15, pt.cex = 1.4,
                   col = c(grDevices::adjustcolor("#2166ac", 0.6),
                           grDevices::adjustcolor("#b2182b", 0.6)),
                   legend = c(sprintf("Reference (n=%d)", length(ref_lens)),
                              sprintf("Sample (n=%d)", length(sam_lens))))
  out_file %||% invisible(TRUE)
}

#' Extract a numeric FORMAT field (DP, AF, ...) from a vcfR object
#'
#' `vcfR::extract_gt` is not exported, so we parse the @gt slot directly:
#' the first column is the FORMAT key string (e.g. "GT:DP:AF"), the
#' subsequent columns are per-sample values (e.g. "0/1:120:0.50"). We find
#' the field index in the FORMAT string and pull the matching value from
#' the first sample column.
#' @noRd
extract_format_field <- function(vcf, field) {
  if (is.null(vcf) || nrow(vcf@fix) == 0L) return(numeric(0L))
  if (nrow(vcf@gt) == 0L) return(numeric(0L))
  fmt <- vcf@gt[, "FORMAT"]
  # First (and usually only) sample column.
  samp_col <- colnames(vcf@gt)[2L]
  if (is.na(samp_col) || samp_col == "FORMAT") return(numeric(0L))
  vals <- vapply(seq_len(nrow(vcf@gt)), function(i) {
    keys <- strsplit(fmt[i], ":", fixed = TRUE)[[1L]]
    idx <- which(keys == field)
    if (length(idx) == 0L) return(NA_real_)
    sample_str <- vcf@gt[i, samp_col]
    parts <- strsplit(sample_str, ":", fixed = TRUE)[[1L]]
    if (idx[1L] > length(parts)) return(NA_real_)
    # AF may have multiple comma-separated values per allele; take the first.
    first <- strsplit(parts[idx[1L]], ",", fixed = TRUE)[[1L]][1L]
    suppressWarnings(as.numeric(first))
  }, numeric(1L), USE.NAMES = FALSE)
  vals[!is.na(vals)]
}

#' Write concordance graphs & summaries
#' @noRd
write_graphs <- function(ref_split, sam_split, out_dir, sample, tag,
                         caller = "default", total_sites = NA_integer_,
                         ref_vcf_full = NULL, sam_vcf_full = NULL) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  made <- character()

  for (vtype in c("SNV", "INDEL")) {
    ref_keys <- variant_keys(ref_split[[vtype]])
    sam_keys <- variant_keys(sam_split[[vtype]])
    cmp <- compare_variant_sets(ref_split[[vtype]], sam_split[[vtype]])
    venn_file <- file.path(out_dir, paste0("venn.", vtype, ".", caller, ".pdf"))
    ok <- draw_venn2(
      counts = list(ref_only = cmp$missing, shared = cmp$positive,
                    sam_only = cmp$noise),
      labels = c("Reference VCF", "Sample VCF"),
      out_file = venn_file,
      title = sprintf("%s - %s / %s (%s): %s concordance",
                      sample, tag, caller, vtype,
                      length(ref_keys) + length(sam_keys)),
      subtitle = sprintf("TP=%d  FN=%d  FP=%d",
                         cmp$positive, cmp$missing, cmp$noise)
    )
    if (!is.null(ok)) made <- c(made, ok)
  }

  all_ref <- unique(c(variant_keys(ref_split$SNV), variant_keys(ref_split$INDEL)))
  all_sam <- unique(c(variant_keys(sam_split$SNV), variant_keys(sam_split$INDEL)))
  gfile <- file.path(out_dir, paste0("genome_plot.", caller, ".pdf"))
  ok <- draw_genome_plot(
    all_ref, all_sam, gfile,
    title = sprintf("%s - %s / %s: variant distribution", sample, tag, caller),
    subtitle = sprintf("Reference=%d   Sample=%d   Shared=%d",
                       length(all_ref), length(all_sam),
                       length(intersect(all_ref, all_sam)))
  )
  if (!is.null(ok)) made <- c(made, ok)

  # ---- ROC and PR curves per variant type --------------------------------
  # Use the post-filter, post-norm sample VCF for the QUAL sweep. The
  # negative class proxy is total_sites - ref_total (BED length minus the
  # number of reference variants).
  for (vtype in c("SNV", "INDEL")) {
    ref_keys <- variant_keys(ref_split[[vtype]])
    sam_t    <- sam_split[[vtype]]
    ref_t    <- ref_split[[vtype]]
    ref_total <- length(ref_keys)

    roc_file <- file.path(out_dir, paste0("roc.", vtype, ".", caller, ".pdf"))
    ok <- draw_roc_curve(
      sam_t, ref_keys, total_sites = total_sites, out_file = roc_file,
      title = sprintf("%s / %s -- %s ROC", sample, caller, vtype)
    )
    if (!is.null(ok)) made <- c(made, ok)

    pr_file <- file.path(out_dir, paste0("pr.", vtype, ".", caller, ".pdf"))
    ok <- draw_pr_curve(
      sam_t, ref_keys, total_sites = total_sites, out_file = pr_file,
      title = sprintf("%s / %s -- %s Precision-Recall", sample, caller, vtype)
    )
    if (!is.null(ok)) made <- c(made, ok)

    # QUAL histogram for this variant type
    qual_ref <- suppressWarnings(as.numeric(ref_t@fix[, "QUAL"]))
    qual_sam <- suppressWarnings(as.numeric(sam_t@fix[, "QUAL"]))
    qfile <- file.path(out_dir, paste0("hist.QUAL.", vtype, ".", caller, ".pdf"))
    ok <- draw_histogram(
      qual_ref, qual_sam, qfile,
      x_label = "QUAL score",
      title = sprintf("%s / %s -- %s QUAL distribution", sample, caller, vtype)
    )
    if (!is.null(ok)) made <- c(made, ok)
  }

  # ---- Variant-length histogram (combined SNV + INDEL) -------------------
  len_ref <- ref_split$SNV; len_sam <- sam_split$SNV
  if (vcf_count(ref_split$INDEL) > 0L || vcf_count(sam_split$INDEL) > 0L) {
    len_ref <- rbind_vcf(list(ref_split$SNV, ref_split$INDEL))
    len_sam <- rbind_vcf(list(sam_split$SNV, sam_split$INDEL))
  }
  lfile <- file.path(out_dir, paste0("hist.length.", caller, ".pdf"))
  ok <- draw_length_histogram(
    len_ref, len_sam, lfile,
    title = sprintf("%s / %s -- variant length distribution", sample, caller)
  )
  if (!is.null(ok)) made <- c(made, ok)

  # ---- DP and AF histograms (sample-only; FORMAT-driven) ----------------
  for (field in c("DP", "AF")) {
    ref_vals <- extract_format_field(ref_vcf_full %||% ref_split[[1L]], field)
    sam_vals <- extract_format_field(sam_vcf_full %||% sam_split[[1L]], field)
    if (length(ref_vals) == 0L && length(sam_vals) == 0L) next
    ffile <- file.path(out_dir, paste0("hist.", field, ".", caller, ".pdf"))
    ok <- draw_histogram(
      ref_vals, sam_vals, ffile,
      x_label = field,
      title = sprintf("%s / %s -- %s distribution", sample, caller, field)
    )
    if (!is.null(ok)) made <- c(made, ok)
  }

  write_compare_summary(ref_split, sam_split, out_dir, caller)
  made
}

#' Combine two vcfR objects by row (used for the length histogram)
#' @noRd
rbind_vcf <- function(vcfs) {
  vcfs <- vcfs[!vapply(vcfs, is.null, logical(1L)) &
               vapply(vcfs, function(v) nrow(v@fix) > 0L, logical(1L))]
  if (length(vcfs) == 0L) return(NULL)
  if (length(vcfs) == 1L) return(vcfs[[1L]])
  out <- vcfs[[1L]]
  for (i in seq_along(vcfs)[-1L]) {
    v <- vcfs[[i]]
    out@fix <- rbind(out@fix, v@fix)
    if (nrow(out@gt) > 0L && nrow(v@gt) > 0L) {
      out@gt <- rbind(out@gt, v@gt)
    }
  }
  out
}

#' Write summary table (now per-caller)
#' @noRd
write_compare_summary <- function(ref_split, sam_split, out_dir, caller = "default") {
  out_file <- file.path(out_dir, paste0("compare_summary.", caller, ".txt"))
  lines <- character()
  for (vtype in c("SNV", "INDEL")) {
    st <- concordance_stats(compare_variant_sets(ref_split[[vtype]],
                                                 sam_split[[vtype]]))
    lines <- c(
      lines,
      sprintf("## %s  /  caller=%s", vtype, caller),
      sprintf("True positives:  %d", st$tp),
      sprintf("False negatives: %d", st$fn),
      sprintf("False positives: %d", st$fp),
      sprintf("Precision (PPV): %s%%", st$precision),
      sprintf("Recall (Sens):   %s%%", st$recall),
      sprintf("F1 Score:        %s%%", st$f1),
      ""
    )
  }
  cat(lines, file = out_file, sep = "\n")
  out_file %||% invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Plotly versions for the HTML report (interactive, hover tooltips)
# ---------------------------------------------------------------------------
#
# The PDF report keeps the native-R `draw_*` PDF functions; the HTML report
# uses these `plotly_*` functions so the user can hover, zoom and toggle
# traces. Each returns a plotly htmlwidget that htmltools can embed
# directly.

# plotly's fluent API needs the magrittr pipe; load it locally so the rest
# of the package is unaffected. (%||% is already defined S4-safely in utils.R.)
if (requireNamespace("magrittr", quietly = TRUE)) {
  `%>%` <- magrittr::`%>%`
} else {
  stop("The 'magrittr' package is required for the plotly HTML report.")
}

.REF_BLUE  <- "#2166ac"
.SAM_RED   <- "#b2182b"
.SHARED_GY <- "#4a4a4a"

#' Plotly two-set Venn diagram (reference vs sample)
#' @noRd
plotly_venn2 <- function(counts, labels, title = NULL) {
  n_ref_only <- as.numeric(counts$ref_only %||% 0)
  n_shared   <- as.numeric(counts$shared %||% 0)
  n_sam_only <- as.numeric(counts$sam_only %||% 0)

  # Two overlapping circles, centred at (-1, 0) and (1, 0), radius 1.6.
  cx <- c(-1, 1); cy <- c(0, 0); r <- 1.6
  shapes <- list(
    list(type = "circle",
         x0 = cx[1] - r, y0 = cy[1] - r, x1 = cx[1] + r, y1 = cy[1] + r,
         fillcolor = sprintf("rgba(%d,%d,%d,0.35)", 33, 102, 172),
         line = list(color = .REF_BLUE, width = 2)),
    list(type = "circle",
         x0 = cx[2] - r, y0 = cy[2] - r, x1 = cx[2] + r, y1 = cy[2] + r,
         fillcolor = sprintf("rgba(%d,%d,%d,0.35)", 178, 24, 43),
         line = list(color = .SAM_RED, width = 2))
  )

  p <- plotly::plot_ly(
    type = "scatter", mode = "markers",
    x = c(-3, 3), y = c(-2, 2.6),
    showlegend = FALSE
  ) %>%
    plotly::layout(
      title = list(text = title %||% "", x = 0.5, xanchor = "center",
                   font = list(size = 14)),
      xaxis = list(range = c(-3.2, 3.2), zeroline = FALSE,
                   showgrid = FALSE, showticklabels = FALSE, title = ""),
      yaxis = list(range = c(-2.2, 2.8), zeroline = FALSE,
                   showgrid = FALSE, showticklabels = FALSE, title = "",
                   scaleanchor = "x", scaleratio = 1),
      shapes = shapes,
      margin = list(l = 10, r = 10, t = 50, b = 10)
    ) %>%
    plotly::add_annotations(
      x = c(-1.9, 0, 1.9), y = c(0, 0, 0),
      text = c(
        sprintf("<b>%s</b><br>ref only", format(n_ref_only, big.mark = " ")),
        sprintf("<b>%s</b><br>shared",   format(n_shared, big.mark = " ")),
        sprintf("<b>%s</b><br>sample only", format(n_sam_only, big.mark = " "))
      ),
      font = list(size = 14, color = c(.REF_BLUE, .SHARED_GY, .SAM_RED)),
      showarrow = FALSE
    ) %>%
    plotly::add_annotations(
      x = c(-1, 1), y = c(2.1, 2.1),
      text = c(sprintf("<b>%s</b>", labels[1]), sprintf("<b>%s</b>", labels[2])),
      font = list(size = 13, color = c(.REF_BLUE, .SAM_RED)),
      showarrow = FALSE
    )
  p
}

#' Plotly ROC curve with hover tooltips
#' @noRd
plotly_roc_curve <- function(sam_vcf, ref_keys, total_sites, title = NULL) {
  if (is.null(sam_vcf) || nrow(sam_vcf@fix) == 0L) return(NULL)
  qual <- suppressWarnings(as.numeric(sam_vcf@fix[, "QUAL"]))
  keys <- variant_keys(sam_vcf)
  ok <- !is.na(qual) & nzchar(keys)
  qual <- qual[ok]; keys <- keys[ok]
  if (length(qual) == 0L) return(NULL)

  is_tp <- keys %in% ref_keys
  ord <- order(qual, decreasing = TRUE)
  qual <- qual[ord]; is_tp <- is_tp[ord]
  cum_tp <- cumsum(is_tp); cum_fp <- cumsum(!is_tp)
  ref_total <- length(unique(ref_keys))
  neg_total <- max(0L, as.integer(total_sites) - ref_total)
  tpr <- if (ref_total > 0L) cum_tp / ref_total else rep(0, length(cum_tp))
  fpr <- if (neg_total > 0L) cum_fp / neg_total else rep(0, length(cum_fp))
  tpr <- c(0, tpr); fpr <- c(0, fpr); qual_at <- c(Inf, qual)
  auc <- if (length(fpr) >= 2L)
           sum((fpr[-1L] - fpr[-length(fpr)]) *
                (tpr[-1L] + tpr[-length(tpr)]) / 2) else NA_real_

  hover <- sprintf("QUAL >= %.1f<br>FPR: %.4f<br>TPR: %.4f", qual_at, fpr, tpr)

  plotly::plot_ly(
    x = fpr, y = tpr, type = "scatter", mode = "lines+markers",
    text = hover, hoverinfo = "text",
    line = list(color = .REF_BLUE, width = 3),
    marker = list(size = 7, color = .REF_BLUE)
  ) %>%
    plotly::add_trace(x = c(0, 1), y = c(0, 1), type = "scatter",
                       mode = "lines", inherit = FALSE,
                       line = list(color = "grey", dash = "dash", width = 1),
                       showlegend = FALSE, hoverinfo = "skip") %>%
    plotly::layout(
      title = list(text = title %||% "ROC curve",
                   font = list(size = 14), x = 0.5, xanchor = "center"),
      xaxis = list(title = "False positive rate (FPR)",
                   range = c(0, 1), tickformat = ".2f"),
      yaxis = list(title = "True positive rate (TPR = recall)",
                   range = c(0, 1), tickformat = ".2f",
                   scaleanchor = "x", scaleratio = 1),
      margin = list(l = 60, r = 20, t = 60, b = 50),
      annotations = list(
        list(x = 0.6, y = 0.05, showarrow = FALSE,
             text = sprintf("AUC = %.3f", ifelse(is.na(auc), 0, auc)),
             font = list(size = 12))
      )
    )
}

#' Plotly Precision-Recall curve with hover tooltips
#' @noRd
plotly_pr_curve <- function(sam_vcf, ref_keys, total_sites, title = NULL) {
  if (is.null(sam_vcf) || nrow(sam_vcf@fix) == 0L) return(NULL)
  qual <- suppressWarnings(as.numeric(sam_vcf@fix[, "QUAL"]))
  keys <- variant_keys(sam_vcf)
  ok <- !is.na(qual) & nzchar(keys)
  qual <- qual[ok]; keys <- keys[ok]
  if (length(qual) == 0L) return(NULL)

  is_tp <- keys %in% ref_keys
  ord <- order(qual, decreasing = TRUE)
  qual <- qual[ord]; is_tp <- is_tp[ord]
  cum_tp <- cumsum(is_tp); cum_fp <- cumsum(!is_tp)
  ref_total <- length(unique(ref_keys))
  recall <- if (ref_total > 0L) cum_tp / ref_total else rep(0, length(cum_tp))
  denom <- cum_tp + cum_fp
  precision <- ifelse(denom > 0L, cum_tp / denom, 0)
  start_prec <- if (length(precision)) precision[1L] else 1
  recall <- c(0, recall); precision <- c(start_prec, precision)
  qual_at <- c(Inf, qual)
  hover <- sprintf("QUAL >= %.1f<br>Recall: %.4f<br>Precision: %.4f",
                    qual_at, recall, precision)

  plotly::plot_ly(
    x = recall, y = precision, type = "scatter", mode = "lines+markers",
    text = hover, hoverinfo = "text",
    line = list(color = .SAM_RED, width = 3),
    marker = list(size = 7, color = .SAM_RED)
  ) %>%
    plotly::layout(
      title = list(text = title %||% "Precision-Recall",
                   font = list(size = 14), x = 0.5, xanchor = "center"),
      xaxis = list(title = "Recall (TPR)", range = c(0, 1), tickformat = ".2f"),
      yaxis = list(title = "Precision (PPV)", range = c(0, 1),
                   tickformat = ".2f", scaleanchor = "x", scaleratio = 1),
      margin = list(l = 60, r = 20, t = 60, b = 50)
    )
}

#' Plotly histogram (ref vs sample overlay)
#' @noRd
plotly_histogram <- function(ref_values, sam_values, x_label, title = NULL) {
  ref_values <- ref_values[!is.na(ref_values)]
  sam_values <- sam_values[!is.na(sam_values)]
  if (length(ref_values) == 0L && length(sam_values) == 0L) return(NULL)

  plotly::plot_ly(
    type = "histogram", x = ref_values, name = sprintf("Reference (n=%d)",
              length(ref_values)),
    marker = list(color = sprintf("rgba(%d,%d,%d,0.55)", 33, 102, 172)),
    opacity = 0.6, nbinsx = 20
  ) %>%
    plotly::add_histogram(x = sam_values, name = sprintf("Sample (n=%d)",
              length(sam_values)), inherit = FALSE,
              marker = list(color = sprintf("rgba(%d,%d,%d,0.55)", 178, 24, 43)),
              opacity = 0.6, nbinsx = 20) %>%
    plotly::layout(
      title = list(text = title %||% x_label,
                   font = list(size = 14), x = 0.5, xanchor = "center"),
      xaxis = list(title = x_label),
      yaxis = list(title = "Count"),
      barmode = "overlay",
      bargap = 0.05,
      margin = list(l = 50, r = 20, t = 50, b = 50)
    )
}

#' Plotly variant-length histogram (ref vs sample)
#' @noRd
plotly_length_histogram <- function(ref_vcf, sam_vcf, title = NULL) {
  vlen <- function(vcf) {
    if (is.null(vcf) || nrow(vcf@fix) == 0L) return(integer(0L))
    ref <- vcf@fix[, "REF"]
    alt <- vcf@fix[, "ALT"]
    alt1 <- vapply(alt, function(a) strsplit(a, ",", fixed = TRUE)[[1L]][1L],
                   character(1L), USE.NAMES = FALSE)
    as.integer(nchar(ref) - nchar(alt1))
  }
  ref_lens <- vlen(ref_vcf); sam_lens <- vlen(sam_vcf)
  if (length(ref_lens) == 0L && length(sam_lens) == 0L) return(NULL)

  plotly::plot_ly(
    type = "histogram", x = ref_lens, name = sprintf("Reference (n=%d)",
              length(ref_lens)),
    marker = list(color = sprintf("rgba(%d,%d,%d,0.55)", 33, 102, 172)),
    opacity = 0.6
  ) %>%
    plotly::add_histogram(x = sam_lens, name = sprintf("Sample (n=%d)",
              length(sam_lens)), inherit = FALSE,
              marker = list(color = sprintf("rgba(%d,%d,%d,0.55)", 178, 24, 43)),
              opacity = 0.6) %>%
    plotly::layout(
      title = list(text = title %||% "Variant length distribution",
                   font = list(size = 14), x = 0.5, xanchor = "center"),
      xaxis = list(title = "Variant length (REF_len - ALT_len, bp)",
                   dtick = 1),
      yaxis = list(title = "Count"),
      barmode = "overlay", bargap = 0.05,
      margin = list(l = 50, r = 20, t = 50, b = 50),
      shapes = list(list(type = "line", x0 = 0, x1 = 0, y0 = 0, y1 = 1,
                         yref = "paper", line = list(color = "grey",
                         dash = "dash", width = 1)))
    )
}

#' Plotly per-caller metrics bar chart
#'
#' Grouped bar chart, one cluster per caller, one bar per metric
#' (PPV, NPV, Sensitivity, Specificity, F1). Makes PPV / NPV visible at a
#' glance in the report's Per-caller tab.
#' @noRd
plotly_caller_metrics_chart <- function(per_caller_metrics, title = NULL) {
  rows <- lapply(per_caller_metrics, aggregate_metrics)
  if (length(rows) == 0L) return(NULL)
  callers <- vapply(rows, `[[`, character(1L), "caller")
  metric_df <- data.frame(
    caller      = callers,
    PPV         = vapply(rows, function(r) ifelse(is.na(r$precision_num), 0, r$precision_num), numeric(1L)),
    NPV         = vapply(rows, function(r) ifelse(is.na(r$npv_num), 0, r$npv_num), numeric(1L)),
    Sensitivity = vapply(rows, function(r) ifelse(is.na(r$recall_num), 0, r$recall_num), numeric(1L)),
    Specificity = vapply(rows, function(r) ifelse(is.na(r$specificity_num), 0, r$specificity_num), numeric(1L)),
    F1          = vapply(rows, function(r) ifelse(is.na(r$f1_num), 0, r$f1_num), numeric(1L)),
    stringsAsFactors = FALSE
  )

  metric_cols <- list(
    PPV         = .SAM_RED,
    NPV         = .REF_BLUE,
    Sensitivity = sprintf("rgba(%d,%d,%d,1)", 10, 122, 10),
    Specificity = sprintf("rgba(%d,%d,%d,1)", 176, 96, 0),
    F1          = .SHARED_GY
  )

  p <- plotly::plot_ly(
    type = "bar", x = metric_df$caller, y = metric_df$PPV,
    name = "PPV (Precision)",
    marker = list(color = metric_cols$PPV),
    text = sprintf("%.2f%%", metric_df$PPV), textposition = "outside",
    hoverinfo = "x+y+name"
  )
  for (m in c("NPV", "Sensitivity", "Specificity", "F1")) {
    p <- p %>% plotly::add_trace(
      x = metric_df$caller, y = metric_df[[m]], name = m,
      type = "bar", inherit = FALSE,
      marker = list(color = metric_cols[[m]]),
      text = sprintf("%.2f%%", metric_df[[m]]), textposition = "outside",
      hoverinfo = "x+y+name"
    )
  }
  p %>% plotly::layout(
    title = list(text = title %||% "Per-caller diagnostic metrics",
                 font = list(size = 14), x = 0.5, xanchor = "center"),
    xaxis = list(title = "Caller"),
    yaxis = list(title = "Percent", range = c(0, 110), tickformat = ".0f"),
    barmode = "group",
    legend = list(orientation = "h", x = 0, y = 1.12),
    margin = list(l = 50, r = 20, t = 80, b = 50)
  )
}

#' Plotly interactive chromosome genome distribution plot
#' Replaces the static PDF embed in the HTML report
#' @noRd
plotly_genome_plot <- function(ref_keys, sam_keys, title = NULL) {
  parse_df <- function(keys, origin) {
    if (length(keys) == 0L) {
      return(data.frame(chr = character(), pos = integer(),
                        key = character(), origin = character(),
                        stringsAsFactors = FALSE))
    }
    parts <- strsplit(keys, ":", fixed = TRUE)
    data.frame(
      chr    = vapply(parts, `[`, character(1L), 1L),
      pos    = suppressWarnings(as.integer(vapply(parts, `[`, character(1L), 2L))),
      key    = keys,
      origin = origin,
      stringsAsFactors = FALSE
    )
  }

  df <- rbind(parse_df(ref_keys, "reference"),
              parse_df(sam_keys, "sample"))
  df <- df[!is.na(df$pos) & nzchar(df$chr), , drop = FALSE]
  if (nrow(df) == 0L) return(NULL)

  df$class <- ifelse(
    df$origin == "reference",
    ifelse(df$key %in% sam_keys, "Shared (TP)", "Reference only (FN)"),
    ifelse(df$key %in% ref_keys, "Shared (TP)", "Sample only (FP)")
  )
  df <- df[!duplicated(paste(df$key, df$class, sep = "\r")), , drop = FALSE]

  chrs <- unique(df$chr)
  max_pos <- vapply(split(df$pos, df$chr)[chrs], max, numeric(1L))
  max_pos[max_pos <= 0] <- 1
  df$norm_pos <- df$pos / max_pos[df$chr]
  df$chr_factor <- factor(df$chr, levels = rev(chrs))

  cols <- c(
    "Shared (TP)"         = "#4a4a4a",
    "Reference only (FN)" = "#2166ac",
    "Sample only (FP)"    = "#b2182b"
  )

  p <- plotly::plot_ly()
  for (cls in names(cols)) {
    sub <- df[df$class == cls, , drop = FALSE]
    if (nrow(sub) == 0L) next
    p <- p %>% plotly::add_trace(
      data = sub,
      x = ~norm_pos,
      y = ~chr_factor,
      type = "scatter",
      mode = "markers",
      name = sprintf("%s (n=%d)", cls, nrow(sub)),
      marker = list(color = cols[[cls]], size = 7, opacity = 0.8),
      text = ~sprintf("Variant: %s<br>Class: %s<br>Position: %s bp (%.1f%%)",
                      key, class, format(pos, big.mark = ","), norm_pos * 100),
      hoverinfo = "text"
    )
  }

  p %>% plotly::layout(
    title = list(text = title %||% "Genome-wide variant distribution",
                 font = list(size = 14), x = 0.5, xanchor = "center"),
    xaxis = list(title = "Normalised chromosomal position",
                 range = c(-0.02, 1.02), tickformat = ".0%"),
    yaxis = list(title = "Chromosome", type = "category"),
    legend = list(orientation = "h", x = 0, y = 1.12),
    margin = list(l = 65, r = 20, t = 75, b = 50)
  )
}

#' Plotly interactive confusion matrix and diagnostic rate overview
#' @noRd
plotly_diagnostic_dashboard <- function(st, label = "SNV") {
  tn_value <- if (length(st$tn) == 0L || is.na(st$tn)) NA_real_ else st$tn
  z <- matrix(c(st$tp, st$fn, st$fp,
                if (is.na(tn_value)) 0 else tn_value),
              nrow = 2L, byrow = TRUE)
  txt <- matrix(c(
    sprintf("<b>TP</b><br>%s", format(st$tp, big.mark = ",")),
    sprintf("<b>FN</b><br>%s", format(st$fn, big.mark = ",")),
    sprintf("<b>FP</b><br>%s", format(st$fp, big.mark = ",")),
    sprintf("<b>TN (proxy)</b><br>%s",
            if (is.na(tn_value)) "NA" else format(tn_value, big.mark = ","))
  ), nrow = 2L, byrow = TRUE)

  p_cm <- plotly::plot_ly(
    x = c("Predicted +", "Predicted -"),
    y = c("Reference +", "Reference -"),
    z = log10(z + 1),
    type = "heatmap",
    colorscale = "Blues",
    showscale = FALSE,
    text = txt,
    texttemplate = "%{text}",
    hoverinfo = "text"
  ) %>% plotly::layout(
    title = list(text = sprintf("%s Confusion Matrix", label),
                 font = list(size = 13)),
    yaxis = list(autorange = "reversed"),
    margin = list(l = 90, r = 20, t = 45, b = 45)
  )

  rates <- c(st$recall_num, st$specificity_num, st$precision_num,
             st$npv_num, st$f1_num)
  rate_names <- c("Sensitivity (TPR)", "Specificity (TNR)",
                  "PPV (Precision)", "NPV", "F1 Score")
  rate_text <- ifelse(is.na(rates), "NA", sprintf("%.2f%%", rates))
  rate_values <- rates
  rate_values[is.na(rate_values)] <- 0

  p_rates <- plotly::plot_ly(
    x = rate_values,
    y = factor(rate_names, levels = rev(rate_names)),
    type = "bar",
    orientation = "h",
    marker = list(color = c("#10b981", "#f59e0b", "#ef4444",
                            "#3b82f6", "#64748b")),
    text = rate_text,
    textposition = "outside",
    hoverinfo = "y+text"
  ) %>% plotly::layout(
    title = list(text = sprintf("%s Diagnostic Rates", label),
                 font = list(size = 13)),
    xaxis = list(title = "Percentage (%)", range = c(0, 115)),
    yaxis = list(title = ""),
    margin = list(l = 125, r = 30, t = 45, b = 45)
  )

  plotly::subplot(p_cm, p_rates, nrows = 1L, margin = 0.08,
                  titleX = TRUE, titleY = TRUE)
}

#' Plotly stacked horizontal bar chart for cross-caller TP / FN / FP
#' @noRd
plotly_caller_tp_fn_fp <- function(per_caller_metrics, title = NULL) {
  rows <- lapply(per_caller_metrics, aggregate_metrics)
  if (length(rows) == 0L) return(NULL)
  df <- data.frame(
    caller = vapply(rows, `[[`, character(1L), "caller"),
    TP = vapply(rows, `[[`, integer(1L), "tp"),
    FN = vapply(rows, `[[`, integer(1L), "fn"),
    FP = vapply(rows, `[[`, integer(1L), "fp"),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$TP, decreasing = FALSE), , drop = FALSE]

  plotly::plot_ly(df, y = ~caller, x = ~TP, type = "bar",
                  orientation = "h", name = "TP (Shared)",
                  marker = list(color = "#4a4a4a")) %>%
    plotly::add_trace(x = ~FN, type = "bar", name = "FN (Missing)",
                      marker = list(color = "#2166ac")) %>%
    plotly::add_trace(x = ~FP, type = "bar", name = "FP (Noise)",
                      marker = list(color = "#b2182b")) %>%
    plotly::layout(
      barmode = "stack",
      title = list(text = title %||% "Cross-caller TP / FN / FP counts",
                   font = list(size = 14), x = 0.5, xanchor = "center"),
      xaxis = list(title = "Variant count"),
      yaxis = list(title = "Caller"),
      legend = list(orientation = "h", x = 0, y = 1.12),
      margin = list(l = 90, r = 20, t = 75, b = 50)
    )
}

#' Apply a consistent dark dashboard theme and responsive Plotly controls
#' @noRd
plotly_dashboard_theme <- function(p) {
  if (is.null(p)) return(NULL)
  p <- plotly::layout(
    p,
    paper_bgcolor = "rgba(0,0,0,0)",
    plot_bgcolor = "rgba(0,0,0,0)",
    font = list(family = "Inter, system-ui, sans-serif", color = "#cbd5e1"),
    xaxis = list(gridcolor = "#263449", zerolinecolor = "#334155",
                 linecolor = "#334155"),
    yaxis = list(gridcolor = "#263449", zerolinecolor = "#334155",
                 linecolor = "#334155"),
    legend = list(bgcolor = "rgba(0,0,0,0)")
  )
  plotly::config(
    p, responsive = TRUE, displaylogo = FALSE,
    modeBarButtonsToRemove = c("lasso2d", "select2d")
  )
}

#' Build all Plotly widgets for one caller's graphs
#'
#' Returns named Plotly htmlwidgets used by the interactive HTML report.
#' The PDF report continues to use the static graphics from `write_graphs()`.
#' @noRd
build_plotly_graphs <- function(ref_split, sam_split, caller,
                                 total_sites, ref_vcf_full, sam_vcf_full,
                                 sample, tag) {
  out <- list()

  for (vtype in c("SNV", "INDEL")) {
    ref_keys <- variant_keys(ref_split[[vtype]])
    cmp <- compare_variant_sets(ref_split[[vtype]], sam_split[[vtype]])
    st <- concordance_stats(cmp, total_sites = as.integer(total_sites))

    out[[paste0("venn.", vtype)]] <- plotly_venn2(
      counts = list(ref_only = cmp$missing, shared = cmp$positive,
                    sam_only = cmp$noise),
      labels = c("Reference VCF", "Sample VCF"),
      title = sprintf("%s / %s -- %s Venn", sample, caller, vtype)
    )
    out[[paste0("roc.", vtype)]] <- plotly_roc_curve(
      sam_split[[vtype]], ref_keys, total_sites = total_sites,
      title = sprintf("%s / %s -- %s ROC", sample, caller, vtype)
    )
    out[[paste0("pr.", vtype)]] <- plotly_pr_curve(
      sam_split[[vtype]], ref_keys, total_sites = total_sites,
      title = sprintf("%s / %s -- %s Precision-Recall", sample, caller, vtype)
    )
    qual_ref <- suppressWarnings(as.numeric(ref_split[[vtype]]@fix[, "QUAL"]))
    qual_sam <- suppressWarnings(as.numeric(sam_split[[vtype]]@fix[, "QUAL"]))
    out[[paste0("hist.QUAL.", vtype)]] <- plotly_histogram(
      qual_ref, qual_sam, x_label = "QUAL score",
      title = sprintf("%s / %s -- %s QUAL distribution", sample, caller, vtype)
    )
    out[[paste0("diagnostic.", vtype)]] <- plotly_diagnostic_dashboard(
      st, label = paste(caller, vtype)
    )
  }

  # ---- Combined (SNV + INDEL) widgets -- computed over ALL variants -------
  # The "SNV + INDEL" subtabs show results COMPUTED over the pooled variant
  # set (both variant types together), never a side-by-side of the two
  # types: the Venn counts, the ROC / PR QUAL sweep, the QUAL histogram and
  # the diagnostic dashboard are all recomputed from the pooled variants.
  # Widget names carry the ".SNV+INDEL" suffix, which report.R routes to the
  # combined subtab only (never to the plain SNV / INDEL groups).
  all_ref_vcf <- rbind_vcf(list(ref_split$SNV, ref_split$INDEL))
  all_sam_vcf <- rbind_vcf(list(sam_split$SNV, sam_split$INDEL))
  all_ref_keys <- unique(c(variant_keys(ref_split$SNV),
                           variant_keys(ref_split$INDEL)))
  cmp_all <- compare_variant_sets(all_ref_vcf, all_sam_vcf)
  st_all <- concordance_stats(cmp_all, total_sites = as.integer(total_sites))
  out[["venn.SNV+INDEL"]] <- plotly_venn2(
    counts = list(ref_only = cmp_all$missing, shared = cmp_all$positive,
                  sam_only = cmp_all$noise),
    labels = c("Reference VCF", "Sample VCF"),
    title = sprintf("%s / %s -- SNV+INDEL Venn", sample, caller)
  )
  out[["roc.SNV+INDEL"]] <- plotly_roc_curve(
    all_sam_vcf, all_ref_keys, total_sites = total_sites,
    title = sprintf("%s / %s -- SNV+INDEL ROC", sample, caller)
  )
  out[["pr.SNV+INDEL"]] <- plotly_pr_curve(
    all_sam_vcf, all_ref_keys, total_sites = total_sites,
    title = sprintf("%s / %s -- SNV+INDEL Precision-Recall", sample, caller)
  )
  qual_ref_all <- if (!is.null(all_ref_vcf))
    suppressWarnings(as.numeric(all_ref_vcf@fix[, "QUAL"])) else numeric(0)
  qual_sam_all <- if (!is.null(all_sam_vcf))
    suppressWarnings(as.numeric(all_sam_vcf@fix[, "QUAL"])) else numeric(0)
  out[["hist.QUAL.SNV+INDEL"]] <- plotly_histogram(
    qual_ref_all, qual_sam_all, x_label = "QUAL score",
    title = sprintf("%s / %s -- SNV+INDEL QUAL distribution", sample, caller)
  )
  out[["diagnostic.SNV+INDEL"]] <- plotly_diagnostic_dashboard(
    st_all, label = paste(caller, "SNV+INDEL")
  )

  # Variant-length histogram (combined SNV + INDEL)
  len_ref <- ref_split$SNV
  len_sam <- sam_split$SNV
  if (vcf_count(ref_split$INDEL) > 0L || vcf_count(sam_split$INDEL) > 0L) {
    len_ref <- rbind_vcf(list(ref_split$SNV, ref_split$INDEL))
    len_sam <- rbind_vcf(list(sam_split$SNV, sam_split$INDEL))
  }
  out[["hist.length"]] <- plotly_length_histogram(
    len_ref, len_sam,
    title = sprintf("%s / %s -- variant length distribution", sample, caller)
  )

  # DP and AF histograms
  for (field in c("DP", "AF")) {
    ref_vals <- extract_format_field(ref_vcf_full, field)
    sam_vals <- extract_format_field(sam_vcf_full, field)
    if (length(ref_vals) == 0L && length(sam_vals) == 0L) next
    out[[paste0("hist.", field)]] <- plotly_histogram(
      ref_vals, sam_vals, x_label = field,
      title = sprintf("%s / %s -- %s distribution", sample, caller, field)
    )
  }

  # Genome-wide plot is now a native Plotly scatter, not a static PDF embed.
  all_ref <- unique(c(variant_keys(ref_split$SNV),
                      variant_keys(ref_split$INDEL)))
  all_sam <- unique(c(variant_keys(sam_split$SNV),
                      variant_keys(sam_split$INDEL)))
  out[["genome.plot"]] <- plotly_genome_plot(
    all_ref, all_sam,
    title = sprintf("%s / %s -- Genome-wide variant distribution",
                    sample, caller)
  )

  out <- Filter(Negate(is.null), out)
  lapply(out, plotly_dashboard_theme)
}
