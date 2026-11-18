#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))), "common.R"))
args <- parse_cli(); require_args(args, c("evidence", "out_dir"))
out_dir <- ensure_dir(args$out_dir); evidence <- read_tsv(args$evidence, TRUE, "candidate evidence")
required <- c("sample", "taxid", "baseline_pass", "extended_pass", "confidence_score", "barcode_rho", "unique_fraction")
if (!all(required %in% names(evidence))) stop("Candidate evidence table is missing plotting columns", call. = FALSE)
to_logical <- function(x) tolower(as.character(x)) %in% c("true", "t", "1", "yes")
evidence$baseline_pass <- to_logical(evidence$baseline_pass); evidence$extended_pass <- to_logical(evidence$extended_pass)
pdf(file.path(out_dir, "SAHMI-Advanced_report.pdf"), width = 10, height = 8, onefile = TRUE)
# Core function: Generate a complete report for empty or all-NA evidence.
blank_panel <- function(title, message = "No finite data available") {
  plot.new(); title(main = title); text(0.5, 0.5, message, col = "grey40")
}
safe_hist <- function(x, title) {
  x <- suppressWarnings(as.numeric(x)); x <- x[is.finite(x)]
  if (!length(x)) blank_panel(title) else hist(x, breaks = seq(0, 100, 5), col = "#67A9CF", border = "white", xlab = "Evidence score", main = title)
}
safe_scatter <- function(x, y, status, xlab, ylab, title, cex = 1) {
  x <- suppressWarnings(as.numeric(x)); y <- suppressWarnings(as.numeric(y)); ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(blank_panel(title))
  cex <- rep_len(cex, length(x)); plot(x[ok], y[ok], pch = 19, cex = cex[ok], col = palette[status[ok]], xlab = xlab, ylab = ylab, main = title)
  legend("bottomright", legend = names(palette), col = palette, pch = 19, bty = "n")
}

counts <- c(baseline = sum(evidence$baseline_pass), rescued = sum(evidence$extended_pass & !evidence$baseline_pass), exploratory = sum(!evidence$extended_pass))
# Core function: Display baseline, rescued, and exploratory candidates separately.
barplot(counts, col = c("#2166AC", "#F4A261", "grey80"), ylab = "Sample-taxon candidates", main = "Baseline preservation and evidence-supported rescue")
safe_hist(evidence$confidence_score, "Candidate evidence scores")

status <- ifelse(evidence$baseline_pass, "Baseline", ifelse(evidence$extended_pass, "Rescued", "Exploratory"))
palette <- c(Baseline = "#2166AC", Rescued = "#F4A261", Exploratory = "grey75")
safe_scatter(evidence$barcode_rho, evidence$unique_fraction, status, "Barcode Spearman rho", "Unique k-mer fraction", "Barcode evidence")

if (all(c("specific_kmers", "paired_consistency") %in% names(evidence))) {
# Core function: Display species-specific k-mers, paired consistency, and combined evidence scores.
  size <- pmax(0.7, pmin(2.5, sqrt(as.numeric(evidence$specific_kmers) + 1)))
  safe_scatter(evidence$paired_consistency, evidence$confidence_score, status, "Paired-read consistency", "Evidence score", "Sequence-specific and paired evidence", size)
}

if (!is.null(args$counts) && file.exists(args$counts)) {
# Core function: Prefer ambient-adjusted counts for heatmaps and fall back to corrected counts.
  x <- read_tsv(args$counts, TRUE, "count table")
  value_col <- if ("ambient_adjusted_umis" %in% names(x)) "ambient_adjusted_umis" else if ("corrected_umis" %in% names(x)) "corrected_umis" else NULL
  if (!is.null(value_col) && nrow(x)) {
    totals <- aggregate(x[[value_col]], list(taxid = x$taxid), sum); names(totals)[2] <- "total"
    top <- head(totals$taxid[order(-totals$total)], 25L); y <- x[x$taxid %in% top, ]
    plot_data <- data.frame(value = y[[value_col]], taxid = y$taxid, barcode = y$barcode)
    matrix_values <- xtabs(value ~ taxid + barcode, data = plot_data)
    if (nrow(matrix_values) && ncol(matrix_values)) {
      image(t(log1p(as.matrix(matrix_values))[nrow(matrix_values):1, , drop = FALSE]), axes = FALSE,
            col = colorRampPalette(c("white", "#67A9CF", "#2166AC"))(100), main = "Top taxa across cell barcodes")
      axis(2, at = seq(0, 1, length.out = nrow(matrix_values)), labels = rev(rownames(matrix_values)), las = 2, cex.axis = 0.55)
    }
  }
}
dev.off()
write_tsv(data.frame(metric = names(counts), value = as.numeric(counts)), file.path(out_dir, "report_summary.tsv"))
cat("Report completed\n")
