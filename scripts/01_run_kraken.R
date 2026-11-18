#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))), "common.R"))
args <- parse_cli()
require_args(args, c("sample", "fq1", "out_dir", "kraken", "database"))

sample <- as.character(args$sample)
fq1 <- ensure_file(args$fq1, "FASTQ1")
fq2 <- if (!is.null(args$fq2)) ensure_file(args$fq2, "FASTQ2") else NULL
paired <- bool_arg(args, "paired", !is.null(fq2))
if (paired && is.null(fq2)) stop("Paired-end mode requires --fq2", call. = FALSE)
threads <- num_arg(args, "threads", 24, 1, 1024, TRUE)
out <- ensure_dir(args$out_dir)
kraken <- ensure_file(args$kraken, "Kraken2 or compatible executable")
database <- ensure_dir(args$database)
kreport2mpa <- if (is.null(args$kreport2mpa)) file.path(script_dir(), "kreport2mpa.py") else ensure_file(args$kreport2mpa, "kreport2mpa.py")
python <- if (is.null(args$python)) "python3" else as.character(args$python)

report <- file.path(out, paste0(sample, ".kraken.report.txt"))
raw_output <- file.path(out, paste0(sample, ".kraken.output.txt"))
classified_pattern <- file.path(out, if (paired) paste0(sample, "#.classified.fq") else paste0(sample, ".classified.fq"))
kraken_args <- c("--db", database, "--threads", threads, "--use-names", "--report-minimizer-data",
                 "--classified-out", classified_pattern, "--output", raw_output, "--report", report)
# Substantive enhancement: Build separate Kraken arguments for single-end and paired-end data, avoiding --paired in single-end mode.
if (paired) kraken_args <- c(kraken_args, "--paired", fq1, fq2) else kraken_args <- c(kraken_args, fq1)
# Core function: Run classification and check the external command exit status.
run_command(kraken, kraken_args)

x <- read.delim(report, header = FALSE, fill = TRUE, quote = "", comment.char = "")
if (ncol(x) < 8L) stop("Kraken report has fewer than 8 columns; enable --report-minimizer-data", call. = FALSE)
standard <- x[, c(1, 2, 3, 6, 7, 8)]
# Core function: Retain the extended report and create the standard six-column report required for MPA conversion.
standard_path <- file.path(out, paste0(sample, ".kraken.report.std.txt"))
write.table(standard, standard_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
mpa <- file.path(out, paste0(sample, ".kraken.report.mpa.txt"))
run_command(python, c(kreport2mpa, "-r", standard_path, "-o", mpa, "--intermediate-ranks"))

outputs <- data.frame(sample = sample, report = report, standard_report = standard_path,
                      mpa_report = mpa, kraken_output = raw_output,
                      classified_fq1 = if (paired) sub("#", "_1", classified_pattern, fixed = TRUE) else classified_pattern,
                      classified_fq2 = if (paired) sub("#", "_2", classified_pattern, fixed = TRUE) else NA_character_)
write_tsv(outputs, file.path(out, paste0(sample, ".classification.outputs.tsv")))
cat("Classification completed: ", sample, "\n", sep = "")
