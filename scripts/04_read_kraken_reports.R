read_kraken_reports_advanced <- function(files, sample_names = basename(files), study_names = rep("study1", length(files)), controls = rep(FALSE, length(files))) {
# Core function: Read multi-sample Kraken reports consistently while retaining study, control, RPM, and RPMM fields.
  if (!(length(files) == length(sample_names) && length(files) == length(study_names) && length(files) == length(controls))) stop("Report and metadata lengths are inconsistent")
  rows <- lapply(seq_along(files), function(i) {
    x <- read.delim(files[i], header = FALSE, fill = TRUE, quote = "", comment.char = "")
    if (ncol(x) < 8L) stop("Kraken reportrequires at least 8 columns: ", files[i])
    x <- x[, 1:8]; names(x) <- c("percent", "reads", "direct", "minimizers", "unique_minimizers", "rank", "taxid", "name")
    x$name <- trimws(x$name); x$taxid <- as.character(x$taxid)
    total <- sum(head(x$reads, 2), na.rm = TRUE)
    microbial <- sum(x$reads[x$name %in% c("Bacteria", "Fungi", "Viruses")], na.rm = TRUE)
    x$sample <- sample_names[i]; x$study <- study_names[i]; x$control <- as.logical(controls[i])
    x$rpm <- if (total > 0) x$reads / total * 1e6 else 0
    x$rpmm <- if (microbial > 0) x$reads / microbial * 1e6 else 0
    x[, c("sample", "study", "control", "rank", "taxid", "name", "reads", "minimizers", "unique_minimizers", "rpm", "rpmm")]
  })
  do.call(rbind, rows)
}
