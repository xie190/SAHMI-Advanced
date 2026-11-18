options(stringsAsFactors = FALSE, warn = 1)

parse_cli <- function(x = commandArgs(trailingOnly = TRUE)) {
# Core function: Provide consistent command-line parsing for all R scripts.
  out <- list(); i <- 1L
  while (i <= length(x)) {
    if (!startsWith(x[[i]], "--")) stop("Unrecognized argument: ", x[[i]], call. = FALSE)
    key <- sub("^--", "", x[[i]])
    if (i == length(x) || startsWith(x[[i + 1L]], "--")) {
      out[[key]] <- TRUE; i <- i + 1L
    } else {
      out[[key]] <- x[[i + 1L]]; i <- i + 2L
    }
  }
  out
}

require_args <- function(args, keys) {
  missing <- keys[!vapply(keys, function(k) !is.null(args[[k]]) && nzchar(as.character(args[[k]])), logical(1))]
  if (length(missing)) stop("Missing required arguments: ", paste(missing, collapse = ", "), call. = FALSE)
}

num_arg <- function(args, key, default, lower = -Inf, upper = Inf, integer = FALSE) {
  value <- if (is.null(args[[key]])) default else suppressWarnings(as.numeric(args[[key]]))
  if (length(value) != 1L || !is.finite(value) || value < lower || value > upper) stop("Argument --", key, " is invalid", call. = FALSE)
  if (integer) as.integer(value) else value
}

bool_arg <- function(args, key, default = FALSE) {
  if (is.null(args[[key]])) return(default)
  value <- tolower(as.character(args[[key]]))
  if (value %in% c("true", "t", "1", "yes", "y")) return(TRUE)
  if (value %in% c("false", "f", "0", "no", "n")) return(FALSE)
  stop("Argument --", key, " must be TRUE or FALSE", call. = FALSE)
}

ensure_file <- function(path, label = "File") {
  if (!file.exists(path)) stop(label, " does not exist: ", path, call. = FALSE)
  normalizePath(path, mustWork = TRUE)
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("Cannot create directory: ", path, call. = FALSE)
  normalizePath(path, mustWork = TRUE)
}

read_tsv <- function(path, header = TRUE, label = "TSV file") {
  ensure_file(path, label)
  tryCatch(read.delim(path, header = header, check.names = FALSE, quote = "", comment.char = "", fill = TRUE),
           error = function(e) stop("Failed to read ", label, ": ", conditionMessage(e), call. = FALSE))
}

# Core function: Support original whitespace-delimited tables and advanced TSV tables.
read_table_flexible <- function(path, header = TRUE, label = "table") {
  ensure_file(path, label)
  first <- readLines(path, n = 1L, warn = FALSE)
  if (length(first) && grepl("\t", first, fixed = TRUE)) return(read_tsv(path, header, label))
  tryCatch(read.table(path, header = header, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "", quote = ""),
           error = function(e) stop("Failed to read ", label, ": ", conditionMessage(e), call. = FALSE))
}

write_tsv <- function(x, path, header = TRUE) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = header, na = "NA")
}

run_command <- function(command, args, stdout = "", stderr = "") {
# Core function: Run external commands with structured arguments and stop on nonzero status.
  quoted_args <- vapply(as.character(args), shQuote, character(1))
  status <- system2(command, args = quoted_args, stdout = stdout, stderr = stderr)
  if (!identical(status, 0L)) stop("External command failed: ", command, " with exit code ", status, call. = FALSE)
  invisible(status)
}

safe_spearman <- function(x, y) {
# Core function: Return NA safely for insufficient samples, invariant data, or test errors.
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3L || length(unique(x)) < 2L || length(unique(y)) < 2L) return(c(rho = NA_real_, p = NA_real_))
  z <- suppressWarnings(tryCatch(cor.test(x, y, method = "spearman", exact = FALSE), error = function(e) NULL))
  if (is.null(z)) c(rho = NA_real_, p = NA_real_) else c(rho = unname(z$estimate), p = z$p.value)
}

script_dir <- function() {
  argv <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", argv[grepl("^--file=", argv)])
  if (!length(file_arg)) return(normalizePath(".", mustWork = TRUE))
  dirname(normalizePath(file_arg[[1]], mustWork = TRUE))
}
