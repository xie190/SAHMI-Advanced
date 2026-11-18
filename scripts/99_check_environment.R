#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))), "common.R"))
args <- parse_cli()

# Core function: Check R, Python, optional readxl, Kraken, and the database path.
checks <- data.frame(component = c("R", "Python3", "readxl", "Kraken executable", "Kraken database"),
                     required = c(TRUE, TRUE, FALSE, !is.null(args$kraken), !is.null(args$database)),
                     available = FALSE, detail = "")
checks$available[1] <- getRversion() >= "4.0.0"; checks$detail[1] <- as.character(getRversion())
python <- Sys.which(if (is.null(args$python)) "python3" else args$python)
checks$available[2] <- nzchar(python); checks$detail[2] <- python
checks$available[3] <- requireNamespace("readxl", quietly = TRUE)
checks$detail[3] <- if (checks$available[3]) as.character(packageVersion("readxl")) else "Required only for Excel background input"
checks$available[4] <- if (is.null(args$kraken)) NA else file.exists(args$kraken)
checks$detail[4] <- if (is.null(args$kraken)) "Not checked" else args$kraken
checks$available[5] <- if (is.null(args$database)) NA else dir.exists(args$database)
checks$detail[5] <- if (is.null(args$database)) "Not checked" else args$database
print(checks, row.names = FALSE)
failed <- which(checks$required & !is.na(checks$available) & !checks$available)
if (length(failed)) quit(save = "no", status = 1L)
