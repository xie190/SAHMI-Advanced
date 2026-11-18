#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))), "common.R"))
args <- parse_cli()
require_args(args, c("sample", "kraken_output", "kraken_report", "fq1", "out_dir"))

sample <- as.character(args$sample)
out <- ensure_dir(args$out_dir)
report <- read.delim(ensure_file(args$kraken_report, "Kraken report"), header = FALSE, fill = TRUE, quote = "", comment.char = "")
if (ncol(report) < 8L) stop("Kraken reportrequires at least 8 columns", call. = FALSE)
names(report)[1:8] <- c("percent", "reads", "direct", "minimizers", "unique", "rank", "taxid", "name")
raw_names <- as.character(report$name)
report$taxid <- as.character(report$taxid)

indent <- nchar(raw_names) - nchar(sub("^\\s+", "", raw_names))
clean_name <- trimws(raw_names)
roots <- which(clean_name %in% c("Bacteria", "Fungi", "Viruses"))
# Substantive enhancement: Use Kraken taxonomy indentation to extract all descendant taxids of bacteria, fungi, and viruses instead of fuzzy text matching.
keep_rows <- integer()
for (root in roots) {
  end <- root
  while (end < nrow(report) && indent[end + 1L] > indent[root]) end <- end + 1L
  keep_rows <- c(keep_rows, root:end)
}
micro_taxids <- unique(report$taxid[unique(keep_rows)])
micro_taxids <- micro_taxids[!is.na(micro_taxids) & nzchar(micro_taxids)]

kraken_path <- ensure_file(args$kraken_output, "Kraken raw output")
con <- file(kraken_path, "r")
selected_ids <- character(); selected_taxids <- character(); selected_lines <- character()
# Core function: Read Kraken output in chunks instead of loading the entire file.
repeat {
  lines <- readLines(con, n = 100000L, warn = FALSE)
  if (!length(lines)) break
  fields <- strsplit(lines, "\t", fixed = TRUE)
  valid <- lengths(fields) >= 3L
  taxid <- vapply(fields[valid], function(z) sub(".*\\(taxid[[:space:]]+([^)]*)\\).*", "\\1", z[[3]]), character(1))
  taxid_all <- rep(NA_character_, length(fields)); taxid_all[valid] <- taxid
  hit <- valid
  hit[valid] <- taxid %in% micro_taxids
  if (any(hit)) {
    selected_lines <- c(selected_lines, lines[hit])
    hit_ids <- vapply(fields[hit], function(z) z[[2]], character(1))
    selected_ids <- c(selected_ids, hit_ids)
    selected_taxids <- c(selected_taxids, setNames(taxid_all[hit], hit_ids))
  }
}
close(con)
micro_output <- file.path(out, paste0(sample, ".microbiome.output.txt"))
writeLines(selected_lines, micro_output, useBytes = TRUE)
selected_ids <- unique(selected_ids)
selected_taxids <- selected_taxids[!duplicated(names(selected_taxids))]

extract_fastq <- function(path, destination) {
# Substantive enhancement: Extract FASTA records directly by read ID without grep, awk, or temporary line-number files.
  input <- file(ensure_file(path, "classified FASTQ"), "r"); output <- file(destination, "w")
  on.exit({close(input); close(output)}, add = TRUE)
  repeat {
    block <- readLines(input, n = 400000L, warn = FALSE)
    if (!length(block)) break
    usable <- length(block) - length(block) %% 4L
    if (usable != length(block)) stop("Incomplete FASTQ record: ", path, call. = FALSE)
    mat <- matrix(block, ncol = 4L, byrow = TRUE)
    ids <- sub("^@", "", sub("[[:space:]].*$", "", mat[, 1]))
    hit <- ids %in% selected_ids
    if (any(hit)) {
      # Core function: Write the Kraken taxid into FASTA headers so downstream barcode-by-taxon counts retain assignments.
      fasta_headers <- paste0(sub("^@", ">", mat[hit, 1]), " taxid|", unname(selected_taxids[ids[hit]]))
      fasta <- as.vector(t(cbind(fasta_headers, mat[hit, 2])))
      writeLines(fasta, output, useBytes = TRUE)
    }
  }
}

fa1 <- file.path(out, paste0(sample, "_1.microbiome.fa")); extract_fastq(args$fq1, fa1)
fa2 <- NA_character_
if (!is.null(args$fq2)) { fa2 <- file.path(out, paste0(sample, "_2.microbiome.fa")); extract_fastq(args$fq2, fa2) }
write_tsv(data.frame(sample = sample, selected_reads = length(selected_ids), fa1 = fa1, fa2 = fa2,
                     microbiome_output = micro_output), file.path(out, paste0(sample, ".extraction.outputs.tsv")))
cat("Microbial read extraction completed: ", length(selected_ids), "\n", sep = "")
