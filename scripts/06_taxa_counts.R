#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))), "common.R"))
args <- parse_cli(); require_args(args, c("sample", "fa1", "taxa", "kraken_report", "out_dir"))
sample <- as.character(args$sample); out_dir <- ensure_dir(args$out_dir)
cb_len <- num_arg(args, "cb_len", 16, 1, 100, TRUE); umi_len <- num_arg(args, "umi_len", 10, 1, 100, TRUE)
correct_barcodes <- bool_arg(args, "correct_barcodes", !is.null(args$barcode_whitelist))
correct_umis <- bool_arg(args, "correct_umis", TRUE)
write_empty_counts <- function(reason) {
  empty <- data.frame(barcode = character(), taxid = character(), sample = character(), raw_reads = integer(), raw_umis = integer(), corrected_umis = integer(),
                      rank = character(), name = character(), ambient_fraction = numeric(), ambient_reads = integer(), cell_total_microbial_umis = numeric(),
                      ambient_expected_umis = numeric(), ambient_adjusted_umis = numeric())
  write_tsv(empty, file.path(out_dir, paste0(sample, ".barcode_taxa_counts.tsv")))
  write_tsv(data.frame(sample = sample, status = "no_countable_records", reason = reason, input_assignments = 0, output_barcodes = 0, output_taxa = 0),
            file.path(out_dir, paste0(sample, ".counts.qc.tsv")))
  cat("No countable records; complete empty outputs were generated\n")
}

taxa <- read_tsv(args$taxa, FALSE, "taxaFile")
target_taxids <- unique(as.character(taxa[[1]])); target_taxids <- target_taxids[!is.na(target_taxids) & nzchar(target_taxids) & target_taxids != "taxid"]
if (!length(target_taxids)) stop("taxa file contains no valid taxid", call. = FALSE)

lines <- readLines(ensure_file(args$fa1, "FASTA1"), warn = FALSE); h <- which(startsWith(lines, ">"))
if (!length(h)) {
  write_empty_counts("Microbial FASTA is empty")
  quit(save = "no", status = 0L)
}
ends <- c(h[-1] - 1L, length(lines))
seqs <- vapply(seq_along(h), function(i) paste0(lines[(h[i] + 1L):ends[i]], collapse = ""), character(1))
headers <- sub("^>", "", lines[h]); assigned <- sub(".*taxid\\|([^[:space:]]+).*", "\\1", headers)
reads <- data.frame(barcode = substr(seqs, 1, cb_len), umi = substr(seqs, cb_len + 1L, cb_len + umi_len), assigned_taxid = assigned)

report <- read.delim(ensure_file(args$kraken_report, "Kraken report"), header = FALSE, fill = TRUE, quote = "", comment.char = "")
if (ncol(report) < 8L) stop("Kraken reportrequires at least 8 columns", call. = FALSE)
names(report)[1:8] <- c("percent", "reads", "direct", "minimizers", "unique", "rank", "taxid", "name")
raw_names <- as.character(report$name)
report$taxid <- as.character(report$taxid); report$name <- trimws(raw_names)
indent <- nchar(raw_names) - nchar(sub("^\\s+", "", raw_names)); stack <- integer(); lineage <- vector("list", nrow(report))
for (i in seq_len(nrow(report))) {
  while (length(stack) && indent[tail(stack, 1)] >= indent[i]) stack <- head(stack, -1L)
  lineage[[i]] <- c(report$taxid[stack], report$taxid[i]); stack <- c(stack, i)
}
names(lineage) <- report$taxid

assignment <- do.call(rbind, lapply(target_taxids, function(t) {
# Core function: Aggregate descendant reads to selected target taxa while retaining target taxids.
  children <- report$taxid[vapply(lineage, function(z) t %in% z, logical(1))]
  idx <- which(reads$assigned_taxid %in% children)
  if (!length(idx)) return(NULL)
  data.frame(read_index = idx, taxid = t)
}))
if (is.null(assignment) || !nrow(assignment)) {
  write_empty_counts("Selected taxa have no matching reads in the current sample")
  quit(save = "no", status = 0L)
}
d <- cbind(reads[assignment$read_index, c("barcode", "umi")], taxid = assignment$taxid)

ambient_fraction <- data.frame(taxid = character(), ambient_fraction = numeric(), ambient_reads = integer())
# Substantive enhancement: Estimate ambient composition from empty-droplet barcodes without overwriting raw counts.
ambient_barcodes <- character()
normalize_barcode <- function(x) sub("-[0-9]+$", "", trimws(as.character(x)))
if (!is.null(args$ambient_barcodes)) {
  ambient_barcodes <- unique(normalize_barcode(readLines(ensure_file(args$ambient_barcodes, "ambient barcodes"), warn = FALSE)))
  ambient_barcodes <- ambient_barcodes[nzchar(ambient_barcodes)]
  ambient <- d[d$barcode %in% ambient_barcodes, ]
  if (nrow(ambient)) {
    ambient_counts <- table(ambient$taxid)
    ambient_fraction <- data.frame(taxid = names(ambient_counts), ambient_fraction = as.numeric(ambient_counts) / sum(ambient_counts), ambient_reads = as.integer(ambient_counts))
  }
}

single_edit_neighbors <- function(sequence) {
# Substantive enhancement: Enumerate single-base neighbors and use membership lookup instead of scanning the whitelist.
  bases <- c("A", "C", "G", "T")
  chars <- strsplit(sequence, "", fixed = TRUE)[[1]]
  unique(unlist(lapply(seq_along(chars), function(i) {
    replacements <- setdiff(bases, chars[i])
    vapply(replacements, function(base) {
      candidate <- chars; candidate[i] <- base; paste0(candidate, collapse = "")
    }, character(1))
  }), use.names = FALSE))
}

d$barcode_raw <- d$barcode
if (!is.null(args$barcode_whitelist)) {
# Substantive enhancement: Correct a barcode only when it has one unique edit-distance-one whitelist target.
# Substantive enhancement: Remove common 10x suffixes such as -1 so valid barcodes are retained.
  whitelist <- unique(normalize_barcode(readLines(ensure_file(args$barcode_whitelist, "barcode whitelist"), warn = FALSE)))
  whitelist <- whitelist[nzchar(whitelist)]
  if (correct_barcodes) {
    observed <- unique(d$barcode); mapping <- setNames(observed, observed)
    for (bc in setdiff(observed, whitelist)) {
      hit <- single_edit_neighbors(bc)
      hit <- hit[hit %in% whitelist]
      if (length(hit) == 1L) mapping[[bc]] <- hit
    }
    d$barcode <- unname(mapping[d$barcode])
  }
  d <- d[d$barcode %in% whitelist, ]
} else if (length(ambient_barcodes)) {
  d <- d[!d$barcode %in% ambient_barcodes, ]
}
if (!nrow(d)) {
  write_empty_counts("No records remained after barcode filtering")
  quit(save = "no", status = 0L)
}

collapse_umis <- function(umis) {
# Substantive enhancement: Use directional UMI rules to merge adjacent UMIs likely caused by sequencing errors.
  counts <- sort(table(umis), decreasing = TRUE); parent <- setNames(names(counts), names(counts))
  if (!correct_umis || length(counts) < 2L) return(parent)
  ids <- names(counts)
  rank <- setNames(seq_along(ids), ids)
# Substantive enhancement: Check only observed single-base UMI neighbors instead of all pairs.
  for (i in seq_along(ids)) {
    neighbors <- single_edit_neighbors(ids[i])
    neighbors <- neighbors[neighbors %in% ids]
    for (neighbor in neighbors) {
      j <- rank[[neighbor]]
      if (j <= i || counts[i] < counts[j]) next
      if (counts[i] >= 2 * counts[j] - 1) parent[[neighbor]] <- parent[[ids[i]]]
    }
  }
  parent
}

groups <- split(d, interaction(d$barcode, d$taxid, drop = TRUE)); corrected <- do.call(rbind, lapply(groups, function(g) {
  map <- collapse_umis(g$umi); g$corrected_umi <- unname(map[g$umi]); g
}))
counts <- do.call(rbind, lapply(split(corrected, interaction(corrected$barcode, corrected$taxid, drop = TRUE)), function(g)
  data.frame(sample = sample, barcode = g$barcode[1], taxid = g$taxid[1], raw_reads = nrow(g), raw_umis = length(unique(g$umi)), corrected_umis = length(unique(g$corrected_umi)))))
# Substantive enhancement: Deduplicate taxid metadata before merging to prevent Cartesian duplication.
meta <- unique(report[match(unique(counts$taxid), report$taxid), c("taxid", "rank", "name"), drop = FALSE])
counts <- merge(counts, meta, by = "taxid", all.x = TRUE); counts <- counts[order(counts$barcode, -counts$corrected_umis, counts$taxid), ]
counts <- merge(counts, ambient_fraction, by = "taxid", all.x = TRUE)
counts$ambient_fraction[is.na(counts$ambient_fraction)] <- 0; counts$ambient_reads[is.na(counts$ambient_reads)] <- 0L
cell_totals <- aggregate(corrected_umis ~ barcode, counts, sum); names(cell_totals)[2] <- "cell_total_microbial_umis"
counts <- merge(counts, cell_totals, by = "barcode", all.x = TRUE)
counts$ambient_expected_umis <- counts$cell_total_microbial_umis * counts$ambient_fraction
# Core function: Retain raw, UMI-corrected, and ambient-adjusted counts.
counts$ambient_adjusted_umis <- pmax(0, counts$corrected_umis - counts$ambient_expected_umis)
counts <- counts[order(counts$barcode, -counts$corrected_umis, counts$taxid), ]
write_tsv(counts, file.path(out_dir, paste0(sample, ".barcode_taxa_counts.tsv")))

barcode_qc <- data.frame(sample = sample, input_assignments = nrow(d), corrected_barcode_assignments = sum(d$barcode != d$barcode_raw),
                         output_barcodes = length(unique(counts$barcode)), output_taxa = length(unique(counts$taxid)),
                         raw_umis = sum(counts$raw_umis), corrected_umis = sum(counts$corrected_umis),
                         ambient_barcodes = length(ambient_barcodes), ambient_adjusted_umis = sum(counts$ambient_adjusted_umis))
write_tsv(barcode_qc, file.path(out_dir, paste0(sample, ".counts.qc.tsv")))
cat("Count matrix completed: ", sample, "\n", sep = "")
