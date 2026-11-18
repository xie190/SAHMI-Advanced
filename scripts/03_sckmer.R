#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))), "common.R"))
args <- parse_cli()
require_args(args, c("sample", "fa1", "microbiome_output", "kraken_report", "out_dir"))

sample <- as.character(args$sample); out_dir <- ensure_dir(args$out_dir)
cb_len <- num_arg(args, "cb_len", 16, 1, 100, TRUE)
umi_len <- num_arg(args, "umi_len", 10, 0, 100, TRUE)
kmer_len <- num_arg(args, "kmer_len", 35, 1, 1000, TRUE)
min_frac <- num_arg(args, "min_frac", 0.5, 0, 1)
max_reads_per_taxon <- num_arg(args, "max_reads_per_taxon", 0, 0, 1e9, TRUE)
seed <- num_arg(args, "seed", 20261005, 1, .Machine$integer.max, TRUE)
write_kmer_evidence <- bool_arg(args, "write_kmer_evidence", TRUE)
host_taxid <- if (is.null(args$host_taxid)) "9606" else as.character(args$host_taxid)
ranks <- strsplit(if (is.null(args$ranks)) "G,S" else as.character(args$ranks), ",", fixed = TRUE)[[1]]
ranks <- trimws(ranks)

read_fasta <- function(path) {
  lines <- readLines(ensure_file(path, "FASTA"), warn = FALSE)
  headers <- which(startsWith(lines, ">"))
  if (!length(headers)) return(data.frame(id = character(), header = character(), sequence = character()))
  ends <- c(headers[-1L] - 1L, length(lines))
  sequences <- vapply(seq_along(headers), function(i) paste0(lines[(headers[i] + 1L):ends[i]], collapse = ""), character(1))
  ids <- sub("^>", "", lines[headers])
  data.frame(id = sub("[[:space:]].*$", "", ids), header = ids, sequence = sequences)
}

fa1 <- read_fasta(args$fa1)
fa2 <- if (!is.null(args$fa2) && nzchar(args$fa2)) read_fasta(args$fa2) else NULL
if (!is.null(fa2)) {
  common_ids <- intersect(fa1$id, fa2$id)
  fa1 <- fa1[match(common_ids, fa1$id), ]; fa2 <- fa2[match(common_ids, fa2$id), ]
}
reads <- data.frame(id = fa1$id, barcode = substr(fa1$sequence, 1L, cb_len),
                    umi = if (umi_len > 0) substr(fa1$sequence, cb_len + 1L, cb_len + umi_len) else rep("", nrow(fa1)),
                    r1 = fa1$sequence, r2 = if (is.null(fa2)) rep(NA_character_, nrow(fa1)) else fa2$sequence)

report <- read.delim(ensure_file(args$kraken_report, "Kraken report"), header = FALSE, fill = TRUE, quote = "", comment.char = "")
if (ncol(report) < 8L) stop("Kraken reportrequires at least 8 columns", call. = FALSE)
names(report)[1:8] <- c("percent", "reads", "direct", "minimizers", "unique", "rank", "taxid", "name")
report$taxid <- as.character(report$taxid)
indent <- nchar(report$name) - nchar(sub("^\\s+", "", report$name))
report$name <- trimws(report$name)

lineages <- vector("list", nrow(report)); stack_rows <- integer()
# Substantive enhancement: Build lineage and descendant indexes once instead of repeatedly parsing MPA paths for every taxon.
for (i in seq_len(nrow(report))) {
  while (length(stack_rows) && indent[tail(stack_rows, 1)] >= indent[i]) stack_rows <- head(stack_rows, -1L)
  lineages[[i]] <- c(report$taxid[stack_rows], report$taxid[i])
  stack_rows <- c(stack_rows, i)
}
names(lineages) <- report$taxid
target_taxids <- unique(report$taxid[report$rank %in% ranks & report$taxid != host_taxid])
descendants <- lapply(target_taxids, function(t) report$taxid[vapply(lineages, function(z) t %in% z, logical(1))])
names(descendants) <- target_taxids

microbiome_output_path <- ensure_file(args$microbiome_output, "microbiome output")
if (file.info(microbiome_output_path)$size == 0) {
  raw <- data.frame(status = character(), id = character(), classification = character(), length = character(), mapping = character(), assigned_taxid = character())
} else {
  raw <- read.delim(microbiome_output_path, header = FALSE, fill = TRUE, quote = "", comment.char = "")
  if (ncol(raw) < 5L) stop("microbiome output requires at least 5 columns", call. = FALSE)
  names(raw)[1:5] <- c("status", "id", "classification", "length", "mapping")
  raw$assigned_taxid <- sub(".*\\(taxid[[:space:]]+([^)]*)\\).*", "\\1", raw$classification)
  raw <- raw[raw$id %in% reads$id, ]
}
read_index <- match(raw$id, reads$id)

parse_mate <- function(mapping, sequence, allowed, host) {
# Core function: Parse Kraken k-mer mappings for each mate while applying host exclusion and target-lineage fraction checks.
  empty <- list(kmers = character(), target_fraction = 0, host_hit = FALSE, informative = FALSE)
  if (is.na(mapping) || !nzchar(trimws(mapping)) || is.na(sequence)) return(empty)
  tokens <- strsplit(trimws(mapping), "[[:space:]]+")[[1]]
  parts <- strsplit(tokens, ":", fixed = TRUE)
  ids <- vapply(parts, function(z) z[[1]], character(1))
  counts <- suppressWarnings(as.integer(vapply(parts, function(z) if (length(z) >= 2L) z[[2]] else NA_character_, character(1))))
  valid <- is.finite(counts) & counts > 0
  ids <- ids[valid]; counts <- counts[valid]
  if (!length(counts)) return(empty)
  if (host %in% ids) return(list(kmers = character(), target_fraction = 0, host_hit = TRUE, informative = TRUE))
  informative <- ids %in% c("0", allowed)
  fraction <- sum(counts[informative]) / sum(counts)
  if (fraction < min_frac) return(list(kmers = character(), target_fraction = fraction, host_hit = FALSE, informative = TRUE))
  starts <- cumsum(c(1L, head(counts, -1L)))
  out <- character()
  for (j in which(informative)) {
    positions <- starts[j] + seq_len(counts[j]) - 1L
    out <- c(out, substring(sequence, positions, positions + kmer_len - 1L))
  }
  list(kmers = out[nchar(out) == kmer_len], target_fraction = fraction, host_hit = FALSE, informative = TRUE)
}

set.seed(seed)
results <- list(); counter <- 0L
evidence_path <- file.path(out_dir, paste0(sample, ".kmer_evidence.tsv.gz"))
evidence_connection <- NULL
if (write_kmer_evidence) {
# Substantive enhancement: Write observed k-mer evidence to compressed files by taxon to avoid accumulating all evidence in memory.
  evidence_connection <- gzfile(evidence_path, "wt")
  write.table(data.frame(read_id = character(), barcode = character(), umi = character(), taxid = character(), mate = character(), pair_status = character(), kmer_seq = character()),
              evidence_connection, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}
# Substantive enhancement: Use all candidate reads by default and a fixed seed for explicit subsampling.
for (taxid in target_taxids) {
  idx <- which(raw$assigned_taxid %in% descendants[[taxid]])
  if (!length(idx)) next
  if (max_reads_per_taxon > 0L && length(idx) > max_reads_per_taxon) idx <- sort(sample(idx, max_reads_per_taxon))
  per_read <- vector("list", length(idx))
  for (j in seq_along(idx)) {
    row <- idx[j]; ri <- read_index[row]
    mate_map <- strsplit(as.character(raw$mapping[row]), "\\|:\\|")[[1]]
    allowed_taxids <- unique(c(lineages[[taxid]], descendants[[taxid]]))
    m1 <- parse_mate(mate_map[1], reads$r1[ri], allowed_taxids, host_taxid)
    m2 <- if (length(mate_map) >= 2L && !is.na(reads$r2[ri])) parse_mate(mate_map[2], reads$r2[ri], allowed_taxids, host_taxid) else list(kmers = character(), target_fraction = 0, host_hit = FALSE, informative = FALSE)
    pair_status <- if (length(m1$kmers) && length(m2$kmers)) "both_mates" else if ((m1$informative && m2$informative) && xor(m1$target_fraction >= min_frac, m2$target_fraction >= min_frac)) "mate_conflict" else if (length(m1$kmers) || length(m2$kmers)) "single_mate" else "unsupported"
# Substantive enhancement: Distinguish paired agreement, single-mate support, and mate conflicts as independent evidence.
    mate <- c(rep("R1", length(m1$kmers)), rep("R2", length(m2$kmers)))
    kmers <- c(m1$kmers, m2$kmers)
    if (length(kmers)) {
      per_read[[j]] <- data.frame(read_id = reads$id[ri], barcode = reads$barcode[ri], umi = reads$umi[ri], taxid = taxid,
                                  mate = mate, pair_status = pair_status, kmer_seq = kmers)
    }
  }
  per_read <- per_read[lengths(per_read) > 0L]
  if (!length(per_read)) next
  d <- do.call(rbind, per_read)
  if (write_kmer_evidence) {
    evidence_chunk <- unique(d[, c("read_id", "barcode", "umi", "taxid", "mate", "pair_status", "kmer_seq")])
    write.table(evidence_chunk, evidence_connection, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
  groups <- split(d, interaction(d$barcode, d$taxid, drop = TRUE))
  summary <- do.call(rbind, lapply(groups, function(g) data.frame(
    barcode = g$barcode[1], taxid = g$taxid[1], kmer = nrow(g), uniq = length(unique(g$kmer_seq)),
    supporting_umis = length(unique(g$umi)), unique_fraction = length(unique(g$kmer_seq)) / nrow(g),
    paired_both_reads = length(unique(g$read_id[g$pair_status == "both_mates"])),
    single_mate_reads = length(unique(g$read_id[g$pair_status == "single_mate"])),
    mate_conflict_reads = length(unique(g$read_id[g$pair_status == "mate_conflict"])))))
  counter <- counter + 1L; results[[counter]] <- summary
}
if (!is.null(evidence_connection)) close(evidence_connection)

result <- if (length(results)) do.call(rbind, results) else data.frame(barcode = character(), taxid = character(), kmer = integer(), uniq = integer(), supporting_umis = integer(), unique_fraction = numeric(), paired_both_reads = integer(), single_mate_reads = integer(), mate_conflict_reads = integer())
result <- result[order(result$taxid, -result$kmer, result$barcode), ]
path <- file.path(out_dir, paste0(sample, ".sckmer.advanced.tsv"))
write_tsv(result, path)
if (!write_kmer_evidence) evidence_path <- NA_character_
write_tsv(data.frame(sample = sample, paired = !is.null(fa2), input_reads = nrow(reads), candidate_taxa = length(target_taxids),
                     output_rows = nrow(result), seed = seed, max_reads_per_taxon = max_reads_per_taxon, kmer_evidence = evidence_path),
          file.path(out_dir, paste0(sample, ".sckmer.qc.tsv")))
cat("Single-cell k-mer statistics completed: ", path, "\n", sep = "")
