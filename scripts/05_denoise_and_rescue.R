#!/usr/bin/env Rscript
base_dir <- dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])))
source(file.path(base_dir, "common.R")); source(file.path(base_dir, "04_read_kraken_reports.R"))
args <- parse_cli(); require_args(args, c("sckmer_manifest", "kraken_manifest", "out_dir"))
out_dir <- ensure_dir(args$out_dir)
background_quantile <- num_arg(args, "background_quantile", 0.99, 0.5, 1)
bootstrap_n <- num_arg(args, "bootstrap", 500, 0, 10000, TRUE)
seed <- num_arg(args, "seed", 20261005, 1, .Machine$integer.max, TRUE)
min_rescue_samples <- num_arg(args, "min_rescue_samples", 2, 2, 100000, TRUE)
min_rescue_barcodes <- num_arg(args, "min_rescue_barcodes", 3, 2, 100000, TRUE)
min_specific_kmers <- num_arg(args, "min_specific_kmers", 3, 1, 100000, TRUE)

read_manifest <- function(path, required, label) {
  x <- read_tsv(path, TRUE, label); names(x) <- tolower(trimws(names(x)))
  absent <- setdiff(required, names(x)); if (length(absent)) stop(label, " is missing columns: ", paste(absent, collapse = ", "), call. = FALSE)
  x$sample <- trimws(as.character(x$sample)); x$path <- trimws(as.character(x$path))
  if (!"study" %in% names(x)) x$study <- "study1"
  x$study[is.na(x$study) | !nzchar(x$study)] <- "study1"
  root <- dirname(normalizePath(path, mustWork = TRUE))
  x$path <- vapply(x$path, function(p) normalizePath(if (startsWith(p, "/")) p else file.path(root, p), mustWork = FALSE), character(1))
  if (anyDuplicated(x$sample)) stop(label, " must contain unique sample values", call. = FALSE)
  invisible(lapply(x$path, ensure_file, label = label)); x
}

sm <- read_manifest(args$sckmer_manifest, c("sample", "path"), "sckmer manifest")
km <- read_manifest(args$kraken_manifest, c("sample", "path"), "kraken manifest")
if (!"control" %in% names(km)) km$control <- FALSE
km$control <- tolower(as.character(km$control)) %in% c("true", "t", "1", "yes", "y", "control")
if (!all(sm$sample %in% km$sample)) stop("Every sckmer sample must have a corresponding Kraken report", call. = FALSE)
if (any(sm$study != km$study[match(sm$sample, km$sample)])) stop("Study definitions differ between manifests", call. = FALSE)
if (!any(!km$control)) stop("At least one non-control sample is required", call. = FALSE)

sckmer <- do.call(rbind, lapply(seq_len(nrow(sm)), function(i) {
  x <- read_table_flexible(sm$path[i], TRUE, "sckmer"); names(x) <- tolower(names(x))
  absent <- setdiff(c("barcode", "taxid", "kmer", "uniq"), names(x)); if (length(absent)) stop("sckmer is missing columns: ", paste(absent, collapse = ", "))
  optional <- c("supporting_umis", "unique_fraction", "paired_both_reads", "single_mate_reads", "mate_conflict_reads")
  x <- x[, intersect(c("barcode", "taxid", "kmer", "uniq", optional), names(x)), drop = FALSE]
  for (v in setdiff(optional, names(x))) x[[v]] <- rep(0, nrow(x))
  x$sample <- rep(sm$sample[i], nrow(x)); x$study <- rep(sm$study[i], nrow(x)); x$taxid <- as.character(x$taxid)
  x$kmer <- suppressWarnings(as.numeric(x$kmer)); x$uniq <- suppressWarnings(as.numeric(x$uniq))
  x[is.finite(x$kmer) & is.finite(x$uniq) & x$kmer >= 0 & x$uniq >= 0, ]
}))
if (!nrow(sckmer)) {
# Core function: Generate complete empty outputs when no microbial signal is present and exit normally.
  empty <- data.frame(sample = character(), study = character(), taxid = character(), name = character(), rank = character(),
                      baseline_pass = logical(), extended_pass = logical(), confidence_score = numeric(), confidence_level = character(),
                      barcode_rho = numeric(), unique_fraction = numeric(), rescue_reason = character())
  write_tsv(empty, file.path(out_dir, "05_all_candidates.tsv"))
  write_tsv(empty, file.path(out_dir, "06_primary_baseline_preserved.tsv"))
  write_tsv(empty, file.path(out_dir, "07_extended_candidates.tsv"))
  write_tsv(data.frame(taxid = character(), name = character(), rank = character(), confidence_level = character()), file.path(out_dir, "08_taxa_with_evidence.tsv"))
  write.table(character(), file.path(out_dir, "08_taxa_for_counts.tsv"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  write_tsv(data.frame(metric = c("baseline", "extended", "rescued", "baseline_retention_rate", "background_warnings"), value = c(0, 0, 0, 1, 0)), file.path(out_dir, "09_qc_summary.tsv"))
  write_tsv(data.frame(parameter = c("model_status", "baseline_policy"), value = c("not_applicable", "baseline_union_rescue")), file.path(out_dir, "10_run_metadata.tsv"))
  cat("No valid sckmer records; complete empty outputs were generated\n")
  quit(save = "no", status = 0L)
}

bootstrap_ci <- function(x, y, local_seed) {
# Substantive enhancement: Use bootstrap intervals to evaluate barcode-correlation stability rather than one p-value.
  if (bootstrap_n <= 0L || length(x) < 4L) return(c(NA_real_, NA_real_))
  set.seed(local_seed)
  z <- replicate(bootstrap_n, { i <- sample.int(length(x), replace = TRUE); safe_spearman(x[i], y[i])[["rho"]] })
  z <- z[is.finite(z)]; if (length(z) < max(20, bootstrap_n / 2)) c(NA_real_, NA_real_) else unname(quantile(z, c(.025, .975)))
}

groups <- split(sckmer, interaction(sckmer$sample, sckmer$taxid, drop = TRUE))
barcode <- do.call(rbind, lapply(seq_along(groups), function(i) {
  g0 <- groups[[i]]; g <- g0[g0$kmer > 1, ]; z <- safe_spearman(g$kmer, g$uniq); ci <- bootstrap_ci(g$kmer, g$uniq, seed + i)
  data.frame(sample = g0$sample[1], study = g0$study[1], taxid = g0$taxid[1], positive_barcodes = length(unique(g0$barcode[g0$kmer > 0])),
             tested_barcodes = nrow(g), total_kmer = sum(g0$kmer), total_unique_kmer = sum(g0$uniq),
             unique_fraction = if (sum(g0$kmer) > 0) sum(g0$uniq) / sum(g0$kmer) else NA_real_,
             paired_both_reads = sum(g0$paired_both_reads), single_mate_reads = sum(g0$single_mate_reads),
             mate_conflict_reads = sum(g0$mate_conflict_reads),
             barcode_rho = z[["rho"]], barcode_p = z[["p"]], bootstrap_low = ci[1], bootstrap_high = ci[2])
}))
barcode$paired_consistency <- with(barcode, paired_both_reads / pmax(1, paired_both_reads + single_mate_reads + mate_conflict_reads))
barcode$pair_conflict_fraction <- with(barcode, mate_conflict_reads / pmax(1, paired_both_reads + single_mate_reads + mate_conflict_reads))
barcode$barcode_q <- ave(barcode$barcode_p, barcode$sample, FUN = function(p) p.adjust(p, "BH"))
# Core function: Preserve the original SAHMI baseline while the advanced branch adds effect-size, FDR, and stability evidence.
barcode$baseline_barcode_pass <- with(barcode, tested_barcodes > 3 & barcode_rho > 0 & barcode_q < .05)
barcode$advanced_barcode_support <- with(barcode, positive_barcodes >= min_rescue_barcodes & barcode_rho >= .30 &
                                          ((barcode_q <= .10) | (is.finite(bootstrap_low) & bootstrap_low > 0)))

kraken <- read_kraken_reports_advanced(km$path, km$sample, km$study, km$control)
targets <- unique(barcode[, c("study", "taxid")]); samples <- unique(kraken[, c("sample", "study", "control")])
# Substantive enhancement: Build a complete sample-by-taxon grid and include undetected samples as zeros.
grid <- merge(samples, targets, by = "study")
meta <- kraken[!duplicated(kraken$taxid), c("taxid", "rank", "name")]
grid <- merge(grid, kraken[, c("sample", "taxid", "reads", "minimizers", "unique_minimizers", "rpmm")], by = c("sample", "taxid"), all.x = TRUE)
for (v in c("reads", "minimizers", "unique_minimizers", "rpmm")) grid[[v]][is.na(grid[[v]])] <- 0

loo_fraction <- function(x, y) {
  if (length(x) < 5L) return(NA_real_)
  z <- vapply(seq_along(x), function(i) safe_spearman(x[-i], y[-i])[["rho"]], numeric(1)); z <- z[is.finite(z)]
  if (length(z)) mean(z > 0) else NA_real_
}

sample_groups <- split(grid[!grid$control, ], interaction(grid$study[!grid$control], grid$taxid[!grid$control], drop = TRUE))
sample_ev <- do.call(rbind, lapply(sample_groups, function(g) {
  b <- g[g$reads >= 2 & g$unique_minimizers >= 2, ]
  b1 <- safe_spearman(b$minimizers, b$unique_minimizers); b2 <- safe_spearman(b$minimizers, b$reads); b3 <- safe_spearman(b$reads, b$unique_minimizers)
  z1 <- safe_spearman(g$minimizers, g$unique_minimizers); z2 <- safe_spearman(g$minimizers, g$reads); z3 <- safe_spearman(g$reads, g$unique_minimizers)
  loo <- c(loo_fraction(g$minimizers, g$unique_minimizers), loo_fraction(g$minimizers, g$reads), loo_fraction(g$reads, g$unique_minimizers)); loo <- loo[is.finite(loo)]
  data.frame(study = g$study[1], taxid = g$taxid[1], n_samples = nrow(g), detected_samples = nrow(b),
             baseline_rho_ku = b1[1], baseline_p_ku = b1[2], baseline_rho_kr = b2[1], baseline_p_kr = b2[2], baseline_rho_ru = b3[1], baseline_p_ru = b3[2],
             rho_ku = z1[1], p_ku = z1[2], rho_kr = z2[1], p_kr = z2[2], rho_ru = z3[1], p_ru = z3[2],
             loo_positive_fraction = if (length(loo)) min(loo) else NA_real_)
}))
for (p in c("p_ku", "p_kr", "p_ru")) sample_ev[[sub("^p", "q", p)]] <- ave(sample_ev[[p]], sample_ev$study, FUN = function(z) p.adjust(z, "BH"))
sample_ev$baseline_sample_pass <- with(sample_ev, detected_samples > 2 & baseline_rho_ku > 0 & baseline_rho_kr > 0 & baseline_rho_ru > 0 & baseline_p_ku < .05 & baseline_p_kr < .05 & baseline_p_ru < .05)
# Substantive enhancement: Evaluate correlation strength, FDR, and leave-one-out directional stability.
sample_ev$advanced_sample_support <- with(sample_ev, detected_samples >= min_rescue_samples &
  rowSums(cbind(rho_ku >= .30, rho_kr >= .30, rho_ru >= .30), na.rm = TRUE) >= 2 &
  rowSums(cbind(q_ku <= .10, q_kr <= .10, q_ru <= .10), na.rm = TRUE) >= 1 &
  (is.na(loo_positive_fraction) | loo_positive_fraction >= .75))

background <- data.frame(taxid = character(), reference_threshold = numeric())
if (!is.null(args$background)) {
  ensure_file(args$background, "background file")
  if (grepl("\\.xlsx?$", args$background, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Excel background input requires readxl; alternatively provide TSV", call. = FALSE)
    bg <- as.data.frame(readxl::read_excel(args$background), check.names = FALSE)
  } else bg <- read_tsv(args$background, TRUE, "background file")
  qnames <- suppressWarnings(as.numeric(names(bg))); valid <- which(is.finite(qnames))
  if (!all(c("taxid", "name", "rank") %in% names(bg)) || !length(valid)) stop("Invalid background table format", call. = FALSE)
  chosen <- valid[which.min(abs(qnames[valid] - background_quantile))]
  background <- data.frame(taxid = as.character(bg$taxid), reference_threshold = as.numeric(bg[[chosen]]))
}

control <- grid[grid$control, ]; matched <- data.frame(study = character(), taxid = character(), matched_threshold = numeric(), n_controls = integer())
# Substantive enhancement: Prefer matched negative controls and fall back to reference background quantiles.
if (nrow(control)) matched <- do.call(rbind, lapply(split(control, interaction(control$study, control$taxid, drop = TRUE)), function(g)
  data.frame(study = g$study[1], taxid = g$taxid[1], matched_threshold = if (nrow(g) >= 3) unname(quantile(g$rpmm, background_quantile)) else NA_real_, n_controls = nrow(g))))
contam <- merge(grid[!grid$control, c("sample", "study", "taxid", "rpmm")], matched, by = c("study", "taxid"), all.x = TRUE)
contam <- merge(contam, background, by = "taxid", all.x = TRUE)
contam$background_threshold <- ifelse(is.finite(contam$matched_threshold), contam$matched_threshold, contam$reference_threshold)
contam$background_source <- ifelse(is.finite(contam$matched_threshold), "matched_control", ifelse(is.finite(contam$reference_threshold), "reference", "unavailable"))
contam$background_support <- is.finite(contam$background_threshold) & contam$rpmm > contam$background_threshold
contam$background_warning <- is.finite(contam$background_threshold) & contam$rpmm <= contam$background_threshold
contam$baseline_background_pass <- !is.finite(contam$background_threshold) | contam$background_support

cell_ev <- data.frame(sample = character(), taxid = character(), best_cell_type = character(), celltype_odds_ratio = numeric(), celltype_q = numeric(), celltype_support = logical())
host_ev <- data.frame(sample = character(), taxid = character(), host_response_difference = numeric(), host_response_q = numeric(), host_response_support = logical())
if (!is.null(args$barcode_metadata)) {
# Core function: Optionally evaluate cell-type enrichment and host response; neither independently defines microbial positivity.
  bm <- read_tsv(args$barcode_metadata, TRUE, "barcode metadata"); names(bm) <- tolower(names(bm))
  if (!all(c("sample", "barcode", "cell_type") %in% names(bm))) stop("barcode metadata is missing required columns", call. = FALSE)
  positive <- unique(sckmer[sckmer$kmer > 0, c("sample", "barcode", "taxid")]); tests <- list(); host_tests <- list(); n <- 0L; hn <- 0L
  for (key in unique(interaction(positive$sample, positive$taxid, drop = TRUE))) {
    p <- positive[interaction(positive$sample, positive$taxid, drop = TRUE) == key, ]; m <- unique(bm[bm$sample == p$sample[1], c("barcode", "cell_type")])
    if (!nrow(m)) next
    if ("host_response_score" %in% names(bm)) {
      hm <- unique(bm[bm$sample == p$sample[1], c("barcode", "host_response_score")]); hm$host_response_score <- suppressWarnings(as.numeric(hm$host_response_score)); hm <- hm[is.finite(hm$host_response_score), ]
      positive_score <- hm$host_response_score[hm$barcode %in% p$barcode]; negative_score <- hm$host_response_score[!hm$barcode %in% p$barcode]
      if (length(positive_score) >= 3L && length(negative_score) >= 3L) {
        wt <- suppressWarnings(wilcox.test(positive_score, negative_score, alternative = "greater", exact = FALSE)); hn <- hn + 1L
        host_tests[[hn]] <- data.frame(sample = p$sample[1], taxid = p$taxid[1], host_response_difference = median(positive_score) - median(negative_score), host_response_p = wt$p.value)
      }
    }
    for (ct in unique(m$cell_type)) {
      tab <- table(m$cell_type == ct, m$barcode %in% p$barcode); if (!all(dim(tab) == c(2, 2))) next
      ft <- suppressWarnings(fisher.test(tab, alternative = "greater")); n <- n + 1L
      tests[[n]] <- data.frame(sample = p$sample[1], taxid = p$taxid[1], best_cell_type = ct, celltype_odds_ratio = unname(ft$estimate), celltype_p = ft$p.value)
    }
  }
  if (length(tests)) {
    all_tests <- do.call(rbind, tests); all_tests$celltype_q <- ave(all_tests$celltype_p, all_tests$sample, FUN = function(z) p.adjust(z, "BH"))
    cell_ev <- do.call(rbind, lapply(split(all_tests, interaction(all_tests$sample, all_tests$taxid, drop = TRUE)), function(g) g[order(g$celltype_q, -g$celltype_odds_ratio)[1], ]))
    cell_ev$celltype_support <- with(cell_ev, celltype_odds_ratio >= 2 & celltype_q <= .10)
  }
  if (length(host_tests)) {
    host_ev <- do.call(rbind, host_tests); host_ev$host_response_q <- ave(host_ev$host_response_p, host_ev$sample, FUN = function(z) p.adjust(z, "BH"))
    host_ev$host_response_support <- with(host_ev, host_response_difference > 0 & host_response_q <= .10)
  }
}

e <- merge(barcode, sample_ev, by = c("study", "taxid"), all.x = TRUE)
e <- merge(e, contam[, c("sample", "study", "taxid", "rpmm", "background_source", "background_threshold", "baseline_background_pass", "background_support", "background_warning")], by = c("sample", "study", "taxid"), all.x = TRUE)
e <- merge(e, meta, by = "taxid", all.x = TRUE)
specific <- data.frame(sample = character(), taxid = character(), specific_kmers = numeric(), specific_fraction = numeric(), specific_supporting_reads = numeric(), specific_supporting_barcodes = numeric(), comparator_available = logical())
if (!is.null(args$specific_kmer_summary)) {
  specific <- read_tsv(args$specific_kmer_summary, TRUE, "specific k-mer summary")
  required_specific <- c("sample", "taxid", "specific_kmers", "specific_fraction", "specific_supporting_reads", "specific_supporting_barcodes", "comparator_available")
  if (!all(required_specific %in% names(specific))) stop("specific k-mer summary is missing required columns", call. = FALSE)
  specific$taxid <- as.character(specific$taxid)
  specific$comparator_available <- tolower(as.character(specific$comparator_available)) %in% c("true", "t", "1", "yes")
}
e <- merge(e, specific, by = c("sample", "taxid"), all.x = TRUE)
if (nrow(cell_ev)) e <- merge(e, cell_ev[, c("sample", "taxid", "best_cell_type", "celltype_odds_ratio", "celltype_q", "celltype_support")], by = c("sample", "taxid"), all.x = TRUE) else { e$best_cell_type <- NA; e$celltype_odds_ratio <- NA; e$celltype_q <- NA; e$celltype_support <- FALSE }
if (nrow(host_ev)) e <- merge(e, host_ev[, c("sample", "taxid", "host_response_difference", "host_response_q", "host_response_support")], by = c("sample", "taxid"), all.x = TRUE) else { e$host_response_difference <- NA; e$host_response_q <- NA; e$host_response_support <- FALSE }
flags <- c("baseline_barcode_pass", "advanced_barcode_support", "baseline_sample_pass", "advanced_sample_support", "baseline_background_pass", "background_support", "background_warning", "celltype_support", "host_response_support")
for (v in flags) e[[v]][is.na(e[[v]])] <- FALSE
for (v in c("specific_kmers", "specific_fraction", "specific_supporting_reads", "specific_supporting_barcodes")) e[[v]][is.na(e[[v]])] <- 0
e$comparator_available[is.na(e$comparator_available)] <- FALSE
replication_source <- e[e$positive_barcodes > 0, c("sample", "study", "taxid")]
if (nrow(replication_source)) {
  replication <- aggregate(sample ~ study + taxid, replication_source, function(z) length(unique(z))); names(replication)[3] <- "detected_sckmer_samples"
} else replication <- data.frame(study = character(), taxid = character(), detected_sckmer_samples = integer())
e <- merge(e, replication, by = c("study", "taxid"), all.x = TRUE); e$detected_sckmer_samples[is.na(e$detected_sckmer_samples)] <- 0
e$cross_sample_support <- e$detected_sckmer_samples >= min_rescue_samples
# Core function: Retain baseline results independently; advanced evidence is used only for union-based rescue and ranking.
e$baseline_pass <- with(e, baseline_barcode_pass & baseline_sample_pass & baseline_background_pass)
e$rescue_barcode_sample <- with(e, advanced_barcode_support & advanced_sample_support)
e$rescue_cross_sample <- with(e, cross_sample_support & positive_barcodes >= min_rescue_barcodes & unique_fraction >= .5 & (advanced_sample_support | background_support))
e$rescue_celltype <- with(e, celltype_support & positive_barcodes >= min_rescue_barcodes & unique_fraction >= .5 & (advanced_sample_support | background_support))
e$paired_support <- with(e, paired_both_reads >= 2 & paired_consistency >= .25 & pair_conflict_fraction <= .20)
e$specific_kmer_support <- with(e, comparator_available & specific_kmers >= min_specific_kmers & specific_supporting_barcodes >= 2)
# Substantive enhancement: Use species-specific k-mers, paired consistency, cross-sample support, and host evidence as parallel rescue channels.
e$rescue_specific <- with(e, specific_kmer_support & (paired_support | background_support | cross_sample_support))
e$rescue_paired <- with(e, paired_support & unique_fraction >= .5 & (background_support | advanced_sample_support | cross_sample_support))
e$rescue_host_response <- with(e, host_response_support & (specific_kmer_support | paired_support | background_support | cross_sample_support))
e$extended_pass <- with(e, baseline_pass | rescue_barcode_sample | rescue_cross_sample | rescue_celltype | rescue_specific | rescue_paired | rescue_host_response)
# Core function: Define extended results as the union of baseline and evidence-supported rescues without removing baseline calls.
e$confidence_score <- with(e, pmin(100, 17 * baseline_barcode_pass + 8 * advanced_barcode_support + 17 * baseline_sample_pass + 8 * advanced_sample_support + 12 * background_support + 8 * cross_sample_support + 7 * celltype_support + 7 * host_response_support + 12 * specific_kmer_support + 6 * paired_support + 2 * pmin(1, unique_fraction)))
e$confidence_level <- ifelse(e$baseline_pass & e$confidence_score >= 70, "high", ifelse(e$extended_pass, "supported", "exploratory"))
e$rescue_reason <- apply(e[, c("rescue_barcode_sample", "rescue_cross_sample", "rescue_celltype", "rescue_specific", "rescue_paired", "rescue_host_response")], 1, function(z) paste(c("barcode_sample", "cross_sample", "celltype", "specific_kmer", "paired_consistency", "host_response")[as.logical(z)], collapse = ";"))

e$probability_real <- NA_real_; model_status <- "not_requested"
# Substantive enhancement: Report probability only when labels are sufficient and the model converges; otherwise retain NA.
if (!is.null(args$training_labels)) {
  labels <- read_tsv(args$training_labels, TRUE, "training labels"); names(labels) <- tolower(names(labels))
  if (!all(c("sample", "taxid", "label") %in% names(labels))) stop("training labels require sample, taxid, and label", call. = FALSE)
  labels$taxid <- as.character(labels$taxid); labels$label <- as.integer(labels$label)
  train <- merge(e, labels[, c("sample", "taxid", "label")], by = c("sample", "taxid"))
  predictors <- c("barcode_rho", "unique_fraction", "rho_ku", "rho_kr", "rho_ru", "paired_consistency", "pair_conflict_fraction", "specific_fraction", "background_support", "cross_sample_support")
  train <- train[complete.cases(train[, c("label", predictors)]) & train$label %in% c(0L, 1L), ]
  if (nrow(train) >= 20L && length(unique(train$label)) == 2L && min(table(train$label)) >= 5L) {
    formula <- as.formula(paste("label ~", paste(predictors, collapse = " + ")))
    model <- suppressWarnings(tryCatch(glm(formula, data = train, family = binomial()), error = function(z) NULL))
    if (!is.null(model) && isTRUE(model$converged)) {
      prediction_rows <- complete.cases(e[, predictors]); e$probability_real[prediction_rows] <- suppressWarnings(predict(model, newdata = e[prediction_rows, ], type = "response"))
      model_status <- "fitted"
      capture.output(summary(model), file = file.path(out_dir, "10_probability_model.txt"))
    } else model_status <- "fit_failed"
  } else model_status <- "insufficient_labels"
}
e <- e[order(!e$extended_pass, !e$baseline_pass, -e$confidence_score, e$sample, e$taxid), ]

primary <- e[e$baseline_pass, ]; extended <- e[e$extended_pass, ]; taxa <- unique(extended[, c("taxid", "name", "rank", "confidence_level")])
write_tsv(barcode, file.path(out_dir, "01_barcode_evidence.tsv")); write_tsv(sample_ev, file.path(out_dir, "02_sample_evidence.tsv"))
write_tsv(contam, file.path(out_dir, "03_contamination_evidence.tsv")); write_tsv(cell_ev, file.path(out_dir, "04_celltype_evidence.tsv"))
write_tsv(host_ev, file.path(out_dir, "04_host_response_evidence.tsv"))
write_tsv(e, file.path(out_dir, "05_all_candidates.tsv")); write_tsv(primary, file.path(out_dir, "06_primary_baseline_preserved.tsv"))
write_tsv(extended, file.path(out_dir, "07_extended_candidates.tsv")); write_tsv(taxa, file.path(out_dir, "08_taxa_with_evidence.tsv"))
write_tsv(unique(data.frame(taxid = taxa$taxid)), file.path(out_dir, "08_taxa_for_counts.tsv"), FALSE)
qc <- data.frame(metric = c("baseline", "extended", "rescued", "baseline_retention_rate", "background_warnings"),
                 value = c(nrow(primary), nrow(extended), sum(extended$extended_pass & !extended$baseline_pass), if (nrow(primary)) 1 else 1, sum(e$background_warning)))
write_tsv(qc, file.path(out_dir, "09_qc_summary.tsv"))
write_tsv(data.frame(parameter = c("model_status", "min_specific_kmers", "baseline_policy"),
                     value = c(model_status, min_specific_kmers, "baseline_union_rescue")), file.path(out_dir, "10_run_metadata.tsv"))
cat("Joint denoising completed; baseline=", nrow(primary), ", extended=", nrow(extended), "\n", sep = "")
