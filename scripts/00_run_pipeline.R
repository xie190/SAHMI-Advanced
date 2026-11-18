#!/usr/bin/env Rscript
base_dir <- dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])))
source(file.path(base_dir, "common.R"))
args <- parse_cli(); require_args(args, c("config"))
config_path <- ensure_file(args$config, "pipeline configuration")

# Core function: Load the unified configuration and orchestrate classification, extraction, k-mer analysis, denoising, counting, and reporting.
config <- read.delim(config_path, header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE)
if (!all(c("key", "value") %in% names(config))) stop("Configuration must contain key and value columns", call. = FALSE)
config$value[is.na(config$value)] <- ""
cfg <- setNames(as.character(config$value), config$key)
required <- c("sample", "fq1", "out_dir", "kraken", "database", "cb_len", "umi_len")
missing <- required[!required %in% names(cfg) | !nzchar(cfg[required])]
if (length(missing)) stop("Configuration is missing: ", paste(missing, collapse = ", "), call. = FALSE)

root <- ensure_dir(cfg[["out_dir"]]); logs <- ensure_dir(file.path(root, "logs"))
status_path <- file.path(root, "pipeline_status.tsv")
# Core function: Continuously record stage status so core failures are traceable and optional enhancements can degrade safely.
status_rows <- list(); status_counter <- 0L
record_status <- function(stage_name, status, detail = "") {
  status_counter <<- status_counter + 1L
  status_rows[[status_counter]] <<- data.frame(stage = stage_name, status = status, detail = detail, time_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
  write_tsv(do.call(rbind, status_rows), status_path)
}
stage <- function(script, stage_args, log_name, optional = FALSE) {
  log <- file.path(logs, log_name)
  command <- c(file.path(base_dir, script), unlist(Map(function(k, v) c(paste0("--", k), v), names(stage_args), stage_args), use.names = FALSE))
  status <- system2(file.path(R.home("bin"), "Rscript"), vapply(command, shQuote, character(1)), stdout = log, stderr = log)
  if (!identical(status, 0L)) {
    record_status(script, if (optional) "degraded" else "failed", paste0("Log: ", log))
    if (optional) { warning("Optional stage skipped with degraded status: ", script, call. = FALSE); return(invisible(FALSE)) }
    stop("Core stage failed: ", script, "; status and log saved at: ", log, call. = FALSE)
  }
  record_status(script, "completed", log)
  invisible(TRUE)
}

classification_dir <- ensure_dir(file.path(root, "01_classification"))
extraction_dir <- ensure_dir(file.path(root, "02_extraction"))
sckmer_dir <- ensure_dir(file.path(root, "03_sckmer"))
denoise_dir <- ensure_dir(file.path(root, "04_denoise"))
counts_dir <- ensure_dir(file.path(root, "05_counts"))

if (!file.exists(file.path(classification_dir, paste0(cfg[["sample"]], ".classification.outputs.tsv")))) {
# Core function: Reuse completed stage outputs for safe resumption without redundant computation.
  a <- list(sample = cfg[["sample"]], fq1 = cfg[["fq1"]], out_dir = classification_dir, kraken = cfg[["kraken"]], database = cfg[["database"]],
            paired = if ("paired" %in% names(cfg)) cfg[["paired"]] else ifelse("fq2" %in% names(cfg) && nzchar(cfg[["fq2"]]), "TRUE", "FALSE"))
  if ("fq2" %in% names(cfg) && nzchar(cfg[["fq2"]])) a$fq2 <- cfg[["fq2"]]
  if ("threads" %in% names(cfg)) a$threads <- cfg[["threads"]]
  stage("01_run_kraken.R", a, "01_run_kraken.log")
} else record_status("01_run_kraken.R", "reused", "Reused existing classification output")
class_out <- read_tsv(file.path(classification_dir, paste0(cfg[["sample"]], ".classification.outputs.tsv")), TRUE, "classification output")

if (!file.exists(file.path(extraction_dir, paste0(cfg[["sample"]], ".extraction.outputs.tsv")))) {
  a <- list(sample = cfg[["sample"]], kraken_output = class_out$kraken_output[1], kraken_report = class_out$report[1], fq1 = class_out$classified_fq1[1], out_dir = extraction_dir)
  if (!is.na(class_out$classified_fq2[1])) a$fq2 <- class_out$classified_fq2[1]
  stage("02_extract_microbiome.R", a, "02_extract_microbiome.log")
} else record_status("02_extract_microbiome.R", "reused", "Reused existing extraction output")
extract_out <- read_tsv(file.path(extraction_dir, paste0(cfg[["sample"]], ".extraction.outputs.tsv")), TRUE, "extraction output")

sckmer_path <- file.path(sckmer_dir, paste0(cfg[["sample"]], ".sckmer.advanced.tsv"))
if (!file.exists(sckmer_path)) {
  a <- list(sample = cfg[["sample"]], fa1 = extract_out$fa1[1], microbiome_output = extract_out$microbiome_output[1],
            kraken_report = class_out$report[1], out_dir = sckmer_dir, cb_len = cfg[["cb_len"]], umi_len = cfg[["umi_len"]])
  if (!is.na(extract_out$fa2[1])) a$fa2 <- extract_out$fa2[1]
  for (k in c("host_taxid", "min_frac", "kmer_len", "ranks", "seed", "max_reads_per_taxon", "write_kmer_evidence")) if (k %in% names(cfg)) a[[k]] <- cfg[[k]]
  stage("03_sckmer.R", a, "03_sckmer.log")
} else record_status("03_sckmer.R", "reused", "Reused existing sckmer output")

manifest_dir <- ensure_dir(file.path(root, "generated_manifests"))
# Substantive enhancement: Automatically generate missing or invalid manifests so core denoising is not silently skipped.
if (!("sckmer_manifest" %in% names(cfg)) || !nzchar(cfg[["sckmer_manifest"]]) || !file.exists(cfg[["sckmer_manifest"]])) {
  if ("sckmer_manifest" %in% names(cfg) && nzchar(cfg[["sckmer_manifest"]]) && !file.exists(cfg[["sckmer_manifest"]]))
    record_status("sckmer_manifest", "degraded", "Configured manifest was not found; generated one from the current sample output")
  cfg[["sckmer_manifest"]] <- file.path(manifest_dir, "sckmer_manifest.tsv")
  write_tsv(data.frame(sample = cfg[["sample"]], path = sckmer_path, study = if ("study" %in% names(cfg) && nzchar(cfg[["study"]])) cfg[["study"]] else "study1"), cfg[["sckmer_manifest"]])
}
if (!("kraken_manifest" %in% names(cfg)) || !nzchar(cfg[["kraken_manifest"]]) || !file.exists(cfg[["kraken_manifest"]])) {
  if ("kraken_manifest" %in% names(cfg) && nzchar(cfg[["kraken_manifest"]]) && !file.exists(cfg[["kraken_manifest"]]))
    record_status("kraken_manifest", "degraded", "Configured manifest was not found; generated one from the current sample output")
  cfg[["kraken_manifest"]] <- file.path(manifest_dir, "kraken_manifest.tsv")
  write_tsv(data.frame(sample = cfg[["sample"]], path = class_out$report[1], study = if ("study" %in% names(cfg) && nzchar(cfg[["study"]])) cfg[["study"]] else "study1", control = FALSE), cfg[["kraken_manifest"]])
}

if (file.exists(cfg[["sckmer_manifest"]]) && file.exists(cfg[["kraken_manifest"]])) {
# Substantive enhancement: Optionally add species-specific k-mer evidence before joint denoising and candidate rescue.
  a <- list(sckmer_manifest = cfg[["sckmer_manifest"]], kraken_manifest = cfg[["kraken_manifest"]], out_dir = denoise_dir)
  evidence_path <- file.path(sckmer_dir, paste0(cfg[["sample"]], ".kmer_evidence.tsv.gz"))
  if ("reference_manifest" %in% names(cfg) && nzchar(cfg[["reference_manifest"]]) && (!("kmer_evidence_manifest" %in% names(cfg)) || !nzchar(cfg[["kmer_evidence_manifest"]])) && file.exists(evidence_path)) {
    cfg[["kmer_evidence_manifest"]] <- file.path(manifest_dir, "kmer_evidence_manifest.tsv")
    write_tsv(data.frame(sample = cfg[["sample"]], path = evidence_path), cfg[["kmer_evidence_manifest"]])
  }
  if (all(c("kmer_evidence_manifest", "reference_manifest") %in% names(cfg)) && nzchar(cfg[["kmer_evidence_manifest"]]) && nzchar(cfg[["reference_manifest"]])) {
    prefix <- file.path(denoise_dir, "specificity")
    specific_log <- file.path(logs, "04_validate_specific_kmers.log")
    python_args <- c(file.path(base_dir, "04_validate_specific_kmers.py"), "--kmer-manifest", cfg[["kmer_evidence_manifest"]],
                     "--reference-manifest", cfg[["reference_manifest"]], "--output-prefix", prefix)
    status <- system2(if ("python" %in% names(cfg) && nzchar(cfg[["python"]])) cfg[["python"]] else "python3",
                      vapply(python_args, shQuote, character(1)), stdout = specific_log, stderr = specific_log)
    if (identical(status, 0L)) {
      record_status("04_validate_specific_kmers.py", "completed", specific_log)
      a$specific_kmer_summary <- paste0(prefix, ".specific_kmer_summary.tsv")
    } else {
# Substantive enhancement: Disable only species-specific evidence when validation is unavailable and continue with remaining evidence.
      record_status("04_validate_specific_kmers.py", "degraded", paste0("Specificity evidence was not used; log: ", specific_log))
      warning("Species-specific k-mer validation is unavailable; continuing with remaining evidence", call. = FALSE)
    }
  }
  for (k in c("background_quantile", "bootstrap", "seed", "min_rescue_samples", "min_rescue_barcodes", "min_specific_kmers")) if (k %in% names(cfg) && nzchar(cfg[[k]])) a[[k]] <- cfg[[k]]
  for (k in c("background", "barcode_metadata", "training_labels")) if (k %in% names(cfg) && nzchar(cfg[[k]])) {
    if (file.exists(cfg[[k]])) a[[k]] <- cfg[[k]] else record_status(k, "degraded", "Optional input was not found and was skipped")
  }
  stage("05_denoise_and_rescue.R", a, "05_denoise_and_rescue.log")
  taxa_path <- file.path(denoise_dir, "08_taxa_for_counts.tsv")
  if (file.exists(taxa_path) && file.info(taxa_path)$size > 0) {
    a <- list(sample = cfg[["sample"]], fa1 = extract_out$fa1[1], taxa = taxa_path, kraken_report = class_out$report[1], out_dir = counts_dir,
              cb_len = cfg[["cb_len"]], umi_len = cfg[["umi_len"]])
    for (k in c("correct_barcodes", "correct_umis")) if (k %in% names(cfg) && nzchar(cfg[[k]])) a[[k]] <- cfg[[k]]
    for (k in c("barcode_whitelist", "ambient_barcodes")) if (k %in% names(cfg) && nzchar(cfg[[k]])) {
      if (file.exists(cfg[[k]])) a[[k]] <- cfg[[k]] else record_status(k, "degraded", "Optional input was not found and was skipped")
    }
    stage("06_taxa_counts.R", a, "06_taxa_counts.log")
    counts_path <- file.path(counts_dir, paste0(cfg[["sample"]], ".barcode_taxa_counts.tsv"))
    report_args <- list(evidence = file.path(denoise_dir, "05_all_candidates.tsv"), counts = counts_path, out_dir = file.path(root, "06_report"))
    stage("07_make_report.R", report_args, "07_make_report.log", optional = TRUE)
  } else {
    record_status("06_taxa_counts.R", "not_applicable", "No taxon passed baseline or rescue; workflow completed normally")
  }
}

write_tsv(data.frame(key = names(cfg), value = unname(cfg)), file.path(root, "resolved_config.tsv"))
write_tsv(data.frame(project = "SAHMI-Advanced", version = "1.0.0", completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)), file.path(root, "run_info.tsv"))
cat("SAHMI-Advanced completed all stages allowed by the current configuration: ", root, "\n", sep = "")
