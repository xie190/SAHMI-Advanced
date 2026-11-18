# SAHMI-Advanced

SAHMI-Advanced is an advanced single-cell microbial analysis workflow based on SAHMI. It preserves the original SAHMI baseline decisions and adds union-based candidate rescue, stability assessment, species-specific k-mer evidence, paired-read consistency, contamination background modeling, barcode and UMI correction, and ambient signal adjustment. Advanced evidence never removes baseline results.

## License and use

This project retains the Rutgers Non-commercial Research License from the source repository and is intended only for uses permitted by that license. Keep `LICENSE.MD`, the original copyright notice, and the complete license text when redistributing the project.

## Project structure

```text
SAHMI-Advanced/
├── scripts/                 Complete workflow scripts
├── config/                  Pipeline configuration example
├── templates/               Manifests and optional input templates
├── tests/                   Regression test and fixtures
├── .gitignore
├── LICENSE.MD
├── README.md
└── VERSION
```

## Workflow

1. `01_run_kraken.R`: run Kraken2 or a compatible classifier.
2. `02_extract_microbiome.R`: extract bacterial, fungal, and viral reads using the taxonomy tree.
3. `03_sckmer.R`: calculate barcode-level k-mer, UMI, and paired-read evidence.
4. `04_validate_specific_kmers.py`: optionally validate species-specific k-mers against target and competitor references.
5. `05_denoise_and_rescue.R`: preserve baseline calls and combine stability, background, cross-sample, and sequence evidence for candidate rescue.
6. `06_taxa_counts.R`: produce barcode-by-taxon counts with barcode, UMI, and ambient correction.
7. `07_make_report.R`: generate the result report.

`00_run_pipeline.R` connects the complete workflow, stores logs, records stage status, and supports safe resumption.

## Requirements

- R 4.0 or later. The main analysis uses base R.
- Python 3.
- Kraken2 or a compatible KrakenUniq executable and database.
- The R package `readxl` only when an Excel background file is used. TSV background files do not require it.

## Quick start

Copy and edit the configuration:

```bash
cp config/pipeline_config.tsv my_config.tsv
```

Check the environment:

```bash
Rscript scripts/99_check_environment.R \
  --kraken /path/to/kraken2 \
  --database /path/to/kraken_database
```

Run the complete workflow:

```bash
Rscript scripts/00_run_pipeline.R --config my_config.tsv
```

The configuration must provide `sample`, `fq1`, `out_dir`, `kraken`, `database`, `cb_len`, and `umi_len`. Paired-end data also require `fq2` and `paired=TRUE`.

## Main outputs

- `pipeline_status.tsv`: `completed`, `reused`, `degraded`, `not_applicable`, or `failed` status for each stage.
- `run_info.tsv`: project name, version, and completion time.
- `03_sckmer/*.sckmer.advanced.tsv`: barcode-level k-mer evidence.
- `04_denoise/05_all_candidates.tsv`: all candidates and evidence.
- `04_denoise/06_primary_baseline_preserved.tsv`: preserved baseline results.
- `04_denoise/07_extended_candidates.tsv`: union of baseline and evidence-rescued candidates.
- `04_denoise/08_taxa_for_counts.tsv`: taxids passed to final counting.
- `05_counts/*.barcode_taxa_counts.tsv`: raw, UMI-corrected, and ambient-adjusted counts.
- `06_report/SAHMI-Advanced_report.pdf`: integrated report.

When no microbial signal is detected, the workflow generates structurally complete empty outputs and exits normally. Unavailable optional inputs are recorded as `degraded`, and the remaining evidence continues through the workflow.

## Multi-sample inputs

Use `templates/sckmer_manifest.tsv` and `templates/kraken_manifest.tsv` for study-level multi-sample analysis. For a single-sample run, the workflow creates manifests from current outputs when they are not provided or their configured paths are unavailable.

Species-specific k-mer validation also uses:

- `templates/kmer_evidence_manifest.tsv`
- `templates/reference_manifest.tsv`

Multiple related competitor references can be separated with semicolons in `competitor_fasta`. Without a competitor reference, the workflow reports target-supported k-mers but does not label them species-specific.

## Tests

```bash
python3 tests/test_specificity.py
Rscript -e 'for (f in list.files("scripts", "[.]R$", full.names=TRUE)) parse(f)'
```

## Boundaries

- Specificity depends on the completeness of target and related competitor references.
- Missing related species may lead to overestimated specificity.
- Large FASTA files are loaded into R memory; very large datasets should be processed by sample.
- Corrupt FASTQ input, an unavailable core Kraken database, or an invalid required report causes the workflow to stop and retain diagnostic logs.
