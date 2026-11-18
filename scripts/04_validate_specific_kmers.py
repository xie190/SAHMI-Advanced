#!/usr/bin/env python3
import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def read_manifest(path, required):
    with open(path, encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    missing = required.difference(rows[0] if rows else {})
    if missing:
        raise ValueError(f"{path} missing columns: {','.join(sorted(missing))}")
    return rows


def fasta_sequences(path):
    sequence = []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip().upper()
            if line.startswith(">"):
                if sequence:
                    yield "".join(sequence)
                    sequence = []
            elif line:
                sequence.append(line)
    if sequence:
        yield "".join(sequence)


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def canonical(sequence):
    rc = reverse_complement(sequence)
    return min(sequence, rc)


def scan_references(paths, queries, k):
    # Core function: Track only observed k-mers and perform strand-normalized exact searches in reference sequences.
    hits = set()
    if not paths or not queries:
        return hits
    for path in paths:
        if not Path(path).is_file():
            raise FileNotFoundError(path)
        for sequence in fasta_sequences(path):
            for i in range(max(0, len(sequence) - k + 1)):
                value = canonical(sequence[i:i + k])
                if value in queries:
                    hits.add(value)
            if len(hits) == len(queries):
                return hits
    return hits


def split_paths(value, root):
    if not value or not value.strip():
        return []
    paths = []
    for item in value.split(";"):
        item = item.strip()
        path = Path(item) if Path(item).is_absolute() else root / item
        paths.append(str(path.resolve()))
    return paths


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmer-manifest", required=True)
    parser.add_argument("--reference-manifest", required=True)
    parser.add_argument("--output-prefix", required=True)
    options = parser.parse_args()
    kmer_rows = read_manifest(options.kmer_manifest, {"sample", "path"})
    reference_rows = read_manifest(options.reference_manifest, {"taxid", "target_fasta", "competitor_fasta"})
    kmer_root = Path(options.kmer_manifest).resolve().parent
    reference_root = Path(options.reference_manifest).resolve().parent
    evidence = defaultdict(lambda: {"samples": set(), "reads": set(), "barcodes": set(), "mates": set(), "count": 0})
    sample_evidence = defaultdict(lambda: {"reads": set(), "barcodes": set(), "mates": set(), "count": 0})
    for item in kmer_rows:
        path = Path(item["path"])
        if not path.is_absolute():
            path = kmer_root / path
        with open_text(path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"read_id", "barcode", "taxid", "mate", "kmer_seq"}
            if not required.issubset(reader.fieldnames or []):
                raise ValueError(f"{path} missing k-mer evidence columns")
            for row in reader:
                sequence = row["kmer_seq"].upper()
                if not sequence or set(sequence).difference("ACGTN"):
                    continue
                key = (row["taxid"], canonical(sequence))
                value = evidence[key]
                value["samples"].add(item["sample"])
                value["reads"].add((item["sample"], row["read_id"]))
                value["barcodes"].add((item["sample"], row["barcode"]))
                value["mates"].add(row["mate"])
                value["count"] += 1
                sample_value = sample_evidence[(item["sample"], row["taxid"], canonical(sequence))]
                sample_value["reads"].add(row["read_id"])
                sample_value["barcodes"].add(row["barcode"])
                sample_value["mates"].add(row["mate"])
                sample_value["count"] += 1
    details = []
    summaries = []
    references = {row["taxid"]: row for row in reference_rows}
    for taxid in sorted({key[0] for key in evidence}):
        queries = {key[1] for key in evidence if key[0] == taxid}
        lengths = {len(kmer) for kmer in queries}
        if len(lengths) != 1:
            raise ValueError(f"taxid {taxid} has mixed k-mer lengths")
        reference = references.get(taxid)
        if reference is None:
            target_hits, competitor_hits, comparator_available = set(), set(), False
        else:
            target_paths = split_paths(reference["target_fasta"], reference_root)
            competitor_paths = split_paths(reference["competitor_fasta"], reference_root)
            target_hits = scan_references(target_paths, queries, next(iter(lengths)))
            competitor_hits = scan_references(competitor_paths, queries, next(iter(lengths)))
            comparator_available = bool(competitor_paths)
        # Substantive enhancement: Define a k-mer as species-specific only when it matches the target and not a related competitor.
        specific = target_hits.difference(competitor_hits) if comparator_available else set()
        for kmer in sorted(queries):
            value = evidence[(taxid, kmer)]
            details.append({"taxid": taxid, "kmer_seq": kmer, "observations": value["count"],
                            "supporting_samples": len(value["samples"]), "supporting_reads": len(value["reads"]),
                            "supporting_barcodes": len(value["barcodes"]), "both_mates_observed": {"R1", "R2"}.issubset(value["mates"]),
                            "target_hit": kmer in target_hits, "competitor_hit": kmer in competitor_hits,
                            "specific_kmer": kmer in specific, "comparator_available": comparator_available})
        samples = sorted({key[0] for key in sample_evidence if key[1] == taxid})
        for sample in samples:
            # Substantive enhancement: Summarize specific evidence by sample and taxid to prevent evidence leakage across samples.
            sample_queries = {key[2] for key in sample_evidence if key[0] == sample and key[1] == taxid}
            sample_specific = sample_queries.intersection(specific)
            summaries.append({"sample": sample, "taxid": taxid, "observed_unique_kmers": len(sample_queries),
                              "target_supported_kmers": len(sample_queries.intersection(target_hits)),
                              "competitor_supported_kmers": len(sample_queries.intersection(competitor_hits)),
                              "specific_kmers": len(sample_specific),
                              "specific_fraction": len(sample_specific) / len(sample_queries) if sample_queries else 0,
                              "specific_supporting_reads": len(set().union(*(sample_evidence[(sample, taxid, k)]["reads"] for k in sample_specific))) if sample_specific else 0,
                              "specific_supporting_barcodes": len(set().union(*(sample_evidence[(sample, taxid, k)]["barcodes"] for k in sample_specific))) if sample_specific else 0,
                              "comparator_available": comparator_available})
    prefix = Path(options.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix, rows in [(".specific_kmers.tsv.gz", details), (".specific_kmer_summary.tsv", summaries)]:
        path = str(prefix) + suffix
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "wt", encoding="utf-8", newline="") as handle:
            detail_fields = ["taxid", "kmer_seq", "observations", "supporting_samples", "supporting_reads", "supporting_barcodes", "both_mates_observed", "target_hit", "competitor_hit", "specific_kmer", "comparator_available"]
            summary_fields = ["sample", "taxid", "observed_unique_kmers", "target_supported_kmers", "competitor_supported_kmers", "specific_kmers", "specific_fraction", "specific_supporting_reads", "specific_supporting_barcodes", "comparator_available"]
            fields = list(rows[0]) if rows else (detail_fields if "kmers" in suffix else summary_fields)
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
