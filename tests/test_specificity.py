#!/usr/bin/env python3
import csv
import subprocess
import sys
import tempfile
from pathlib import Path


root = Path(__file__).resolve().parents[1]
fixtures = root / "tests" / "fixtures"
expected_path = root / "tests" / "expected_specific_kmer_summary.tsv"


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


with tempfile.TemporaryDirectory() as directory:
    prefix = Path(directory) / "specificity"
    subprocess.run(
        [
            sys.executable,
            str(root / "scripts" / "04_validate_specific_kmers.py"),
            "--kmer-manifest",
            str(fixtures / "kmer_manifest.tsv"),
            "--reference-manifest",
            str(fixtures / "reference_manifest.tsv"),
            "--output-prefix",
            str(prefix),
        ],
        check=True,
    )
    observed = rows(Path(str(prefix) + ".specific_kmer_summary.tsv"))
    expected = rows(expected_path)
    if observed != expected:
        raise SystemExit("specific k-mer regression test failed")

print("specific k-mer regression test passed")
