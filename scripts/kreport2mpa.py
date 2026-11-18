#!/usr/bin/env python3
import argparse


def parse_line(line):
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 6:
        return None
    try:
        count = int(fields[1])
        percent = float(fields[0])
    except ValueError:
        return None
    raw_name = fields[-1]
    spaces = len(raw_name) - len(raw_name.lstrip(" "))
    return raw_name.strip().replace(" ", "_"), spaces // 2, fields[3], count, percent


def main():
    # Core function: Convert a standard Kraken report to MPA format with complete taxonomic paths.
    parser = argparse.ArgumentParser()
    parser.add_argument("-r", "--report-file", required=True)
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument("--intermediate-ranks", action="store_true")
    parser.add_argument("--percentages", action="store_true")
    options = parser.parse_args()
    main_ranks = {"R", "K", "D", "P", "C", "O", "F", "G", "S"}
    path = []
    previous_level = -1
    with open(options.report_file, encoding="utf-8") as source, open(options.output, "w", encoding="utf-8") as target:
        for line in source:
            record = parse_line(line)
            if record is None:
                continue
            name, level, rank, count, percent = record
            if rank == "U":
                continue
            rank = "k" if rank in {"K", "D"} else (rank.lower() if rank in main_ranks else "x")
            label = f"{rank}__{name}"
            if previous_level < 0:
                path.append(label)
                previous_level = level
                continue
            while path and level != previous_level + 1:
                path.pop()
                previous_level -= 1
            if rank != "x" or options.intermediate_ranks:
                visible = [item for item in path if not item.startswith("r__") and (options.intermediate_ranks or not item.startswith("x__"))]
                value = percent if options.percentages else count
                target.write("|".join(visible + [label]) + f"\t{value}\n")
            path.append(label)
            previous_level = level


if __name__ == "__main__":
    main()
