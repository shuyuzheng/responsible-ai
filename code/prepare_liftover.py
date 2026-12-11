#!/usr/bin/env python3

import argparse
import csv
import gzip
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert GWAS 1-based positions to single-base BED intervals"
    )
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    with gzip.open(args.input, "rt", newline="") as source, args.output.open(
        "w"
    ) as bed:
        rows = csv.DictReader(source, delimiter="\t")
        required = {"chromosome", "base_pair_location"}
        if not rows.fieldnames or not required.issubset(rows.fieldnames):
            raise ValueError(f"Input must contain columns: {sorted(required)}")

        count = 0
        for count, row in enumerate(rows, start=1):
            chromosome = row["chromosome"]
            if not chromosome:
                raise ValueError(f"Missing chromosome on input row {count}")
            chromosome = (
                chromosome
                if chromosome.lower().startswith("chr")
                else f"chr{chromosome}"
            )
            try:
                position = int(row["base_pair_location"])
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"Invalid position on input row {count}: "
                    f"{row['base_pair_location']!r}"
                ) from error
            if position < 1:
                raise ValueError(
                    f"Position must be 1-based and positive on input row {count}"
                )
            bed.write(f"{chromosome}\t{position - 1}\t{position}\t{count}\n")

    print(f"Prepared records: {count}")


if __name__ == "__main__":
    main()
