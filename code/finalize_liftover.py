#!/usr/bin/env python3

import argparse
import csv
import gzip
from pathlib import Path


def chromosome_label(chromosome: str, original: str) -> str:
    chromosome = chromosome.removeprefix("chr")
    return f"chr{chromosome}" if original.lower().startswith("chr") else chromosome


def read_bed(path: Path, *, mapped: bool) -> dict[int, tuple[str, int] | None]:
    records = {}
    with path.open() as bed:
        for line in bed:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                raise ValueError(f"Expected at least four BED columns in {path}")
            try:
                row_id = int(fields[3])
            except ValueError as error:
                raise ValueError(f"Invalid record ID in {path}: {fields[3]!r}") from error
            if row_id in records:
                raise ValueError(f"Duplicate record ID {row_id} in {path}")

            if not mapped:
                records[row_id] = None
                continue

            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError as error:
                raise ValueError(f"Invalid coordinates in {path}: {line.rstrip()}") from error
            if start < 0 or end != start + 1:
                raise ValueError(
                    f"Expected a single-base BED interval in {path}: "
                    f"{line.rstrip()}"
                )
            records[row_id] = (fields[0], start + 1)
    return records


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Restore mapped coordinates to the original GWAS TSV"
    )
    parser.add_argument("input", type=Path)
    parser.add_argument("mapped_bed", type=Path)
    parser.add_argument("unmapped_bed", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    mapped = read_bed(args.mapped_bed, mapped=True)
    unmapped = read_bed(args.unmapped_bed, mapped=False)
    if mapped.keys() & unmapped.keys():
        raise ValueError("A record appears in both mapped and unmapped output")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.input, "rt", newline="") as source, gzip.open(
        args.output, "wt", newline=""
    ) as destination:
        rows = csv.reader(source, delimiter="\t")
        output = csv.writer(destination, delimiter="\t", lineterminator="\n")
        header = next(rows, None)
        if header is None:
            raise ValueError("Input GWAS file is empty")
        try:
            chromosome_column = header.index("chromosome")
            position_column = header.index("base_pair_location")
        except ValueError as error:
            raise ValueError(
                "Input must contain chromosome and base_pair_location columns"
            ) from error

        output.writerow(header)
        input_count = 0
        for input_count, row in enumerate(rows, start=1):
            if len(row) != len(header):
                raise ValueError(f"Malformed TSV record {input_count}")
            if input_count in mapped:
                chromosome, position = mapped[input_count]
                row[chromosome_column] = chromosome_label(
                    chromosome, row[chromosome_column]
                )
                row[position_column] = str(position)
                output.writerow(row)
            elif input_count not in unmapped:
                raise ValueError(
                    f"Input record {input_count} is absent from liftOver output"
                )

    expected_ids = set(range(1, input_count + 1))
    if mapped.keys() | unmapped.keys() != expected_ids:
        raise ValueError("liftOver output contains unknown or missing record IDs")

    print(f"Input records: {input_count}")
    print(f"Mapped records: {len(mapped)}")
    print(f"Unmapped records: {len(unmapped)}")


if __name__ == "__main__":
    main()
