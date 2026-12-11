#!/usr/bin/env python3

import argparse
import gzip
from pathlib import Path


def fetch_window(
    fasta_path: Path, chromosome: str, position_1based: int, flank: int
) -> tuple[int, int, str]:
    start_1based = position_1based - flank
    end_1based = position_1based + flank
    if start_1based < 1:
        raise ValueError("The requested window starts before position 1")

    sequence_parts = []
    sequence_position = 0
    target_header = f">{chromosome}"
    found_chromosome = False

    with gzip.open(fasta_path, "rt") as fasta:
        for line in fasta:
            if line.startswith(">"):
                if found_chromosome:
                    break
                found_chromosome = line.strip().split()[0] == target_header
                continue
            if not found_chromosome:
                continue

            line_sequence = line.strip()
            line_start = sequence_position + 1
            line_end = sequence_position + len(line_sequence)
            sequence_position = line_end

            if line_end < start_1based:
                continue
            if line_start > end_1based:
                break

            overlap_start = max(start_1based, line_start) - line_start
            overlap_end = min(end_1based, line_end) - line_start + 1
            sequence_parts.append(line_sequence[overlap_start:overlap_end])
            if line_end >= end_1based:
                break

    sequence = "".join(sequence_parts)
    if not found_chromosome:
        raise ValueError(f"FASTA does not contain chromosome {chromosome}")
    expected_length = end_1based - start_1based + 1
    if len(sequence) != expected_length:
        raise ValueError(
            f"Expected {expected_length} bases, found {len(sequence)}"
        )
    return start_1based, end_1based, sequence


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract a 1-based reference window from a gzipped FASTA"
    )
    parser.add_argument("fasta", type=Path)
    parser.add_argument("chromosome")
    parser.add_argument("position", type=int, help="1-based genomic position")
    parser.add_argument("--flank", type=int, default=5)
    args = parser.parse_args()

    start, end, sequence = fetch_window(
        args.fasta, args.chromosome, args.position, args.flank
    )
    mark_index = args.position - start
    marked_sequence = (
        sequence[:mark_index] + "[" + sequence[mark_index] + "]"
        + sequence[mark_index + 1 :]
    )
    print(f"{args.chromosome}:{start}-{end} (1-based, inclusive)")
    print(marked_sequence)


if __name__ == "__main__":
    main()
