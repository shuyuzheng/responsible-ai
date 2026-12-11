#!/usr/bin/env python3

import argparse
import csv
import gzip
from dataclasses import dataclass
from pathlib import Path

import pysam


DNA_BASES = frozenset("ACGT")
STUDIES = ("CAS", "IHD")
BUILD_FILES = {
    "hg19": "hg19-chr21.fa.gz",
    "hg38": "hg38-chr21.fa.gz",
}


@dataclass(frozen=True)
class Variant:
    position: int
    effect_allele: str
    other_allele: str


@dataclass
class StudyRecords:
    variants: list[Variant]
    excluded_alleles: int = 0
    excluded_positions: int = 0

    @property
    def excluded(self) -> int:
        return self.excluded_alleles + self.excluded_positions


def load_chr21_records(path: Path) -> StudyRecords:
    variants = []
    excluded_alleles = 0
    excluded_positions = 0

    with gzip.open(path, "rt", newline="") as gwas_file:
        rows = csv.DictReader(gwas_file, delimiter="\t")
        for row in rows:
            chromosome = row["chromosome"].lower().removeprefix("chr")
            if chromosome != "21":
                continue

            effect_allele = row["effect_allele"].upper()
            other_allele = row["other_allele"].upper()
            if (
                len(effect_allele) != 1
                or len(other_allele) != 1
                or effect_allele not in DNA_BASES
                or other_allele not in DNA_BASES
            ):
                excluded_alleles += 1
                continue

            try:
                position = int(row["base_pair_location"])
            except ValueError:
                excluded_positions += 1
                continue
            if position < 1:
                excluded_positions += 1
                continue

            variants.append(
                Variant(position, effect_allele, other_allele)
            )

    return StudyRecords(variants, excluded_alleles, excluded_positions)


def count_matches(records: StudyRecords, fasta_path: Path) -> dict[str, int | float]:
    hits = 0
    out_of_range = 0

    with pysam.FastaFile(str(fasta_path)) as fasta:
        if "chr21" not in fasta.references:
            raise ValueError(f"{fasta_path} does not contain a chr21 sequence")
        chromosome_length = fasta.get_reference_length("chr21")

        for variant in records.variants:
            if variant.position > chromosome_length:
                out_of_range += 1
                continue

            reference_base = fasta.fetch(
                "chr21", variant.position - 1, variant.position
            ).upper()
            if reference_base in (
                variant.effect_allele,
                variant.other_allele,
            ):
                hits += 1

    eligible = len(records.variants)
    misses = eligible - hits
    return {
        "eligible": eligible,
        "hits": hits,
        "misses": misses,
        "hit_fraction": hits / eligible if eligible else float("nan"),
        "out_of_range_misses": out_of_range,
    }


def main() -> None:
    repository_root = Path(__file__).resolve().parent.parent
    project_data = repository_root / "OBiWoW-2026-responsible-ai" / "data"

    parser = argparse.ArgumentParser(
        description="Compare chr21 GWAS alleles against hg19 and hg38"
    )
    parser.add_argument(
        "--gwas-dir", type=Path, default=project_data / "gwas"
    )
    parser.add_argument(
        "--reference-dir", type=Path, default=project_data / "reference"
    )
    args = parser.parse_args()

    for study in STUDIES:
        records = load_chr21_records(args.gwas_dir / f"{study}.tsv.gz")
        print(
            f"{study}: eligible={len(records.variants)}, "
            f"excluded={records.excluded} "
            f"(non-single/unambiguous alleles={records.excluded_alleles}, "
            f"invalid positions={records.excluded_positions})"
        )
        for build, filename in BUILD_FILES.items():
            result = count_matches(
                records, args.reference_dir / filename
            )
            print(
                f"  {build}: hits={result['hits']}, "
                f"misses={result['misses']}, "
                f"hit_fraction={result['hit_fraction']:.6f} "
                f"({result['hit_fraction']:.2%}), "
                f"out_of_range_misses={result['out_of_range_misses']}"
            )


if __name__ == "__main__":
    main()
