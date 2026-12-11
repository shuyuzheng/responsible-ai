#!/usr/bin/env python3

import argparse
import gzip
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection


CHROMOSOMES = ("chr9", "chr19")
COLORS = {"+": "#3973ac", "-": "#c44e52"}


def load_chain_blocks(
    path: Path,
) -> tuple[
    dict[str, dict[str, list[tuple[tuple[int, int], tuple[int, int]]]]],
    dict[str, tuple[int, int]],
]:
    blocks = {
        chromosome: {"+": [], "-": []}
        for chromosome in CHROMOSOMES
    }
    chromosome_sizes = {}

    with gzip.open(path, "rt") as chain_file:
        lines = iter(chain_file)
        for line in lines:
            if not line.startswith("chain "):
                continue

            header = line.split()
            (
                _,
                _score,
                target_name,
                target_size,
                _target_strand,
                target_start,
                _target_end,
                query_name,
                query_size,
                query_strand,
                query_start,
                _query_end,
                _chain_id,
            ) = header
            if (
                target_name != query_name
                or target_name not in blocks
            ):
                for block_line in lines:
                    if len(block_line.split()) <= 1:
                        break
                continue

            chromosome_sizes[target_name] = (
                int(query_size),
                int(target_size),
            )
            target_position = int(target_start)
            query_position = int(query_start)

            for block_line in lines:
                values = block_line.split()
                if not values:
                    break

                size = int(values[0])
                if query_strand == "+":
                    x_start = query_position
                    x_end = query_position + size
                    y_start = target_position
                    y_end = target_position + size
                else:
                    x_start = int(query_size) - (query_position + size)
                    x_end = int(query_size) - query_position
                    y_start = target_position + size
                    y_end = target_position

                blocks[target_name][query_strand].append(
                    ((x_start, y_start), (x_end, y_end))
                )
                target_position += size
                query_position += size

                if len(values) == 1:
                    break
                target_position += int(values[1])
                query_position += int(values[2])

    if set(chromosome_sizes) != set(CHROMOSOMES):
        raise ValueError("The chain file has no same-chromosome chains for chr9 and chr19")
    return blocks, chromosome_sizes


def plot_alignment(blocks, chromosome_sizes, output_path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), constrained_layout=True)

    for axis, chromosome in zip(axes, CHROMOSOMES):
        source_size, destination_size = chromosome_sizes[chromosome]
        for strand in ("+", "-"):
            segments = [
                (
                    (x_start / 1_000_000, y_start / 1_000_000),
                    (x_end / 1_000_000, y_end / 1_000_000),
                )
                for (x_start, y_start), (x_end, y_end)
                in blocks[chromosome][strand]
            ]
            axis.add_collection(
                LineCollection(
                    segments,
                    colors=COLORS[strand],
                    linewidths=0.65,
                    alpha=0.35 if strand == "+" else 0.7,
                    label=(
                        "Forward orientation"
                        if strand == "+"
                        else "Reverse orientation"
                    ),
                    rasterized=True,
                )
            )

        diagonal_end = min(source_size, destination_size) / 1_000_000
        axis.plot(
            [0, diagonal_end],
            [0, diagonal_end],
            color="black",
            linestyle="--",
            linewidth=1,
            label="y = x",
        )
        axis.set_xlim(0, source_size / 1_000_000)
        axis.set_ylim(0, destination_size / 1_000_000)
        axis.set_aspect("equal", adjustable="box")
        axis.set_title(chromosome)
        axis.grid(alpha=0.18, linewidth=0.5)
        axis.legend(loc="upper left", fontsize=8, frameon=False)

    fig.supxlabel("hg19 coordinate (Mb)")
    fig.supylabel("Corresponding hg38 coordinate (Mb)")
    fig.suptitle(
        "hg19 to hg38 liftOver chain blocks\n"
        "Same-chromosome alignments; all chain blocks shown"
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=250, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    repository_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(
        description="Plot hg19-to-hg38 chain blocks for chromosomes 9 and 19"
    )
    parser.add_argument(
        "--chain",
        type=Path,
        default=(
            repository_root
            / "OBiWoW-2026-responsible-ai/data/liftover/"
            "hg19ToHg38.over.chain.gz"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parent / "chain_chr9_chr19.png",
    )
    args = parser.parse_args()

    blocks, chromosome_sizes = load_chain_blocks(args.chain)
    plot_alignment(blocks, chromosome_sizes, args.output)


if __name__ == "__main__":
    main()
