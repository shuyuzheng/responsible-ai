#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
input="$root/OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz"
chain="$root/OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz"
output_dir="$root/task3"

command -v liftOver >/dev/null || {
    echo "UCSC liftOver is required but was not found on PATH" >&2
    exit 1
}
mkdir -p "$output_dir"
work_dir="$(mktemp -d)"
trap 'rm -rf -- "$work_dir"' EXIT

python3 "$root/code/prepare_liftover.py" "$input" "$work_dir/CAS_hg19.bed"
liftOver "$work_dir/CAS_hg19.bed" "$chain" \
    "$work_dir/CAS_hg38.bed" "$work_dir/CAS_unmapped.bed"
python3 "$root/code/finalize_liftover.py" \
    "$input" "$work_dir/CAS_hg38.bed" "$work_dir/CAS_unmapped.bed" \
    "$work_dir/CAS_GRCh38.tsv.gz"

mv "$work_dir/CAS_GRCh38.tsv.gz" "$output_dir/CAS_GRCh38.tsv.gz"
mv "$work_dir/CAS_unmapped.bed" "$output_dir/CAS_unmapped.bed"
