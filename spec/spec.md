# GWAS build harmonization and Miami plots

## Inputs

Use the filtered GWAS summary-statistics files:

- `OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz` (coronary atherosclerosis,
  GRCh37/hg19; retained records have `p_value < 0.05`)
- `OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz` (ischaemic heart disease,
  GRCh38/hg38; retained records have `p_value < 0.01`)
- `OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz`

Keep the original inputs unchanged. Reusable conversion and plotting code
belongs in `code/`.

## Coordinate conversion

Convert CAS positions from GRCh37 to GRCh38 with the supplied UCSC chain file.
GWAS base-pair positions are 1-based; represent each position for liftOver as
a single-base, 0-based half-open BED interval `[position - 1, position)`.
Convert a mapped BED start back to a 1-based position by adding one.

The converted CAS TSV must retain the original GWAS columns and values, except
for `chromosome` and `base_pair_location`, which must contain the mapped GRCh38
coordinates. Include mapped records only; write records that do not map to
`task3/CAS_unmapped.bed` in source GRCh37 BED coordinates. With the supplied
input data and chain, expect 789,357 mapped records and 372 unmapped records.

## Miami plots

Use converted CAS and the original GRCh38 IHD data. Plot `-log10(p_value)`
against genomic position, with CAS in the upper panel and IHD mirrored in the
lower panel. Include a dashed reference at `p = 5e-8`.

Produce a genome-wide plot with chromosomes ordered 1–22, X, and a chromosome
19-only plot. Save them at:

- `task3/miami_grch38.png`
- `task3/miami_grch38_chr19.png`

## Limitations

Conversion is coordinate-only: it does not validate alleles against the
GRCh38 reference or reverse-complement alleles for reverse-strand mappings.
Each record is treated as a single-base position, so this does not handle
multi-base variant spans. Unmapped records are excluded from the converted
TSV and plots. LiftOver results and plot comparisons should not be treated as
full allele harmonization or proof that signals are equivalent across studies.

## Gene labels for Miami plots

Use the GRCh38 coordinates in `task3/CAS_GRCh38.tsv.gz` and
`OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz`. Read protein-coding gene
records from
`OBiWoW-2026-responsible-ai/data/annotation/gencode.v50.primary_assembly.genes.gtf.gz`.
GWAS chromosome and position columns use GRCh38; GTF chromosome names have a
`chr` prefix and its start/end coordinates are 1-based and inclusive.

For each study independently, label up to six variants with the lowest
p-values. Starting from the lowest p-value, accept a variant only when it is
at least 1 Mb from every already selected variant on the same chromosome;
continue down the ranking until six variants have been selected or no
candidates remain. There is no additional significance threshold for labels.
For each selected variant, label the nearest protein-coding gene on the same
chromosome. A position inside the gene interval has distance zero. Show the
gene name and the variant's chromosome and position in a connected callout so
the label can be matched to its peak. Apply labels to the genome-wide and
chromosome 19 Miami plots.

Save the annotated plots as `task4/miami_grch38_annotated.png` and
`task4/miami_grch38_annotated_chr19.png`.

### Assumptions and decisions

- Peak selection is independent for CAS and IHD, and independently applied
  within each plotted view (the chromosome 19 view selects among chromosome
  19 variants only).
- When p-values tie, rank by chromosome, then position, then original input
  row. When equally near genes tie, use the alphabetically first gene name,
  then the lowest start and end coordinates.
- “Distance” is the absolute coordinate difference to the nearest gene
  boundary when outside a gene; coordinates are not converted to interbase
  gaps. The GTF's inclusive coordinates determine overlap.

Gene proximity is descriptive and does not imply that a gene causes or
mediates the association.
