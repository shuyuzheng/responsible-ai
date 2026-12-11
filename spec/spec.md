# GWAS build harmonization and Miami plots

## Inputs

Use the filtered GWAS summary-statistics files:

- `OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz` (coronary atherosclerosis,
  GRCh37/hg19; retained records have `p_value < 0.05`)
- `OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz` (ischaemic heart disease,
  GRCh38/hg38; retained records have `p_value < 0.01`)
- `OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz`
- `OBiWoW-2026-responsible-ai/data/annotation/gencode.v50.primary_assembly.genes.gtf.gz`
  (GENCODE v50 genes on GRCh38)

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

## Gene labels

For each study, select up to six variants with the smallest p-values. Selected
variants on the same chromosome must be at least 1 Mb apart. Do not apply an
additional significance threshold. From GTF `gene` records with
`gene_type "protein_coding"`, label each selected variant with the nearest
same-chromosome gene using its `gene_name`. Compute distance to the gene
interval (zero for a variant inside a gene); GTF intervals are 1-based and
inclusive. Labels must identify their variant peak with a leader line and
remain readable.

The annotated genome-wide plot must be saved as
`task4/miami_grch38_annotated.png`. Use the same selected variants and gene
assignments for any chromosome-specific view, showing only candidates on that
chromosome.

### Assumptions to confirm

- Apply a greedy selection in ascending p-value order: accept a variant only
  when it is at least 1 Mb from every already accepted variant on that
  chromosome. If p-values tie, order by chromosome, position, then input row.
- If genes tie for nearest distance, choose the gene with the
  lexicographically smallest name, then earliest GTF start and end
  coordinates.
- Show the gene name and variant chromosome/position in each label; use
  staggered label placement and leader lines to reduce overlap. A gene may be
  labeled more than once if it is nearest to multiple selected peaks.

## Limitations

Conversion is coordinate-only: it does not validate alleles against the
GRCh38 reference or reverse-complement alleles for reverse-strand mappings.
Each record is treated as a single-base position, so this does not handle
multi-base variant spans. Unmapped records are excluded from the converted
TSV and plots. LiftOver results and plot comparisons should not be treated as
full allele harmonization or proof that signals are equivalent across studies.
Gene labels indicate genomic proximity, not functional association or
causality.
