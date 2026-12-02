# Build promoter regions from an annotation

Build promoter regions from an annotation

## Usage

``` r
promotersFromGff(
  annotation,
  upstream = 300,
  downstream = 50,
  feature = c("auto", "gene", "transcript"),
  genes = NULL
)
```

## Arguments

- annotation:

  A data frame from \[readGFF()\], or a path to a GTF/GFF file.

- upstream:

  Bases upstream of the TSS (positive number).

- downstream:

  Bases downstream of the TSS (positive number).

- feature:

  Which feature type to use: \`"gene"\`, \`"transcript"\`, or \`"auto"\`
  (genes when present, otherwise transcripts).

- genes:

  Optional vector of gene IDs or gene names to keep.

## Value

A \`GRanges\` object with \`name\`, \`gene_id\`, and \`gene_name\`
metadata columns.
