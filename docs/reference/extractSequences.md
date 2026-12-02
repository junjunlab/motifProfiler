# Extract genomic sequences for regions

Extract genomic sequences for regions

## Usage

``` r
extractSequences(genome, regions, orient = FALSE)
```

## Arguments

- genome:

  A \`GenomeRef\`, FASTA path, or sequence vector.

- regions:

  A \`GRanges\` object.

- orient:

  If \`TRUE\`, reverse-complement regions on the minus strand.

## Value

A named character vector.
