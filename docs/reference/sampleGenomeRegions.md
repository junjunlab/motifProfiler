# Sample random genomic regions

Sample random genomic regions

## Usage

``` r
sampleGenomeRegions(
  genome,
  n,
  width,
  gc = NULL,
  exclude = NULL,
  maxTries = 100,
  seed = 1
)
```

## Arguments

- genome:

  A \`GenomeRef\`, FASTA path, or sequence vector.

- n:

  Number of regions.

- width:

  Region width in bp.

- gc:

  Optional target GC values; when supplied, candidates are accepted
  until their GC content falls within the range of \`gc\`.

- exclude:

  Optional \`GRanges\` to avoid (target regions).

- maxTries:

  Maximum sampling attempts.

- seed:

  Random seed.

## Value

A \`GRanges\` object.
