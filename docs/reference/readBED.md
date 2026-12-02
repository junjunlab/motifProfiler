# Read a BED file

BED coordinates are 0-based and half-open. The returned data frame uses
1-based inclusive coordinates, matching \`GRanges\` and HOMER's internal
representation.

## Usage

``` r
readBED(file, ...)
```

## Arguments

- file:

  Path to a BED file.

- ...:

  Additional arguments passed to \[utils::read.delim()\].

## Value

A data frame with columns \`seqnames\`, \`start\`, \`end\`, \`name\`,
\`score\`, \`strand\` and any extra BED columns.
