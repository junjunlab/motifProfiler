# Read a GTF or GFF annotation file

Read a GTF or GFF annotation file

## Usage

``` r
readGFF(file, format = c("auto", "gtf", "gff"), ...)
```

## Arguments

- file:

  Path to a GTF/GFF file.

- format:

  One of \`"auto"\`, \`"gtf"\`, \`"gff"\`.

- ...:

  Unused.

## Value

A data frame with columns \`seqnames\`, \`start\`, \`end\`, \`strand\`,
\`feature\`, \`gene_id\`, \`transcript_id\`, \`gene_name\`,
\`gene_biotype\`, \`source\`, \`score\`, \`frame\`, \`attributes\`.
