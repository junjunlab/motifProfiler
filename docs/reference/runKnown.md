# Test known motif enrichment

Test known motif enrichment

## Usage

``` r
runKnown(
  targetSeqs,
  bgSeqs,
  db,
  revcomp = TRUE,
  buildSitesFor = 100L,
  rna = FALSE,
  scoring = c("binomial", "hypergeometric"),
  verbose = TRUE
)
```

## Arguments

- targetSeqs:

  Target sequences.

- bgSeqs:

  Background sequences.

- db:

  A \[MotifList\] of known motifs.

- revcomp:

  Search both strands.

- buildSitesFor:

  Number of top motifs for which per-sequence sites are retained
  (default 100).

- rna:

  Logical; RNA mode (display T as U).

- scoring:

  Enrichment statistic: \`"binomial"\` (HOMER default) or
  \`"hypergeometric"\`.

- verbose:

  Print progress.

## Value

A list with \`motifs\` (\[MotifList\]) and \`table\` (data frame).
