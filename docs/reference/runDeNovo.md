# Run de novo motif discovery

Run de novo motif discovery

## Usage

``` r
runDeNovo(
  targetSeqs,
  bgSeqs,
  len = c(8, 10, 12),
  S = 25,
  mis = 2,
  minSites = 3,
  seedLogP = -3,
  revcomp = TRUE,
  maxIter = 10,
  hitRate = 1e-04,
  pseudo = 0.5,
  seedCap = 5000L,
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

- len:

  Motif widths to search.

- S:

  Number of motifs to report.

- mis:

  Maximum substitutions used when expanding seed k-mers.

- minSites:

  Minimum number of target sequences with a site.

- seedLogP:

  Seed k-mer log10 p-value threshold.

- revcomp:

  Search both strands.

- maxIter:

  Maximum PWM optimisation iterations.

- hitRate:

  Fallback background hit rate when threshold optimisation cannot
  satisfy its background cap.

- pseudo:

  Pseudocount for PWM estimation.

- seedCap:

  Maximum number of seed k-mers optimised per motif width.

- rna:

  Logical; RNA mode (display T as U).

- scoring:

  Enrichment statistic: \`"binomial"\` (HOMER default) or
  \`"hypergeometric"\`.

- verbose:

  Print progress.

## Value

A \[MotifList\].
