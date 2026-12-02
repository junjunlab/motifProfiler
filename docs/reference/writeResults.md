# Write motifProfiler results to disk

Writes HOMER-compatible \`knownResults.txt\`/\`.html\`,
\`homerResults/\`, \`motifFindingParameters.txt\`, optionally
\`target.fa\`/\`background.fa\`, and a serialised
\`motifProfiler_result.rds\` for direct use in R.

## Usage

``` r
writeResults(result, outdir, ...)
```

## Arguments

- result:

  A \[MotifProfilerResult\].

- outdir:

  Output directory.

- ...:

  Unused.

## Value

Invisibly, the output directory.
