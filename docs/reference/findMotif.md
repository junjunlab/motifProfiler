# Scan one motif against regions

Scan one motif against regions

## Usage

``` r
findMotif(motif, regions, genome, outdir = "motifProfiler_output", ...)
```

## Arguments

- motif:

  A \[Motif\] or a HOMER-format motif file.

- regions:

  BED/GTF/GFF path, \`GRanges\`, or data frame.

- genome:

  Genome reference.

- outdir:

  Output directory.

- ...:

  Arguments passed to \[findMotifsGenome()\].

## Value

A \[MotifProfilerResult\] containing only the known-motif scan.
