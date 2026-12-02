# Plot a set of motif logos in a grid

Plot a set of motif logos in a grid

## Usage

``` r
plotMotifLogos(motifs, ncol = 2, stats_width = 42, ...)
```

## Arguments

- motifs:

  A \[MotifList\] or list of \[Motif\] objects.

- ncol:

  Number of columns.

- stats_width:

  Wrap width for each panel's statistics subtitle.

- ...:

  Passed to \[plotMotifLogo()\].

## Value

A \`patchwork\` object when available, otherwise a list of plots.
