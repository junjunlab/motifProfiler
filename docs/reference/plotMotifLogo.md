# Plot a motif logo

Draws a classic sequence logo from a PWM, with letters stacked and
scaled by their information content (bits), matching the HOMER result
pages. When the suggested package \`ggseqlogo\` is installed it is used
for rendering (the default); otherwise a pure-\`ggplot2\` fallback is
drawn.

## Usage

``` r
plotMotifLogo(
  motif,
  title = NULL,
  color = TRUE,
  method = c("bits", "probability"),
  stats = TRUE,
  stats_width = 75,
  ...
)
```

## Arguments

- motif:

  A \[Motif\] or a 4 x L PWM matrix.

- title:

  Plot title (defaults to the motif name).

- color:

  Bases are coloured A/green, C/blue, G/orange, T/red.

- method:

  \`"bits"\` (information content) or \`"probability"\`.

- stats:

  Show fold, target and background statistics in the subtitle (default
  \`TRUE\`; only available when \`motif\` is a \[Motif\]).

- stats_width:

  Wrap width for the statistics subtitle.

- ...:

  Unused.

## Value

A \`ggplot\` object.
