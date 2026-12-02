# Class "MotifProfilerResult"

The complete result of a motifProfiler run.

## Usage

``` r
MotifProfilerResult(
  deNovo = new("MotifList"),
  known = new("MotifList"),
  enrichment = data.frame(),
  target = list(),
  background = list(),
  parameters = list(),
  outdir = NA_character_,
  call = NULL,
  genome = NA_character_,
  annotation = data.frame()
)

# S4 method for class 'MotifProfilerResult'
show(object)

# S4 method for class 'MotifProfilerResult'
summary(object, ...)
```

## Arguments

- deNovo:

  A \[MotifList\] of de novo motifs.

- known:

  A \[MotifList\] of known motifs.

- enrichment:

  Known-motif enrichment data frame.

- target:

  List describing the target sequences/regions.

- background:

  List describing the background sequences/regions.

- parameters:

  Analysis parameters.

- outdir:

  Output directory.

- call:

  The originating call.

- genome:

  Genome label.

- annotation:

  Annotation data frame, if any.

- object:

  A \`MotifProfilerResult\` object.

- ...:

  Ignored.

## Slots

- `deNovo`:

  A \[MotifList\] of de novo motifs.

- `known`:

  A \[MotifList\] of known motifs (all tested motifs, sorted by
  p-value).

- `enrichment`:

  A data frame with one row per known motif and enrichment statistics
  (\`motif\`, \`consensus\`, \`p.value\`, \`logP\`, \`fold\`,
  \`targetHits\`, \`targetPercent\`, \`backgroundHits\`,
  \`backgroundPercent\`, \`fdr\`).

- `target`:

  List with \`seqs\`, \`names\`, \`regions\`, \`gc\`.

- `background`:

  List with \`seqs\`, \`names\`, \`regions\`, \`gc\`.

- `parameters`:

  List of analysis parameters.

- `outdir`:

  Output directory.

- `call`:

  The matched call.

- `genome`:

  Genome name or path.

- `annotation`:

  Annotation data frame (gene mode) or \`NULL\`.

- `version`:

  Package version.
