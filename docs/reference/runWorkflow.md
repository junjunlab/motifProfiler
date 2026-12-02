# Run the shared de novo + known motif workflow

Run the shared de novo + known motif workflow

## Usage

``` r
runWorkflow(
  targetSeqs,
  bgSeqs,
  targetRegions = NULL,
  bgRegions = NULL,
  db = NULL,
  params = list(),
  annotation = data.frame(),
  genome = NA_character_,
  outdir = NA_character_,
  call = NULL,
  verbose = TRUE
)
```

## Arguments

- targetSeqs:

  Target sequences.

- bgSeqs:

  Background sequences.

- targetRegions:

  Optional target \`GRanges\`.

- bgRegions:

  Optional background \`GRanges\`.

- db:

  Known motif database (\[MotifList\]).

- params:

  Analysis parameter list.

- annotation:

  Optional annotation data frame.

- genome:

  Genome label.

- outdir:

  Output directory.

- call:

  Matched call.

- verbose:

  Print progress.

## Value

A \[MotifProfilerResult\].
