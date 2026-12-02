# Class "Motif"

An S4 class representing a position weight matrix (PWM) together with
the statistics and genomic sites produced by motifProfiler.

## Usage

``` r
Motif(
  pwm,
  name = "Motif",
  id = name,
  consensus = NULL,
  threshold = NA_real_,
  logP = NA_real_,
  fold = NA_real_,
  targetHits = 0L,
  backgroundHits = 0L,
  targetTotal = 0L,
  backgroundTotal = 0L,
  sites = data.frame(),
  source = "de novo",
  seed = NA_character_,
  strand = "+-",
  rna = FALSE,
  ...
)

# S4 method for class 'Motif'
show(object)
```

## Arguments

- pwm:

  A 4 x L numeric matrix of base probabilities (rows A, C, G, T).

- name:

  Display name for the motif.

- id:

  Unique identifier.

- consensus:

  IUPAC consensus; computed from \`pwm\` when \`NULL\`.

- threshold:

  Log-odds score threshold used for scanning.

- logP:

  Enrichment log10 p-value.

- fold:

  Fold enrichment.

- targetHits:

  Number of target sequences with a site.

- backgroundHits:

  Number of background sequences with a site.

- targetTotal:

  Number of target sequences.

- backgroundTotal:

  Number of background sequences.

- sites:

  Data frame of motif sites.

- source:

  \`"de novo"\` or \`"known"\`.

- seed:

  Seed k-mer for de novo motifs.

- strand:

  Strand search mode (\`"+"\` or \`"+-"\`).

- rna:

  Logical; RNA mode (display T as U).

- ...:

  Ignored.

- object:

  A \`Motif\` object.

## Slots

- `id`:

  Character identifier, e.g. \`"deNovo_1"\`.

- `name`:

  Display name, e.g. \`"Motif1"\` or the known-motif name.

- `consensus`:

  IUPAC consensus sequence.

- `pwm`:

  A 4 x L numeric matrix with rows \`A\`, \`C\`, \`G\`, \`T\` containing
  probabilities.

- `threshold`:

  Log-odds score threshold used for scanning.

- `logP`:

  Enrichment log10 p-value (negative values are significant).

- `logPAdjust`:

  BH-adjusted log10 p-value.

- `fold`:

  Fold enrichment of target versus background sequences.

- `targetHits`:

  Number of target sequences with at least one site.

- `backgroundHits`:

  Number of background sequences with at least one site.

- `targetPercent`:

  Fraction of target sequences with a site.

- `backgroundPercent`:

  Fraction of background sequences with a site.

- `targetTotal`:

  Number of target sequences scanned.

- `backgroundTotal`:

  Number of background sequences scanned.

- `sites`:

  Data frame of motif sites with columns \`seq\`, \`start\`, \`strand\`,
  \`score\` (and optionally \`seqname\`).

- `source`:

  \`"de novo"\` or \`"known"\`.

- `seed`:

  Seed k-mer for de novo motifs.

- `length`:

  Motif width.

- `info`:

  Total information content in bits.

- `strand`:

  \`"+"\` or \`"+-"\` (strand search mode).

- `rna`:

  Logical; whether the motif was found in RNA mode (display T as U).
