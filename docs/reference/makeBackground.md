# Build a background sequence set

Three background models are supported, mirroring HOMER: \* \`"genome"\`:
random genomic regions matched to the target GC distribution (GC bins,
\`numBins\`), \* \`"model"\`: target sequences shuffled with a
first-order Markov model, \* \`"custom"\`: user-supplied FASTA sequences
or BED regions.

## Usage

``` r
makeBackground(
  targetSeqs,
  genome = NULL,
  n = NULL,
  type = c("genome", "model", "custom"),
  custom = NULL,
  targetRegions = NULL,
  numBins = 10,
  ikmer = 2,
  mask = TRUE,
  seed = 1,
  verbose = TRUE
)
```

## Arguments

- targetSeqs:

  Character vector of target sequences.

- genome:

  Genome reference (required for \`"genome"\` and for custom BED).

- n:

  Number of background sequences.

- type:

  Background type.

- custom:

  Custom sequences, a FASTA path, or a BED path.

- targetRegions:

  Target regions, used to avoid overlaps.

- numBins:

  Number of GC bins.

- ikmer:

  Match the background k-mer composition to the target (\`ikmer = 2\`
  matches dinucleotides; \`0\` disables matching), mirroring HOMER's
  \`-ikmer\` option.

- mask:

  Mask lowercase (soft-masked) bases.

- seed:

  Random seed.

- verbose:

  Print progress.

## Value

A list with \`seqs\`, \`regions\`, \`gc\`, and \`type\`.
