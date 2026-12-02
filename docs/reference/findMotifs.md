# Find motifs in FASTA sequences (HOMER \`findMotifs.pl\` sequence mode)

Find motifs in FASTA sequences (HOMER \`findMotifs.pl\` sequence mode)

## Usage

``` r
findMotifs(
  input,
  background = NULL,
  outdir = "motifProfiler_output",
  fastaBg = NULL,
  len = c(8, 10, 12),
  S = 25,
  mis = 2,
  norevopp = FALSE,
  nomotif = FALSE,
  noknown = FALSE,
  rna = FALSE,
  mknown = NULL,
  mcheck = NULL,
  motifDb = NULL,
  minSites = 3,
  seedLogP = -3,
  hitRate = 1e-04,
  maxIter = 10,
  pseudo = 0.5,
  seedCap = 5000L,
  seed = 1,
  verbose = TRUE,
  ...
)
```

## Arguments

- input:

  A FASTA path, \`DNAStringSet\`, or character vector of sequences.

- background:

  Background sequences: a FASTA path, \`DNAStringSet\`, a character
  vector, or \`NULL\` to shuffle the target sequences.

- outdir:

  Output directory.

- fastaBg:

  Optional background FASTA (alias of \`background\`).

- len:

  Motif widths for de novo discovery.

- S:

  Number of de novo motifs.

- mis:

  Maximum seeding mismatches.

- norevopp:

  Do not search the reverse strand.

- nomotif:

  Skip de novo discovery.

- noknown:

  Skip known motif enrichment.

- rna:

  Use the RNA motif database.

- mknown:

  Custom known-motif file.

- mcheck:

  Only test motifs matching these patterns.

- motifDb:

  A \[MotifList\] to use instead of \`mknown\`.

- minSites:

  Minimum number of target sequences with a site.

- seedLogP:

  Seed enrichment log10 p-value threshold.

- hitRate:

  Background hit rate used to set thresholds.

- maxIter:

  Maximum PWM optimisation iterations.

- pseudo:

  Pseudocount for PWM estimation.

- seedCap:

  Maximum number of seed k-mers optimised per motif width (default
  5000). Lower values speed up de novo discovery on large inputs.

- seed:

  Random seed.

- verbose:

  Print progress messages.

- ...:

  Further arguments passed to \[findMotifsGenome()\].

## Value

A \[MotifProfilerResult\].
