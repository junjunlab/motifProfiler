# Find motifs in genomic regions (HOMER \`findMotifsGenome.pl\`)

This is the main entry point. It accepts BED files, GTF/GFF annotations,
\`GRanges\`, or data frames and performs de novo motif discovery plus
known motif enrichment against a genome background.

## Usage

``` r
findMotifsGenome(
  regions,
  genome,
  outdir = "motifProfiler_output",
  size = 200,
  len = c(8, 10, 12),
  S = 25,
  mis = 2,
  N = NULL,
  numBins = 10,
  ikmer = 2,
  pkmer = 0,
  mask = TRUE,
  bg = c("genome", "model", "custom"),
  bgFile = NULL,
  norevopp = FALSE,
  nomotif = FALSE,
  noknown = FALSE,
  rna = FALSE,
  mknown = NULL,
  mcheck = NULL,
  motifDb = NULL,
  p = 1,
  cache = 500,
  find = NULL,
  dumpFasta = FALSE,
  allowTargetOverlaps = FALSE,
  allowBgOverlaps = FALSE,
  orient = FALSE,
  minSites = 3,
  seedLogP = -3,
  hitRate = 1e-04,
  maxIter = 10,
  pseudo = 0.5,
  seedCap = 5000L,
  seed = 1,
  verbose = TRUE,
  scoring = c("binomial", "hypergeometric"),
  ...
)
```

## Arguments

- regions:

  BED/GTF/GFF path, \`GRanges\`, or data frame with \`seqnames\`,
  \`start\`, \`end\` (1-based).

- genome:

  Genome name/path (FASTA), a character vector of FASTA paths, a
  `BSgenome` object (e.g. `BSgenome.Hsapiens.UCSC.hg38`), or an
  in-memory sequence vector. A \`.fai\` index is created automatically
  for FASTA files. A single gzipped or \>1.5 GB FASTA is split by
  chromosome into cache parts automatically (override the cache with
  \`options(motifProfiler.cache = "...")\`), avoiding the 2 GB htslib
  offset limit on Windows.

- outdir:

  Output directory (created if needed).

- size:

  Region size: a single number (centred), two numbers \`c(start, end)\`
  relative to the region centre, or \`"given"\`.

- len:

  Motif widths for de novo discovery (HOMER \`-len\`).

- S:

  Number of de novo motifs to report (HOMER \`-S\`).

- mis:

  Maximum substitutions allowed when expanding a seed k-mer into motif
  candidates (HOMER \`-mis\`).

- N:

  Number of background sequences (HOMER \`-N\`).

- numBins:

  Number of GC bins for the genome background.

- ikmer:

  Length of the k-mer composition used to match background sequences to
  the target (HOMER \`-ikmer\`; \`0\` disables matching).

- pkmer:

  Positional k-mer matching.

- mask:

  Mask soft-masked (lowercase) bases.

- bg:

  Background type: \`"genome"\`, \`"model"\`, or \`"custom"\`.

- bgFile:

  Custom background BED or FASTA.

- norevopp:

  Do not search the reverse strand (HOMER \`-norevopp\`).

- nomotif:

  Skip de novo discovery (HOMER \`-nomotif\`).

- noknown:

  Skip known motif enrichment (HOMER \`-noknown\`).

- rna:

  Use the RNA motif database and disable reverse-complement search.

- mknown:

  Custom known-motif file (HOMER \`-mknown\`).

- mcheck:

  Only test motifs whose names match these patterns.

- motifDb:

  A \[MotifList\] to use instead of \`mknown\` (programmatic use).

- p:

  Number of threads (currently accepted for compatibility).

- cache:

  Cache size (accepted for compatibility).

- find:

  Only scan the motif(s) in this file (HOMER \`-find\`).

- dumpFasta:

  Write \`target.fa\` and \`background.fa\`.

- allowTargetOverlaps:

  Allow background regions to overlap targets.

- allowBgOverlaps:

  Allow background regions to overlap each other.

- orient:

  Reverse-complement minus-strand regions (used for promoters).

- minSites:

  Minimum number of target sequences with a site.

- seedLogP:

  Seed enrichment log10 p-value threshold.

- hitRate:

  Fallback background hit rate used to set a motif threshold when
  enrichment-based threshold optimisation cannot satisfy its background
  cap.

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

- scoring:

  Enrichment statistic: \`"binomial"\` (HOMER default) or
  \`"hypergeometric"\`.

- ...:

  Additional arguments (ignored).

## Value

A \[MotifProfilerResult\].
