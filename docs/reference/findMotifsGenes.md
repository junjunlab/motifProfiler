# Find motifs in gene promoters (HOMER \`findMotifs.pl\` gene mode)

Find motifs in gene promoters (HOMER \`findMotifs.pl\` gene mode)

## Usage

``` r
findMotifsGenes(
  genes = NULL,
  annotation,
  genome,
  outdir = "motifProfiler_output",
  start = -300,
  end = 50,
  ...
)
```

## Arguments

- genes:

  Gene IDs or gene names. \`NULL\` uses all genes.

- annotation:

  GTF/GFF path or a data frame from \[readGFF()\].

- genome:

  Genome reference.

- outdir:

  Output directory.

- start:

  Promoter start relative to the TSS (usually negative).

- end:

  Promoter end relative to the TSS.

- ...:

  Arguments passed to \[findMotifsGenome()\].

## Value

A \[MotifProfilerResult\].
