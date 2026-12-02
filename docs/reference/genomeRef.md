# Genome reference

Genome reference

## Usage

``` r
genomeRef(genome, auto_split = TRUE, cache_dir = NULL, ...)
```

## Arguments

- genome:

  A FASTA path, a character vector of FASTA paths (for genomes split
  into several files), a named character vector, a \`DNAStringSet\`, a
  \`BSgenome\` object (e.g. \`BSgenome.Hsapiens.UCSC.hg38\`), or a
  \`GenomeRef\`.

- auto_split:

  Logical; split a gzipped or \>1.5 GB FASTA by chromosome into cache
  parts automatically (default \`TRUE\`).

- cache_dir:

  Directory for split FASTA parts. Defaults to
  \`getOption("motifProfiler.cache")\` or the package user cache.

- ...:

  Unused.

## Value

A \`GenomeRef\` list with \`seqs\` (in-memory), \`fa\` (indexed FASTA),
or \`bsgenome\` (a \`BSgenome\` object), plus \`seqinfo\`.
