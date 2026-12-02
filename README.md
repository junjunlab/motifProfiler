# motifProfiler

[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D%204.1-276DC3?logo=r&logoColor=white)](https://cran.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/license-GPL--3.0-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
![R CMD check](https://img.shields.io/badge/R%20CMD%20check-OK-brightgreen)
![Version](https://img.shields.io/badge/version-0.0.1-blue)
![Platform](https://img.shields.io/badge/platform-Windows%20%7C%20Linux%20%7C%20macOS-lightgrey)
![HOMER compatible](https://img.shields.io/badge/HOMER-compatible-orange)
[![pkgdown](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://junjunlab.github.io/motifProfiler/)

`motifProfiler` is an R/C++ re-implementation of the core motif-discovery
workflow of [HOMER](http://homer.ucsd.edu/homer/). It provides R-native
equivalents of `findMotifsGenome.pl` and `findMotifs.pl`:

* **de novo motif discovery** from genomic regions or a set of sequences
  (seed-and-optimise with HOMER-style `-mis` mismatch seed expansion,
  enrichment-optimised thresholds, ZOOPS-style site scoring,
  binomial or hypergeometric enrichment, site masking, reverse-complement
  aware);
* **known-motif enrichment** against HOMER-format motif libraries
  (1,049 motifs bundled from HOMER's `known.motifs`, optional RNA library);
* **flexible input**: one BED/GTF/GFF file, FASTA, `DNAStringSet`, `GRanges`,
  or a `BSgenome` object, or several BED files (plain or `.bed.gz`) analysed side by side;
  promoter windows can be built directly from an annotation;
  automatic `chr1` vs `1` seqname harmonisation for Ensembl genomes;
* **R-native results and plots**: S4 `Motif`, `MotifList`, and
  `MotifProfilerResult` objects, ggplot2 sequence logos, enrichment bars,
  heatmaps, occurrence plots, and converters to `universalmotif`/`ggseqlogo`.

## Installation

The package needs a C++17 compiler.

Install the development version directly from GitHub:

```r
# install.packages("remotes")
remotes::install_github("junjunlab/motifProfiler")
```

Or install from a local clone/checkout (the repository root is the package):

```r
remotes::install_local(".")
# or: devtools::install(".")
```

```sh
R CMD INSTALL .
```

A pre-built source tarball is available from the repository's
[Releases](https://github.com/junjunlab/motifProfiler/releases) page, or can be
built with `R CMD build .`.

## Large or compressed genomes

`findMotifsGenome()` accepts a single `.fa`, `.fasta`, `.fna`, or `.gz` file.
If the file is gzipped or larger than 1.5 GB, it is streamed once and split by
chromosome into cache parts (default under `tools::R_user_dir("motifProfiler",
"cache")`), so no manual `samtools faidx` or pre-splitting is needed.  Gzip
input is decompressed in C++ (zlib) rather than with R `readLines()`, which
splits a ~3 GB GRCh38 `.fa.gz` in well under a minute on a typical laptop.  The
cache can be redirected with:

```r
options(motifProfiler.cache = "D:/motifProfiler-cache")
```

## BSgenome input

`genome` can also be any installed `BSgenome` object; no FASTA path or index is
needed:

```r
library(BSgenome.Hsapiens.UCSC.hg38)
hg38 <- BSgenome.Hsapiens.UCSC.hg38

res <- findMotifsGenome(
  bed,
  genome = hg38,
  outdir = "motif_hg38",
  size   = 200,
  len    = c(8, 10, 12)
)
```

The BSgenome's `seqinfo` is used directly, and sequences are fetched with
`Biostrings::getSeq()` (masked bases remain `N`).

## Bundled peak data

Two real ChIP-seq peak sets are included as `GRanges` objects and as raw BED
files:

```r
data(POU5F1_peaks)   # 5,029 POU5F1 IDR peaks (H1, GRCh38)
data(NR2F1_peaks)    # 38,754 NR2F1 IDR peaks (K562, GRCh38)
data(GSE162199_heLa_m6A_peaks)  # 22,989 HeLa m6A peaks (GSE162199, GRCh38)

findMotifsGenome(POU5F1_peaks, "hg38.fa", outdir = "pou5f1_motifs")

# RNA / m6A mode
findMotifsGenome(GSE162199_heLa_m6A_peaks, "hg38.fa", outdir = "m6a_motifs",
                 rna = TRUE, len = c(6, 8), noknown = TRUE)
```

Raw files live under `inst/extdata/peaks/` and can be located with
`system.file("extdata", "peaks", package = "motifProfiler")`.

## Multiple BED files

Pass several `.bed` or `.bed.gz` files as a character vector.  Each file is analysed as an
independent experiment, written to its own sub-directory of `outdir`, and
returned together as a `MotifProfilerResultList`:

```r
files <- c("rep1.bed", "rep2.bed", "rep3.bed")

res <- findMotifsGenome(files, genome = "genome.fa", outdir = "multi_motifs")

res                   # <MotifProfilerResultList> 3 result(s)
names(res)            # "rep1" "rep2" "rep3"
res[["rep2"]]         # a normal MotifProfilerResult
resultList(res)       # named list of all results
enrichmentTable(res)  # known-motif tables, row-bound with a `sample` column
deNovoMotifs(res)     # named list of MotifList objects

# multi_motifs/
#   rep1/  knownResults.txt, homerResults/, motifProfiler_result.rds, ...
#   rep2/
#   rep3/
```

The folder name is the input file name without its extension; duplicates are
made unique (`peaks`, `peaks.1`).  Only BED files are accepted in multi-file
mode; GTF/GFF, FASTA, `GRanges` and data frames remain available as a single
input.

## Quick start

```r
library(motifProfiler)

## 1. Regions from a BED file -------------------------------------------
bed <- readBED("peaks.bed")

res <- findMotifsGenome(
  bed,
  genome  = "genome.fa",          # FASTA, BSgenome, or DNAStringSet
  outdir  = "motif_output",
  size    = 200,                  # resize each region to 200 bp around its centre
  len     = c(8, 10, 12),         # de novo motif widths
  S       = 25,                   # number of de novo motifs
  N       = 20000,                # background sequences
  numBins = 10                    # GC bins for the background
)

res
enrichmentTable(res)              # known-motif table
deNovoMotifs(res)                 # discovered motifs
plotMotifLogo(deNovoMotifs(res)[[1]])
plotMotifEnrichment(res, top = 20)

## 2. Promoters from a GTF/GFF ------------------------------------------
prom <- promotersFromGff("annotation.gtf", upstream = 300, downstream = 50)
res2 <- findMotifsGenome(prom, "genome.fa", outdir = "promoter_motifs")

## 3. Gene-list mode (findMotifs.pl promoter mode) -----------------------
res3 <- findMotifsGenes(
  genes = c("GENE1", "GENE2"),
  annotation = "annotation.gtf",
  genome = "genome.fa",
  outdir = "gene_motifs"
)

## 4. Sequence mode (findMotifs.pl -fasta) ------------------------------
fa <- readFasta("sequences.fa")
res4 <- findMotifs(fa, outdir = "fasta_motifs")
```

## HOMER compatibility

- De novo and known enrichment default to HOMER's **binomial** upper-tail statistic (with ZOOPS conversion for k-mer seeds and background-coverage rescaling); use `scoring = "hypergeometric"` for the previous behaviour.

The de novo search mirrors HOMER's main steps: canonical k-mer counting,
`-mis` mismatch seed expansion, greedy PWM optimisation with site masking,
enrichment-based threshold optimisation (`optimizeThreshold`), and a
background matched to the target by GC content plus `-ikmer` k-mer
composition.  Exact numeric results will still differ from HOMER; the
reported statistics (binomial or hypergeometric ZOOPS enrichment, BH
adjustment, fold) follow the same definitions.

## Main functions

| Function | HOMER equivalent | Purpose |
| --- | --- | --- |
| `findMotifsGenome()` | `findMotifsGenome.pl` | regions + genome → de novo/known motifs |
| `findMotifs()` | `findMotifs.pl` (FASTA/sequence input) | sequences vs. background sequences |
| `findMotifsGenes()` | `findMotifs.pl` (gene list) | promoter windows for a gene list |
| `findMotif()` | `findMotifsGenome.pl -find` | scan one motif/PWM in regions |
| `readBED()`, `readGFF()`, `readFasta()` | — | input parsers |
| `promotersFromGff()` | `-start/-end` promoter mode | TSS-oriented promoter regions |
| `makeBackground()` | `-bg/-genomeBg/-modelBg` | GC-matched or model background |
| `readMotifs()` | — | HOMER/`*.motif` library parser |
| `writeResults()` | — | HOMER-style `knownResults.txt` etc. |

`findMotifsGenome()` keeps HOMER's option names (`-size`, `-len`, `-S`,
`-mis`, `-N`, `-numBins`, `-ikmer`, `-norevopp`, `-nomotif`, `-noknown`,
`-rna`, `-mknown`, `-mask`, `-find`, ...) as R arguments, without the leading
dash. See `?findMotifsGenome` for the full list.

## Performance

Hot loops are written in C++ and parallelised with OpenMP when the
toolchain supports it (`SHLIB_OPENMP_CXXFLAGS`).  On a 5,029-peak BED
(POU5F1, GRCh38) with the full 1,049-motif library, a complete run
(background, de novo 8/10/12, known enrichment, HTML/SVG report) takes
about **0.7–1.5 minutes**; a 38,728-peak NR2F1 BED takes about
**2–3 minutes**.  The earlier pure-R/serial implementation needed
~48 minutes.  The main wins are a precomputed log-odds scorer, bounded
`-mis` seed expansion, enrichment-based threshold selection that scans
each sequence only once, and OpenMP parallelism in the sequence scans.

## Output

Each run writes a self-contained directory:

```
motif_output/
  knownResults.txt          # known-motif enrichment table
  knownResults.html
  knownLogos/               # inline SVG logos used by knownResults.html
  homerResults/             # de novo motifs in HOMER .motif format + logoN.svg
  homerResults.html
  motifFindingParameters.txt
  motifProfiler_result.rds  # full S4 result, read with readRDS()
  target.fa / background.fa # optional (-dumpFasta)
```

The returned `MotifProfilerResult` contains the same information as R objects,
so downstream analysis does not need to parse the text files.

## Motif visualization

All plots default to `theme_classic()` (white background, no grid, axis lines)
and motif-level plots show `Fold`, `Target` and `Background` in the subtitle.
Use `stats = FALSE` to hide it, or add any ggplot2 theme on top.

```r
m <- deNovoMotifs(res)[[1]]
plotMotifLogo(m)                       # classic theme; subtitle = Fold/Target/Background
plotMotifLogo(m, stats = FALSE)        # hide the statistics subtitle
plotMotifHeatmap(m)                    # per-position A/C/G/T heatmap
plotMotifLogos(deNovoMotifs(res), ncol = 2)
plotMotifEnrichment(res, top = 20)
plotMotifSites(res, motif = 1)         # best site per sequence
plotMotifSimilarity(deNovoMotifs(res))
plotGCBias(res)
as_universalmotif(m)                   # universalmotif::create_motif
as_ggseqlogo(m)                        # ggseqlogo::ggseqlogo
```

## Bundled data

* `inst/extdata/motifs/known.motifs` — HOMER `known.motifs` (1,049 PWMs).
* `inst/extdata/motifs/known.rna.motifs` — HOMER RNA motif library.
* `inst/extdata/peaks/` — POU5F1 (H1), NR2F1 (K562), and HeLa m6A
  (GSE162199) GRCh38 BED files, also available as `data(POU5F1_peaks)`,
  `data(NR2F1_peaks)`, and `data(GSE162199_heLa_m6A_peaks)`.
* `inst/extdata/example/` — a small synthetic genome, BED, and GTF used by the
  unit tests and examples.

## License

GPL-3, following HOMER. The bundled motif libraries come from HOMER
(v5.1) and retain their original attribution.

## Stranded BED input and RNA mode

`readBED()` keeps the BED strand column (column 6). By default
`findMotifsGenome(orient = FALSE)` extracts the genomic forward sequence; motif
scanning itself still searches both strands.

With `rna = TRUE`, if the input has a valid `+`/`-` strand column and `orient`
is not supplied, minus-strand regions are reverse-complemented automatically
so the motif is reported in the transcript direction. If there is no valid
strand column (or the values are `.`/invalid), both strands are scanned, unless
`norevopp = TRUE` was set explicitly:

```r
res <- findMotifsGenome(
  "m6a_peaks.bed", "genome.fa",
  rna = TRUE              # orient if +/- strands exist; else both strands
)
```

Pass `orient = FALSE` explicitly to keep genomic-forward sequences, or
`orient = TRUE` in DNA mode to force transcript-oriented extraction.
