# POU5F1 IDR peaks (H1, GRCh38)

IDR-thresholded POU5F1 ChIP-seq peaks in H1 cells, provided as a small
bundled example for \[findMotifsGenome()\]. Coordinates are 1-based
(BED-style intervals converted by \`readBED()\`).

## Usage

``` r
POU5F1_peaks
```

## Format

A \`GRanges\` object with 5,029 ranges and 2 metadata columns:

- name:

  Peak name from the BED file (usually \`"."\`).

- score:

  BED score column.

## Source

Example peaks bundled with motifProfiler; GRCh38/hg38 coordinates.

## See also

\[findMotifsGenome()\]
