#' POU5F1 IDR peaks (H1, GRCh38)
#'
#' IDR-thresholded POU5F1 ChIP-seq peaks in H1 cells, provided as a small
#' bundled example for [findMotifsGenome()].  Coordinates are 1-based
#' (BED-style intervals converted by `readBED()`).
#'
#' @format A `GRanges` object with 5,029 ranges and 2 metadata columns:
#' \describe{
#'   \item{name}{Peak name from the BED file (usually `"."`).}
#'   \item{score}{BED score column.}
#' }
#' @source Example peaks bundled with motifProfiler; GRCh38/hg38 coordinates.
#' @seealso [findMotifsGenome()]
"POU5F1_peaks"

#' NR2F1 IDR peaks (K562, GRCh38)
#'
#' Optimal IDR peaks for NR2F1 in K562 cells, bundled for testing
#' [findMotifsGenome()].
#'
#' @format A `GRanges` object with 38,754 ranges and 2 metadata columns:
#' \describe{
#'   \item{name}{Peak name from the BED file (usually `"."`).}
#'   \item{score}{BED score column.}
#' }
#' @source Example peaks bundled with motifProfiler; GRCh38/hg38 coordinates.
#' @seealso [findMotifsGenome()]
"NR2F1_peaks"
