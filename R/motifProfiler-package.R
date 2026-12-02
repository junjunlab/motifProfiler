#' motifProfiler: HOMER-style motif discovery and enrichment in R
#'
#' `motifProfiler` is an R/C++ re-implementation of the core functionality of
#' HOMER's `findMotifs.pl` and `findMotifsGenome.pl`.  It discovers de novo
#' motifs and tests known motif enrichment in sets of genomic regions, promoter
#' sequences, or plain FASTA sequences.  Results are returned as S4 objects that
#' can be plotted directly with [plotMotifLogo()], [plotMotifEnrichment()],
#' [plotMotifHeatmap()], and [plotMotifSites()].
#'
#' The package accepts:
#' * BED files (0-based, half-open, as produced by HOMER and the UCSC tools),
#' * GTF and GFF/GF3 annotation files,
#' * FASTA files or in-memory DNA sequences,
#' * genomic regions supplied as `GRanges` or data frames.
#'
#' @keywords internal
#' @useDynLib motifProfiler, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @import methods
"_PACKAGE"

#' @importFrom stats phyper p.adjust p.adjust.methods qnorm setNames
#' @importFrom utils read.delim write.table head tail
#' @importFrom grDevices hcl.colors colorRampPalette
#' @importFrom graphics par
NULL

# Variables used in ggplot2 aes() mappings; declared to silence R CMD check.
utils::globalVariables(c(
  "base", "height", "log2fold", "motif", "p.value", "pos", "position",
  "probability", "score", "seqname", "set", "value", "ymax", "ymin"
))
