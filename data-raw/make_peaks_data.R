## Build the bundled peak data objects.
## Run from the package root:
##   Rscript data-raw/make_peaks_data.R
library(motifProfiler)
library(usethis)

pou_bed <- "inst/extdata/peaks/POU5F1_H1_GRCh38_IDR_peaks.bed"
nr_bed  <- "inst/extdata/peaks/NR2F1_K562_GRCh38_optimal_IDR_peaks.bed"

POU5F1_peaks <- asRegions(readBED(pou_bed))
NR2F1_peaks  <- asRegions(readBED(nr_bed))

stopifnot(length(POU5F1_peaks) == 5029L)
stopifnot(length(NR2F1_peaks) == 38754L)

use_data(POU5F1_peaks, NR2F1_peaks, overwrite = TRUE, compress = "xz")
message("wrote data/POU5F1_peaks.rda and data/NR2F1_peaks.rda")
