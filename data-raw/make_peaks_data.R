## Build the bundled peak data objects.
## Run from the package root:
##   Rscript data-raw/make_peaks_data.R
library(motifProfiler)
library(usethis)

pou_bed <- "inst/extdata/peaks/POU5F1_H1_GRCh38_IDR_peaks.bed"
nr_bed  <- "inst/extdata/peaks/NR2F1_K562_GRCh38_optimal_IDR_peaks.bed"
m6a_bed <- "inst/extdata/peaks/GSE162199_hela_m6a_peaks.bed.gz"

POU5F1_peaks <- asRegions(readBED(pou_bed))
NR2F1_peaks  <- asRegions(readBED(nr_bed))
GSE162199_heLa_m6A_peaks <- asRegions(readBED(m6a_bed))

stopifnot(length(POU5F1_peaks) == 5029L)
stopifnot(length(NR2F1_peaks) == 38754L)
stopifnot(length(GSE162199_heLa_m6A_peaks) == 22989L)

use_data(POU5F1_peaks, NR2F1_peaks, GSE162199_heLa_m6A_peaks,
         overwrite = TRUE, compress = "xz")
message("wrote data/POU5F1_peaks.rda, data/NR2F1_peaks.rda, data/GSE162199_heLa_m6A_peaks.rda")
