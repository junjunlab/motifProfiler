example_path <- function(...) {
  system.file("extdata", "example", ..., package = "motifProfiler")
}

test_that("genomeRef extracts sequences and clamps coordinates", {
  ref <- genomeRef(example_path("genome.fa"))
  expect_true(inherits(ref, "GenomeRef"))
  gr <- asRegions(data.frame(seqnames = c("chr1", "chr1"),
                             start = c(1L, 59990L),
                             end = c(10L, 70000L),
                             strand = c("+", "-")))
  seqs <- extractSequences(ref, gr)
  expect_equal(length(seqs), 2L)
  expect_equal(unname(nchar(seqs[1])), 10L)
  expect_equal(unname(nchar(seqs[2])), 11L)
  expect_equal(names(seqs), c("seq1", "seq2"))
})

test_that("findMotifsGenome runs end to end on BED input", {
  ref <- genomeRef(example_path("genome.fa"))
  bed <- readBED(example_path("example.bed"))
  out <- tempfile("mpg")
  res <- findMotifsGenome(bed, ref, outdir = out, size = 200,
                          len = c(6, 8), S = 2, N = 200, numBins = 2,
                          maxIter = 4, verbose = FALSE)
  expect_s4_class(res, "MotifProfilerResult")
  expect_gt(length(deNovoMotifs(res)), 0L)
  expect_gt(nrow(enrichmentTable(res)), 100L)
  expect_true(all(enrichmentTable(res)$p.value >= 0 & enrichmentTable(res)$p.value <= 1))
  expect_true(any(grepl("GATA", enrichmentTable(res)$motif, ignore.case = TRUE)))
  expect_true(file.exists(file.path(out, "motifFindingParameters.txt")))
  expect_true(file.exists(file.path(out, "knownResults.txt")))
  expect_true(file.exists(file.path(out, "motifProfiler_result.rds")))
})

test_that("findMotifsGenes builds promoters from a GTF", {
  ref <- genomeRef(example_path("genome.fa"))
  out <- tempfile("mpgenes")
  res <- findMotifsGenes(annotation = example_path("example.gtf"),
                         genome = ref, outdir = out, start = -300,
                         end = 50, len = 6, S = 1, N = 100, numBins = 1,
                         maxIter = 3, noknown = TRUE, verbose = FALSE)
  expect_s4_class(res, "MotifProfilerResult")
  regs <- resultRegions(res)
  expect_s4_class(regs, "GRanges")
  expect_equal(length(regs), 3L)
  expect_true(all(GenomicRanges::width(regs) == 350L))
})

test_that("visualization functions return ggplot objects", {
  ref <- genomeRef(example_path("genome.fa"))
  bed <- readBED(example_path("example.bed"))
  res <- findMotifsGenome(bed, ref, outdir = tempfile("mpv"), size = 200,
                          len = 6, S = 1, N = 100, numBins = 1,
                          maxIter = 3, noknown = TRUE, verbose = FALSE)
  m <- deNovoMotifs(res)[[1]]
  m2 <- m
  m2@name <- paste0(m@name, "_copy")
  expect_s3_class(plotMotifLogo(m), "ggplot")
  expect_s3_class(plotMotifHeatmap(m), "ggplot")
  expect_s3_class(plotMotifSites(res, motif = 1), "ggplot")
  expect_s3_class(plotMotifSimilarity(MotifList(list(m, m2))), "ggplot")
  expect_s3_class(plotGCBias(res), "ggplot")
})

test_that("ikmer background matching reduces k-mer distance", {
  ref <- genomeRef(example_path("genome.fa"))
  bed <- readBED(example_path("example.bed"))
  regions <- asRegions(bed)[1:100]
  tgt <- extractSequences(ref, regions)
  b0 <- makeBackground(tgt, ref, n = 150, type = "genome", ikmer = 0,
                       numBins = 3, seed = 1, verbose = FALSE)
  b2 <- makeBackground(tgt, ref, n = 150, type = "genome", ikmer = 2,
                       numBins = 3, seed = 1, verbose = FALSE)
  expect_equal(length(b2$seqs), 150L)
  dist <- function(bg) {
    of <- Biostrings::oligonucleotideFrequency(
      Biostrings::DNAStringSet(bg), 2, as.prob = TRUE)
    tf <- colMeans(Biostrings::oligonucleotideFrequency(
      Biostrings::DNAStringSet(tgt), 2, as.prob = TRUE))
    mean(rowSums(abs(of - matrix(tf, nrow = nrow(of), ncol = 16,
                                 byrow = TRUE))), na.rm = TRUE)
  }
  expect_lt(dist(b2$seqs), dist(b0$seqs))
})

test_that("findMotifsGenome harmonises chr prefixes", {
  ref <- genomeRef(example_path("genome.fa"))
  regions <- asRegions(readBED(example_path("example.bed")))[1:30]
  GenomeInfoDb::seqlevels(regions) <-
    sub("^chr", "", GenomeInfoDb::seqlevels(regions))
  res <- findMotifsGenome(regions, ref, outdir = tempfile("mpchr"),
                          size = 200, len = 6, S = 1, N = 100,
                          numBins = 1, maxIter = 3, noknown = TRUE,
                          verbose = FALSE)
  expect_s4_class(res, "MotifProfilerResult")
  expect_equal(length(resultRegions(res)), 30L)
})

test_that("RNA mode auto-orients valid BED strands", {
  ref <- genomeRef(example_path("genome.fa"))
  bed <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t2000\t2040\tminus\t0\t-",
               "chr1\t3000\t3040\tplus\t0\t+"), bed)
  out <- tempfile("mprnaorient")
  res <- findMotifsGenome(
    bed, ref, outdir = out, size = "given", rna = TRUE, nomotif = TRUE,
    noknown = TRUE, N = 10, numBins = 1, len = 6, S = 1, verbose = FALSE
  )
  fwd <- extractSequences(ref, asRegions(bed))
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(fwd[1])))
  seqs <- resultSequences(res)
  expect_equal(unname(seqs[1]), rc)
  expect_equal(unname(seqs[2]), unname(fwd[2]))

  out2 <- tempfile("mprnaforward")
  res2 <- findMotifsGenome(
    bed, ref, outdir = out2, size = "given", rna = TRUE, orient = FALSE,
    nomotif = TRUE, noknown = TRUE, N = 10, numBins = 1, len = 6, S = 1,
    verbose = FALSE
  )
  expect_equal(unname(resultSequences(res2)[1]), unname(fwd[1]))
})

test_that("RNA mode scans both strands when BED has no valid strand", {
  ref <- genomeRef(example_path("genome.fa"))
  bed3 <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t2000\t2040\tminus", "chr1\t3000\t3040\tplus"), bed3)
  out <- tempfile("mprna3")
  res <- findMotifsGenome(
    bed3, ref, outdir = out, size = "given", rna = TRUE, nomotif = TRUE,
    noknown = TRUE, N = 10, numBins = 1, len = 6, S = 1, verbose = FALSE
  )
  expect_false(isTRUE(res@parameters$norevopp))
  fwd <- extractSequences(ref, asRegions(bed3))
  expect_equal(unname(resultSequences(res)), unname(fwd))

  bed6 <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t2000\t2040\tminus\t0\t.",
               "chr1\t3000\t3040\tplus\t0\t."), bed6)
  out2 <- tempfile("mprna6")
  res2 <- findMotifsGenome(
    bed6, ref, outdir = out2, size = "given", rna = TRUE, nomotif = TRUE,
    noknown = TRUE, N = 10, numBins = 1, len = 6, S = 1, verbose = FALSE
  )
  expect_false(isTRUE(res2@parameters$norevopp))
})
