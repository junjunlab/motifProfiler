example <- function(...) {
  system.file("extdata", "example", ..., package = "motifProfiler")
}

test_that("readBED converts 0-based BED to 1-based inclusive ranges", {
  bed <- readBED(example("example.bed"))
  expect_s3_class(bed, "data.frame")
  expect_equal(nrow(bed), 104L)
  expect_equal(bed$seqnames[1], "chr1")
  expect_equal(bed$start[1], 2000L)
  expect_equal(bed$end[1], 2199L)
  expect_true(all(bed$strand %in% c("+", "-", "*")))
})

test_that("readGFF parses GTF attributes and features", {
  ann <- readGFF(example("example.gtf"))
  expect_true(all(c("seqnames", "start", "end", "strand", "feature",
                    "gene_id", "transcript_id", "gene_name") %in% names(ann)))
  expect_true("gene" %in% ann$feature)
  expect_equal(sum(ann$feature == "gene"), 3L)
  expect_equal(ann$gene_name[ann$feature == "gene"][1], "GeneOne")
})

test_that("promotersFromGff orients promoters around the TSS", {
  ann <- readGFF(example("example.gtf"))
  pr <- promotersFromGff(ann, upstream = 300, downstream = 50)
  expect_s4_class(pr, "GRanges")
  plus <- pr[as.character(GenomicRanges::strand(pr)) == "+"][1]
  minus <- pr[as.character(GenomicRanges::strand(pr)) == "-"][1]
  expect_equal(GenomicRanges::start(plus), 700L)
  expect_equal(GenomicRanges::end(plus), 1049L)
  expect_equal(GenomicRanges::start(minus), 33951L)
  expect_equal(GenomicRanges::end(minus), 34300L)
})

test_that("motif databases parse HOMER format", {
  db <- readMotifs(system.file("extdata", "motifs", "known.motifs",
                               package = "motifProfiler"))
  expect_s4_class(db, "MotifList")
  expect_gt(length(db), 1000L)
  m <- db[[1]]
  expect_equal(nrow(motifPwm(m)), 4L)
  expect_equal(colSums(motifPwm(m)), rep(1, ncol(motifPwm(m))), tolerance = 1e-6)
  expect_equal(nchar(motifConsensus(m)), ncol(motifPwm(m)))
})

test_that("reverse complement and GC helpers work", {
  expect_equal(revcomp("ACGT"), "ACGT")
  expect_equal(revcomp("GATAAG"), "CTTATC")
  expect_equal(seqGC(c("GCGC", "ATAT")), c(1, 0))
})

test_that("PWM normalization and consensus are consistent", {
  pwm <- matrix(c(0.9, 0.05, 0.03, 0.02,
                  0.05, 0.9, 0.03, 0.02,
                  0.02, 0.03, 0.9, 0.05,
                  0.03, 0.02, 0.05, 0.9), nrow = 4,
                dimnames = list(c("A", "C", "G", "T"), NULL))
  pwm <- normalizePwm(pwm)
  expect_equal(colSums(pwm), rep(1, 4), tolerance = 1e-8)
  expect_equal(consensusFromPwm(pwm), "ACGT")
  expect_gt(pwmInfo(pwm), 0)
})

test_that("genomeRef splits a gzipped FASTA automatically", {
  fa <- system.file("extdata", "example", "genome.fa", package = "motifProfiler")
  gz <- tempfile(fileext = ".fa.gz")
  con <- gzfile(gz, "wb")
  writeLines(readLines(fa), con)
  close(con)
  ref <- genomeRef(gz, cache_dir = tempdir())
  expect_s3_class(ref, "GenomeRef")
  expect_true(length(ref$fa) >= 1L)
  reg <- asRegions(readBED(system.file("extdata", "example", "example.bed", package = "motifProfiler")))[1:3]
  sq <- extractSequences(ref, reg)
  expect_equal(length(sq), 3L)
  expect_equal(nchar(as.character(sq)), c(200L, 200L, 200L))
})
