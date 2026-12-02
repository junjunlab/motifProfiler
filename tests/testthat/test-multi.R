ex <- function(...) {
  system.file("extdata", "example", ..., package = "motifProfiler")
}

split_bed <- function(lines, n = 52L) {
  b1 <- tempfile(fileext = ".bed")
  b2 <- tempfile(fileext = ".bed")
  writeLines(lines[seq_len(n)], b1)
  writeLines(lines[-seq_len(n)], b2)
  c(b1, b2)
}

test_that("several BED files are analysed into separate folders", {
  files <- split_bed(readLines(ex("example.bed")))
  out <- tempfile("mpmulti")
  res <- findMotifsGenome(
    files, genome = ex("genome.fa"), outdir = out, size = 200,
    len = 6, S = 1, N = 60, numBins = 1, maxIter = 2,
    noknown = TRUE, verbose = FALSE
  )
  expect_s4_class(res, "MotifProfilerResultList")
  expect_equal(length(res), 2L)
  expect_equal(names(res), tools::file_path_sans_ext(basename(files)))
  expect_equal(res@files, files)
  expect_s4_class(res[[1]], "MotifProfilerResult")
  expect_s4_class(res[[2]], "MotifProfilerResult")
  expect_equal(res[[names(res)[1]]]@outdir, file.path(out, names(res)[1]))
  expect_true(file.exists(file.path(out, names(res)[1], "knownResults.txt")))
  expect_true(file.exists(file.path(out, names(res)[2],
                                    "motifProfiler_result.rds")))
  expect_equal(names(resultList(res)), names(res))
})

test_that("duplicate input file names get unique output folders", {
  lines <- readLines(ex("example.bed"))
  d1 <- tempfile("d1"); d2 <- tempfile("d2")
  dir.create(d1); dir.create(d2)
  writeLines(lines[1:52], file.path(d1, "peaks.bed"))
  writeLines(lines[53:104], file.path(d2, "peaks.bed"))
  out <- tempfile("mpdup")
  res <- findMotifsGenome(
    c(file.path(d1, "peaks.bed"), file.path(d2, "peaks.bed")),
    genome = ex("genome.fa"), outdir = out, size = 200, len = 6,
    S = 1, N = 50, numBins = 1, maxIter = 2, noknown = TRUE,
    verbose = FALSE
  )
  expect_equal(names(res), c("peaks", "peaks.1"))
  expect_true(all(dir.exists(file.path(out, names(res)))))
})

test_that("multi-file mode accepts only BED files", {
  bed <- ex("example.bed")
  gtf <- ex("example.gtf")
  fa <- ex("genome.fa")
  expect_error(
    findMotifsGenome(c(bed, gtf), genome = fa, outdir = tempfile("mpgtf"),
                     verbose = FALSE),
    "Only BED files"
  )
  expect_error(
    findMotifsGenome(c(bed, fa), genome = fa, outdir = tempfile("mpfa"),
                     verbose = FALSE),
    "Only BED files"
  )
  expect_error(
    findMotifsGenome(list(bed, bed), genome = fa, outdir = tempfile("mplist"),
                     verbose = FALSE),
    "character vector"
  )
})

test_that("collection accessors combine and name results", {
  mk <- function(p) {
    MotifProfilerResult(enrichment = data.frame(
      motif = "M1", consensus = "ACGT", p.value = p, logP = log10(p),
      fold = 2, targetHits = 1L, targetPercent = 0.1,
      backgroundHits = 0L, backgroundPercent = 0, fdr = p,
      stringsAsFactors = FALSE
    ))
  }
  r <- MotifProfilerResultList(list(a = mk(0.01), b = mk(0.2)),
                               names = c("a", "b"))
  expect_equal(length(r), 2L)
  expect_equal(names(r), c("a", "b"))
  expect_s4_class(r[["b"]], "MotifProfilerResult")
  expect_null(r[["missing"]])
  tab <- enrichmentTable(r)
  expect_equal(unique(tab$sample), c("a", "b"))
  expect_equal(nrow(tab), 2L)
  expect_equal(names(deNovoMotifs(r)), c("a", "b"))
  expect_equal(names(summary(r)), c("a", "b"))
  expect_equal(names(resultList(r)), c("a", "b"))
  expect_equal(unique(motifTable(r)$sample), c("a", "b"))

  empty <- MotifProfilerResultList(list())
  expect_true("sample" %in% names(enrichmentTable(empty)))
  expect_equal(nrow(enrichmentTable(empty)), 0L)
  expect_true("sample" %in% names(motifTable(empty)))
  expect_equal(nrow(motifTable(empty)), 0L)
})

test_that("multi-file mode accepts gzipped BED files", {
  files <- split_bed(readLines(ex("example.bed")))
  gz <- paste0(files, ".gz")
  for (i in seq_along(files)) {
    con <- gzfile(gz[i], "wt")
    writeLines(readLines(files[i]), con)
    close(con)
  }
  out <- tempfile("mpgzm")
  res <- findMotifsGenome(
    gz, genome = ex("genome.fa"), outdir = out, size = 200, len = 6,
    S = 1, N = 60, numBins = 1, maxIter = 2, noknown = TRUE,
    verbose = FALSE
  )
  expect_s4_class(res, "MotifProfilerResultList")
  expect_equal(length(res), 2L)
  expect_equal(names(res), sub("\\.bed\\.gz$", "", basename(gz)))
  expect_true(file.exists(file.path(out, names(res)[1], "knownResults.txt")))

  plain <- readBED(files[1])
  zipped <- readBED(gz[1])
  expect_equal(zipped, plain)
})
