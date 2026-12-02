make_seqs <- function(n, motif = "GATAAG", width = 40, seed = 1) {
  set.seed(seed)
  background <- vapply(seq_len(n), function(i) {
    paste(sample(c("A", "C", "G", "T"), width, replace = TRUE), collapse = "")
  }, character(1))
  pos <- seq_len(min(n, 20L))
  for (i in pos) {
    at <- 5L
    s <- strsplit(background[i], "")[[1]]
    s[at:(at + nchar(motif) - 1L)] <- strsplit(motif, "")[[1]]
    background[i] <- paste(s, collapse = "")
  }
  background
}

test_that("de novo discovery recovers a planted motif", {
  target <- make_seqs(40, "GATAAG")
  bg <- make_seqs(200, seed = 99)
  res <- findMotifs(target, background = bg, outdir = tempfile("mp"),
                    len = 6, S = 3, minSites = 3, maxIter = 6,
                    noknown = TRUE, verbose = FALSE)
  expect_s4_class(res, "MotifProfilerResult")
  expect_gt(length(deNovoMotifs(res)), 0L)
  cons <- vapply(deNovoMotifs(res), motifConsensus, character(1))
  expect_true(any(cons %in% c("GATAAG", "CTTATC", "GATAAGN", "NCTTATC")))
  expect_true(all(vapply(deNovoMotifs(res), function(m) ncol(motifPwm(m)),
                         integer(1)) == 6L))
})

test_that("known motif enrichment detects the planted motif", {
  target <- make_seqs(40, "GATAAG")
  bg <- make_seqs(200, seed = 99)
  res <- findMotifs(target, background = bg, outdir = tempfile("mp"),
                    len = 6, S = 2, nomotif = TRUE, verbose = FALSE)
  tab <- enrichmentTable(res)
  expect_gt(nrow(tab), 0L)
  expect_true(any(grepl("GATA", tab$motif, ignore.case = TRUE) &
                    tab$p.value < 0.01))
  best <- tab[which.min(tab$p.value), ]
  expect_lt(best$p.value, 0.01)
  expect_true(best$fold > 1)
})

test_that("hypergeometric scoring returns finite log p-values", {
  expect_lt(motifProfiler:::cpp_hypergeo_logp(1000, 100, 50, 20), 0)
  expect_lte(motifProfiler:::cpp_hypergeo_logp(1000, 100, 50, 0), 0)
  expect_equal(motifProfiler:::cpp_hypergeo_logp(100, 10, 10, 0), 0)
})

test_that("sequence shuffling preserves composition", {
  seqs <- c(a = "ACGTACGTAC", b = "GGGTTTAAAA")
  sh <- motifProfiler:::cpp_shuffle_seqs(seqs, 1L, 7L)
  expect_equal(length(sh), 2L)
  expect_equal(unname(nchar(sh)), unname(nchar(seqs)))
  expect_equal(unname(vapply(strsplit(sh, ""), function(x) sum(x == "A"), integer(1))),
               unname(vapply(strsplit(seqs, ""), function(x) sum(x == "A"), integer(1))))
})

test_that("result conversion helpers work", {
  target <- make_seqs(20, "GATAAG")
  bg <- make_seqs(100, seed = 5)
  res <- findMotifs(target, background = bg, outdir = tempfile("mp"),
                    len = 6, S = 1, noknown = TRUE, maxIter = 4,
                    verbose = FALSE)
  m <- deNovoMotifs(res)[[1]]
  expect_s3_class(as.data.frame(m), "data.frame")
  expect_equal(dim(as.matrix(m)), c(4L, ncol(motifPwm(m))))
  tab <- motifTable(deNovoMotifs(res))
  expect_equal(nrow(tab), length(deNovoMotifs(res)))
  expect_true(all(c("name", "consensus", "logP", "fold") %in% names(tab)))
})

test_that("mismatch seed expansion recovers a motif with no exact seed", {
  set.seed(42)
  n <- 40L
  target <- vapply(seq_len(n), function(i) {
    s <- strsplit("GATAAG", "")[[1]]
    pos <- (i - 1L) %% 6L + 1L
    alt <- setdiff(c("A", "C", "G", "T"), s[pos])
    s[pos] <- sample(alt, 1)
    paste0(paste(sample(c("A", "C", "G", "T"), 20, TRUE), collapse = ""),
           paste(s, collapse = ""),
           paste(sample(c("A", "C", "G", "T"), 20, TRUE), collapse = ""))
  }, character(1))
  bg <- vapply(seq_len(200), function(i)
    paste(sample(c("A", "C", "G", "T"), 46, TRUE), collapse = ""), character(1))
  res <- findMotifs(target, background = bg, outdir = tempfile("mpmis"),
                    len = 6, S = 3, mis = 2, minSites = 8, maxIter = 6,
                    seedLogP = -3, noknown = TRUE, verbose = FALSE)
  dm <- deNovoMotifs(res)
  expect_gt(length(dm), 0L)
  expect_true(any(vapply(dm, function(m) m@targetHits >= 8L, logical(1))))
})
