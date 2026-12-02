.emptyKnownTable <- function() {
  data.frame(
    motif = character(), consensus = character(), p.value = numeric(),
    logP = numeric(), fold = numeric(), targetHits = integer(),
    targetPercent = numeric(), backgroundHits = integer(),
    backgroundPercent = numeric(), fdr = numeric(),
    stringsAsFactors = FALSE
  )
}

.motifListData <- function(x) x@.Data

#' Run de novo motif discovery
#'
#' @param targetSeqs Target sequences.
#' @param bgSeqs Background sequences.
#' @param len Motif widths to search.
#' @param S Number of motifs to report.
#' @param mis Maximum substitutions used when expanding seed k-mers.
#' @param minSites Minimum number of target sequences with a site.
#' @param seedLogP Seed k-mer log10 p-value threshold.
#' @param revcomp Search both strands.
#' @param maxIter Maximum PWM optimisation iterations.
#' @param hitRate Fallback background hit rate when threshold optimisation
#'   cannot satisfy its background cap.
#' @param pseudo Pseudocount for PWM estimation.
#' @param seedCap Maximum number of seed k-mers optimised per motif width.
#' @param rna Logical; RNA mode (display T as U).
#' @param scoring Enrichment statistic: `"binomial"` (HOMER default) or
#'   `"hypergeometric"`.
#' @param verbose Print progress.
#' @return A [MotifList].
#' @export
runDeNovo <- function(targetSeqs, bgSeqs, len = c(8, 10, 12), S = 25,
                      mis = 2, minSites = 3, seedLogP = -3, revcomp = TRUE,
                      maxIter = 10, hitRate = 1e-4, pseudo = 0.5,
                      seedCap = 5000L, rna = FALSE,
                      scoring = c("binomial", "hypergeometric"),
                      verbose = TRUE) {
  scoring <- match.arg(scoring)
  targetSeqs <- as.character(targetSeqs)
  bgSeqs <- as.character(bgSeqs)
  nT <- length(targetSeqs)
  nB <- length(bgSeqs)
  if (!nT || !nB) return(new("MotifList"))
  found <- list()
  for (k in as.integer(len)) {
    .motifMsg("de novo discovery, k = ", k, verbose = verbose)
    res <- cpp_de_novo(
      targetSeqs, bgSeqs, k, as.integer(mis), as.integer(S),
      as.integer(minSites), as.numeric(seedLogP), isTRUE(revcomp),
      as.integer(maxIter), as.numeric(hitRate), as.numeric(pseudo),
      as.integer(seedCap), if (scoring == "binomial") 1L else 0L
    )
    if (!length(res)) next
    for (r in res) {
      sites <- as.data.frame(r$sites, stringsAsFactors = FALSE)
      if (nrow(sites)) {
        sites$seqname <- names(targetSeqs)[sites$seq]
      }
      m <- Motif(
        pwm = r$pwm,
        name = paste0("Motif", length(found) + 1L),
        id = paste0("deNovo_", length(found) + 1L),
        consensus = if (isTRUE(rna)) chartr("T", "U", r$consensus) else r$consensus,
        threshold = r$threshold,
        logP = r$logP,
        fold = r$fold,
        targetHits = r$targetHits,
        backgroundHits = r$backgroundHits,
        targetTotal = nT,
        backgroundTotal = nB,
        sites = sites,
        source = "de novo",
        seed = r$seed,
        strand = if (isTRUE(revcomp)) "+-" else "+",
        rna = isTRUE(rna)
      )
      found[[length(found) + 1L]] <- m
    }
  }
  if (!length(found)) return(new("MotifList"))

  logp <- vapply(found, function(m) m@logP, numeric(1))
  found <- found[order(logp)]
  # Remove redundant motifs across the different k values.
  keep <- logical(length(found))
  for (i in seq_along(found)) {
    dup <- FALSE
    for (j in which(keep)) {
      if (found[[i]]@length == found[[j]]@length) {
        cc <- stats::cor(as.vector(found[[i]]@pwm), as.vector(found[[j]]@pwm))
        if (is.finite(cc) && cc > 0.8) { dup <- TRUE; break }
      }
    }
    keep[i] <- !dup
  }
  found <- found[keep]
  if (length(found) > S) found <- found[seq_len(S)]
  for (i in seq_along(found)) {
    found[[i]]@name <- paste0("Motif", i)
    found[[i]]@id <- paste0("deNovo_", i)
  }
  MotifList(found)
}

#' Test known motif enrichment
#'
#' @param targetSeqs Target sequences.
#' @param bgSeqs Background sequences.
#' @param db A [MotifList] of known motifs.
#' @param revcomp Search both strands.
#' @param buildSitesFor Number of top motifs for which per-sequence sites are
#'   retained (default 100).
#' @param rna Logical; RNA mode (display T as U).
#' @param scoring Enrichment statistic: `"binomial"` (HOMER default) or
#'   `"hypergeometric"`.
#' @param verbose Print progress.
#' @return A list with `motifs` ([MotifList]) and `table` (data frame).
#' @export
runKnown <- function(targetSeqs, bgSeqs, db, revcomp = TRUE,
                     buildSitesFor = 100L, rna = FALSE,
                     scoring = c("binomial", "hypergeometric"),
                     verbose = TRUE) {
  scoring <- match.arg(scoring)
  targetSeqs <- as.character(targetSeqs)
  bgSeqs <- as.character(bgSeqs)
  nT <- length(targetSeqs)
  nB <- length(bgSeqs)
  if (!is(db, "MotifList") || !length(db) || !nT || !nB) {
    return(list(motifs = new("MotifList"), table = .emptyKnownTable()))
  }
  .motifMsg("scanning ", length(db), " known motifs", verbose = verbose)
  pwms <- lapply(.motifListData(db), function(m) m@pwm)
  thresholds <- vapply(.motifListData(db), function(m) m@threshold, numeric(1))
  scan <- cpp_scan_known(targetSeqs, bgSeqs, pwms, thresholds,
                         isTRUE(revcomp), 1L)
  ht <- as.integer(rowSums(scan$hitT))
  hb <- as.integer(rowSums(scan$hitB))
  if (scoring == "binomial") {
    # HOMER's default: binomial upper tail with p = background hit rate.
    logp <- stats::pbinom(ht - 1L, nT, pmax(hb, 1L) / nB,
                          lower.tail = FALSE, log.p = TRUE) / log(10)
  } else {
    logp <- stats::phyper(ht - 1L, nT, nB, ht + hb,
                          lower.tail = FALSE, log.p = TRUE) / log(10)
  }
  logp[!is.finite(logp)] <- 0
  pval <- 10^logp
  fdr <- stats::p.adjust(pval, method = "BH")
  fold <- ((ht + 1) / (nT + 1)) / ((hb + 1) / (nB + 1))

  ord <- order(logp)
  nSites <- min(length(ord), max(50L, sum(pval < 0.05, na.rm = TRUE)))
  nSites <- min(nSites, as.integer(buildSitesFor))
  siteIdx <- ord[seq_len(nSites)]

  motifs <- vector("list", length(db))
  for (i in seq_along(db)) {
    sites <- data.frame(seq = integer(), start = integer(),
                        strand = character(), score = numeric(),
                        stringsAsFactors = FALSE)
    if (i %in% siteIdx) {
      idx <- which(scan$hitT[i, ] == 1L)
      if (length(idx)) {
        sites <- data.frame(
          seq = idx,
          start = as.integer(scan$posT[i, idx]),
          strand = ifelse(scan$strandT[i, idx] > 0, "+", "-"),
          score = as.numeric(scan$scoreT[i, idx]),
          stringsAsFactors = FALSE
        )
        sites$seqname <- names(targetSeqs)[sites$seq]
      }
    }
    m <- Motif(
      pwm = db[[i]]@pwm,
      name = db[[i]]@name,
      id = paste0("known_", i),
      consensus = if (isTRUE(rna)) chartr("T", "U", db[[i]]@consensus) else db[[i]]@consensus,
      threshold = scan$thresholds[i],
      logP = logp[i],
      fold = fold[i],
      targetHits = ht[i],
      backgroundHits = hb[i],
      targetTotal = nT,
      backgroundTotal = nB,
      sites = sites,
      source = "known",
      strand = if (isTRUE(revcomp)) "+-" else "+",
      rna = isTRUE(rna)
    )
    m@logPAdjust <- log10(pmax(fdr[i], .Machine$double.xmin))
    motifs[[i]] <- m
  }
  table <- data.frame(
    motif = vapply(motifs, function(m) m@name, character(1)),
    consensus = vapply(motifs, function(m) m@consensus, character(1)),
    p.value = pval,
    logP = logp,
    fold = fold,
    targetHits = ht,
    targetPercent = ht / nT,
    backgroundHits = hb,
    backgroundPercent = hb / nB,
    fdr = fdr,
    stringsAsFactors = FALSE
  )
  table <- table[ord, , drop = FALSE]
  rownames(table) <- NULL
  list(motifs = MotifList(motifs[ord]), table = table)
}

#' Run the shared de novo + known motif workflow
#'
#' @param targetSeqs Target sequences.
#' @param bgSeqs Background sequences.
#' @param targetRegions Optional target `GRanges`.
#' @param bgRegions Optional background `GRanges`.
#' @param db Known motif database ([MotifList]).
#' @param params Analysis parameter list.
#' @param annotation Optional annotation data frame.
#' @param genome Genome label.
#' @param outdir Output directory.
#' @param call Matched call.
#' @param verbose Print progress.
#' @return A [MotifProfilerResult].
#' @export
runWorkflow <- function(targetSeqs, bgSeqs, targetRegions = NULL,
                        bgRegions = NULL, db = NULL, params = list(),
                        annotation = data.frame(), genome = NA_character_,
                        outdir = NA_character_, call = NULL, verbose = TRUE) {
  targetSeqs <- as.character(targetSeqs)
  bgSeqs <- as.character(bgSeqs)
  if (!length(targetSeqs)) stop("No target sequences to analyse", call. = FALSE)
  if (!length(bgSeqs)) stop("No background sequences to analyse", call. = FALSE)

  deNovo <- new("MotifList")
  if (!isTRUE(params$nomotif)) {
    deNovo <- runDeNovo(
      targetSeqs, bgSeqs,
      len = params$len %||% c(8, 10, 12),
      S = params$S %||% 25,
      mis = params$mis %||% 2,
      minSites = params$minSites %||% 3,
      seedLogP = params$seedLogP %||% -3,
      revcomp = params$revcomp %||% TRUE,
      maxIter = params$maxIter %||% 10,
      hitRate = params$hitRate %||% 1e-4,
      pseudo = params$pseudo %||% 0.5,
      seedCap = params$seedCap %||% 5000L,
      rna = isTRUE(params$rna),
      scoring = params$scoring %||% "binomial",
      verbose = verbose
    )
  }

  known <- list(motifs = new("MotifList"), table = .emptyKnownTable())
  if (!isTRUE(params$noknown) && !is.null(db) && length(db)) {
    known <- runKnown(targetSeqs, bgSeqs, db,
                      revcomp = params$revcomp %||% TRUE,
                      rna = isTRUE(params$rna),
                      scoring = params$scoring %||% "binomial",
                      verbose = verbose)
  }

  target <- list(
    seqs = targetSeqs, names = names(targetSeqs),
    regions = targetRegions, gc = seqGC(targetSeqs)
  )
  background <- list(
    seqs = bgSeqs, names = names(bgSeqs),
    regions = bgRegions, gc = seqGC(bgSeqs)
  )
  MotifProfilerResult(
    deNovo = deNovo, known = known$motifs, enrichment = known$table,
    target = target, background = background, parameters = params,
    outdir = outdir, call = call, genome = genome, annotation = annotation
  )
}
