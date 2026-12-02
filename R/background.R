#' Build a background sequence set
#'
#' Three background models are supported, mirroring HOMER:
#' * `"genome"`: random genomic regions matched to the target GC distribution
#'   (GC bins, `numBins`),
#' * `"model"`: target sequences shuffled with a first-order Markov model,
#' * `"custom"`: user-supplied FASTA sequences or BED regions.
#'
#' @param targetSeqs Character vector of target sequences.
#' @param genome Genome reference (required for `"genome"` and for custom BED).
#' @param n Number of background sequences.
#' @param type Background type.
#' @param custom Custom sequences, a FASTA path, or a BED path.
#' @param targetRegions Target regions, used to avoid overlaps.
#' @param numBins Number of GC bins.
#' @param ikmer Match the background k-mer composition to the target
#'   (`ikmer = 2` matches dinucleotides; `0` disables matching), mirroring
#'   HOMER's `-ikmer` option.
#' @param mask Mask lowercase (soft-masked) bases.
#' @param seed Random seed.
#' @param verbose Print progress.
#' @return A list with `seqs`, `regions`, `gc`, and `type`.
#' @export
makeBackground <- function(targetSeqs, genome = NULL, n = NULL,
                           type = c("genome", "model", "custom"),
                           custom = NULL, targetRegions = NULL, numBins = 10,
                           ikmer = 2, mask = TRUE, seed = 1, verbose = TRUE) {
  type <- match.arg(type)
  targetSeqs <- as.character(targetSeqs)
  if (!length(targetSeqs)) stop("No target sequences", call. = FALSE)
  n <- as.integer(n %||% max(1000L, 2L * length(targetSeqs)))
  if (n < 10L) n <- 10L
  width <- as.integer(stats::median(nchar(targetSeqs)))

  if (type == "model") {
    .motifMsg("shuffling target sequences for the background (n = ", n, ")", verbose = verbose)
    idx <- sample.int(length(targetSeqs), n, replace = TRUE)
    seqs <- cpp_shuffle_seqs(targetSeqs[idx], 1L, as.integer(seed))
    names(seqs) <- paste0("bg", seq_along(seqs))
    return(list(seqs = seqs, regions = NULL, gc = seqGC(seqs), type = type))
  }

  if (type == "custom") {
    if (is.null(custom)) stop("type = \"custom\" requires `custom`", call. = FALSE)
    regions <- NULL
    if (is.character(custom) && length(custom) == 1L && file.exists(custom)) {
      if (grepl("\\.(fa|fasta|fna|fa\\.gz|fasta\\.gz)$", custom, ignore.case = TRUE)) {
        seqs <- readFasta(custom)
      } else {
        if (is.null(genome)) stop("A genome is required to extract custom BED regions", call. = FALSE)
        regions <- asRegions(custom)
        seqs <- extractSequences(genome, regions)
      }
    } else {
      seqs <- .asSeqVector(custom)
    }
    if (mask) seqs <- cpp_mask_lowercase(seqs)
    names(seqs) <- .seqNames(seqs)
    return(list(seqs = seqs, regions = regions, gc = seqGC(seqs), type = type))
  }

  # Genome background: match the target GC distribution with GC bins.
  if (is.null(genome)) stop("type = \"genome\" requires `genome`", call. = FALSE)
  ref <- genomeRef(genome)
  gc <- seqGC(targetSeqs)
  # Keep one GC value per target sequence so bin membership and target
  # sequences stay aligned even when a sequence is all-N.
  gcOk <- gc
  gcOk[!is.finite(gcOk)] <- stats::median(gc[is.finite(gc)], na.rm = TRUE)
  if (!length(gcOk)) gcOk <- rep(0.5, length(targetSeqs))
  probs <- seq(0, 1, length.out = numBins + 1L)
  breaks <- unique(as.numeric(stats::quantile(gcOk, probs = probs, na.rm = TRUE)))
  if (length(breaks) < 2L) breaks <- c(min(gcOk) - 1e-6, max(gcOk) + 1e-6)
  bin <- cut(gcOk, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  tab <- table(bin)
  alloc <- as.integer(round(n * as.numeric(tab) / sum(tab)))
  # Make the allocation sum to n.
  if (length(alloc)) {
    alloc[which.max(alloc)] <- alloc[which.max(alloc)] + (n - sum(alloc))
  }
  pieces <- list()
  for (b in seq_along(alloc)) {
    if (alloc[b] <= 0L) next
    lo <- breaks[b]
    hi <- breaks[b + 1L]
    want <- alloc[b]
    # HOMER's -ikmer: oversample candidates, then keep the sequences whose
    # k-mer composition is closest to the target sequences in this GC bin.
    pool <- if (ikmer >= 1L) max(want * 3L, want + 50L) else want
    gr <- tryCatch(
      sampleGenomeRegions(ref, pool, width, gc = c(lo, hi),
                          exclude = targetRegions,
                          seed = as.integer(seed) + b),
      error = function(e) NULL
    )
    if (is.null(gr) || !length(gr)) {
      gr <- sampleGenomeRegions(ref, pool, width,
                                exclude = targetRegions,
                                seed = as.integer(seed) + 100L + b)
    }
    if (ikmer >= 1L && length(gr) > want) {
      sq <- extractSequences(ref, gr)
      keep <- .kmerMatch(sq, targetSeqs[bin == b], want, as.integer(ikmer))
      gr <- gr[keep]
    }
    pieces[[length(pieces) + 1L]] <- gr
  }
  if (!length(pieces)) stop("Could not build a genomic background", call. = FALSE)
  regions <- do.call(c, pieces)
  if (length(regions) > n) regions <- regions[seq_len(n)]
  seqs <- extractSequences(ref, regions)
  if (mask) seqs <- cpp_mask_lowercase(seqs)
  names(seqs) <- paste0("bg", seq_along(seqs))
  list(seqs = seqs, regions = regions, gc = seqGC(seqs), type = type)
}


# Select the n sequences whose k-mer composition is closest to the target
# set (HOMER -ikmer).  Distances are L1 over oligonucleotide frequencies.
.kmerMatch <- function(seqs, targetSeqs, n, k) {
  if (length(seqs) <= n || !length(targetSeqs) || k < 1L) return(seq_along(seqs))
  of <- Biostrings::oligonucleotideFrequency(
    Biostrings::DNAStringSet(seqs), width = k, as.prob = TRUE)
  tf <- Biostrings::oligonucleotideFrequency(
    Biostrings::DNAStringSet(targetSeqs), width = k, as.prob = TRUE)
  target <- colMeans(tf, na.rm = TRUE)
  target[!is.finite(target)] <- 0
  d <- rowSums(abs(of - matrix(target, nrow = nrow(of),
                               ncol = length(target), byrow = TRUE)))
  d[!is.finite(d)] <- Inf
  order(d)[seq_len(n)]
}
