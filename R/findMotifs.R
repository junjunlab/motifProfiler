.regionNames <- function(regions) {
  nm <- regions$name
  if (is.null(nm) || !length(nm)) nm <- paste0("region", seq_along(regions))
  nm <- as.character(nm)
  nm[is.na(nm) | !nzchar(nm)] <- paste0("region", which(is.na(nm) | !nzchar(nm)))
  make.unique(nm)
}

.selectMotifDb <- function(mknown = NULL, rna = FALSE, mcheck = NULL,
                           motifDb = NULL) {
  if (!is.null(motifDb)) {
    db <- motifDb
  } else if (!is.null(mknown)) {
    db <- readMotifs(mknown)
  } else {
    db <- readMotifs(motifDatabase(rna))
  }
  if (!is.null(mcheck) && length(mcheck)) {
    keep <- vapply(.motifListData(db), function(m) {
      any(vapply(mcheck, function(p) grepl(p, m@name, fixed = TRUE), logical(1)))
    }, logical(1))
    db <- MotifList(.motifListData(db)[keep])
  }
  db
}

# TRUE when `regions` describes several independent BED files rather than one
# region set.
.isMultiRegionInput <- function(x) {
  is.character(x) && length(x) > 1L
}

# Analyse each BED file separately, writing one sub-directory per file and
# returning the results together as a MotifProfilerResultList.
.findMotifsGenomeMulti <- function(regions, outdir, call, env) {
  if (!is.character(regions) || length(regions) < 2L) {
    stop("Several region files must be supplied as a character vector",
         call. = FALSE)
  }
  is_bed <- grepl("\\.bed(\\.gz)?$", regions, ignore.case = TRUE)
  if (any(!is_bed)) {
    stop("Only BED files (.bed or .bed.gz) are supported when several region ",
         "files are supplied; not: ",
         paste(regions[!is_bed], collapse = ", "), call. = FALSE)
  }
  missing <- regions[!file.exists(regions)]
  if (length(missing)) {
    stop("BED file(s) not found: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  bad_dir <- regions[dir.exists(regions)]
  if (length(bad_dir)) {
    stop("BED path is a directory, not a file: ",
         paste(bad_dir, collapse = ", "), call. = FALSE)
  }

  labels <- basename(regions)
  labels <- sub("\\.gz$", "", labels, ignore.case = TRUE)
  labels <- sub("\\.bed$", "", labels, ignore.case = TRUE)
  labels <- make.unique(.safeName(labels))
  outdirs <- file.path(outdir, labels)

  results <- vector("list", length(regions))
  for (i in seq_along(regions)) {
    cl <- call
    cl$regions <- regions[i]
    cl$outdir <- outdirs[i]
    results[[i]] <- eval(cl, envir = env)
  }
  names(results) <- labels

  MotifProfilerResultList(
    results = results, names = labels, files = regions,
    outdirs = outdirs, call = call
  )
}

#' Find motifs in genomic regions (HOMER `findMotifsGenome.pl`)
#'
#' This is the main entry point.  It accepts BED files, GTF/GFF annotations,
#' `GRanges`, or data frames and performs de novo motif discovery plus known
#' motif enrichment against a genome background.
#'
#' @param regions BED/GTF/GFF path, `GRanges`, or data frame with `seqnames`,
#'   `start`, `end` (1-based).  A character vector of several `.bed` or
#'   `.bed.gz` files is
#'   also accepted; each file is then analysed independently and written to
#'   its own sub-directory of `outdir`.
#' @param genome Genome name/path (FASTA), a character vector of FASTA paths,
#'   a \code{BSgenome} object (e.g. \code{BSgenome.Hsapiens.UCSC.hg38}), or an
#'   in-memory sequence vector.  A `.fai` index is created automatically
#'   for FASTA files.  A single gzipped or >1.5 GB FASTA is split by chromosome
#'   into cache parts automatically (override the cache with
#'   `options(motifProfiler.cache = "...")`), avoiding the 2 GB htslib offset
#'   limit on Windows.
#' @param outdir Output directory (created if needed).
#' @param size Region size: a single number (centred), two numbers
#'   `c(start, end)` relative to the region centre, or `"given"`.
#' @param len Motif widths for de novo discovery (HOMER `-len`).
#' @param S Number of de novo motifs to report (HOMER `-S`).
#' @param mis Maximum substitutions allowed when expanding a seed k-mer
#'   into motif candidates (HOMER `-mis`).
#' @param N Number of background sequences (HOMER `-N`).
#' @param numBins Number of GC bins for the genome background.
#' @param ikmer Length of the k-mer composition used to match background
#'   sequences to the target (HOMER `-ikmer`; `0` disables matching).
#' @param pkmer Positional k-mer matching.
#' @param mask Mask soft-masked (lowercase) bases.
#' @param bg Background type: `"genome"`, `"model"`, or `"custom"`.
#' @param bgFile Custom background BED or FASTA.
#' @param norevopp Do not search the reverse strand (HOMER `-norevopp`).
#' @param nomotif Skip de novo discovery (HOMER `-nomotif`).
#' @param noknown Skip known motif enrichment (HOMER `-noknown`).
#' @param rna Use the RNA motif database and disable reverse-complement
#'   search.  If the input has a valid `+`/`-` strand column and `orient` is
#'   not supplied, minus-strand regions are oriented automatically; if the
#'   input has no valid strand, both strands are scanned unless `norevopp`
#'   was set explicitly.
#' @param mknown Custom known-motif file (HOMER `-mknown`).
#' @param mcheck Only test motifs whose names match these patterns.
#' @param motifDb A [MotifList] to use instead of `mknown` (programmatic use).
#' @param p Number of threads (currently accepted for compatibility).
#' @param cache Cache size (accepted for compatibility).
#' @param find Only scan the motif(s) in this file (HOMER `-find`).
#' @param dumpFasta Write `target.fa` and `background.fa`.
#' @param allowTargetOverlaps Allow background regions to overlap targets.
#' @param allowBgOverlaps Allow background regions to overlap each other.
#' @param orient Reverse-complement minus-strand regions.  In RNA mode,
#'   when this argument is omitted and the input carries a valid `+`/`-`
#'   strand column, it defaults to `TRUE`; otherwise it defaults to `FALSE`.
#' @param minSites Minimum number of target sequences with a site.
#' @param seedLogP Seed enrichment log10 p-value threshold.
#' @param hitRate Fallback background hit rate used to set a motif threshold
#'   when enrichment-based threshold optimisation cannot satisfy its
#'   background cap.
#' @param maxIter Maximum PWM optimisation iterations.
#' @param pseudo Pseudocount for PWM estimation.
#' @param seedCap Maximum number of seed k-mers optimised per motif width
#'   (default 5000).  Lower values speed up de novo discovery on large inputs.
#' @param scoring Enrichment statistic: `"binomial"` (HOMER default) or
#'   `"hypergeometric"`.
#' @param seed Random seed.
#' @param verbose Print progress messages.
#' @param ... Additional arguments, forwarded to each per-input analysis when
#'   several region inputs are supplied.
#' @details When `regions` is a character vector of several `.bed`/`.bed.gz`
#'   files, each file is analysed as an independent experiment: the output of file `i` goes
#'   to `file.path(outdir, label_i)`, where `label_i` is the file name without
#'   its extension (made unique when two files share a name).  The per-file
#'   results are returned together as a [MotifProfilerResultList].  Only BED
#'   files are accepted in this multi-file mode; GTF/GFF, FASTA, `GRanges` and
#'   data frames remain available as a single input.
#' @return A [MotifProfilerResult], or a [MotifProfilerResultList] when several
#'   region inputs are supplied.
#' @export
findMotifsGenome <- function(regions, genome, outdir = "motifProfiler_output",
                             size = 200, len = c(8, 10, 12), S = 25, mis = 2,
                             N = NULL, numBins = 10, ikmer = 2, pkmer = 0,
                             mask = TRUE, bg = c("genome", "model", "custom"),
                             bgFile = NULL, norevopp = FALSE, nomotif = FALSE,
                             noknown = FALSE, rna = FALSE, mknown = NULL,
                             mcheck = NULL, motifDb = NULL, p = 1, cache = 500,
                             find = NULL, dumpFasta = FALSE,
                             allowTargetOverlaps = FALSE, allowBgOverlaps = FALSE,
                             orient = FALSE, minSites = 3, seedLogP = -3,
                             hitRate = 1e-4, maxIter = 10, pseudo = 0.5,
                             seedCap = 5000L,
                             seed = 1, verbose = TRUE,
                             scoring = c("binomial", "hypergeometric"), ...) {
  bg <- match.arg(bg)
  scoring <- match.arg(scoring)
  orient_missing <- missing(orient)
  norevopp_missing <- missing(norevopp)
  call <- match.call()
  if (.isMultiRegionInput(regions)) {
    return(.findMotifsGenomeMulti(regions, outdir, call,
                                  env = parent.frame()))
  }
  if (is.list(regions) && !is.data.frame(regions) &&
      !is(regions, "GRanges")) {
    stop("Pass several BED files as a character vector, e.g. ",
         "c(\"a.bed\", \"b.bed\")", call. = FALSE)
  }
  if (rna) {
    norevopp <- TRUE
    if (is.null(mknown) && is.null(motifDb)) mknown <- motifDatabase(rna = TRUE)
  }
  if (!is.null(find)) {
    motifDb <- readMotifs(find)
    nomotif <- TRUE
  }
  regions <- asRegions(regions)
  if (!length(regions)) stop("No regions supplied", call. = FALSE)
  if (rna && orient_missing) {
    st <- as.character(GenomicRanges::strand(regions))
    if (any(st %in% c("+", "-"))) {
      orient <- TRUE
      .motifMsg("RNA mode: using BED +/- strand to orient regions",
                verbose = verbose)
    } else if (norevopp_missing) {
      norevopp <- FALSE
      .motifMsg("RNA mode: no valid +/- strand; scanning both strands",
                verbose = verbose)
    }
  }
  regions <- .resizeRegions(regions, size)
  regions$name <- .regionNames(regions)
  if (verbose) {
    .motifMsg("analysing ", length(regions), " regions (",
              paste0(unique(as.character(GenomicRanges::seqnames(regions))),
                     collapse = ", "), ")", verbose = TRUE)
  }

  ref <- genomeRef(genome)
  # BED/GTF files commonly use "chr1" while Ensembl/GRCh38 FASTAs use "1".
  # Harmonise this unambiguous prefix difference before extracting sequences.
  gnames <- names(ref$seqinfo)
  if (all(grepl("^chr", as.character(GenomicRanges::seqnames(regions)))) &&
      length(gnames) && !any(grepl("^chr", gnames))) {
    GenomeInfoDb::seqlevels(regions) <-
      sub("^chr", "", GenomeInfoDb::seqlevels(regions))
  } else if (!any(grepl("^chr", as.character(GenomicRanges::seqnames(regions)))) &&
             length(gnames) && all(grepl("^chr", gnames))) {
    GenomeInfoDb::seqlevels(regions) <-
      paste0("chr", GenomeInfoDb::seqlevels(regions))
  }
  targetSeqs <- extractSequences(ref, regions, orient = orient)
  if (mask) targetSeqs <- cpp_mask_lowercase(targetSeqs)
  names(targetSeqs) <- .seqNames(targetSeqs)

  if (is.null(N)) N <- max(1000L, 2L * length(targetSeqs))
  N <- as.integer(N)
  if (N > 100000L) {
    warning("N = ", N, " background sequences may be slow; consider a smaller N",
            call. = FALSE)
  }
  .motifMsg("building background (", bg, ", n = ", N, ")", verbose = verbose)
  bgInfo <- makeBackground(
    targetSeqs, genome = ref, n = N, type = bg, custom = bgFile,
    targetRegions = if (allowTargetOverlaps) NULL else regions,
    numBins = numBins, ikmer = ikmer, mask = mask, seed = seed,
    verbose = verbose
  )

  db <- NULL
  if (!noknown || !is.null(motifDb)) {
    db <- .selectMotifDb(mknown = mknown, rna = rna, mcheck = mcheck,
                         motifDb = motifDb)
  }

  params <- list(
    size = size, len = len, S = S, mis = mis, N = N, numBins = numBins,
    ikmer = ikmer, pkmer = pkmer, mask = mask, bg = bg, bgFile = bgFile,
    norevopp = norevopp, nomotif = nomotif, noknown = noknown, rna = rna,
    mknown = mknown, mcheck = mcheck, find = find, p = p, cache = cache,
    dumpFasta = dumpFasta, allowTargetOverlaps = allowTargetOverlaps,
    allowBgOverlaps = allowBgOverlaps, orient = orient,
    minSites = minSites, seedLogP = seedLogP, hitRate = hitRate,
    maxIter = maxIter, pseudo = pseudo, seedCap = seedCap, seed = seed,
    scoring = scoring, revcomp = !norevopp
  )

  result <- runWorkflow(
    targetSeqs = targetSeqs, bgSeqs = bgInfo$seqs,
    targetRegions = regions, bgRegions = bgInfo$regions,
    db = db, params = params,
    genome = if (length(ref$path) > 1L) {
      paste(basename(ref$path), collapse = ", ")
    } else if (!is.null(ref$path)) {
      ref$path
    } else if (!is.null(ref$bsgenome)) {
      paste0("BSgenome ", methods::slot(ref$bsgenome, "pkgname"))
    } else {
      "in-memory"
    },
    outdir = outdir, call = call, verbose = verbose
  )
  writeResults(result, outdir)
  result
}

#' Find motifs in FASTA sequences (HOMER `findMotifs.pl` sequence mode)
#'
#' @param input A FASTA path, `DNAStringSet`, or character vector of sequences.
#' @param background Background sequences: a FASTA path, `DNAStringSet`, a
#'   character vector, or `NULL` to shuffle the target sequences.
#' @param outdir Output directory.
#' @param fastaBg Optional background FASTA (alias of `background`).
#' @param len Motif widths for de novo discovery.
#' @param S Number of de novo motifs.
#' @param mis Maximum seeding mismatches.
#' @param norevopp Do not search the reverse strand.
#' @param nomotif Skip de novo discovery.
#' @param noknown Skip known motif enrichment.
#' @param rna Use the RNA motif database.
#' @param mknown Custom known-motif file.
#' @param mcheck Only test motifs matching these patterns.
#' @param motifDb A [MotifList] to use instead of `mknown`.
#' @param minSites Minimum number of target sequences with a site.
#' @param seedLogP Seed enrichment log10 p-value threshold.
#' @param hitRate Background hit rate used to set thresholds.
#' @param maxIter Maximum PWM optimisation iterations.
#' @param pseudo Pseudocount for PWM estimation.
#' @param seedCap Maximum number of seed k-mers optimised per motif width
#'   (default 5000).  Lower values speed up de novo discovery on large inputs.
#' @param seed Random seed.
#' @param verbose Print progress messages.
#' @param ... Further arguments passed to [findMotifsGenome()].
#' @return A [MotifProfilerResult].
#' @export
findMotifs <- function(input, background = NULL, outdir = "motifProfiler_output",
                       fastaBg = NULL, len = c(8, 10, 12), S = 25, mis = 2,
                       norevopp = FALSE, nomotif = FALSE, noknown = FALSE,
                       rna = FALSE, mknown = NULL, mcheck = NULL, motifDb = NULL,
                       minSites = 3, seedLogP = -3, hitRate = 1e-4,
                       maxIter = 10, pseudo = 0.5, seedCap = 5000L, seed = 1,
                       verbose = TRUE, ...) {
  call <- match.call()
  if (rna) norevopp <- TRUE
  targetSeqs <- .asSeqVector(input)
  names(targetSeqs) <- .seqNames(targetSeqs)
  bgInput <- background %||% fastaBg
  if (is.null(bgInput)) {
    bgSeqs <- cpp_shuffle_seqs(targetSeqs, 1L, as.integer(seed))
    names(bgSeqs) <- paste0("bg", seq_along(bgSeqs))
    bgRegions <- NULL
    bgLabel <- "model"
  } else {
    bgSeqs <- .asSeqVector(bgInput)
    names(bgSeqs) <- .seqNames(bgSeqs)
    bgRegions <- NULL
    bgLabel <- "custom"
  }
  db <- NULL
  if (!noknown || !is.null(motifDb)) {
    db <- .selectMotifDb(mknown = mknown, rna = rna, mcheck = mcheck,
                         motifDb = motifDb)
  }
  params <- list(
    len = len, S = S, mis = mis, N = length(bgSeqs), bg = bgLabel,
    norevopp = norevopp, nomotif = nomotif, noknown = noknown, rna = rna,
    mknown = mknown, mcheck = mcheck, minSites = minSites,
    seedLogP = seedLogP, hitRate = hitRate, maxIter = maxIter,
    pseudo = pseudo, seedCap = seedCap, seed = seed, revcomp = !norevopp
  )
  result <- runWorkflow(
    targetSeqs = targetSeqs, bgSeqs = bgSeqs,
    targetRegions = NULL, bgRegions = bgRegions,
    db = db, params = params, genome = NA_character_,
    outdir = outdir, call = call, verbose = verbose
  )
  writeResults(result, outdir)
  result
}

#' Find motifs in gene promoters (HOMER `findMotifs.pl` gene mode)
#'
#' @param genes Gene IDs or gene names.  `NULL` uses all genes.
#' @param annotation GTF/GFF path or a data frame from [readGFF()].
#' @param genome Genome reference.
#' @param outdir Output directory.
#' @param start Promoter start relative to the TSS (usually negative).
#' @param end Promoter end relative to the TSS.
#' @param ... Arguments passed to [findMotifsGenome()].
#' @return A [MotifProfilerResult].
#' @export
findMotifsGenes <- function(genes = NULL, annotation, genome,
                            outdir = "motifProfiler_output",
                            start = -300, end = 50, ...) {
  call <- match.call()
  if (is.character(annotation) && length(annotation) == 1L) {
    annotation <- readGFF(annotation)
  }
  upstream <- abs(as.integer(start))
  downstream <- as.integer(end)
  if (downstream < 0) downstream <- abs(downstream)
  prom <- promotersFromGff(annotation, upstream = upstream,
                           downstream = downstream, genes = genes)
  res <- findMotifsGenome(
    regions = prom, genome = genome, outdir = outdir,
    size = "given", orient = TRUE, ...
  )
  res@annotation <- annotation
  res@call <- call
  res
}

#' Scan one motif against regions
#'
#' @param motif A [Motif] or a HOMER-format motif file.
#' @param regions BED/GTF/GFF path, `GRanges`, or data frame.
#' @param genome Genome reference.
#' @param outdir Output directory.
#' @param ... Arguments passed to [findMotifsGenome()].
#' @return A [MotifProfilerResult] containing only the known-motif scan.
#' @export
findMotif <- function(motif, regions, genome, outdir = "motifProfiler_output", ...) {
  db <- if (is(motif, "Motif")) MotifList(motif) else readMotifs(motif)
  findMotifsGenome(regions = regions, genome = genome, outdir = outdir,
                   nomotif = TRUE, motifDb = db, ...)
}

.htmlEscape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

.fmtG <- function(x, digits = 3) {
  ifelse(is.na(x), "NA", formatC(x, format = "g", digits = digits))
}

# Read an SVG logo and return it without the XML/DOCTYPE header, for inlining.
.svgInline <- function(path) {
  if (is.null(path) || !grepl("\\.svg$", path) || !file.exists(path)) return(NULL)
  s <- paste(readLines(path, warn = FALSE), collapse = "\n")
  s <- sub("^\\s*<\\?xml[^>]*\\?>\\s*", "", s)
  s <- sub("^\\s*<!DOCTYPE[^>]*>\\s*", "", s)
  s
}

# Format a p-value from its log10 so values below double underflow still show.
.fmtP <- function(logp) {
  ifelse(is.na(logp), "NA",
         ifelse(logp < -300, sprintf("1e%.0f", logp),
                .fmtG(10^logp)))
}

# "OCT4-SOX2-TCF-NANOG(POU,Homeobox,HMG)/mES-.../Homer" -> "OCT4-SOX2-TCF-NANOG"
.cleanTfName <- function(x) {
  x <- as.character(x)
  x <- sub("\\(.*$", "", x)
  x <- sub("/.*$", "", x)
  trimws(x)
}


# HOMER-style PWM comparison: Pearson correlation over all 4 x overlap
# entries, with offsets and reverse complement, minimum overlap 6 columns
# (see _ref/bin/compareMotifs.pl compareMotifs/scoreComparison).
.localPwmCor <- function(a, b, minOverlap = 6L) {
  La <- ncol(a); Lb <- ncol(b)
  best <- -Inf
  for (bb in list(b, b[4:1, rev(seq_len(Lb)), drop = FALSE])) {
    for (off in seq.int(-(Lb - minOverlap), La - minOverlap)) {
      ia <- seq_len(La); ib <- ia + off
      keep <- ia >= 1L & ib >= 1L & ia <= La & ib <= Lb
      if (sum(keep) < minOverlap) next
      av <- as.vector(a[, ia[keep], drop = FALSE])
      bv <- as.vector(bb[, ib[keep], drop = FALSE])
      r <- suppressWarnings(stats::cor(av, bv))
      if (is.finite(r) && r > best) best <- r
    }
  }
  if (is.finite(best)) best else NA_real_
}

.bestTfMatch <- function(motif, db) {
  if (!length(db)) return(NULL)
  a <- motifPwm(motif)
  a <- a / pmax(colSums(a), 1e-12)
  scores <- vapply(seq_along(db), function(j) {
    b <- motifPwm(db[[j]])
    b <- b / pmax(colSums(b), 1e-12)
    .localPwmCor(a, b)
  }, numeric(1))
  if (!length(scores) || all(is.na(scores))) return(NULL)
  j <- which.max(scores)
  list(name = .cleanTfName(db[[j]]@name), full = db[[j]]@name,
       score = scores[j])
}


# Pearson correlation with the best offset/orientation (HOMER compareMotifs).
.comparePwm <- function(a, b, minOverlap = 6L) {
  if (is.null(a) || is.null(b) || ncol(a) < minOverlap || ncol(b) < minOverlap) {
    return(list(score = -Inf, offset = 0L, dir = 0L))
  }
  br <- b[c(4, 3, 2, 1), rev(seq_len(ncol(b))), drop = FALSE]
  best <- list(score = -Inf, offset = 0L, dir = 0L)
  for (dir in 0:1) {
    bb <- if (dir == 0L) b else br
    for (off in seq(-(ncol(bb) - 1L), ncol(a) - 1L)) {
      ia <- seq_len(ncol(a))
      ib <- ia + off
      ok <- ib >= 1L & ib <= ncol(bb)
      if (sum(ok) < minOverlap) next
      x <- as.vector(a[, ia[ok], drop = FALSE])
      y <- as.vector(bb[, ib[ok], drop = FALSE])
      sc <- suppressWarnings(stats::cor(x, y))
      if (is.finite(sc) && sc > best$score) {
        best <- list(score = sc, offset = off, dir = dir)
      }
    }
  }
  best
}

# Top similar HOMER database motifs for a de novo motif.
.similarTfMatches <- function(motif, db, top = 15L) {
  q <- motifPwm(motif)
  q <- q / pmax(colSums(q), 1e-12)
  full <- vapply(db, function(k) k@name, character(1))
  cmp <- lapply(seq_along(db), function(k) {
    p <- motifPwm(db[[k]])
    .comparePwm(q, p / pmax(colSums(p), 1e-12))
  })
  sc <- vapply(cmp, function(z) z$score, numeric(1))
  offv <- vapply(cmp, function(z) as.integer(z$offset), integer(1))
  dirv <- vapply(cmp, function(z) as.integer(z$dir), integer(1))
  ord <- order(sc, decreasing = TRUE)
  idx <- utils::head(ord, top)
  data.frame(
    name = .cleanTfName(full[idx]),
    full = full[idx],
    score = sc[idx],
    offset = offv[idx],
    dir = dirv[idx],
    idx = idx,
    stringsAsFactors = FALSE
  )
}


# Cached inline SVG logo for a database motif or de novo motif.
.similarLogoTag <- function(motif, stem, height = 1.0) {
  dir.create(dirname(stem), showWarnings = FALSE, recursive = TRUE)
  f <- .writeMotifLogoFile(motif, stem, height = height)
  if (is.null(f) || !file.exists(f)) return("")
  svg <- .svgInline(f)
  if (is.null(svg)) "" else sprintf("<span class=\"logo-inline similar-logo\">%s</span>", svg)
}

# Write the per-motif "More Information" and "Similar Motifs Found" pages.
.writeMotifInfoPage <- function(outdir, i, motif, logoTag, hits, db = NULL, all_motifs = NULL) {
  homerDir <- file.path(outdir, "homerResults")
  pwm <- motifPwm(motif)
  css <- paste0(
    "body{font-family:sans-serif;margin:2em;color:#222}",
    "table{border-collapse:collapse;margin:0.6em 0;display:inline-table;width:auto;max-width:100%;table-layout:auto}",
    "th,td{border:1px solid #ccc;padding:4px 8px;text-align:left;white-space:nowrap}",
    "td.logo-cell,th.logo-cell{width:auto;padding:0;white-space:nowrap;vertical-align:middle}",
    "td.mname{white-space:normal;max-width:320px}",
    "th{background:#f2f2f2}",
    ".logo-inline{display:block;overflow:visible;text-align:left}",
    ".logo-inline svg{display:block;width:auto;height:50px}",
    ".similar-logo svg{height:50px;width:auto}",
    "code{background:#f6f6f6;padding:1px 3px}",
    "pre.aln{font-family:monospace;font-size:11px;margin:0;white-space:pre}"
  )
  base_rows <- vapply(seq_len(nrow(pwm)), function(b) {
    paste0("<tr><td>", c("A", "C", "G", "T")[b], "</td>",
           paste(sprintf("<td>%.3f</td>", pwm[b, ]), collapse = ""), "</tr>")
  }, character(1))
  head_cells <- paste0("<th>", seq_len(ncol(pwm)), "</th>", collapse = "")
  revp <- pwm[c(4, 3, 2, 1), rev(seq_len(ncol(pwm))), drop = FALSE]
  revm <- Motif(pwm = revp, name = paste0("reverse_", motif@name), id = "reverse")
  revLogo <- .similarLogoTag(revm, file.path(homerDir, sprintf("logo%d_rev", i)), height = 0.8)
  writeMotifFile(revm, file.path(homerDir, sprintf("motif%d.RV.motif", i)))
  if (nzchar(revLogo)) revLogo <- paste0("<p><b>Reverse opposite</b></p>", revLogo)
  info <- c(
    "<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\">",
    sprintf("<title>motif%d information</title>", i),
    paste0("<style>", css, "</style></head><body>"),
    sprintf("<h1>Motif %d: <code>%s</code></h1>", i, .htmlEscape(motif@consensus)),
    logoTag,
    if (!is.null(revLogo)) revLogo,
    "<h2>Summary</h2><table>",
    sprintf("<tr><th>Information content per bp</th><td>%.3f</td></tr>", pwmInfo(motif) / max(1, ncol(pwm))),
    sprintf("<tr><th>Consensus</th><td>%s</td></tr>", .htmlEscape(motif@consensus)),
    sprintf("<tr><th>Length</th><td>%d</td></tr>", ncol(pwm)),
    sprintf("<tr><th>log10 P</th><td>%s</td></tr>", .fmtG(motif@logP)),
    sprintf("<tr><th>Fold</th><td>%.2f</td></tr>", motif@fold),
    sprintf("<tr><th>Threshold</th><td>%.3f</td></tr>", motif@threshold),
    sprintf("<tr><th>Target</th><td>%d / %d (%.1f%%)</td></tr>",
            motif@targetHits, motif@targetTotal,
            if (motif@targetTotal > 0) 100 * motif@targetHits / motif@targetTotal else 0),
    sprintf("<tr><th>Background</th><td>%d / %d (%.1f%%)</td></tr>",
            motif@backgroundHits, motif@backgroundTotal,
            if (motif@backgroundTotal > 0) 100 * motif@backgroundHits / motif@backgroundTotal else 0),
    if (!is.null(motif@sites) && nrow(motif@sites)) {
      st <- motif@sites
      pos <- st$start + ncol(pwm) / 2
      sprintf("<tr><th>Average position in targets</th><td>%.1f +/- %.1fbp</td></tr>",
              mean(pos), stats::sd(pos))
    } else "<tr><th>Average position in targets</th><td>NA</td></tr>",
    if (!is.null(motif@sites) && nrow(motif@sites)) {
      st <- motif@sites
      sprintf("<tr><th>Strand bias (log2 + / -)</th><td>%.2f</td></tr>",
              log2((sum(st$strand == "+") + 1) / (sum(st$strand == "-") + 1)))
    } else "<tr><th>Strand bias</th><td>NA</td></tr>",
    if (!is.null(motif@sites) && nrow(motif@sites)) {
      sprintf("<tr><th>Multiplicity</th><td>%.2f</td></tr>",
              nrow(motif@sites) / max(1, length(unique(motif@sites$seq))))
    } else "<tr><th>Multiplicity</th><td>NA</td></tr>",
    sprintf("<tr><th>Seed</th><td><code>%s</code></td></tr>", .htmlEscape(motif@seed %||% "")),
    sprintf("<tr><th>Motif File</th><td><a target=\"_blank\" href=\"motif%d.motif\">file (matrix)</a><br><a target=\"_blank\" href=\"motif%d.RV.motif\">reverse opposite</a></td></tr>", i, i),
    sprintf("<tr><th>SVG Files for Logos</th><td><a href=\"logo%d.svg\">forward logo</a><br><a href=\"logo%d_rev.svg\">reverse opposite</a></td></tr>", i, i),
    "</table>",
    "<h2>PWM</h2><table><tr><th>base</th>", head_cells, "</tr>",
    base_rows, "</table>"
  )
  if (!is.null(hits) && nrow(hits)) {
    info <- c(info, "<h2>Matches to known motifs</h2>",
              "<table><tr><th class=\"logo-cell\">Logo</th><th>#</th><th>Motif</th><th>Score</th><th>Offset</th><th>Orientation</th><th>Alignment</th></tr>")
    for (k in seq_len(min(10L, nrow(hits)))) {
      logo <- ""
      aln <- ""
      if (!is.null(db) && !is.na(hits$idx[k])) {
        hm <- db[[hits$idx[k]]]
        p2 <- motifPwm(hm)
        if (isTRUE(hits$dir[k] == 1L)) {
          p2 <- p2[c(4, 3, 2, 1), rev(seq_len(ncol(p2))), drop = FALSE]
        }
        p1 <- pwm
        c1 <- motif@consensus
        c2 <- consensusFromPwm(p2)
        off <- as.integer(hits$offset[k])
        pad1 <- max(0L, off)
        pad2 <- max(0L, -off)
        if (pad1 > 0L) p1 <- cbind(matrix(0.25, 4L, pad1), p1)
        if (pad2 > 0L) p2 <- cbind(matrix(0.25, 4L, pad2), p2)
        L <- max(ncol(p1), ncol(p2))
        if (ncol(p1) < L) p1 <- cbind(p1, matrix(0.25, 4L, L - ncol(p1)))
        if (ncol(p2) < L) p2 <- cbind(p2, matrix(0.25, 4L, L - ncol(p2)))
        c1 <- paste0(strrep("-", pad1), c1)
        c2 <- paste0(strrep("-", pad2), c2)
        if (nchar(c1) < L) c1 <- paste0(c1, strrep("-", L - nchar(c1)))
        if (nchar(c2) < L) c2 <- paste0(c2, strrep("-", L - nchar(c2)))
        m1 <- Motif(pwm = p1, name = paste0("q_", i), id = "q", rna = isTRUE(motif@rna))
        m2 <- Motif(pwm = p2, name = paste0("m_", k), id = "m", rna = isTRUE(motif@rna))
        l1 <- .similarLogoTag(m1, file.path(homerDir, "similarLogos", sprintf("align%d_%d_q", i, k)), height = 0.85)
        l2 <- .similarLogoTag(m2, file.path(homerDir, "similarLogos", sprintf("align%d_%d_m", i, k)), height = 0.85)
        logo <- paste0(l1, "<br>", l2)
        aln <- sprintf("<pre class=\"aln\">%s\n%s</pre>",
                       .htmlEscape(c1), .htmlEscape(c2))
      }
      info <- c(info, sprintf("<tr><td class=\"logo-cell\">%s</td><td>%d</td><td>%s</td><td>%.3f</td><td>%d</td><td>%s</td><td>%s</td></tr>",
                              logo, k, .htmlEscape(hits$full[k]), hits$score[k],
                              as.integer(hits$offset[k]),
                              if (isTRUE(hits$dir[k] == 1L)) "reverse" else "forward", aln))
    }
    info <- c(info, "</table>")
  }
  info <- c(info, "<p><a href=\"../homerResults.html\">Back to results</a></p>",
            "</body></html>")
  writeLines(info, file.path(homerDir, sprintf("motif%d.info.html", i)))

  sh <- c(
    "<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\">",
    sprintf("<title>motif%d similar motifs</title>", i),
    paste0("<style>", css, "</style></head><body>"),
    sprintf("<h1>Similar motifs for motif%d: <code>%s</code></h1>",
            i, .htmlEscape(motif@consensus)),
    "<h2>Similar de novo motifs found</h2>"
  )
  if (!is.null(all_motifs) && length(all_motifs) > 1L) {
    q <- motifPwm(motif); q <- q / pmax(colSums(q), 1e-12)
    others <- setdiff(seq_along(all_motifs), i)
    cors <- vapply(others, function(j) {
      pj <- motifPwm(all_motifs[[j]]); pj <- pj / pmax(colSums(pj), 1e-12)
      .localPwmCor(q, pj)
    }, numeric(1))
    oo <- utils::head(order(cors, decreasing = TRUE), 10L)
    sh <- c(sh, "<table><tr><th>Rank</th><th>Match Score</th><th class=\"logo-cell\">Motif</th><th>P-value</th><th>log P-value</th><th>% Targets</th><th>% Background</th><th>Motif file</th></tr>")
    for (r in seq_along(oo)) {
      j <- others[oo[r]]; mm <- all_motifs[[j]]
      logo <- .similarLogoTag(mm, file.path(homerDir, "similarLogos", sprintf("denovo%d", j)))
      tp <- if (mm@targetTotal > 0) 100 * mm@targetHits / mm@targetTotal else 0
      bp <- if (mm@backgroundTotal > 0) 100 * mm@backgroundHits / mm@backgroundTotal else 0
      sh <- c(sh, sprintf("<tr><td>%d</td><td>%.3f</td><td class=\"logo-cell\">%s</td><td>%s</td><td>%s</td><td>%.2f%%</td><td>%.2f%%</td><td><a href=\"motif%d.motif\">motif%d.motif</a></td></tr>",
                          r, cors[oo[r]], logo, .fmtP(mm@logP), .fmtG(mm@logP), tp, bp, j, j))
    }
    sh <- c(sh, "</table>")
  }
  sh <- c(sh, "<h2>Matches to known motifs</h2>",
          "<table><tr><th class=\"logo-cell\">Logo</th><th>#</th><th>Motif</th><th>TF</th><th>Correlation</th></tr>")
  if (!is.null(hits) && nrow(hits)) {
    logo_dir <- file.path(homerDir, "similarLogos")
    if (!dir.exists(logo_dir)) dir.create(logo_dir, showWarnings = FALSE, recursive = TRUE)
    sh <- c(sh, vapply(seq_len(nrow(hits)), function(k) {
      logo <- ""
      if (!is.null(db) && !is.na(hits$idx[k])) {
        logo <- tryCatch({
          stem <- file.path(logo_dir, sprintf("db%d", hits$idx[k]))
          f <- paste0(stem, ".svg")
          if (!file.exists(f)) f <- paste0(stem, ".png")
          if (!file.exists(f)) {
            f <- .writeMotifLogoFile(db[[hits$idx[k]]], stem, height = 0.4)
          }
          svg <- if (is.null(f)) NULL else .svgInline(f)
          if (is.null(svg)) "" else sprintf("<span class=\"logo-inline similar-logo\">%s</span>", svg)
        }, error = function(e) "")
      }
      sprintf("<tr><td>%s</td><td>%d</td><td>%s</td><td>%s</td><td>%.3f</td></tr>",
              logo, k, .htmlEscape(hits$full[k]), .htmlEscape(hits$name[k]), hits$score[k])
    }, character(1)))
  } else {
    sh <- c(sh, "<tr><td colspan=\"5\">No similar motifs found.</td></tr>")
  }
  sh <- c(sh, "</table><p><a href=\"../homerResults.html\">Back to results</a></p>",
          "</body></html>")
  writeLines(sh, file.path(homerDir, sprintf("motif%d.similar.html", i)))
  invisible(NULL)
}

#' Write motifProfiler results to disk
#'
#' Writes HOMER-compatible `knownResults.txt`/`.html`, `homerResults/`,
#' `motifFindingParameters.txt`, optionally `target.fa`/`background.fa`, and a
#' serialised `motifProfiler_result.rds` for direct use in R.
#'
#' @param result A [MotifProfilerResult].
#' @param outdir Output directory.
#' @param ... Unused.
#' @return Invisibly, the output directory.
#' @export
writeResults <- function(result, outdir, ...) {
  stopifnot(is(result, "MotifProfilerResult"))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  homerDir <- file.path(outdir, "homerResults")
  dir.create(homerDir, showWarnings = FALSE, recursive = TRUE)

  # knownResults.txt
  tab <- result@enrichment
  knownFile <- file.path(outdir, "knownResults.txt")
  if (!nrow(tab)) {
    writeLines(paste(
      "Motif Name", "Consensus", "P-value", "Log P-value",
      "Log2 Enrichment", "# Target Sequences with Motif",
      "% of Target Sequences with Motif",
      "# Background Sequences with Motif",
      "% of Background Sequences with Motif", sep = "\t"), knownFile)
  } else {
    out <- data.frame(
      `Motif Name` = tab$motif,
      TF = .cleanTfName(tab$motif),
      Consensus = tab$consensus,
      `P-value` = .fmtP(tab$logP),
      `Log P-value` = .fmtG(tab$logP),
      `Log2 Enrichment` = .fmtG(log2(pmax(tab$fold, 1e-12))),
      `# Target Sequences with Motif` = tab$targetHits,
      `% of Target Sequences with Motif` = sprintf("%.2f%%", 100 * tab$targetPercent),
      `# Background Sequences with Motif` = tab$backgroundHits,
      `% of Background Sequences with Motif` = sprintf("%.2f%%", 100 * tab$backgroundPercent),
      FDR = .fmtG(tab$fdr),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    utils::write.table(out, knownFile, sep = "\t", quote = FALSE,
                       row.names = FALSE)
  }

  # knownResults.html
  html <- c("<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\">",
            "<title>motifProfiler known motif results</title>",
            "<style>body{font-family:sans-serif;margin:2em}table{border-collapse:collapse}",
            "th,td{border:1px solid #ccc;padding:4px 8px;text-align:left;white-space:nowrap}",
            "th{background:#f2f2f2}tr:nth-child(even){background:#fafafa}",
            "table{display:inline-table;table-layout:auto;width:auto;max-width:100%}",
            "td.logo-cell,th.logo-cell{width:auto;padding:0;white-space:nowrap;vertical-align:middle}",
            "img.logo{height:60px;vertical-align:middle}",
            ".logo-inline svg{display:block;vertical-align:bottom}",
            "td.mname{font-size:11px;color:#555;max-width:340px}",
            "td.tf{font-weight:600;white-space:nowrap}",
            "</style>",
            "</head><body>",
            sprintf("<h1>Known motif enrichment</h1><p>%d target / %d background sequences</p>",
                    length(result@target$seqs), length(result@background$seqs)))
  if (nrow(tab)) {
    top <- utils::head(tab, 100)
    logoDir <- file.path(outdir, "knownLogos")
    dir.create(logoDir, showWarnings = FALSE)
    knownNames <- vapply(result@known, function(m) m@name, "")
    kstyle <- ""
    logoHtml <- rep("", nrow(top))
    for (i in seq_len(nrow(top))) {
      j <- match(top$motif[i], knownNames)
      if (is.na(j) || j > length(result@known)) next
      lp <- tryCatch(
        .writeMotifLogoFile(result@known[[j]],
                            file.path(logoDir, sprintf("logo%d", i))),
        error = function(e) NULL
      )
      if (!is.null(lp)) {
        svg <- .svgInline(lp)
        logoHtml[i] <- if (!is.null(svg)) {
          sprintf("<span class=\"logo-inline\">%s</span>", svg)
        } else {
          sprintf("<img class=\"logo\" src=\"%s\" alt=\"%s\">",
                  file.path("knownLogos", basename(lp)),
                  .htmlEscape(top$consensus[i]))
        }
      }
    }
    html <- c(html, "<table>")
    html <- c(html, sprintf("<tr><th class=\"logo-cell known-logo\"%s>Motif</th><th>Consensus</th><th>P-value</th><th>log10 P</th><th>Fold</th><th>Target</th><th>Background</th><th>TF</th><th>Best Match/Details</th></tr>", kstyle))
    for (i in seq_len(nrow(top))) {
      row <- sprintf(
        "<tr><td class=\"logo-cell known-logo\"%s>%s</td><td><code>%s</code></td><td>%s</td><td>%s</td><td>%.2f</td><td>%d (%.1f%%)</td><td>%d (%.1f%%)</td><td class=\"tf\">%s</td>",
        kstyle, logoHtml[i], .htmlEscape(top$consensus[i]),
        .fmtP(top$logP[i]), .fmtG(top$logP[i]), top$fold[i],
        top$targetHits[i], 100 * top$targetPercent[i],
        top$backgroundHits[i], 100 * top$backgroundPercent[i],
        .htmlEscape(.cleanTfName(top$motif[i])))
      row <- paste0(row, "<td class=\"mname\">",
                    .htmlEscape(top$motif[i]), "</td></tr>")
      html <- c(html, row)
    }
    html <- c(html, "</table>")
  } else {
    html <- c(html, "<p>No known motifs were tested.</p>")
  }
  html <- c(html, "</body></html>")
  writeLines(html, file.path(outdir, "knownResults.html"))

  # De novo motifs in HOMER format
  writeMotifs(result@deNovo, homerDir, prefix = "motif")

  # homerResults.html
  h <- c("<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\">",
         "<title>motifProfiler de novo results</title>",
         "<style>body{font-family:sans-serif;margin:2em}table{border-collapse:collapse}",
         "th,td{border:1px solid #ccc;padding:4px 8px;text-align:left;white-space:nowrap}th{background:#f2f2f2}",
         "tr:nth-child(even){background:#fafafa}",
         "table{display:inline-table;table-layout:auto;width:auto;max-width:100%}",
         "td.logo-cell,th.logo-cell{width:auto;padding:0;white-space:nowrap;vertical-align:middle}",
         "img.logo{height:60px;vertical-align:middle}",
         ".logo-inline svg{display:block;vertical-align:bottom}",
         "td.bestmatch{white-space:normal;min-width:300px}",
         "th,td{padding:3px 8px}</style>",
         "</head><body><h1>De novo motifs</h1>")
  if (length(result@deNovo)) {
    logoFiles <- vapply(seq_along(result@deNovo), function(i) {
      tryCatch(
        basename(.writeMotifLogoFile(result@deNovo[[i]],
                                     file.path(homerDir, sprintf("logo%d", i)))),
        error = function(e) NA_character_
      )
    }, character(1))
    tfDb <- tryCatch(readMotifs(motifDatabase(type = "all")),
                     error = function(e) result@known)
    tfHits <- if (length(tfDb)) {
      lapply(seq_along(result@deNovo), function(i) .similarTfMatches(result@deNovo[[i]], tfDb))
    } else rep(list(NULL), length(result@deNovo))
    logoHtml <- vector("list", length(result@deNovo))
    dw <- max(c(1L, vapply(result@deNovo, function(m) m@length, 1L)))
    dstyle <- ""
    h <- c(h, sprintf("<table><tr><th>#</th><th class=\"logo-cell known-logo\"%s>Motif</th><th>Consensus</th><th>TF</th><th>log10 P</th><th>Fold</th><th>Target</th><th>Background</th><th>Best Match</th><th>Motif file</th></tr>", dstyle))
    for (i in seq_along(result@deNovo)) {
      m <- result@deNovo[[i]]
      tperc <- if (m@targetTotal > 0) 100 * m@targetHits / m@targetTotal else 0
      bperc <- if (m@backgroundTotal > 0) 100 * m@backgroundHits / m@backgroundTotal else 0
      logoTag <- if (!is.na(logoFiles[i])) {
        svg <- .svgInline(file.path(homerDir, logoFiles[i]))
        if (!is.null(svg)) {
          sprintf("<span class=\"logo-inline\">%s</span>", svg)
        } else {
          sprintf("<img class=\"logo\" src=\"homerResults/%s\" alt=\"%s\">",
                  logoFiles[i], .htmlEscape(m@consensus))
        }
      } else ""
      logoHtml[[i]] <- logoTag
      tfv <- if (is.null(tfHits[[i]]) || !nrow(tfHits[[i]])) NULL else tfHits[[i]][1, ]
      tfName <- if (is.null(tfv)) "NA" else tfv$name
      tfFull <- if (is.null(tfv)) "" else tfv$full
      bestMatch <- if (is.null(tfv)) "NA" else sprintf(
        "%s(%.3f)<br><a target=\"_blank\" href=\"homerResults/motif%d.info.html\">More Information</a> | <a target=\"_blank\" href=\"homerResults/motif%d.similar.html\">Similar Motifs Found</a>",
        .htmlEscape(tfv$full), tfv$score, i, i)
      h <- c(h, sprintf(
        "<tr><td>%d</td><td class=\"logo-cell known-logo\"%s>%s</td><td><code>%s</code></td><td class=\"tf\" title=\"%s\">%s</td><td>%s</td><td>%.2f</td><td>%d/%d (%.1f%%)</td><td>%d/%d (%.1f%%)</td><td class=\"bestmatch\">%s</td><td><a href=\"homerResults/motif%d.motif\">motif%d.motif</a></td></tr>",
        i, dstyle, logoTag, .htmlEscape(m@consensus),
        .htmlEscape(tfFull), .htmlEscape(tfName),
        .fmtG(m@logP), m@fold,
        m@targetHits, m@targetTotal, tperc,
        m@backgroundHits, m@backgroundTotal, bperc,
        bestMatch, i, i))
    }
    h <- c(h, "</table>")
    unlink(file.path(homerDir, "similarLogos"), recursive = TRUE, force = TRUE)
    for (i in seq_along(result@deNovo)) {
      .writeMotifInfoPage(outdir, i, result@deNovo[[i]], logoHtml[[i]],
                          tfHits[[i]], tfDb, result@deNovo)
    }
  } else {
    h <- c(h, "<p>No de novo motifs.</p>")
  }
  h <- c(h, "</body></html>")
  writeLines(h, file.path(outdir, "homerResults.html"))

  # Parameters
  params <- result@parameters
  pf <- file.path(outdir, "motifFindingParameters.txt")
  plines <- vapply(names(params), function(nm) {
    val <- params[[nm]]
    if (is.null(val)) val <- "NULL"
    paste(nm, paste(as.character(val), collapse = ","), sep = "\t")
  }, character(1))
  writeLines(plines, pf)

  # Sequences
  if (isTRUE(result@parameters$dumpFasta)) {
    writeFasta(result@target$seqs, file.path(outdir, "target.fa"))
    writeFasta(result@background$seqs, file.path(outdir, "background.fa"))
  }

  saveRDS(result, file.path(outdir, "motifProfiler_result.rds"))
  invisible(outdir)
}
