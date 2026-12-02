#' Class "Motif"
#'
#' An S4 class representing a position weight matrix (PWM) together with the
#' statistics and genomic sites produced by motifProfiler.
#'
#' @slot id Character identifier, e.g. `"deNovo_1"`.
#' @slot name Display name, e.g. `"Motif1"` or the known-motif name.
#' @slot consensus IUPAC consensus sequence.
#' @slot pwm A 4 x L numeric matrix with rows `A`, `C`, `G`, `T` containing
#'   probabilities.
#' @slot threshold Log-odds score threshold used for scanning.
#' @slot logP Enrichment log10 p-value (negative values are significant).
#' @slot logPAdjust BH-adjusted log10 p-value.
#' @slot fold Fold enrichment of target versus background sequences.
#' @slot targetHits Number of target sequences with at least one site.
#' @slot backgroundHits Number of background sequences with at least one site.
#' @slot targetPercent Fraction of target sequences with a site.
#' @slot backgroundPercent Fraction of background sequences with a site.
#' @slot targetTotal Number of target sequences scanned.
#' @slot backgroundTotal Number of background sequences scanned.
#' @slot sites Data frame of motif sites with columns `seq`, `start`,
#'   `strand`, `score` (and optionally `seqname`).
#' @slot source `"de novo"` or `"known"`.
#' @slot seed Seed k-mer for de novo motifs.
#' @slot length Motif width.
#' @slot info Total information content in bits.
#' @slot strand `"+"` or `"+-"` (strand search mode).
#' @slot rna Logical; whether the motif was found in RNA mode (display T as U).
#' @export
setClass(
  "Motif",
  slots = c(
    id = "character",
    name = "character",
    consensus = "character",
    pwm = "matrix",
    threshold = "numeric",
    logP = "numeric",
    logPAdjust = "numeric",
    fold = "numeric",
    targetHits = "integer",
    backgroundHits = "integer",
    targetPercent = "numeric",
    backgroundPercent = "numeric",
    targetTotal = "integer",
    backgroundTotal = "integer",
    sites = "data.frame",
    source = "character",
    seed = "character",
    length = "integer",
    info = "numeric",
    strand = "character",
    rna = "logical"
  ),
  prototype = list(
    id = character(),
    name = character(),
    consensus = character(),
    pwm = matrix(numeric(0), nrow = 4, ncol = 0),
    threshold = NA_real_,
    logP = NA_real_,
    logPAdjust = NA_real_,
    fold = NA_real_,
    targetHits = 0L,
    backgroundHits = 0L,
    targetPercent = NA_real_,
    backgroundPercent = NA_real_,
    targetTotal = 0L,
    backgroundTotal = 0L,
    sites = data.frame(),
    source = "de novo",
    seed = NA_character_,
    length = 0L,
    info = NA_real_,
    strand = "+-",
    rna = FALSE
  ),
  validity = function(object) {
    if (length(object@pwm) && nrow(object@pwm) != 4L) {
      return("pwm must have exactly 4 rows (A, C, G, T)")
    }
    if (length(object@pwm) && any(object@pwm < 0)) {
      return("pwm entries must be non-negative")
    }
    TRUE
  }
)

#' @param pwm A 4 x L numeric matrix of base probabilities (rows A, C, G, T).
#' @param name Display name for the motif.
#' @param id Unique identifier.
#' @param consensus IUPAC consensus; computed from `pwm` when `NULL`.
#' @param threshold Log-odds score threshold used for scanning.
#' @param logP Enrichment log10 p-value.
#' @param fold Fold enrichment.
#' @param targetHits Number of target sequences with a site.
#' @param backgroundHits Number of background sequences with a site.
#' @param targetTotal Number of target sequences.
#' @param backgroundTotal Number of background sequences.
#' @param sites Data frame of motif sites.
#' @param source `"de novo"` or `"known"`.
#' @param seed Seed k-mer for de novo motifs.
#' @param strand Strand search mode (`"+"` or `"+-"`).
#' @param rna Logical; RNA mode (display T as U).
#' @param object A `Motif` object.
#' @param ... Ignored.
#' @rdname Motif-class
#' @export
Motif <- function(pwm, name = "Motif", id = name, consensus = NULL,
                  threshold = NA_real_, logP = NA_real_, fold = NA_real_,
                  targetHits = 0L, backgroundHits = 0L,
                  targetTotal = 0L, backgroundTotal = 0L,
                  sites = data.frame(), source = "de novo",
                  seed = NA_character_, strand = "+-", rna = FALSE, ...) {
  pwm <- as.matrix(pwm)
  storage.mode(pwm) <- "double"
  if (is.null(rownames(pwm)) || !identical(toupper(rownames(pwm)),
                                           c("A", "C", "G", "T"))) {
    if (nrow(pwm) == 4L) rownames(pwm) <- c("A", "C", "G", "T")
  }
  if (is.null(consensus)) consensus <- consensusFromPwm(pwm)
  new("Motif",
      id = as.character(id), name = as.character(name),
      consensus = as.character(consensus), pwm = pwm,
      threshold = as.numeric(threshold), logP = as.numeric(logP),
      logPAdjust = as.numeric(logP), fold = as.numeric(fold),
      targetHits = as.integer(targetHits),
      backgroundHits = as.integer(backgroundHits),
      targetPercent = if (targetTotal > 0) targetHits / targetTotal else NA_real_,
      backgroundPercent = if (backgroundTotal > 0) backgroundHits / backgroundTotal else NA_real_,
      targetTotal = as.integer(targetTotal),
      backgroundTotal = as.integer(backgroundTotal),
      sites = as.data.frame(sites), source = as.character(source),
      seed = as.character(seed), length = as.integer(ncol(pwm)),
      info = pwmInfo(pwm), strand = as.character(strand),
      rna = isTRUE(rna))
}

#' Class "MotifList"
#'
#' A list-like container for [Motif] objects.
#'
#' @export
setClass("MotifList", contains = "list")

#' @param ... `Motif` objects, or a single list of `Motif` objects.
#' @param object A `MotifList` object.
#' @param x A `MotifList` object.
#' @param i Index (numeric or name).
#' @param j Missing.
#' @rdname MotifList-class
#' @export
MotifList <- function(...) {
  x <- list(...)
  if (length(x) == 1L && is.list(x[[1]]) && !is(x[[1]], "Motif")) x <- x[[1]]
  x <- Filter(function(z) is(z, "Motif"), x)
  new("MotifList", x)
}

#' Class "MotifProfilerResult"
#'
#' The complete result of a motifProfiler run.
#'
#' @slot deNovo A [MotifList] of de novo motifs.
#' @slot known A [MotifList] of known motifs (all tested motifs, sorted by p-value).
#' @slot enrichment A data frame with one row per known motif and enrichment
#'   statistics (`motif`, `consensus`, `p.value`, `logP`, `fold`, `targetHits`,
#'   `targetPercent`, `backgroundHits`, `backgroundPercent`, `fdr`).
#' @slot target List with `seqs`, `names`, `regions`, `gc`.
#' @slot background List with `seqs`, `names`, `regions`, `gc`.
#' @slot parameters List of analysis parameters.
#' @slot outdir Output directory.
#' @slot call The matched call.
#' @slot genome Genome name or path.
#' @slot annotation Annotation data frame (gene mode) or `NULL`.
#' @slot version Package version.
#' @export
setClass(
  "MotifProfilerResult",
  slots = c(
    deNovo = "MotifList",
    known = "MotifList",
    enrichment = "data.frame",
    target = "list",
    background = "list",
    parameters = "list",
    outdir = "character",
    call = "ANY",
    genome = "character",
    annotation = "data.frame",
    version = "character"
  ),
  prototype = list(
    deNovo = new("MotifList"),
    known = new("MotifList"),
    enrichment = data.frame(),
    target = list(),
    background = list(),
    parameters = list(),
    outdir = NA_character_,
    call = NULL,
    genome = NA_character_,
    annotation = data.frame(),
    version = "0.0.1"
  )
)

#' @param deNovo A [MotifList] of de novo motifs.
#' @param known A [MotifList] of known motifs.
#' @param enrichment Known-motif enrichment data frame.
#' @param target List describing the target sequences/regions.
#' @param background List describing the background sequences/regions.
#' @param parameters Analysis parameters.
#' @param outdir Output directory.
#' @param call The originating call.
#' @param genome Genome label.
#' @param annotation Annotation data frame, if any.
#' @param object A `MotifProfilerResult` object.
#' @param ... Ignored.
#' @rdname MotifProfilerResult-class
#' @export
MotifProfilerResult <- function(deNovo = new("MotifList"),
                                known = new("MotifList"),
                                enrichment = data.frame(),
                                target = list(), background = list(),
                                parameters = list(), outdir = NA_character_,
                                call = NULL, genome = NA_character_,
                                annotation = data.frame()) {
  new("MotifProfilerResult",
      deNovo = deNovo, known = known, enrichment = enrichment,
      target = target, background = background, parameters = parameters,
      outdir = outdir, call = call, genome = genome, annotation = annotation,
      version = "0.0.1")
}

#' Class "MotifProfilerResultList"
#'
#' A named collection of [MotifProfilerResult] objects, returned by
#' [findMotifsGenome()] when several region files are supplied.  Each element
#' is the complete result for one input file and is written to its own
#' sub-directory of `outdir`.
#'
#' @slot results Named list of [MotifProfilerResult] objects.
#' @slot names Sample names, derived from the input file names.
#' @slot files Input BED file paths.
#' @slot outdirs Per-sample output directories.
#' @slot call The originating call.
#' @export
setClass(
  "MotifProfilerResultList",
  slots = c(
    results = "list",
    names = "character",
    files = "character",
    outdirs = "character",
    call = "ANY"
  ),
  prototype = list(
    results = list(),
    names = character(),
    files = character(),
    outdirs = character(),
    call = NULL
  ),
  validity = function(object) {
    if (length(object@results) &&
        !all(vapply(object@results, function(r) is(r, "MotifProfilerResult"),
                    logical(1)))) {
      return("all `results` must be MotifProfilerResult objects")
    }
    if (length(object@names) &&
        length(object@names) != length(object@results)) {
      return("`names` must have one entry per result")
    }
    TRUE
  }
)

#' @param results A list of [MotifProfilerResult] objects.
#' @param names Sample names; defaults to `sample1`, `sample2`, ...
#' @param files Input BED file paths.
#' @param outdirs Per-sample output directories.
#' @param call The originating call.
#' @param object A `MotifProfilerResultList` object.
#' @param x A `MotifProfilerResultList` object.
#' @param i Index (numeric or name).
#' @param j Missing.
#' @param ... Ignored.
#' @rdname MotifProfilerResultList-class
#' @export
MotifProfilerResultList <- function(results = list(), names = NULL,
                                    files = character(),
                                    outdirs = character(), call = NULL) {
  if (!length(names)) names <- sprintf("sample%d", seq_along(results))
  new("MotifProfilerResultList",
      results = results, names = as.character(names),
      files = as.character(files), outdirs = as.character(outdirs),
      call = call)
}

#' @rdname Motif-class
setMethod("show", "Motif", function(object) {
  cat(sprintf("<Motif> %s  [%s]\n", object@name, object@source))
  cat(sprintf("  consensus : %s\n", object@consensus))
  cat(sprintf("  width     : %d\n", object@length))
  cat(sprintf("  logP      : %.3g\n", object@logP))
  cat(sprintf("  fold      : %.2f\n", object@fold))
  cat(sprintf("  sites     : %d target / %d background\n",
              object@targetHits, object@backgroundHits))
  invisible(object)
})

#' @rdname MotifList-class
setMethod("show", "MotifList", function(object) {
  cat(sprintf("<MotifList> %d motifs\n", length(object)))
  for (i in seq_along(object)) {
    m <- object[[i]]
    cat(sprintf("  [%d] %-28s %-12s logP=%.3g fold=%.2f\n",
                i, m@name, m@consensus, m@logP, m@fold))
  }
  invisible(object)
})

#' @rdname MotifProfilerResult-class
setMethod("show", "MotifProfilerResult", function(object) {
  cat("<MotifProfilerResult>\n")
  cat(sprintf("  de novo motifs : %d\n", length(object@deNovo)))
  cat(sprintf("  known motifs   : %d tested, %d enriched (p < 0.05)\n",
              length(object@known),
              sum(object@enrichment$p.value < 0.05, na.rm = TRUE)))
  cat(sprintf("  target seqs    : %d\n", length(object@target$seqs)))
  cat(sprintf("  background seqs: %d\n", length(object@background$seqs)))
  if (!is.na(object@outdir)) cat(sprintf("  output         : %s\n", object@outdir))
  invisible(object)
})

#' @rdname MotifList-class
setMethod("length", "MotifList", function(x) length(x@.Data))

#' @rdname MotifList-class
setMethod("[[", signature(x = "MotifList", i = "ANY", j = "missing"),
          function(x, i, j, ...) {
            if (is.character(i)) i <- match(i, names(x))
            if (length(i) != 1L || is.na(i) || i < 1L || i > length(x@.Data)) {
              return(NULL)
            }
            x@.Data[[i]]
          })

#' @rdname MotifList-class
setMethod("names", "MotifList", function(x) {
  vapply(x@.Data, function(m) m@name, character(1))
})

#' @rdname MotifProfilerResult-class
setMethod("summary", "MotifProfilerResult", function(object, ...) {
  list(
    deNovo = data.frame(
      name = vapply(object@deNovo, function(m) m@name, character(1)),
      consensus = vapply(object@deNovo, function(m) m@consensus, character(1)),
      logP = vapply(object@deNovo, function(m) m@logP, numeric(1)),
      fold = vapply(object@deNovo, function(m) m@fold, numeric(1)),
      stringsAsFactors = FALSE
    ),
    known = object@enrichment
  )
})

#' @rdname MotifProfilerResultList-class
setMethod("show", "MotifProfilerResultList", function(object) {
  cat(sprintf("<MotifProfilerResultList> %d result(s)\n",
              length(object@results)))
  for (i in seq_along(object@results)) {
    r <- object@results[[i]]
    cat(sprintf("  [%d] %-20s de novo=%d known=%d\n",
                i, object@names[i], length(r@deNovo), nrow(r@enrichment)))
    if (!is.na(object@outdirs[i])) cat(sprintf("      %s\n", object@outdirs[i]))
  }
  invisible(object)
})

#' @rdname MotifProfilerResultList-class
setMethod("length", "MotifProfilerResultList",
          function(x) length(x@results))

#' @rdname MotifProfilerResultList-class
setMethod("[[",
          signature(x = "MotifProfilerResultList", i = "ANY", j = "missing"),
          function(x, i, j, ...) {
            if (is.character(i)) i <- match(i, x@names)
            if (length(i) != 1L || is.na(i) || i < 1L ||
                i > length(x@results)) {
              return(NULL)
            }
            x@results[[i]]
          })

#' @rdname MotifProfilerResultList-class
setMethod("names", "MotifProfilerResultList", function(x) x@names)

#' @rdname MotifProfilerResultList-class
setMethod("summary", "MotifProfilerResultList", function(object, ...) {
  out <- lapply(object@results, summary)
  names(out) <- object@names
  out
})

# Apply a per-result extractor and keep the sample names.
.namedResults <- function(x, fun) {
  out <- lapply(x@results, fun)
  names(out) <- x@names
  out
}

#' Extract the PWM of a motif
#' @param x A [Motif] or [MotifList].
#' @param ... Unused.
#' @return A numeric 4 x L matrix.
#' @export
setGeneric("motifPwm", function(x, ...) standardGeneric("motifPwm"))

#' @rdname motifPwm
setMethod("motifPwm", "Motif", function(x, ...) x@pwm)

#' @rdname motifPwm
setMethod("motifPwm", "MotifList", function(x, ...) lapply(x@.Data, motifPwm))

#' Extract the consensus sequence of a motif
#' @param x A [Motif] or [MotifList].
#' @param ... Unused.
#' @return A character vector.
#' @export
setGeneric("motifConsensus", function(x, ...) standardGeneric("motifConsensus"))

#' @rdname motifConsensus
setMethod("motifConsensus", "Motif", function(x, ...) x@consensus)

#' @rdname motifConsensus
setMethod("motifConsensus", "MotifList",
          function(x, ...) vapply(x@.Data, function(m) m@consensus, character(1)))

#' Extract motif sites
#' @param x A [Motif].
#' @param ... Unused.
#' @return A data frame.
#' @export
setGeneric("motifSites", function(x, ...) standardGeneric("motifSites"))

#' @rdname motifSites
setMethod("motifSites", "Motif", function(x, ...) x@sites)

#' Accessors for a MotifProfilerResult
#'
#' These accessors also accept a [MotifProfilerResultList].  In that case
#' `deNovoMotifs()`, `knownMotifs()` and the other slot extractors return a
#' named list with one element per input file, while `enrichmentTable()`
#' row-binds the known-motif tables and adds a `sample` column.
#'
#' @param x A [MotifProfilerResult] or [MotifProfilerResultList].
#' @param ... Unused.
#' @return The requested slot, or a named list of slots for a
#'   [MotifProfilerResultList].
#' @export
deNovoMotifs <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    return(.namedResults(x, function(r) r@deNovo))
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@deNovo
}

#' @rdname deNovoMotifs
#' @export
knownMotifs <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    return(.namedResults(x, function(r) r@known))
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@known
}

#' @rdname deNovoMotifs
#' @export
enrichmentTable <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    tabs <- lapply(seq_along(x@results), function(i) {
      tab <- x@results[[i]]@enrichment
      if (!nrow(tab)) return(NULL)
      tab$sample <- x@names[i]
      tab
    })
    tabs <- Filter(Negate(is.null), tabs)
    if (!length(tabs)) {
      return(data.frame(
        sample = character(), motif = character(), consensus = character(),
        p.value = numeric(), logP = numeric(), fold = numeric(),
        targetHits = integer(), targetPercent = numeric(),
        backgroundHits = integer(), backgroundPercent = numeric(),
        fdr = numeric(), stringsAsFactors = FALSE
      ))
    }
    out <- do.call(rbind, tabs)
    rownames(out) <- NULL
    return(out[, c("sample", setdiff(names(out), "sample")), drop = FALSE])
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@enrichment
}

#' @rdname deNovoMotifs
#' @export
resultList <- function(x, ...) {
  stopifnot(is(x, "MotifProfilerResultList"))
  x@results
}

#' @rdname deNovoMotifs
#' @export
resultSequences <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    return(.namedResults(x, function(r) r@target$seqs))
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@target$seqs
}

#' @rdname deNovoMotifs
#' @export
resultRegions <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    return(.namedResults(x, function(r) r@target$regions))
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@target$regions
}

#' @rdname deNovoMotifs
#' @export
resultBackground <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    return(.namedResults(x, function(r) r@background$seqs))
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@background$seqs
}

#' @rdname deNovoMotifs
#' @export
resultParameters <- function(x, ...) {
  if (is(x, "MotifProfilerResultList")) {
    return(.namedResults(x, function(r) r@parameters))
  }
  stopifnot(is(x, "MotifProfilerResult"))
  x@parameters
}
