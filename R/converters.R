#' @export
as.data.frame.Motif <- function(x, row.names = NULL, optional = FALSE, ...) {
  pwm <- x@pwm
  data.frame(
    position = seq_len(ncol(pwm)),
    A = pwm[1, ], C = pwm[2, ], G = pwm[3, ], T = pwm[4, ],
    stringsAsFactors = FALSE
  )
}

#' @export
as.matrix.Motif <- function(x, ...) x@pwm

#' Convert a motif to a universalmotif object
#'
#' Requires the `universalmotif` package.
#'
#' @param motif A [Motif].
#' @param ... Passed to [universalmotif::create_motif()].
#' @return A `universalmotif` object.
#' @export
as_universalmotif <- function(motif, ...) {
  if (!requireNamespace("universalmotif", quietly = TRUE)) {
    stop("Package 'universalmotif' is required", call. = FALSE)
  }
  stopifnot(is(motif, "Motif"))
  universalmotif::create_motif(
    motif@pwm, name = motif@name, alphabet = "DNA", type = "PWM", ...
  )
}

#' Convert a motif to a matrix for ggseqlogo
#'
#' @param motif A [Motif] or PWM matrix.
#' @param ... Unused.
#' @return A 4 x L matrix with rows A, C, G, T.
#' @export
as_ggseqlogo <- function(motif, ...) {
  if (is(motif, "Motif")) return(motif@pwm)
  .checkPwm(motif)
}

#' Tabulate motifs
#'
#' @param motifs A [MotifList], a [MotifProfilerResult], or a
#'   [MotifProfilerResultList].
#' @param ... Unused.
#' @return A data frame with one row per motif.  For a
#'   [MotifProfilerResultList] the tables are row-bound and a `sample` column
#'   identifies the input.
#' @export
motifTable <- function(motifs, ...) {
  if (is(motifs, "MotifProfilerResultList")) {
    tabs <- lapply(seq_along(motifs@results), function(i) {
      tab <- motifTable(motifs@results[[i]])
      tab$sample <- motifs@names[i]
      tab
    })
    if (!length(tabs)) {
      return(data.frame(
        sample = character(), source = character(), name = character(),
        consensus = character(), logP = numeric(), fold = numeric(),
        stringsAsFactors = FALSE
      ))
    }
    out <- do.call(rbind, tabs)
    rownames(out) <- NULL
    return(out[, c("sample", setdiff(names(out), "sample")), drop = FALSE])
  }
  if (is(motifs, "MotifProfilerResult")) {
    dn <- motifs@deNovo
    kn <- motifs@enrichment
    dnTab <- data.frame(
      source = rep("de novo", length(dn)),
      name = vapply(dn, function(m) m@name, character(1)),
      consensus = vapply(dn, function(m) m@consensus, character(1)),
      logP = vapply(dn, function(m) m@logP, numeric(1)),
      fold = vapply(dn, function(m) m@fold, numeric(1)),
      stringsAsFactors = FALSE
    )
    knTab <- data.frame(
      source = rep("known", nrow(kn)),
      name = kn$motif,
      consensus = kn$consensus,
      logP = kn$logP,
      fold = kn$fold,
      stringsAsFactors = FALSE
    )
    return(rbind(dnTab, knTab))
  }
  if (!is(motifs, "MotifList")) motifs <- MotifList(motifs)
  data.frame(
    name = vapply(motifs, function(m) m@name, character(1)),
    consensus = vapply(motifs, function(m) m@consensus, character(1)),
    length = vapply(motifs, function(m) m@length, integer(1)),
    logP = vapply(motifs, function(m) m@logP, numeric(1)),
    fold = vapply(motifs, function(m) m@fold, numeric(1)),
    targetHits = vapply(motifs, function(m) m@targetHits, integer(1)),
    backgroundHits = vapply(motifs, function(m) m@backgroundHits, integer(1)),
    stringsAsFactors = FALSE
  )
}
