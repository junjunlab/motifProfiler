`%||%` <- function(x, y) if (is.null(x)) y else x

.motifMsg <- function(..., verbose = TRUE) {
  if (isTRUE(verbose)) message(...)
  invisible(NULL)
}

.isInstalled <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

.checkPwm <- function(pwm) {
  pwm <- as.matrix(pwm)
  storage.mode(pwm) <- "double"
  if (nrow(pwm) != 4L) stop("PWM must have 4 rows (A, C, G, T)", call. = FALSE)
  if (is.null(rownames(pwm))) rownames(pwm) <- c("A", "C", "G", "T")
  rn <- toupper(rownames(pwm))
  if (!all(c("A", "C", "G", "T") %in% rn)) {
    stop("PWM row names must be A, C, G, T", call. = FALSE)
  }
  pwm <- pwm[match(c("A", "C", "G", "T"), rn), , drop = FALSE]
  if (any(pwm < 0)) stop("PWM entries must be non-negative", call. = FALSE)
  pwm
}

#' Normalise PWM columns
#' @param pwm A 4 x L matrix.
#' @param pseudo Pseudocount added to each cell before normalisation.
#' @return A column-normalised matrix.
#' @export
normalizePwm <- function(pwm, pseudo = 0) {
  pwm <- .checkPwm(pwm)
  pwm <- pwm + pseudo
  for (j in seq_len(ncol(pwm))) {
    s <- sum(pwm[, j])
    if (s > 0) pwm[, j] <- pwm[, j] / s
  }
  pwm
}

#' Consensus sequence from a PWM
#' @param pwm A 4 x L matrix.
#' @param iupacThreshold Probability difference below which a position is
#'   reported with an IUPAC ambiguity code.
#' @return A length-one character vector.
#' @export
consensusFromPwm <- function(pwm, iupacThreshold = 0.15) {
  pwm <- .checkPwm(pwm)
  if (ncol(pwm) == 0L) return("")
  paste(cpp_consensus(pwm, iupacThreshold), collapse = "")
}

#' Information content of a PWM
#' @param pwm A 4 x L matrix.
#' @return Total information content in bits.
#' @export
pwmInfo <- function(pwm) {
  pwm <- .checkPwm(pwm)
  if (ncol(pwm) == 0L) return(0)
  cpp_pwm_info(pwm)
}

#' Reverse complement of DNA sequences
#' @param x A character vector, `DNAStringSet`, or [Biostrings::DNAStringSet].
#' @return A character vector of reverse complements.
#' @export
revcomp <- function(x) {
  if (inherits(x, "DNAStringSet")) x <- as.character(x)
  x <- as.character(x)
  subs <- c(A = "T", C = "G", G = "C", T = "A", U = "A", N = "N",
            a = "t", c = "g", g = "c", t = "a", u = "a", n = "n",
            R = "Y", Y = "R", S = "S", W = "W", K = "M", M = "K",
            B = "V", V = "B", D = "H", H = "D")
  vapply(strsplit(x, "", fixed = TRUE), function(chars) {
    chars <- rev(chars)
    out <- subs[chars]
    out[is.na(out)] <- "N"
    paste(out, collapse = "")
  }, character(1))
}

#' GC content of sequences
#' @param seqs A character vector of DNA sequences.
#' @return A numeric vector in `[0, 1]`.
#' @export
seqGC <- function(seqs) {
  seqs <- as.character(seqs)
  n <- nchar(seqs)
  gc <- nchar(gsub("[^GCgc]", "", seqs))
  ifelse(n > 0, gc / n, NA_real_)
}

#' Read sequences from a FASTA file
#' @param file Path to a FASTA file.
#' @return A named character vector of uppercase sequences.
#' @export
readFasta <- function(file) {
  if (!file.exists(file)) stop("FASTA file not found: ", file, call. = FALSE)
  x <- Biostrings::readDNAStringSet(file, format = "fasta")
  s <- as.character(x)
  names(s) <- names(x)
  s
}

#' Write sequences to a FASTA file
#' @param seqs Named character vector or `DNAStringSet`.
#' @param file Output path.
#' @param width Line width.
#' @return Invisibly, `file`.
#' @export
writeFasta <- function(seqs, file, width = 60) {
  if (inherits(seqs, "DNAStringSet")) {
    Biostrings::writeXStringSet(seqs, file, width = width)
    return(invisible(file))
  }
  seqs <- as.character(seqs)
  nm <- names(seqs) %||% paste0("seq", seq_along(seqs))
  con <- file(file, "w")
  on.exit(close(con), add = TRUE)
  for (i in seq_along(seqs)) {
    writeLines(paste0(">", nm[i]), con)
    s <- seqs[i]
    starts <- seq(1, nchar(s), by = width)
    for (st in starts) {
      writeLines(substr(s, st, min(st + width - 1L, nchar(s))), con)
    }
  }
  invisible(file)
}

.seqNames <- function(seqs) {
  nm <- names(seqs)
  if (is.null(nm) || any(!nzchar(nm))) nm <- paste0("seq", seq_along(seqs))
  nm
}

# Turn any sequence input into a plain named character vector.
.asSeqVector <- function(x, what = "sequences") {
  if (inherits(x, "DNAStringSet")) {
    s <- as.character(x)
    names(s) <- names(x)
    return(s)
  }
  if (is.character(x) && length(x) == 1L && file.exists(x)) {
    return(readFasta(x))
  }
  x <- as.character(x)
  if (is.null(names(x))) names(x) <- paste0("seq", seq_along(x))
  x
}

.safeName <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x[!nzchar(x)] <- "motif"
  x
}
