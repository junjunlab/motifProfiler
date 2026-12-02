.asPwm <- function(x) {
  if (is(x, "Motif")) return(x@pwm)
  .checkPwm(x)
}

.motifLabel <- function(x) {
  if (is(x, "Motif")) x@name else "Motif"
}

# One-line summary of fold / target / background for plot subtitles.
.motifStats <- function(m, width = 75) {
  if (!is(m, "Motif")) return(NULL)
  parts <- character()
  if (length(m@fold) && is.finite(m@fold) && m@fold > 0) {
    parts <- c(parts, sprintf("Fold = %.2f", m@fold))
  }
  if (length(m@targetTotal) && m@targetTotal > 0) {
    parts <- c(parts, sprintf("Target %d/%d (%.1f%%)",
                              m@targetHits, m@targetTotal,
                              100 * m@targetHits / m@targetTotal))
  } else if (length(m@targetPercent) && is.finite(m@targetPercent)) {
    parts <- c(parts, sprintf("Target %.1f%%", m@targetPercent))
  }
  if (length(m@backgroundTotal) && m@backgroundTotal > 0) {
    parts <- c(parts, sprintf("Background %d/%d (%.1f%%)",
                              m@backgroundHits, m@backgroundTotal,
                              100 * m@backgroundHits / m@backgroundTotal))
  } else if (length(m@backgroundPercent) && is.finite(m@backgroundPercent)) {
    parts <- c(parts, sprintf("Background %.1f%%", m@backgroundPercent))
  }
  if (!length(parts)) return(NULL)
  txt <- paste(parts, collapse = "  |  ")
  paste(strwrap(txt, width = width), collapse = "\n")
}

# Default plot theme: clean axes, no grid, readable subtitle.
.themeMotif <- function(base_size = 12) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "plain"),
      plot.subtitle = ggplot2::element_text(colour = "grey30",
                                            size = base_size * 0.8),
      legend.key = ggplot2::element_blank()
    )
}

#' Plot a motif logo
#'
#' Draws a classic sequence logo from a PWM, with letters stacked and scaled by
#' their information content (bits), matching the HOMER result pages.  When the
#' suggested package `ggseqlogo` is installed it is used for rendering (the
#' default); otherwise a pure-`ggplot2` fallback is drawn.
#'
#' @param motif A [Motif] or a 4 x L PWM matrix.
#' @param title Plot title (defaults to the motif name).
#' @param color Bases are coloured A/green, C/blue, G/orange, T/red.
#' @param method `"bits"` (information content) or `"probability"`.
#' @param stats Show fold, target and background statistics in the subtitle
#'   (default `TRUE`; only available when `motif` is a [Motif]).
#' @param stats_width Wrap width for the statistics subtitle.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plotMotifLogo <- function(motif, title = NULL, color = TRUE,
                          method = c("bits", "probability"),
                          stats = TRUE, stats_width = 75, ...) {
  method <- match.arg(method)
  pwm <- .asPwm(motif)
  L <- ncol(pwm)
  if (!L) stop("Empty PWM", call. = FALSE)
  rna <- isS4(motif) && "rna" %in% slotNames(motif) &&
    isTRUE(tryCatch(motif@rna, error = function(e) FALSE))
  if (rna && nrow(pwm) == 4L) rownames(pwm) <- c("A", "C", "G", "U")
  lab <- title %||% .motifLabel(motif)
  sub <- if (isTRUE(stats)) .motifStats(motif, stats_width) else NULL

  if (requireNamespace("ggseqlogo", quietly = TRUE)) {
    args <- list(data = pwm, method = method,
                 seq_type = if (rna) "rna" else "dna")
    chars <- if (rna) c("A", "C", "G", "U") else c("A", "C", "G", "T")
    args$col_scheme <- ggseqlogo::make_col_scheme(
      chars = chars,
      cols = if (color) c("#00BB00", "#0000EE", "#F9A500", "#DD0000") else rep("grey25", 4)
    )
    p <- suppressWarnings(do.call(ggseqlogo::ggseqlogo, args))
    p <- suppressWarnings(p +
      ggplot2::labs(title = lab, subtitle = sub, x = "position",
                    y = if (method == "bits") "bits" else "probability") +
      .themeMotif() +
      ggplot2::scale_x_continuous(expand = c(0, 0)) +
      ggplot2::theme(plot.margin = grid::unit(c(0, 0, 0, 0), "pt")))
    return(p)
  }
  bases <- if (rna) c("A", "C", "G", "U") else c("A", "C", "G", "T")
  df <- do.call(rbind, lapply(seq_len(L), function(j) {
    p <- pwm[, j]
    info <- 2 + sum(ifelse(p > 0, p * log2(p), 0))
    h <- p * info
    o <- order(h)
    data.frame(pos = j, base = bases[o], height = h[o],
               ymin = c(0, cumsum(h[o]))[seq_along(o)],
               ymax = cumsum(h[o]), stringsAsFactors = FALSE)
  }))
  df$base <- factor(df$base, levels = bases)
  cols <- c(A = "#00BB00", C = "#0000EE", G = "#F9A500", T = "#DD0000",
            U = "#DD0000")[bases]
  p <- ggplot2::ggplot(df) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = pos - 0.5, xmax = pos + 0.5, ymin = ymin, ymax = ymax,
                   fill = base), color = NA, alpha = 0.15
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = pos, y = (ymin + ymax) / 2, label = base,
                   size = height, colour = base),
      fontface = "bold", show.legend = FALSE
    ) +
    ggplot2::scale_size_continuous(range = c(1.5, 9), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_len(L), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = "position", y = "bits", subtitle = sub,
                  title = title %||% .motifLabel(motif)) +
    .themeMotif()
  if (color) {
    p <- p + ggplot2::scale_fill_manual(values = cols, guide = "none") +
      ggplot2::scale_colour_manual(values = cols, guide = "none")
  } else {
    p <- p + ggplot2::scale_fill_manual(values = rep("grey40", 4), guide = "none") +
      ggplot2::scale_colour_manual(values = rep("black", 4), guide = "none")
  }
  p
}

#' Plot a PWM heatmap
#'
#' @param motif A [Motif] or PWM matrix.
#' @param title Plot title.
#' @param stats Show fold, target and background statistics in the subtitle.
#' @param stats_width Wrap width for the statistics subtitle.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plotMotifHeatmap <- function(motif, title = NULL, stats = TRUE,
                             stats_width = 75, ...) {
  pwm <- .asPwm(motif)
  rna <- isS4(motif) && "rna" %in% slotNames(motif) &&
    isTRUE(tryCatch(motif@rna, error = function(e) FALSE))
  bases <- if (rna) c("A", "C", "G", "U") else c("A", "C", "G", "T")
  sub <- if (isTRUE(stats)) .motifStats(motif, stats_width) else NULL
  df <- data.frame(
    position = rep(seq_len(ncol(pwm)), each = 4),
    base = factor(rep(bases, times = ncol(pwm)), levels = bases),
    probability = as.vector(pwm)
  )
  ggplot2::ggplot(df, ggplot2::aes(x = position, y = base, fill = probability)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradientn(colours = c("#f7fbff", "#6baed6", "#08306b"),
                                  limits = c(0, max(0.01, max(df$probability)))) +
    ggplot2::labs(x = "position", y = NULL, subtitle = sub,
                  title = title %||% .motifLabel(motif), fill = "p") +
    .themeMotif()
}

#' Plot known-motif enrichment
#'
#' @param result A [MotifProfilerResult] or an enrichment data frame.
#' @param top Number of motifs to show.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plotMotifEnrichment <- function(result, top = 20, ...) {
  tab <- if (is(result, "MotifProfilerResult")) result@enrichment else result
  if (is.null(tab) || !nrow(tab)) stop("No known-motif enrichment results", call. = FALSE)
  tab <- tab[order(tab$p.value), , drop = FALSE]
  tab <- utils::head(tab, top)
  tab$motif <- factor(tab$motif, levels = rev(tab$motif))
  tab$log2fold <- log2(pmax(tab$fold, 1e-12))
  ggplot2::ggplot(tab, ggplot2::aes(x = motif, y = -log10(pmax(p.value, 1e-300)),
                                    fill = log2fold)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed",
                        colour = "grey40") +
    ggplot2::scale_fill_gradient2(low = "#4575b4", mid = "white",
                                  high = "#d73027", midpoint = 0) +
    ggplot2::labs(x = NULL, y = expression(-log[10]~italic(P)),
                  fill = expression(log[2]~fold), title = "Known motif enrichment") +
    .themeMotif()
}

#' Plot motif sites along sequences
#'
#' @param result A [MotifProfilerResult].
#' @param motif Motif index or name.
#' @param maxSeqs Maximum number of sequences to display.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plotMotifSites <- function(result, motif = 1, maxSeqs = 50, ...) {
  stopifnot(is(result, "MotifProfilerResult"))
  if (is.character(motif)) {
    idx <- which(vapply(result@known, function(m) m@name == motif, logical(1)))
    if (!length(idx)) idx <- which(vapply(result@deNovo, function(m) m@name == motif, logical(1)))
    if (!length(idx)) stop("Motif not found: ", motif, call. = FALSE)
    m <- result@known[[idx[1]]]
  } else {
    m <- result@known[[motif]]
    if (is.null(m)) m <- result@deNovo[[motif]]
  }
  sites <- m@sites
  if (is.null(sites) || !nrow(sites)) stop("No sites stored for this motif", call. = FALSE)
  if (is.null(sites$seqname)) sites$seqname <- paste0("seq", sites$seq)
  if (length(unique(sites$seqname)) > maxSeqs) {
    keep <- names(sort(table(sites$seqname), decreasing = TRUE))[seq_len(maxSeqs)]
    sites <- sites[sites$seqname %in% keep, , drop = FALSE]
  }
  ggplot2::ggplot(sites, ggplot2::aes(x = start, y = seqname,
                                      colour = strand, size = score)) +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::scale_colour_manual(values = c(`+` = "#1f77b4", `-` = "#d62728")) +
    ggplot2::labs(x = "position (bp)", y = NULL, colour = "strand",
                  size = "score", subtitle = .motifStats(m),
                  title = paste(strwrap(paste0(m@name, " (", m@consensus, ")"),
                                        width = 55), collapse = "\n")) +
    .themeMotif() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
}

#' @rdname plotMotifSites
#' @export
plotMotifOccurrences <- plotMotifSites

#' Plot similarity between motifs of equal width
#'
#' @param motifs A [MotifList] or list of [Motif] objects.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plotMotifSimilarity <- function(motifs, ...) {
  if (is(motifs, "MotifProfilerResult")) motifs <- motifs@deNovo
  if (!is(motifs, "MotifList")) motifs <- MotifList(motifs)
  ms <- .motifListData(motifs)
  if (length(ms) < 2L) stop("Need at least two motifs", call. = FALSE)
  widths <- vapply(ms, function(m) m@length, integer(1))
  w <- names(sort(table(widths), decreasing = TRUE))[1]
  ms <- ms[widths == as.integer(w)]
  if (length(ms) < 2L) stop("No two motifs share a width", call. = FALSE)
  mat <- matrix(1, length(ms), length(ms),
                dimnames = list(names(motifs)[widths == as.integer(w)],
                                names(motifs)[widths == as.integer(w)]))
  for (i in seq_along(ms)) for (j in seq_along(ms)) {
    mat[i, j] <- stats::cor(as.vector(ms[[i]]@pwm), as.vector(ms[[j]]@pwm))
  }
  df <- expand.grid(i = rownames(mat), j = colnames(mat), stringsAsFactors = FALSE)
  df$value <- as.vector(mat)
  ggplot2::ggplot(df, ggplot2::aes(x = i, y = j, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#4575b4", mid = "white",
                                  high = "#d73027", midpoint = 0,
                                  limits = c(-1, 1)) +
    ggplot2::labs(x = NULL, y = NULL, fill = "r", title = "Motif similarity") +
    .themeMotif() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Plot target versus background GC content
#'
#' @param result A [MotifProfilerResult].
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plotGCBias <- function(result, ...) {
  stopifnot(is(result, "MotifProfilerResult"))
  tg <- result@target$gc
  bg <- result@background$gc
  df <- rbind(
    data.frame(gc = tg, set = "target", stringsAsFactors = FALSE),
    data.frame(gc = bg, set = "background", stringsAsFactors = FALSE)
  )
  ggplot2::ggplot(df, ggplot2::aes(x = gc, fill = set, colour = set)) +
    ggplot2::geom_density(alpha = 0.3, linewidth = 0.7) +
    ggplot2::scale_fill_manual(values = c(target = "#d62728", background = "#1f77b4")) +
    ggplot2::scale_colour_manual(values = c(target = "#d62728", background = "#1f77b4")) +
    ggplot2::labs(x = "GC content", y = "density", fill = NULL, colour = NULL,
                  title = "Target vs background GC") +
    .themeMotif()
}

#' Plot a set of motif logos in a grid
#'
#' @param motifs A [MotifList] or list of [Motif] objects.
#' @param ncol Number of columns.
#' @param stats_width Wrap width for each panel's statistics subtitle.
#' @param ... Passed to [plotMotifLogo()].
#' @return A `patchwork` object when available, otherwise a list of plots.
#' @export
plotMotifLogos <- function(motifs, ncol = 2, stats_width = 42, ...) {
  if (is(motifs, "MotifProfilerResult")) motifs <- motifs@deNovo
  if (!is(motifs, "MotifList")) motifs <- MotifList(motifs)
  ps <- lapply(.motifListData(motifs), plotMotifLogo,
               stats_width = stats_width, ...)
  if (!length(ps)) stop("No motifs to plot", call. = FALSE)
  if (requireNamespace("patchwork", quietly = TRUE)) {
    return(patchwork::wrap_plots(ps, ncol = ncol))
  }
  ps
}

# Internal: render a motif logo for the HTML reports.
# Prefers SVG (vector, stays sharp when zoomed), falls back to PNG.
# HOMER-style SVG logo, ported from _ref/bin/HomerSVGLogo.pm
.homerSvgLogo <- function(x, rna = FALSE, width = 25, height = 50, bits = TRUE) {
  pwm <- .asPwm(x)
  pwm <- normalizePwm(pwm, pseudo = 0)
  L <- ncol(pwm)
  if (!L) stop("Empty PWM", call. = FALSE)
  alpha <- c("A", "C", "G", if (isTRUE(rna)) "U" else "T")
  cols <- c("#00BB00", "#0000EE", "#F9A500", "#DD0000")
  xw <- c(0.53, 0.59, 0.55, 0.65)
  xo <- c(2, 0, 0, 1)
  if (isTRUE(rna)) xo[4] <- -1.5
  out <- c(sprintf('<svg width="%d" height="%d" preserveAspectRatio="xMinYMin meet" xmlns="http://www.w3.org/2000/svg">', width * L + 20, height),
           sprintf('<g font-family="Arial" font-weight="bold" font-size="66.5">'))
  for (i in seq_len(L)) {
    p <- pwm[, i]
    H <- -sum(ifelse(p > 0, p * log2(p), 0))
    h <- if (isTRUE(bits)) p * (2 - H) / 2 else p
    o <- order(h)
    cur <- height - 1
    for (j in o) {
      out <- c(out, sprintf(
        '<text fill="%s" x="0" y="0" transform="matrix(%s,0,0,%.4f,%d,%d)">%s</text>',
        cols[j], format(xw[j], nsmall = 2), h[j],
        as.integer((i - 1) * width + xo[j]), as.integer(round(cur)), alpha[j]))
      cur <- cur - h[j] * height
    }
  }
  out <- c(out, '</g>', '</svg>')
  out
}

.writeMotifLogoFile <- function(motif, stem, height = 0.95, dpi = 130) {
  rna <- isS4(motif) && "rna" %in% slotNames(motif) &&
    isTRUE(tryCatch(motif@rna, error = function(e) FALSE))
  f <- paste0(stem, ".svg")
  ok <- tryCatch({
    writeLines(.homerSvgLogo(motif, rna = rna, bits = TRUE), f, useBytes = TRUE)
    file.exists(f) && file.info(f)$size > 0
  }, error = function(e) FALSE)
  if (isTRUE(ok)) return(f)

  p <- plotMotifLogo(motif, title = "", stats = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = grid::unit(c(0, 0, 0, 0), "pt"))
  w <- max(1.0, 0.5 + 0.23 * motif@length)
  f <- paste0(stem, ".png")
  ggplot2::ggsave(filename = f, plot = p, width = w, height = height,
                  dpi = dpi, bg = "white")
  f
}
