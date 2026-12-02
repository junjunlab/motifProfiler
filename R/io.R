#' Read a BED file
#'
#' BED coordinates are 0-based and half-open.  The returned data frame uses
#' 1-based inclusive coordinates, matching `GRanges` and HOMER's internal
#' representation.
#'
#' @param file Path to a BED file, optionally gzip-compressed (`.bed.gz`).
#' @param ... Additional arguments passed to [utils::read.delim()].
#' @return A data frame with columns `seqnames`, `start`, `end`, `name`,
#'   `score`, `strand` and any extra BED columns.
#' @export
readBED <- function(file, ...) {
  if (!file.exists(file)) stop("BED file not found: ", file, call. = FALSE)
  if (grepl("\\.gz$", file, ignore.case = TRUE)) {
    con <- gzfile(file, "rt")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, warn = FALSE)
  } else {
    lines <- readLines(file, warn = FALSE)
  }
  lines <- lines[nzchar(lines) & !grepl("^(#|track|browser)", lines)]
  if (!length(lines)) stop("BED file is empty: ", file, call. = FALSE)
  header <- NULL
  first <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  if (length(first) >= 3L &&
      grepl("^(chrom|chr)$", first[1], ignore.case = TRUE) &&
      grepl("^start", first[2], ignore.case = TRUE) &&
      grepl("^end", first[3], ignore.case = TRUE)) {
    header <- first
    lines <- lines[-1]
  }
  fields <- strsplit(lines, "\t", fixed = TRUE)
  ncol <- max(lengths(fields))
  if (ncol < 3L) stop("BED file needs at least 3 columns", call. = FALSE)
  mat <- matrix("", nrow = length(fields), ncol = ncol)
  for (i in seq_along(fields)) {
    mat[i, seq_along(fields[[i]])] <- fields[[i]]
  }
  if (!is.null(header) && ncol == length(header) + 1L &&
      all(grepl("^[0-9]+$", mat[, 1])) && any(grepl("^chr", mat[, 2]))) {
    mat <- mat[, -1, drop = FALSE]
    ncol <- ncol - 1L
  }
  cn <- if (!is.null(header) && length(header) >= 3L) {
    header
  } else {
    c("chrom", "chromStart", "chromEnd", "name", "score", "strand",
      paste0("V", 7:max(3, ncol)))
  }
  if (length(cn) < ncol) cn <- c(cn, paste0("V", (length(cn) + 1):ncol))
  colnames(mat) <- cn[seq_len(ncol)]
  out <- data.frame(
    seqnames = mat[, 1],
    start = as.integer(mat[, 2]) + 1L,
    end = as.integer(mat[, 3]),
    name = if (ncol >= 4L) mat[, 4] else paste0("region", seq_len(nrow(mat))),
    score = if (ncol >= 5L) suppressWarnings(as.numeric(mat[, 5])) else 0,
    strand = if (ncol >= 6L) mat[, 6] else "*",
    stringsAsFactors = FALSE
  )
  out$strand[!out$strand %in% c("+", "-")] <- "*"
  if (ncol > 6L) {
    extra <- as.data.frame(mat[, 7:ncol, drop = FALSE], stringsAsFactors = FALSE)
    out <- cbind(out, extra)
  }
  out
}

.gtfAttr <- function(x, key) {
  pat <- paste0("(?:^|;)\\s*", key, "\\s+\"([^\"]*)\"")
  out <- rep(NA_character_, length(x))
  for (i in seq_along(x)) {
    g <- regmatches(x[i], regexec(pat, x[i], perl = TRUE))[[1]]
    if (length(g) >= 2L) out[i] <- g[2L]
  }
  out
}

.gffAttr <- function(x, key) {
  pat <- paste0("(?:^|;)\\s*", key, "=([^;]*)")
  out <- rep(NA_character_, length(x))
  for (i in seq_along(x)) {
    g <- regmatches(x[i], regexec(pat, x[i], perl = TRUE))[[1]]
    if (length(g) >= 2L) out[i] <- g[2L]
  }
  out
}

#' Read a GTF or GFF annotation file
#'
#' @param file Path to a GTF/GFF file.
#' @param format One of `"auto"`, `"gtf"`, `"gff"`.
#' @param ... Unused.
#' @return A data frame with columns `seqnames`, `start`, `end`, `strand`,
#'   `feature`, `gene_id`, `transcript_id`, `gene_name`, `gene_biotype`,
#'   `source`, `score`, `frame`, `attributes`.
#' @export
readGFF <- function(file, format = c("auto", "gtf", "gff"), ...) {
  format <- match.arg(format)
  if (!file.exists(file)) stop("Annotation file not found: ", file, call. = FALSE)
  lines <- readLines(file, warn = FALSE)
  fasta_start <- which(grepl("^##FASTA", lines))
  if (length(fasta_start)) lines <- lines[seq_len(fasta_start[1] - 1L)]
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (!length(lines)) stop("No features in annotation file", call. = FALSE)
  fields <- strsplit(lines, "\t", fixed = TRUE)
  keep <- lengths(fields) >= 9L
  if (!all(keep)) {
    lines <- lines[keep]
    fields <- fields[keep]
  }
  mat <- do.call(rbind, lapply(fields, function(z) z[1:9]))
  if (format == "auto") {
    a <- mat[, 9]
    format <- if (any(grepl("gene_id\\s+\"", a[seq_len(min(100, length(a)))]))) {
      "gtf"
    } else {
      "gff"
    }
  }
  getAttr <- if (format == "gtf") .gtfAttr else .gffAttr
  attrs <- mat[, 9]
  out <- data.frame(
    seqnames = mat[, 1],
    start = as.integer(mat[, 4]),
    end = as.integer(mat[, 5]),
    strand = mat[, 7],
    feature = mat[, 3],
    gene_id = getAttr(attrs, "gene_id"),
    transcript_id = getAttr(attrs, "transcript_id"),
    gene_name = getAttr(attrs, "gene_name"),
    gene_biotype = getAttr(attrs, "gene_biotype"),
    source = mat[, 2],
    score = suppressWarnings(as.numeric(mat[, 6])),
    frame = mat[, 8],
    attributes = attrs,
    stringsAsFactors = FALSE
  )
  # Fallbacks used by GFF3 and by GTF files without gene_id.
  id <- getAttr(attrs, "ID")
  parent <- getAttr(attrs, "Parent")
  name <- getAttr(attrs, "Name")
  out$gene_id[is.na(out$gene_id)] <- id[is.na(out$gene_id)]
  out$transcript_id[is.na(out$transcript_id)] <- parent[is.na(out$transcript_id)]
  out$gene_name[is.na(out$gene_name)] <- name[is.na(out$gene_name)]
  out$gene_id[is.na(out$gene_id)] <- out$transcript_id[is.na(out$gene_id)]
  out$gene_name[is.na(out$gene_name)] <- out$gene_id[is.na(out$gene_name)]
  out$strand[!out$strand %in% c("+", "-")] <- "*"
  out$start[out$start < 1L] <- 1L
  out <- out[out$end >= out$start, , drop = FALSE]
  out
}

#' Build promoter regions from an annotation
#'
#' @param annotation A data frame from [readGFF()], or a path to a GTF/GFF file.
#' @param upstream Bases upstream of the TSS (positive number).
#' @param downstream Bases downstream of the TSS (positive number).
#' @param feature Which feature type to use: `"gene"`, `"transcript"`, or
#'   `"auto"` (genes when present, otherwise transcripts).
#' @param genes Optional vector of gene IDs or gene names to keep.
#' @return A `GRanges` object with `name`, `gene_id`, and `gene_name` metadata
#'   columns.
#' @export
promotersFromGff <- function(annotation, upstream = 300, downstream = 50,
                             feature = c("auto", "gene", "transcript"),
                             genes = NULL) {
  feature <- match.arg(feature)
  if (is.character(annotation) && length(annotation) == 1L) {
    annotation <- readGFF(annotation)
  }
  stopifnot(is.data.frame(annotation))
  if (feature == "auto") {
    feature <- if (any(annotation$feature == "gene")) "gene" else "transcript"
  }
  ann <- annotation[annotation$feature == feature, , drop = FALSE]
  if (!nrow(ann)) {
    ann <- annotation[annotation$feature %in% c("gene", "transcript"), , drop = FALSE]
  }
  if (!nrow(ann)) stop("No gene/transcript features in annotation", call. = FALSE)
  if (!is.null(genes)) {
    ann <- ann[ann$gene_id %in% genes | ann$gene_name %in% genes, , drop = FALSE]
    if (!nrow(ann)) stop("None of the requested genes were found", call. = FALSE)
  }
  plus <- ann$strand != "-"
  tss <- ifelse(plus, ann$start, ann$end)
  start <- ifelse(plus, tss - upstream, tss - downstream + 1L)
  end <- ifelse(plus, tss + downstream - 1L, tss + upstream)
  start[start < 1L] <- 1L
  df <- data.frame(
    seqnames = ann$seqnames,
    start = as.integer(start),
    end = as.integer(end),
    strand = ifelse(plus, "+", "-"),
    name = ifelse(is.na(ann$gene_name), ann$gene_id, ann$gene_name),
    gene_id = ann$gene_id,
    stringsAsFactors = FALSE
  )
  gr <- asRegions(df)
  gr$gene_id <- df$gene_id
  gr$gene_name <- df$name
  gr
}

#' Convert input to genomic regions
#'
#' @param x A `GRanges`, a BED/GTF/GFF path, or a data frame with columns
#'   `seqnames`, `start`, `end` (1-based inclusive).
#' @param ... Unused.
#' @return A `GRanges` object.
#' @export
asRegions <- function(x, ...) {
  if (is(x, "GRanges")) return(x)
  if (is.character(x) && length(x) == 1L) {
    ext <- tolower(tools::file_ext(x))
    if (ext %in% c("gtf", "gff", "gff3")) {
      ann <- readGFF(x)
      df <- ann[ann$feature %in% c("gene", "transcript"), , drop = FALSE]
      if (!nrow(df)) df <- ann
      x <- data.frame(seqnames = df$seqnames, start = df$start, end = df$end,
                      strand = df$strand,
                      name = ifelse(is.na(df$gene_name), df$gene_id, df$gene_name),
                      stringsAsFactors = FALSE)
    } else {
      x <- readBED(x)
    }
  }
  if (is.data.frame(x)) {
    need <- c("seqnames", "start", "end")
    if (!all(need %in% names(x))) {
      stop("Regions need columns: ", paste(need, collapse = ", "), call. = FALSE)
    }
    gr <- GenomicRanges::GRanges(
      seqnames = x$seqnames,
      ranges = IRanges::IRanges(start = as.integer(x$start),
                                end = as.integer(x$end)),
      strand = if ("strand" %in% names(x)) x$strand else "*"
    )
    if ("name" %in% names(x)) gr$name <- x$name
    if ("score" %in% names(x)) gr$score <- x$score
    return(gr)
  }
  stop("Cannot convert object of class ", class(x)[1], " to regions", call. = FALSE)
}

.resizeRegions <- function(regions, size) {
  if (is.character(size) && length(size) == 1L && size == "given") return(regions)
  if (!is.numeric(size) || !length(size) %in% c(1L, 2L)) {
    stop("`size` must be a single number, two numbers, or \"given\"", call. = FALSE)
  }
  center <- floor((GenomicRanges::start(regions) + GenomicRanges::end(regions)) / 2)
  if (length(size) == 1L) {
    st <- center - floor(size / 2)
    en <- st + size - 1L
  } else {
    st <- center + size[1]
    en <- center + size[2]
  }
  st[st < 1L] <- 1L
  GenomicRanges::GRanges(
    seqnames = GenomicRanges::seqnames(regions),
    ranges = IRanges::IRanges(start = st, end = en),
    strand = GenomicRanges::strand(regions),
    name = if (!is.null(regions$name)) regions$name else NULL
  )
}

# Split a large (optionally gzipped) FASTA into chromosome-complete parts so
# that Windows/htslib never has to seek past the 2 GB file-offset limit.
# Returns the part paths; results are cached next to the user cache dir.
.splitGenomeFasta <- function(path, max_part_bytes = 1.5e9,
                              cache_dir = NULL, verbose = TRUE) {
  if (is.null(cache_dir)) {
    cache_dir <- getOption("motifProfiler.cache", NULL)
  }
  if (is.null(cache_dir)) {
    cache_dir <- file.path(tools::R_user_dir("motifProfiler", "cache"), "genomes")
  }
  ok <- suppressWarnings(dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE))
  if (!ok && !dir.exists(cache_dir)) cache_dir <- file.path(tempdir(), "motifProfiler-genomes")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  info <- file.info(path)
  key <- paste0(gsub("[^A-Za-z0-9._-]+", "_", basename(path)), "_",
                format(info$size, scientific = FALSE))
  dest <- file.path(cache_dir, key)
  manifest <- file.path(dest, "parts.rds")
  if (file.exists(manifest)) {
    parts <- readRDS(manifest)
    if (length(parts) && all(file.exists(parts))) return(parts)
  }
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  # gzip input: use the C++ streaming splitter (zlib), which is much faster
  # than line-by-line readLines/writeLines for multi-GB genomes.
  if (grepl("\\.gz$", path, ignore.case = TRUE) &&
      exists("cpp_split_fasta_gz", mode = "function")) {
    res <- tryCatch(
      cpp_split_fasta_gz(normalizePath(path, mustWork = TRUE),
                         normalizePath(dest, mustWork = TRUE),
                         as.numeric(max_part_bytes), isTRUE(verbose)),
      error = function(e) NULL)
    if (!is.null(res) && length(res$parts)) {
      part_paths <- as.character(res$parts)
      for (p in part_paths) {
        if (!file.exists(paste0(p, ".fai"))) Rsamtools::indexFa(p)
      }
      saveRDS(part_paths, manifest)
      if (isTRUE(verbose)) {
        message(sprintf("Split %s into %d FASTA part(s) under %s",
                        basename(path), length(part_paths), dest))
      }
      return(part_paths)
    }
    unlink(file.path(dest, "part*.fa"))
  }

  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, open = "rb")
  } else {
    file(path, open = "rb")
  }
  on.exit(close(con), add = TRUE)

  part_paths <- character()
  out <- NULL
  out_bytes <- 0
  part_no <- 1L
  header <- NULL
  seq_chunks <- list()

  flush_chr <- function() {
    if (is.null(header)) return(invisible(NULL))
    seqs <- unlist(seq_chunks, use.names = FALSE)
    bytes <- nchar(header, type = "bytes") + 1L +
      sum(nchar(seqs, type = "bytes")) + length(seqs)
    if (is.null(out) || (out_bytes > 0 && out_bytes + bytes > max_part_bytes)) {
      if (!is.null(out)) close(out)
      out <<- file(file.path(dest, sprintf("part%d.fa", part_no)), open = "wb")
      part_paths <<- c(part_paths, file.path(dest, sprintf("part%d.fa", part_no)))
      part_no <<- part_no + 1L
      out_bytes <<- 0
    }
    writeLines(c(header, seqs), out, useBytes = TRUE)
    out_bytes <<- out_bytes + bytes
    header <<- NULL
    seq_chunks <<- list()
    invisible(NULL)
  }

  repeat {
    lines <- readLines(con, n = 500000L, warn = FALSE)
    if (!length(lines)) break
    is_header <- startsWith(lines, ">")
    idx <- which(is_header)
    if (!length(idx)) {
      seq_chunks[[length(seq_chunks) + 1L]] <- lines
      next
    }
    if (idx[1] > 1L) seq_chunks[[length(seq_chunks) + 1L]] <- lines[seq_len(idx[1] - 1L)]
    for (k in seq_along(idx)) {
      flush_chr()
      end <- if (k < length(idx)) idx[k + 1L] - 1L else length(lines)
      header <- lines[idx[k]]
      if (end > idx[k]) seq_chunks[[1L]] <- lines[(idx[k] + 1L):end]
    }
  }
  flush_chr()
  if (!is.null(out)) close(out)
  if (!length(part_paths)) stop("No sequences found in FASTA: ", path, call. = FALSE)

  for (p in part_paths) {
    if (!file.exists(paste0(p, ".fai"))) Rsamtools::indexFa(p)
  }
  saveRDS(part_paths, manifest)
  if (isTRUE(verbose)) {
    message(sprintf("Split %s into %d FASTA part(s) under %s",
                    basename(path), length(part_paths), dest))
  }
  part_paths
}

#' Genome reference
#'
#' @param genome A FASTA path, a character vector of FASTA paths (for genomes
#'   split into several files), a named character vector, a `DNAStringSet`, a
#'   `BSgenome` object (e.g. `BSgenome.Hsapiens.UCSC.hg38`), or a `GenomeRef`.
#' @param auto_split Logical; split a gzipped or >1.5 GB FASTA by chromosome
#'   into cache parts automatically (default `TRUE`).
#' @param cache_dir Directory for split FASTA parts.  Defaults to
#'   `getOption("motifProfiler.cache")` or the package user cache.
#' @param ... Unused.
#' @return A `GenomeRef` list with `seqs` (in-memory), `fa` (indexed FASTA), or
#'   `bsgenome` (a `BSgenome` object), plus `seqinfo`.
#' @export

genomeRef <- function(genome, auto_split = TRUE, cache_dir = NULL, ...) {
  if (inherits(genome, "GenomeRef")) return(genome)
  if (inherits(genome, "BSgenome")) {
    si <- GenomeInfoDb::seqinfo(genome)
    return(structure(list(path = NULL, fa = NULL, bsgenome = genome,
                          seqs = NULL, seqinfo = si),
                     class = "GenomeRef"))
  }
  if (is.character(genome) && length(genome) > 1L &&
      all(file.exists(genome)) &&
      all(grepl("\\.(fa|fasta|fna|fa\\.gz|fasta\\.gz)$", genome,
                ignore.case = TRUE))) {
    fas <- lapply(genome, function(f) {
      fai <- paste0(f, ".fai")
      if (!file.exists(fai)) {
        if (grepl("\\.gz$", f)) {
          stop("A bgzip-compressed FASTA with an existing .fai is required",
               call. = FALSE)
        }
        Rsamtools::indexFa(f)
      }
      Rsamtools::FaFile(f)
    })
    si_list <- lapply(fas, Rsamtools::seqinfo)
    all_names <- unlist(lapply(si_list, names), use.names = FALSE)
    all_lens <- unlist(lapply(si_list, GenomeInfoDb::seqlengths),
                       use.names = FALSE)
    genomes <- unique(unlist(lapply(si_list, function(s) {
      as.character(GenomeInfoDb::genome(s))
    }), use.names = FALSE))
    genomes <- genomes[!is.na(genomes) & nzchar(genomes)]
    si <- GenomeInfoDb::Seqinfo(
      seqnames = all_names,
      seqlengths = all_lens,
      genome = if (length(genomes)) genomes[[1L]] else "custom"
    )
    if (anyDuplicated(all_names)) {
      stop("Duplicate sequence names across the FASTA files", call. = FALSE)
    }
    chr_file <- stats::setNames(
      rep(seq_along(fas), vapply(si_list, length, 0L)),
      all_names
    )
    return(structure(list(path = genome, fa = fas, chrFile = chr_file,
                          seqs = NULL, seqinfo = si),
                     class = "GenomeRef"))
  }
  if (is.character(genome) && length(genome) == 1L && file.exists(genome) &&
      grepl("\\.(fa|fasta|fna|fa\\.gz|fasta\\.gz)$", genome, ignore.case = TRUE)) {
    gz <- grepl("\\.gz$", genome, ignore.case = TRUE)
    if (isTRUE(auto_split) && (gz || file.info(genome)$size > 1.5e9)) {
      parts <- .splitGenomeFasta(genome, cache_dir = cache_dir,
                                 verbose = isTRUE(getOption("motifProfiler.verbose", FALSE)))
      return(genomeRef(parts, auto_split = FALSE))
    }
    fai <- paste0(genome, ".fai")
    if (!file.exists(fai)) {
      if (gz) {
        stop("A bgzip-compressed FASTA with an existing .fai is required", call. = FALSE)
      }
      Rsamtools::indexFa(genome)
    }
    fa <- Rsamtools::FaFile(genome)
    si <- Rsamtools::seqinfo(fa)
    return(structure(list(path = genome, fa = fa, seqs = NULL, seqinfo = si),
                     class = "GenomeRef"))
  }
  seqs <- .asSeqVector(genome, "genome")
  si <- GenomeInfoDb::Seqinfo(
    seqnames = names(seqs),
    seqlengths = nchar(seqs),
    genome = "custom"
  )
  structure(list(path = NULL, fa = NULL, seqs = seqs, seqinfo = si),
            class = "GenomeRef")
}

#' @export
print.GenomeRef <- function(x, ...) {
  src <- if (length(x$path) > 1L) {
    paste0(length(x$path), " FASTA files")
  } else if (!is.null(x$path)) {
    x$path
  } else if (!is.null(x$bsgenome)) {
    paste0("BSgenome ", methods::slot(x$bsgenome, "pkgname"))
  } else {
    "in-memory"
  }
  cat("<GenomeRef>", src, "\n")
  cat("  sequences:", length(x$seqinfo), "\n")
  invisible(x)
}

.chrLengths <- function(ref) {
  stats::setNames(GenomeInfoDb::seqlengths(ref$seqinfo),
                  GenomeInfoDb::seqnames(ref$seqinfo))
}

#' Extract genomic sequences for regions
#'
#' @param genome A `GenomeRef`, FASTA path, or sequence vector.
#' @param regions A `GRanges` object.
#' @param orient If `TRUE`, reverse-complement regions on the minus strand.
#' @return A named character vector.
#' @export
extractSequences <- function(genome, regions, orient = FALSE) {
  ref <- genomeRef(genome)
  regions <- asRegions(regions)
  lens <- .chrLengths(ref)
  si <- ref$seqinfo
  # Clamp to chromosome bounds before attaching seqinfo, otherwise the
  # GenomicRanges validity check warns about out-of-bound ranges.
  chrlen <- lens[as.character(GenomicRanges::seqnames(regions))]
  if (anyNA(chrlen)) {
    missing_chr <- unique(as.character(GenomicRanges::seqnames(regions))[is.na(chrlen)])
    stop("Some regions are on sequences absent from the genome: ",
         paste(missing_chr, collapse = ", "), call. = FALSE)
  }
  GenomicRanges::start(regions) <- pmax(1L, GenomicRanges::start(regions))
  GenomicRanges::end(regions) <- pmin(GenomicRanges::end(regions), chrlen)
  keep <- GenomicRanges::start(regions) <= GenomicRanges::end(regions)
  regions <- regions[keep]
  if (!length(regions)) stop("No regions overlap the genome", call. = FALSE)
  GenomeInfoDb::seqlevels(regions) <- names(si)
  GenomeInfoDb::seqinfo(regions) <- si
  if (!is.null(ref$bsgenome)) {
    seqs <- as.character(Biostrings::getSeq(ref$bsgenome, regions))
  } else if (!is.null(ref$chrFile)) {
    idx <- unname(ref$chrFile[as.character(GenomicRanges::seqnames(regions))])
    if (anyNA(idx)) {
      stop("Some regions are not present in the FASTA files", call. = FALSE)
    }
    seqs <- character(length(regions))
    for (j in sort(unique(idx))) {
      sel <- which(idx == j)
      seqs[sel] <- as.character(Rsamtools::scanFa(ref$fa[[j]], regions[sel]))
    }
  } else if (is.null(ref$seqs)) {
    seqs <- as.character(Rsamtools::scanFa(ref$fa, regions))
  } else {
    ds <- Biostrings::DNAStringSet(ref$seqs)
    GenomeInfoDb::seqinfo(ds) <- ref$seqinfo
    seqs <- as.character(Biostrings::getSeq(ds, regions))
  }
  names(seqs) <- regions$name %||% paste0("seq", seq_along(seqs))
  if (orient) {
    minus <- as.character(GenomicRanges::strand(regions)) == "-"
    if (any(minus)) seqs[minus] <- revcomp(seqs[minus])
  }
  seqs
}

#' Sample random genomic regions
#'
#' @param genome A `GenomeRef`, FASTA path, or sequence vector.
#' @param n Number of regions.
#' @param width Region width in bp.
#' @param gc Optional target GC values; when supplied, candidates are accepted
#'   until their GC content falls within the range of `gc`.
#' @param exclude Optional `GRanges` to avoid (target regions).
#' @param maxTries Maximum sampling attempts.
#' @param seed Random seed.
#' @return A `GRanges` object.
#' @export
sampleGenomeRegions <- function(genome, n, width, gc = NULL, exclude = NULL,
                                maxTries = 100, seed = 1) {
  ref <- genomeRef(genome)
  lens <- .chrLengths(ref)
  lens <- lens[lens >= width]
  if (!length(lens)) stop("No chromosome is long enough for the requested width", call. = FALSE)
  set.seed(seed)
  probs <- lens / sum(lens)
  gcRange <- if (!is.null(gc)) range(gc, na.rm = TRUE) else NULL
  out <- list()
  total <- 0L
  tries <- 0L
  while (total < n && tries < maxTries) {
    tries <- tries + 1L
    m <- max(50L, (n - total) * 4L)
    chr <- sample(names(lens), m, replace = TRUE, prob = probs)
    st <- floor(stats::runif(m, 0, lens[chr] - width)) + 1L
    gr <- GenomicRanges::GRanges(
      seqnames = chr,
      ranges = IRanges::IRanges(start = st, end = st + width - 1L)
    )
    GenomeInfoDb::seqlevels(gr) <- names(ref$seqinfo)
    GenomeInfoDb::seqinfo(gr) <- ref$seqinfo
    if (!is.null(exclude) && length(exclude)) {
      ov <- GenomicRanges::findOverlaps(gr, exclude, ignore.strand = TRUE)
      if (length(ov)) gr <- gr[-unique(S4Vectors::queryHits(ov))]
    }
    if (!length(gr)) next
    if (!is.null(gcRange)) {
      s <- extractSequences(ref, gr)
      g <- seqGC(s)
      ok <- !is.na(g) & g >= gcRange[1] & g <= gcRange[2]
      gr <- gr[ok]
    }
    out[[length(out) + 1L]] <- gr
    total <- total + length(gr)
  }
  if (!length(out)) stop("Could not sample background regions", call. = FALSE)
  res <- do.call(c, out)
  res[seq_len(min(n, length(res)))]
}

#' De novo and known motif database files
#'
#' @param rna Use the RNA motif database.
#' @param type `"known"` for the curated set, `"all"` for the full HOMER
#'   collection (used when annotating de novo motifs with their best TF match).
#' @return Path to a HOMER-format motif file.
#' @export
motifDatabase <- function(rna = FALSE, type = c("known", "all")) {
  type <- match.arg(type)
  f <- if (isTRUE(rna)) {
    if (type == "all") "all.rna.motifs" else "known.rna.motifs"
  } else {
    if (type == "all") "all.motifs" else "known.motifs"
  }
  p <- system.file("extdata", "motifs", f, package = "motifProfiler")
  if (!nzchar(p)) {
    p <- file.path("inst", "extdata", "motifs", f)
  }
  if (!file.exists(p)) stop("Motif database not found: ", f, call. = FALSE)
  p
}

#' Read HOMER-format motifs
#'
#' @param file A motif file or a directory of `.motif` files.
#' @param source Source label stored in the resulting [Motif] objects.
#' @param ... Unused.
#' @return A [MotifList].
#' @export
readMotifs <- function(file, source = "known", ...) {
  if (dir.exists(file)) {
    files <- list.files(file, pattern = "\\.motif$", full.names = TRUE)
    if (!length(files)) stop("No .motif files in ", file, call. = FALSE)
    all <- lapply(files, readMotifs, source = source)
    return(MotifList(unlist(lapply(all, function(z) z@.Data), recursive = FALSE)))
  }
  if (!file.exists(file)) stop("Motif file not found: ", file, call. = FALSE)
  lines <- readLines(file, warn = FALSE)
  lines <- lines[nzchar(lines)]
  headers <- grep("^>", lines)
  if (!length(headers)) stop("No motifs found in ", file, call. = FALSE)
  ends <- c(headers[-1] - 1L, length(lines))
  motifs <- vector("list", length(headers))
  for (i in seq_along(headers)) {
    h <- sub("^>", "", lines[headers[i]])
    hf <- strsplit(h, "\t", fixed = TRUE)[[1]]
    if (length(hf) < 2L) hf <- strsplit(h, "\\s+")[[1]]
    consensus <- hf[1]
    name <- if (length(hf) >= 2L) hf[2] else paste0("motif", i)
    threshold <- suppressWarnings(as.numeric(hf[3]))
    if (is.na(threshold) || threshold == 0) threshold <- NA_real_
    block <- lines[seq.int(headers[i] + 1L, ends[i])]
    block <- block[!grepl("^#", block)]
    vals <- do.call(rbind, lapply(strsplit(block, "\\s+"), function(z) {
      z <- z[nzchar(z)]
      if (length(z) < 4L) return(NULL)
      suppressWarnings(as.numeric(z[1:4]))
    }))
    if (is.null(vals) || nrow(vals) < 1L || anyNA(vals)) next
    pwm <- t(vals[, 1:4, drop = FALSE])
    rownames(pwm) <- c("A", "C", "G", "T")
    pwm <- normalizePwm(pwm, pseudo = 1e-6)
    motifs[[i]] <- Motif(
      pwm = pwm, name = name, id = paste0("known_", i),
      consensus = consensus, threshold = threshold,
      source = source
    )
  }
  MotifList(Filter(Negate(is.null), motifs))
}

#' Write a motif in HOMER format
#'
#' @param motif A [Motif].
#' @param file Output path.
#' @param ... Unused.
#' @return Invisibly, `file`.
#' @export
writeMotifFile <- function(motif, file, ...) {
  stopifnot(is(motif, "Motif"))
  pwm <- motif@pwm
  con <- file(file, "w")
  on.exit(close(con), add = TRUE)
  writeLines(sprintf(">%s\t%s\t%.6f\t%.6e\t0",
                     motif@consensus, motif@name,
                     ifelse(is.na(motif@threshold), 0, motif@threshold),
                     motif@logP), con)
  for (j in seq_len(ncol(pwm))) {
    writeLines(sprintf("%.3f\t%.3f\t%.3f\t%.3f",
                       pwm[1, j], pwm[2, j], pwm[3, j], pwm[4, j]), con)
  }
  invisible(file)
}

#' Write all motifs of a result to a directory
#'
#' @param motifs A [MotifList].
#' @param dir Output directory.
#' @param prefix File prefix.
#' @return A character vector of written files.
#' @export
writeMotifs <- function(motifs, dir, prefix = "motif") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  files <- character(length(motifs))
  for (i in seq_along(motifs)) {
    files[i] <- file.path(dir, sprintf("%s%d.motif", prefix, i))
    writeMotifFile(motifs[[i]], files[i])
  }
  files
}
