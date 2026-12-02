## Generate a small synthetic genome + BED + GTF used in examples and tests.
set.seed(42)

random_dna <- function(n) {
  paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
}

plant <- function(seq, motif, at) {
  s <- strsplit(seq, "")[[1]]
  m <- strsplit(motif, "")[[1]]
  s[at:(at + length(m) - 1L)] <- m
  paste(s, collapse = "")
}

chr1 <- random_dna(60000)
chr2 <- random_dna(30000)
chr3 <- random_dna(15000)

## Plant a strong GATA-like motif and a weaker CACGTG E-box in target windows.
target_starts <- seq(2000, 52000, by = 500)
for (i in seq_along(target_starts)) {
  st <- target_starts[i]
  chr1 <- plant(chr1, "GATAAG", st + 80)
  if (i %% 2L == 0L) chr1 <- plant(chr1, "CACGTG", st + 110)
}
## A few chr2 targets so multi-chromosome BED input is exercised.
chr2 <- plant(chr2, "GATAAG", 5000)
chr2 <- plant(chr2, "GATAAG", 12000)
chr2 <- plant(chr2, "CACGTG", 18000)

genome <- c(chr1 = chr1, chr2 = chr2, chr3 = chr3)
dir.create("inst/extdata/example", recursive = TRUE, showWarnings = FALSE)
writeLines(
  unlist(lapply(names(genome), function(nm) {
    s <- genome[[nm]]
    chunks <- substring(s, seq(1, nchar(s), by = 60), seq(60, nchar(s) + 59, by = 60))
    c(paste0(">", nm), chunks)
  })),
  "inst/extdata/example/genome.fa"
)

bed <- data.frame(
  chr = "chr1",
  start = target_starts - 1L,
  end = target_starts + 199L,
  name = paste0("region_", seq_along(target_starts)),
  score = 0L,
  strand = "+"
)
bed <- rbind(
  bed,
  data.frame(chr = "chr2", start = c(4799L, 11799L, 17799L),
             end = c(5200L, 12200L, 18200L),
             name = c("chr2_region_1", "chr2_region_2", "chr2_region_3"),
             score = 0L, strand = "+")
)
write.table(bed, "inst/extdata/example/example.bed", sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

## A small GTF with plus- and minus-strand genes, two transcripts, two exons each.
gtf <- data.frame(
  seqname = c("chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr2", "chr2"),
  source = "motifProfiler",
  feature = c("gene", "transcript", "exon", "exon", "gene", "transcript", "gene", "exon"),
  start = c(1000L, 1000L, 1000L, 1400L, 30000L, 30000L, 4000L, 4000L),
  end = c(5000L, 5000L, 1300L, 5000L, 34000L, 34000L, 8000L, 4600L),
  score = ".",
  strand = c("+", "+", "+", "+", "-", "-", "+", "+"),
  frame = ".",
  attributes = c(
    'gene_id "gene1"; gene_name "GeneOne"; gene_biotype "protein_coding";',
    'gene_id "gene1"; transcript_id "tx1"; gene_name "GeneOne";',
    'gene_id "gene1"; transcript_id "tx1"; exon_number "1";',
    'gene_id "gene1"; transcript_id "tx1"; exon_number "1";',
    'gene_id "gene2"; gene_name "GeneTwo"; gene_biotype "protein_coding";',
    'gene_id "gene2"; transcript_id "tx2"; gene_name "GeneTwo";',
    'gene_id "gene3"; gene_name "GeneThree"; gene_biotype "protein_coding";',
    'gene_id "gene3"; transcript_id "tx3"; gene_name "GeneThree";'
  ),
  stringsAsFactors = FALSE
)
write.table(gtf, "inst/extdata/example/example.gtf", sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

cat("wrote", length(genome), "sequences;", nrow(bed), "BED regions;", nrow(gtf), "GTF rows\n")
