# motifProfiler: HOMER-style motif discovery and enrichment in R

\`motifProfiler\` is an R/C++ re-implementation of the core
functionality of HOMER's \`findMotifs.pl\` and \`findMotifsGenome.pl\`.
It discovers de novo motifs and tests known motif enrichment in sets of
genomic regions, promoter sequences, or plain FASTA sequences. Results
are returned as S4 objects that can be plotted directly with
\[plotMotifLogo()\], \[plotMotifEnrichment()\], \[plotMotifHeatmap()\],
and \[plotMotifSites()\].

## Details

The package accepts: \* BED files (0-based, half-open, as produced by
HOMER and the UCSC tools), \* GTF and GFF/GF3 annotation files, \* FASTA
files or in-memory DNA sequences, \* genomic regions supplied as
\`GRanges\` or data frames.

## Author

**Maintainer**: motifProfiler Development Team
<motifprofiler@example.com>
