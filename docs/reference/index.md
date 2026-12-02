# Package index

## All functions

- [`asRegions()`](asRegions.md) : Convert input to genomic regions
- [`as_ggseqlogo()`](as_ggseqlogo.md) : Convert a motif to a matrix for
  ggseqlogo
- [`as_universalmotif()`](as_universalmotif.md) : Convert a motif to a
  universalmotif object
- [`consensusFromPwm()`](consensusFromPwm.md) : Consensus sequence from
  a PWM
- [`deNovoMotifs()`](deNovoMotifs.md) [`knownMotifs()`](deNovoMotifs.md)
  [`enrichmentTable()`](deNovoMotifs.md)
  [`resultSequences()`](deNovoMotifs.md)
  [`resultRegions()`](deNovoMotifs.md)
  [`resultBackground()`](deNovoMotifs.md)
  [`resultParameters()`](deNovoMotifs.md) : Accessors for a
  MotifProfilerResult
- [`extractSequences()`](extractSequences.md) : Extract genomic
  sequences for regions
- [`findMotif()`](findMotif.md) : Scan one motif against regions
- [`findMotifs()`](findMotifs.md) : Find motifs in FASTA sequences
  (HOMER \`findMotifs.pl\` sequence mode)
- [`findMotifsGenes()`](findMotifsGenes.md) : Find motifs in gene
  promoters (HOMER \`findMotifs.pl\` gene mode)
- [`findMotifsGenome()`](findMotifsGenome.md) : Find motifs in genomic
  regions (HOMER \`findMotifsGenome.pl\`)
- [`genomeRef()`](genomeRef.md) : Genome reference
- [`makeBackground()`](makeBackground.md) : Build a background sequence
  set
- [`Motif()`](Motif-class.md) [`show(`*`<Motif>`*`)`](Motif-class.md) :
  Class "Motif"
- [`motifConsensus()`](motifConsensus.md) : Extract the consensus
  sequence of a motif
- [`motifDatabase()`](motifDatabase.md) : De novo and known motif
  database files
- [`MotifList()`](MotifList-class.md)
  [`show(`*`<MotifList>`*`)`](MotifList-class.md)
  [`length(`*`<MotifList>`*`)`](MotifList-class.md)
  [`` `[[`( ``*`<MotifList>`*`,`*`<ANY>`*`,`*`<missing>`*`)`](MotifList-class.md)
  [`names(`*`<MotifList>`*`)`](MotifList-class.md) : Class "MotifList"
- [`MotifProfilerResult()`](MotifProfilerResult-class.md)
  [`show(`*`<MotifProfilerResult>`*`)`](MotifProfilerResult-class.md)
  [`summary(`*`<MotifProfilerResult>`*`)`](MotifProfilerResult-class.md)
  : Class "MotifProfilerResult"
- [`motifPwm()`](motifPwm.md) : Extract the PWM of a motif
- [`motifSites()`](motifSites.md) : Extract motif sites
- [`motifTable()`](motifTable.md) : Tabulate motifs
- [`normalizePwm()`](normalizePwm.md) : Normalise PWM columns
- [`NR2F1_peaks`](NR2F1_peaks.md) : NR2F1 IDR peaks (K562, GRCh38)
- [`plotGCBias()`](plotGCBias.md) : Plot target versus background GC
  content
- [`plotMotifEnrichment()`](plotMotifEnrichment.md) : Plot known-motif
  enrichment
- [`plotMotifHeatmap()`](plotMotifHeatmap.md) : Plot a PWM heatmap
- [`plotMotifLogo()`](plotMotifLogo.md) : Plot a motif logo
- [`plotMotifLogos()`](plotMotifLogos.md) : Plot a set of motif logos in
  a grid
- [`plotMotifSimilarity()`](plotMotifSimilarity.md) : Plot similarity
  between motifs of equal width
- [`plotMotifSites()`](plotMotifSites.md)
  [`plotMotifOccurrences()`](plotMotifSites.md) : Plot motif sites along
  sequences
- [`POU5F1_peaks`](POU5F1_peaks.md) : POU5F1 IDR peaks (H1, GRCh38)
- [`promotersFromGff()`](promotersFromGff.md) : Build promoter regions
  from an annotation
- [`pwmInfo()`](pwmInfo.md) : Information content of a PWM
- [`readBED()`](readBED.md) : Read a BED file
- [`readFasta()`](readFasta.md) : Read sequences from a FASTA file
- [`readGFF()`](readGFF.md) : Read a GTF or GFF annotation file
- [`readMotifs()`](readMotifs.md) : Read HOMER-format motifs
- [`revcomp()`](revcomp.md) : Reverse complement of DNA sequences
- [`runDeNovo()`](runDeNovo.md) : Run de novo motif discovery
- [`runKnown()`](runKnown.md) : Test known motif enrichment
- [`runWorkflow()`](runWorkflow.md) : Run the shared de novo + known
  motif workflow
- [`sampleGenomeRegions()`](sampleGenomeRegions.md) : Sample random
  genomic regions
- [`seqGC()`](seqGC.md) : GC content of sequences
- [`writeFasta()`](writeFasta.md) : Write sequences to a FASTA file
- [`writeMotifFile()`](writeMotifFile.md) : Write a motif in HOMER
  format
- [`writeMotifs()`](writeMotifs.md) : Write all motifs of a result to a
  directory
- [`writeResults()`](writeResults.md) : Write motifProfiler results to
  disk
