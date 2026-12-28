# Module 04: Multiple Sequence Alignment
# Gigartinales Molecular Phylogenetics
# Author: Alejandro Montecinos, PhD
align_coi_sequences <- function(input_file = 'outputs/03_qc/coi_extracted.fasta',
                                output_dir = 'outputs/04_alignment', processors = 2L) {
  stopifnot(file.exists(input_file))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  x <- Biostrings::readDNAStringSet(input_file)
  stopifnot(length(x) > 1L, !anyDuplicated(names(x)))
  aln <- DECIPHER::AlignSeqs(x, processors = processors)
  stopifnot(length(aln) == length(x), setequal(names(aln), names(x)),
            length(unique(Biostrings::width(aln))) == 1L)
  aln <- aln[match(names(x), names(aln))]
  Biostrings::writeXStringSet(aln, file.path(output_dir, 'coi_aligned.fasta'))
  mat <- as.matrix(aln)
  called <- matrix(mat %in% c('A','C','G','T'), nrow = nrow(mat))
  coverage <- colMeans(called)
  write.csv(data.frame(position = seq_along(coverage), coverage = coverage),
            file.path(output_dir, 'site_coverage.csv'), row.names = FALSE)
  audit <- data.frame(metric = c('Input sequences','Aligned sequences','Alignment length',
    'Sites with coverage >= 50%','Sites with coverage >= 80%',
    'Sites with coverage >= 90%','Sites with coverage >= 95%'),
    value = c(length(x),length(aln),ncol(mat),sum(coverage >= .5),
    sum(coverage >= .8),sum(coverage >= .9),sum(coverage >= .95)))
  write.csv(audit,file.path(output_dir,'alignment_audit.csv'),row.names=FALSE)
  print(audit,row.names=FALSE)
  invisible(aln)
}
