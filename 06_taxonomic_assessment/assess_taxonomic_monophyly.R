# Module 06: Taxonomic assessment
# Author: Alejandro Montecinos, PhD
assess_taxonomic_monophyly <- function(tree_file='outputs/05_phylogeny/mazzaella_coi_FINAL.treefile', metadata_file='outputs/02_metadata/mazzaella_coi_metadata.csv', output_dir='outputs/06_taxonomy', outgroup='MN184515') {
  t <- ape::read.tree(tree_file)
  m <- read.csv(metadata_file, stringsAsFactors=FALSE)
  stopifnot(ape::is.rooted(t), outgroup %in% t$tip.label, !anyDuplicated(t$tip.label), !anyDuplicated(m$accession))
  tips <- setdiff(t$tip.label,outgroup)
  stopifnot(setequal(tips,m$accession))
  stopifnot(!anyNA(m$organism), all(nzchar(m$organism)))
  groups <- split(m$accession,m$organism)
  result <- do.call(rbind,lapply(names(groups),function(n) {
    ids <- groups[[n]]
    status <- if(length(ids)==1L) 'Not evaluable' else if(ape::is.monophyletic(t,ids)) 'Monophyletic' else 'Non-monophyletic'
    data.frame(taxon=n,n_sequences=length(ids),status=status)
  }))
  result <- result[order(result$status,-result$n_sequences,result$taxon),]
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(result,file.path(output_dir,'taxonomic_monophyly.csv'),row.names=FALSE)
  print(result,row.names=FALSE)
  print(table(result$status))
  invisible(result)
}
