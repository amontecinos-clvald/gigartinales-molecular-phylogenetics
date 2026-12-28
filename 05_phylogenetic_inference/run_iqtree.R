run_iqtree <- function(input_file='outputs/04_alignment_rooted/coi_trimmed_95.fasta',
                       iqtree=Sys.getenv('IQTREE_BIN', unset='iqtree3'),
                       output_dir='outputs/05_phylogeny', outgroup='MN184515',
                       seed=20261227L, threads='AUTO') {
  stopifnot(file.exists(input_file))
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  prefix <- file.path(output_dir,'mazzaella_coi_rooted_ML')
  args <- c('-s',input_file,'-m','MFP','-B','1000','-alrt','1000','-T',threads,
            '-o',outgroup,'-seed',as.character(seed),'--prefix',prefix)
  if (file.exists(paste0(prefix,'.ckp.gz'))) args <- c(args,'-redo')
  status <- system2(iqtree, shQuote(args))
  stopifnot(status == 0L)
  t <- ape::read.tree(paste0(prefix,'.treefile'))
  x <- Biostrings::readDNAStringSet(input_file)
  stopifnot(!anyDuplicated(t$tip.label),setequal(t$tip.label,names(x)),outgroup %in% t$tip.label)
  t <- ape::root(t,outgroup=outgroup,resolve.root=TRUE,edgelabel=TRUE)
  ape::write.tree(t,file.path(output_dir,'mazzaella_coi_FINAL.treefile'))
  invisible(t)
}
