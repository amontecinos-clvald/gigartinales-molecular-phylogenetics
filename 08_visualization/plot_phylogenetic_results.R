# Module 08: Scientific visualization
# Author: Alejandro Montecinos, PhD
plot_phylogenetic_results <- function(output_dir='outputs/08_figures') {
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  t <- ape::read.tree('outputs/05_phylogeny/mazzaella_coi_FINAL.treefile')
  m <- read.csv('outputs/02_metadata/mazzaella_coi_metadata.csv')
  a <- read.csv('outputs/06_taxonomy/taxonomic_monophyly.csv')
  h <- read.csv('outputs/07_haplotypes/haplotype_frequencies.csv')
  c <- read.csv('outputs/04_alignment_rooted/site_coverage.csv')
  taxa <- as.character(m$organism[match(t$tip.label,m$accession)])
  taxa[t$tip.label=='MN184515'] <- 'Phyllophora crispa (outgroup)'
  stopifnot(!anyNA(taxa))
  groups <- sort(unique(taxa)); pal <- setNames(grDevices::hcl.colors(length(groups),'Dynamic'),groups)
  pal['Phyllophora crispa (outgroup)'] <- '#333333'
  save <- function(name,draw,w=10,h=7) {
    grDevices::png(file.path(output_dir,paste0(name,'.png')),width=w,height=h,units='in',res=300); tryCatch(draw(),finally=grDevices::dev.off())
    grDevices::pdf(file.path(output_dir,paste0(name,'.pdf')),width=w,height=h); tryCatch(draw(),finally=grDevices::dev.off())
  }
  save('01_coi_phylogeny',function(){
    layout(matrix(c(1,2),1),widths=c(3,1.5)); par(mar=c(1,1,3,1))
    ape::plot.phylo(t,type='fan',show.tip.label=FALSE,edge.width=0.7,main='COI maximum-likelihood phylogeny')
    ape::tiplabels(pch=16,col=unname(pal[taxa]),cex=.45)
    ape::add.scale.bar(cex=.7)
    par(mar=c(1,0,3,1)); plot.new(); legend('center',legend=groups,col=pal[groups],pch=16,bty='n',cex=.85,title='GenBank taxon')
  },14,10)
  save('02_alignment_coverage',function(){par(mar=c(5,5,3,1)); plot(c$position,100*c$coverage,type='l',col='#276678',lwd=2,ylim=c(0,100),xlab='Alignment position (bp)',ylab='ACGT coverage (%)',main='COI alignment coverage'); abline(h=95,lty=2,col='#B45309')})
  save('03_taxonomic_monophyly',function(){par(mar=c(5,15,3,2)); a <- a[order(a$status,a$n_sequences),]; colors <- c('Monophyletic'='#27865B','Non-monophyletic'='#D97736','Not evaluable'='#9CA3AF'); barplot(a$n_sequences,names.arg=a$taxon,horiz=TRUE,las=1,col=colors[a$status],border=NA,cex.names=.75,xlab='Number of sequences',main='Taxonomic monophyly'); legend('bottomright',legend=names(colors),fill=colors,bty='n',cex=.8)},11,10)
  save('04_haplotype_frequencies',function(){par(mar=c(5,5,3,1)); barplot(sort(h$frequency,decreasing=TRUE),col='#276678',border=NA,space=.15,xlab='Haplotypes ranked by frequency',ylab='Number of sequences',main='COI haplotype frequencies (complete sequences)')})
  print(list.files(output_dir,full.names=TRUE))
}
