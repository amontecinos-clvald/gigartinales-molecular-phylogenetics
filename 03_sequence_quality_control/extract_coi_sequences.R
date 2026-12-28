# Module 03: Feature-based COI extraction and quality audit
extract_coi_sequences <- function(genbank_file='data/reference/mazzaella_coi.gb', fasta_file='data/reference/mazzaella_coi.fasta', output_dir='outputs/03_qc') {
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  g <- readLines(genbank_file, warn=FALSE)
  s <- grep('^LOCUS ',g); e <- grep('^//\\s*$',g)
  stopifnot(length(s)==length(e), all(s<e))
  x <- Biostrings::readDNAStringSet(fasta_file)
  ids <- sub(' .*','',names(x)); ids <- sub('\\.[0-9]+$','',ids)
  stopifnot(!anyDuplicated(ids))
  out <- list(); audit <- vector('list',length(s))
  for(i in seq_along(s)) {
    r <- g[s[i]:e[i]]
    a <- strsplit(trimws(sub('^ACCESSION +','',grep('^ACCESSION ',r,value=TRUE)[1])), ' +')[[1]][1]
    j <- match(a,ids); stopifnot(!is.na(j))
    f <- grep('^ {5}[^ ]',r); f <- f[f < which(grepl('^ORIGIN',r))[1]]
    loc <- character()
    for(k in seq_along(f)) {
      b <- f[k]; end <- if(k<length(f)) f[k+1]-1L else which(grepl('^ORIGIN',r))[1]-1L
      if(!grepl('^ {5}CDS +',r[b])) next
      block <- r[b:end]
      gene <- any(grepl('^ +/gene="?(cox1|coi|coxI|co1)"? *$',block,ignore.case=TRUE))
      prod <- any(grepl('^ +/product="?cytochrome c oxidase subunit (I|1)"? *$',block,ignore.case=TRUE))
      if(gene || prod) {
        z <- sub('^ +CDS +','',block[1]); continuation <- block[-1]; q <- grep('^ +/',continuation)
        if(length(q) && q[1]>1) z <- paste0(z,paste(trimws(continuation[seq_len(q[1]-1)]),collapse=''))
        loc <- c(loc,z)
      }
    }
    loc <- unique(loc); status <- 'review_no_matching_CDS'; seq <- NULL
    if(length(loc)==1) {
      z <- gsub('[<>]','',loc); rev <- grepl('^complement\\(',z)
      if(rev) z <- sub('\\)$','',sub('^complement\\(','',z))
      if(grepl('^[0-9]+\\.\\.[0-9]+$',z)) {
        p <- as.integer(strsplit(z,'\\.\\.')[[1]])
        if(p[1]>=1 && p[2]>=p[1] && p[2]<=length(x[[j]])) {
          seq <- Biostrings::subseq(x[[j]],start=p[1],end=p[2]); if(rev) seq <- Biostrings::reverseComplement(seq)
          status <- 'extracted'
        } else status <- 'review_invalid_coordinates'
      } else status <- 'review_complex_location'
    } else if(length(loc)>1) status <- 'review_multiple_CDS'
    if(!is.null(seq)) out[[a]] <- as.character(seq)
    audit[[i]] <- data.frame(accession=a, original_length=length(x[[j]]), location=paste(loc,collapse=';'), status=status, extracted_length=if(is.null(seq)) NA_integer_ else length(seq), ambiguous_bases=if(is.null(seq)) NA_integer_ else sum(!strsplit(as.character(seq),'')[[1]] %in% c('A','C','G','T')))
  }
  audit <- do.call(rbind,audit)
  stopifnot(!anyDuplicated(audit$accession),setequal(audit$accession,ids))
  write.csv(audit,file.path(output_dir,'coi_extraction_audit.csv'),row.names=FALSE)
  if(length(out)) {
    dna <- Biostrings::DNAStringSet(unlist(out)); Biostrings::writeXStringSet(dna,file.path(output_dir,'coi_extracted.fasta'))
    cat('Identical extracted sequences (additional copies):',sum(duplicated(as.character(dna))),'\n')
    print(summary(Biostrings::width(dna)))
  }
  print(table(audit$status)); print(audit[audit$status!='extracted',c('accession','status','location')],row.names=FALSE)
  invisible(audit)
}
