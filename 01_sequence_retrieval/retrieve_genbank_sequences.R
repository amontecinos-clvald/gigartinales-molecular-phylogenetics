
# ============================================================
# Module 01: GenBank Sequence Retrieval
# Gigartinales Molecular Phylogenetics
# Author: Alejandro Montecinos, PhD
# ============================================================

retrieve_genbank_sequences <- function(
    query,
    output_dir = "data/reference",
    prefix = "genbank",
    batch_size = 100L
) {

    if (!requireNamespace("rentrez", quietly = TRUE)) {
        stop("Package 'rentrez' is required.")
    }

    dir.create(
        output_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    search <- rentrez::entrez_search(
        db = "nuccore",
        term = query,
        use_history = TRUE,
        retmax = 0
    )

    total <- as.integer(search$count)

    if (total == 0L) {
        stop("No sequences found.")
    }

    message("GenBank records found: ", total)

    fasta_file <- file.path(
        output_dir,
        paste0(prefix, ".fasta")
    )

    genbank_file <- file.path(
        output_dir,
        paste0(prefix, ".gb")
    )

    fasta_con <- file(fasta_file, open = "wt")
    gb_con <- file(genbank_file, open = "wt")

    on.exit({
        close(fasta_con)
        close(gb_con)
    }, add = TRUE)

    for (start in seq.int(0L, total - 1L, by = batch_size)) {

        n <- min(batch_size, total - start)

        fasta <- rentrez::entrez_fetch(
            db = "nuccore",
            web_history = search$web_history,
            rettype = "fasta",
            retmode = "text",
            retstart = start,
            retmax = n
        )

        Sys.sleep(0.4)

        gb <- rentrez::entrez_fetch(
            db = "nuccore",
            web_history = search$web_history,
            rettype = "gb",
            retmode = "text",
            retstart = start,
            retmax = n
        )

        writeLines(fasta, fasta_con)
        writeLines(gb, gb_con)

        message("Retrieved: ", start + n, "/", total)

        Sys.sleep(0.4)
    }

    summary <- data.frame(
        query = query,
        records_found = total,
        retrieval_date = as.character(Sys.Date()),
        database = "NCBI GenBank",
        stringsAsFactors = FALSE
    )

    write.csv(
        summary,
        file.path(
            output_dir,
            paste0(prefix, "_retrieval_summary.csv")
        ),
        row.names = FALSE
    )

    invisible(summary)
}
