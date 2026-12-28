
# ============================================================
# Module 02: GenBank Metadata Extraction
# Gigartinales Molecular Phylogenetics
# Author: Alejandro Montecinos, PhD
# ============================================================

extract_genbank_metadata <- function(
    genbank_file,
    output_dir = "outputs/02_metadata",
    prefix = "mazzaella_coi"
) {

    if (!file.exists(genbank_file)) {
        stop("GenBank input file not found.")
    }

    dir.create(
        output_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    lines <- readLines(genbank_file, warn = FALSE)

    starts <- grep("^LOCUS\\s+", lines)
    ends <- grep("^//\\s*$", lines)

    if (length(starts) != length(ends)) {
        stop("Incomplete GenBank records.")
    }

    get_field <- function(record, pattern) {

        hit <- grep(pattern, record, value = TRUE)

        if (!length(hit)) return(NA_character_)

        trimws(sub(pattern, "", hit[1]))
    }

    get_qualifier <- function(record, key) {

        pattern <- paste0("^\\s+/", key, "=")
        idx <- grep(pattern, record)

        if (!length(idx)) return(NA_character_)

        values <- vapply(idx, function(i) {

            value <- sub(pattern, "", record[i])

            if (startsWith(value, "\"")) {

                value <- substring(value, 2L)

                while (!endsWith(value, "\"") &&
                       i < length(record)) {

                    next_line <- record[i + 1L]

                    if (!grepl("^\\s{21}\\S", next_line) ||
                        grepl("^\\s+/", next_line)) break

                    i <- i + 1L
                    value <- paste(value, trimws(record[i]))
                }

                value <- sub("\"$", "", value)
            }

            value

        }, character(1))

        paste(unique(values), collapse = "; ")
    }

    metadata <- lapply(seq_along(starts), function(i) {

        record <- lines[starts[i]:ends[i]]

        locus <- strsplit(
            trimws(record[1]),
            "\\s+"
        )[[1]]

        data.frame(
            accession = get_field(
                record, "^ACCESSION\\s+"
            ),
            accession_version = get_field(
                record, "^VERSION\\s+"
            ),
            organism = get_field(
                record, "^\\s+ORGANISM\\s+"
            ),
            definition = get_field(
                record, "^DEFINITION\\s+"
            ),
            sequence_length = as.integer(locus[3]),
            gene = get_qualifier(record, "gene"),
            product = get_qualifier(record, "product"),
            country = get_qualifier(record, "country"),
            geo_loc_name = get_qualifier(
                record, "geo_loc_name"
            ),
            lat_lon = get_qualifier(record, "lat_lon"),
            specimen_voucher = get_qualifier(
                record, "specimen_voucher"
            ),
            isolate = get_qualifier(record, "isolate"),
            collection_date = get_qualifier(
                record, "collection_date"
            ),
            organelle = get_qualifier(
                record, "organelle"
            ),
            type_material = get_qualifier(
                record, "type_material"
            ),
            stringsAsFactors = FALSE
        )
    })

    metadata <- do.call(rbind, metadata)

    metadata$geographic_origin <- ifelse(
        is.na(metadata$geo_loc_name),
        metadata$country,
        metadata$geo_loc_name
    )

    write.csv(
        metadata,
        file.path(
            output_dir,
            paste0(prefix, "_metadata.csv")
        ),
        row.names = FALSE,
        na = ""
    )

    audit <- data.frame(
        metric = c(
            "Total records",
            "Unique accessions",
            "Duplicated accessions",
            "Missing organism",
            "Missing geographic origin",
            "Missing specimen voucher",
            "Missing gene annotation",
            "Records longer than 2000 bp"
        ),
        value = c(
            nrow(metadata),
            length(unique(metadata$accession)),
            sum(duplicated(metadata$accession)),
            sum(is.na(metadata$organism)),
            sum(is.na(metadata$geographic_origin)),
            sum(is.na(metadata$specimen_voucher)),
            sum(is.na(metadata$gene)),
            sum(metadata$sequence_length > 2000,
                na.rm = TRUE)
        )
    )

    write.csv(
        audit,
        file.path(
            output_dir,
            paste0(prefix, "_metadata_audit.csv")
        ),
        row.names = FALSE
    )

    print(audit, row.names = FALSE)

    invisible(metadata)
}
