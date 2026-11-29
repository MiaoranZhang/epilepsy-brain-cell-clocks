read_donor_counts <- function(project, donor_subtypes) {
    x <- data.table::fread(file.path(project, "data/counts.tsv.gz"), header=TRUE)
    genes <- data.table::fread(file.path(project, "data/genes.tsv"), header=TRUE)$gene
    # finalize.py writes matrix columns in the zero-based row order of donor_subtype_input.tsv.
    expected_columns <- as.character(seq_len(nrow(donor_subtypes)) - 1L)
    stopifnot(identical(names(x), c("gene", expected_columns)),
              identical(x[[1]], genes), !anyDuplicated(genes),
              !anyDuplicated(donor_subtypes[, .(donor, subtype)]))
    counts <- as.matrix(x[, -1])
    rownames(counts) <- genes
    stopifnot(all(counts >= 0), all(colSums(counts) > 0))
    counts
}
