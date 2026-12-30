# Convert a Seurat v5 counts layer and its cell annotations to a 10x-style directory.
# Run in the R environment that created the Seurat object.
library(SeuratObject)

args <- commandArgs(trailingOnly = TRUE)
object <- qs::qread(args[1])
directory <- args[2]
dir.create(directory, recursive = TRUE, showWarnings = FALSE)

counts <- LayerData(object, assay = DefaultAssay(object), layer = "counts")
cells <- colnames(counts)
genes <- rownames(counts)
features <- data.frame(id = genes, name = genes, type = "Gene Expression")
metadata <- object[[]][cells, , drop = FALSE]

write_tsv <- function(table, name, header = FALSE) {
    path <- file.path(directory, paste0(name, ".tsv.gz"))
    stream <- gzfile(path, "wt")
    on.exit(close(stream))
    write.table(table, stream, sep = "\t", row.names = FALSE, col.names = header, quote = FALSE)
}

write_tsv(features, "features")
write_tsv(cells, "barcodes")
write_tsv(data.frame(cell_bc = cells, metadata), "metadata", header = TRUE)
path <- file.path(directory, "matrix.mtx")
Matrix::writeMM(counts, path)
stopifnot(system2("gzip", c("-f", shQuote(path))) == 0)
