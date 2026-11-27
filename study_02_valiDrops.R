# Documentation example: run in the prepared analysis session; see README.md.
library(DropletUtils)
library(valiDrops)
library(scuttle)

# input_dir and output_dir are supplied by the user.
sce <- read10xCounts(input_dir)
colnames(sce) <- sce$Barcode
rownames(sce) <- scuttle::uniquifyFeatureNames(
    rowData(sce)$ID, rowData(sce)$Symbol
)

valid <- valiDrops(counts(sce), label_dead = TRUE)
sce <- sce[, colnames(sce) %in% valid$barcode]
sce@colData <- cbind(sce@colData, valid[, 2:ncol(valid)])

write10xCounts(
    path = output_dir, x = counts(sce),
    barcodes = colnames(sce),
    gene.id = rowData(sce)$ID,
    gene.symbol = rowData(sce)$Symbol,
    gene.type = rowData(sce)$Type, version = "3"
)
