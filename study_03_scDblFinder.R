# Documentation example: run in the prepared analysis session; see README.md.
library(scDblFinder)
library(BiocParallel)

# Remove zero-count or zero-feature cells before doublet detection.
x <- counts(sce)
positive <- Matrix::colSums(x) > 0 & Matrix::colSums(x > 0) > 0
sce <- sce[, positive]

set.seed(42)
sce <- scDblFinder(sce, BPPARAM = SerialParam(RNGseed = 42))
sce_singlet <- sce[, sce$scDblFinder.class == "singlet"]
