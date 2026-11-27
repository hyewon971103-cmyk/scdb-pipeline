# Documentation example: run in the prepared analysis session; see README.md.
library(Seurat)
library(SCIntRuler)

# seurat.list: one QC-passed raw-count Seurat object per sample.
stopifnot(length(seurat.list) >= 2)
set.seed(1)

fullcluster <- GetCluster(seurat.list, 50, 200)
normCount <- NormData(seurat.list)
distmat <- FindNNDistC(fullcluster, normCount, 20)
testres <- PermTest(fullcluster, distmat, 15)
score_p10 <- CalcuSCIR(fullcluster, seurat.list, testres, p = 0.10)

# Align valid per-sample clusters before BH adjustment.
raw_p <- unlist(testres$allP, use.names = FALSE)
revDiff <- unlist(lapply(seq_along(testres$allP), function(j) {
    n <- length(testres$allP[[j]])
    testres$allrevDiff[seq_len(n), j]
}), use.names = FALSE)
stopifnot(length(raw_p) == length(revDiff),
          all(is.finite(raw_p)), all(is.finite(revDiff)))
score_bh10 <- mean(p.adjust(raw_p, method = "BH") <= 0.10 & revDiff > 0)
