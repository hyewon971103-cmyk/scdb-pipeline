# Documentation example: run in the prepared analysis session; see README.md.
# R: all top20 cells together; no BioSample split.
library(CellChat)
library(Matrix)
future::plan('sequential')
set.seed(0)

data <- as(readMM('expression.mtx'), 'CsparseMatrix')
genes <- readLines('genes.txt')
meta <- read.csv('metadata.csv', row.names=1, check.names=FALSE)
stopifnot(nrow(data) == length(genes), ncol(data) == nrow(meta), !anyDuplicated(genes))
rownames(data) <- genes
colnames(data) <- rownames(meta)
meta$tf_group <- factor(meta$tf_group)
meta$samples <- factor(meta$analysis_unit)
stopifnot(all(table(meta$tf_group) >= 10))

cellchat <- createCellChat(data, meta=meta, group.by='tf_group')
cellchat@DB <- CellChatDB.human # CellChatDB.mouse for mouse
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat, do.fast=FALSE, min.cells=10)
cellchat <- identifyOverExpressedInteractions(cellchat)
if (nrow(cellchat@LR$LRsig) > 0) {
    cellchat <- computeCommunProb(
        cellchat, type='triMean', raw.use=TRUE, population.size=FALSE,
        distance.use=FALSE, nboot=100, seed.use=0
    )
    filter_args <- list(object=cellchat, min.cells=10)
    if ('min.samples' %in% names(formals(filterCommunication))) filter_args$min.samples <- 1
    cellchat <- do.call(filterCommunication, filter_args)
    cellchat <- computeCommunProbPathway(cellchat, thresh=0.05)
    cellchat <- aggregateNet(cellchat, thresh=0.05)
    interactions <- subsetCommunication(cellchat, thresh=0.05)
    write.csv(interactions, 'CellChat_interactions.csv', row.names=FALSE)
} else {
    message('No overexpressed ligand-receptor pairs; no testable interactions.')
}
saveRDS(cellchat, 'CellChat_top20_fine.rds')
