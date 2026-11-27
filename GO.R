# Documentation example: run in the prepared analysis session; see README.md.
# R
library(topGO)
library(org.Hs.eg.db)

# 1. Select Upregulated DEGs for a Specific Cluster (i)
# Input: tested genes from one cluster or one TF fine type vs rest.
allmarkers = read.csv('/path/to/DEG_results')
stopifnot(!anyDuplicated(allmarkers$names))
targetGenes = subset(
    allmarkers,
    allmarkers$logfoldchanges > 0.5 & allmarkers$pvals_adj < 0.05
)$names

# 2. Create the Gene Universe Vector (0: Background, 1: Target Gene)
backgroundGenes = allmarkers$names
allGene = factor(as.integer(backgroundGenes %in% targetGenes), levels=c(0, 1))
names(allGene) = backgroundGenes

# 3. Create the topGOdata object
tgd = new(
    "topGOdata",
    ontology = "BP",
    allGenes = allGene,
    nodeSize = 10,
    annot = annFUN.org,
    mapping = "org.Hs.eg.db", # Use "org.Mm.eg.db" for mouse
    ID = "symbol"
)

# 4. Run GO Enrichment Test
resultTopGO.elim = runTest(
    tgd,
    algorithm = "elim",
    statistic = "Fisher"
)

# 5. Extract and Filter the Result Table
topGOResults = GenTable(
    tgd,
    Fisher.elim = resultTopGO.elim,
    orderBy = "Fisher.elim",
    topNodes = 200,
    numChar = 1000L
)
topGOResults$Fisher.elim = unname(score(resultTopGO.elim)[topGOResults$GO.ID])
topGOResults = topGOResults[topGOResults$Fisher.elim < 0.05, ] # Final P-value cutoff
