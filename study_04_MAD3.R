# Documentation example: run in the prepared analysis session; see README.md.
# Thresholds are calculated using singlets only.
metrics <- list(
    logUMIs = sce_singlet$logUMIs,
    logFeatures = sce_singlet$logFeatures,
    mito_transformed = asin(sqrt(sce_singlet$mitochondrial_fraction)) / (pi / 2)
)

flags <- lapply(names(metrics), function(name) {
    v <- metrics[[name]]
    med <- median(v)
    m <- mad(v, constant = 1.4826)
    if (m == 0) return(rep(FALSE, length(v)))
    if (name == "mito_transformed") v > med + 3 * m else v < med - 3 * m
})

sce_singlet$mad_qc_pass <- !Reduce(function(a, b) a | b, flags)
sce_qc <- sce_singlet[, sce_singlet$mad_qc_pass]
