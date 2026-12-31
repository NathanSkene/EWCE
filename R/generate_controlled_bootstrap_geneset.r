#' generate_controlled_bootstrap_geneset
#'
#' Used to generated cell type-controlled bootstrapped gene sets.
#'
#' See \link[EWCE]{controlled_geneset_enrichment} for examples.
#'
#' @inheritParams bootstrap_enrichment_test
#' @inheritParams get_summed_proportions
#'
#' @returns Matrix of genes
#'  (such that \code{nrows=length(hits)} and \code{ncols=reps}), where each
#' column is a gene list.
#'
#' @keywords internal
#' @importFrom stats quantile
generate_controlled_bootstrap_geneset <- function(hits,
                                                  sct_data,
                                                  annotLevel,
                                                  reps,
                                                  controlledCT = FALSE,
                                                  verbose = TRUE) {
    messager("Generating controlled bootstrap gene sets.", v = verbose)
    #### Check args ####
    check_generate_controlled_bootstrap_geneset(
        controlledCT = controlledCT,
        annotLevel = annotLevel,
        sct_data = sct_data,
        hits = hits
    )
    hit.cells <- cell_list_dist(
        hits = hits,
        sct_data = sct_data,
        annotLevel = annotLevel
    )
    if (length(controlledCT) == 1) {
        byStep <- 0.001
    }
    if (length(controlledCT) == 2) {
        byStep <- 0.01
    }
    if (length(controlledCT) >= 3) {
        byStep <- 0.1
    }
    quantile_probs <- seq(from = 0, to = 1, by = byStep)
    for (cCT in controlledCT) {
        tmp_deciles <- stats::quantile(
            sct_data[[annotLevel]]$specificity[, cCT],
            probs = quantile_probs
        )
        if (cCT == controlledCT[1]) {
            ct_deciles <- tmp_deciles
        } else {
            ct_deciles <- cbind(ct_deciles, tmp_deciles)
        }
    }
    if (is.null(dim(ct_deciles))) {
        ct_deciles <- t(t(ct_deciles))
    }
    colnames(ct_deciles) <- controlledCT
    ct_deciles <- unique(ct_deciles)
    ct_deciles <- ct_deciles[-dim(ct_deciles)[1], , drop = FALSE]

    # For each gene, find its specificity in each controlled cell type
    spec_mat <- sct_data[[annotLevel]]$specificity
    gene_names <- rownames(spec_mat)
    eachGeneSP <- matrix(0,
        nrow = nrow(spec_mat),
        ncol = length(controlledCT)
    )
    rownames(eachGeneSP) <- gene_names
    colnames(eachGeneSP) <- controlledCT
    for (cCT in controlledCT) {
        breaks_c <- ct_deciles[, cCT]
        spec_col <- as.numeric(spec_mat[, cCT])
        idx <- findInterval(spec_col, breaks_c, left.open = TRUE)
        idx[idx < 1L] <- 1L
        eachGeneSP[, cCT] <- breaks_c[idx]
    }
    if (length(controlledCT) == 1L) {
        eachGeneBOX <- as.character(eachGeneSP[, 1L])
    } else {
        eachGeneBOX <- do.call(paste, c(as.data.frame(eachGeneSP), sep = ","))
    }
    names(eachGeneBOX) <- gene_names

    box_genes <- split(gene_names, eachGeneBOX)
    boxes_present_inHits <- table(eachGeneBOX[hits])
    # For each box, sample the number of genes as is present in
    # hits in that box
    parts <- vector("list", length(boxes_present_inHits))
    for (i in seq_len(length(boxes_present_inHits))) {
        boxName <- names(boxes_present_inHits[i])
        boxFreqInHits <- boxes_present_inHits[i]
        allGenesInBox <- box_genes[[boxName]]
        decile_boot <- replicate(reps, sample(allGenesInBox, boxFreqInHits))
        if (!is.matrix(decile_boot)) {
            decile_boot <- matrix(decile_boot, nrow = boxFreqInHits, ncol = reps)
        }
        parts[[i]] <- decile_boot
    }
    controlled_bootstrap_set <- do.call(rbind, parts)

    return(controlled_bootstrap_set)
}
