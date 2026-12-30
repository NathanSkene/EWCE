#' \code{create_list_network}
#'
#' Support function for \code{prepare_genesize_control_network}.
#'
#' @return List network
#'
#' @keywords internal
#' @importFrom  parallel mclapply
#' @importFrom data.table data.table
create_list_network <- function(data_byGene2,
                                hits_NEW,
                                reps = 10000,
                                no_cores = 1) {

    # Get all sctSpecies genes in each quadrant
    quad_genes <- lapply(
        split(data_byGene2$HGNC.symbol, data_byGene2$uniq_quad),
        unique
    )
    first_quad <- data_byGene2$uniq_quad[match(hits_NEW, data_byGene2$HGNC.symbol)]
    list_network <- matrix("", nrow = reps, ncol = length(hits_NEW))
    for (j in seq_along(hits_NEW)) {
        candidates <- quad_genes[[as.character(first_quad[j])]]
        list_network[, j] <- sample(
            x = candidates,
            size = reps,
            replace = TRUE
        )
    }
    return(list_network)
}
