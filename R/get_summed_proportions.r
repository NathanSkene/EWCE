#' Get summed proportions
#'
#' \code{get_summed_proportions} Given the target gene set, randomly sample
#' gene lists of equal length, obtain the specificity of these and then
#' obtain the mean specificity in each sampled list (and the target list).
#'
#' See \link[EWCE]{bootstrap_enrichment_test} for examples.
#'
#' @param hits list of gene names. The target gene set.
#' @param control_network If \code{geneSizeControl=TRUE},
#' then must provide the control network.
#' @inheritParams bootstrap_enrichment_test
#'
#' @returns A list containing three elements:
#' \itemize{
#'   \item \code{hit.cells}: vector containing the summed proportion of
#'   expression in each cell type for the target list.
#'   \item \code{gene_data: } data.table showing the number of time each gene 
#'    appeared in the bootstrap sample.
#'   \item \code{bootstrap_data}: matrix in which each row represents the
#'   summed proportion of expression in each cell type for one of the
#'   random lists
#'   \item \code{controlledCT}: the controlled cell type (if applicable)
#' }
#'
#' @keywords internal
#' @importFrom data.table data.table rbindlist
#' @importFrom parallel mclapply
get_summed_proportions <- function(hits,
                                   sct_data,
                                   annotLevel,
                                   reps,
                                   no_cores = 1,
                                   geneSizeControl,
                                   controlledCT = NULL,
                                   control_network = NULL,
                                   store_gene_data = TRUE,
                                   verbose = TRUE) {
    
    controlledCT <- fix_celltype_names(celltypes = controlledCT)
    rank <- p <- q <- hit <- boot <- .N <- NULL
    combinedGenes <- rownames(sct_data[[annotLevel]]$mean_exp)
    hits <- hits[hits %in% combinedGenes]
    #### cell_list_dist ####
    # cell_list_dist gets the summed proportion of 'hits' across all
    # cell types at annotLevel
    hit.cells <- cell_list_dist(
        hits = hits,
        sct_data = sct_data,
        annotLevel = annotLevel
    )
    #### Check control_network provided if geneSizeControl=TRUE ####
    err_msg <- paste0(
        "ERROR: if geneSizeControl==TRUE then",
        " get_summed_proportions must be passed",
        " control_network as an argument"
    )
    if (isTRUE(geneSizeControl)) {
        if (is.null(control_network)) {
            stop(err_msg)
        }
    }
    # If controlling for expression of another cell type, then the samples of
    # bootstrapped genes must match the deciles of expression specificity
    if (!is.null(controlledCT)) {
        controlled_bootstrap_set <-
            generate_controlled_bootstrap_geneset(
                hits = hits,
                sct_data = sct_data,
                annotLevel = annotLevel,
                reps = reps,
                controlledCT = controlledCT
            )
    }
    spec <- sct_data[[annotLevel]]$specificity
    spec_genes <- rownames(spec)
    n_genes <- nrow(spec)
    n_hits <- length(hits)
    use_fast_c <- !is_delayed_array(spec) && n_genes > 0L && n_hits > 0L && reps > 0L

    if (use_fast_c) {
        if (isTRUE(geneSizeControl)) {
            idx_mat <- matrix(
                match(t(control_network), spec_genes),
                nrow = ncol(control_network),
                ncol = reps
            )
        } else if (!is.null(controlledCT)) {
            idx_mat <- matrix(
                match(controlled_bootstrap_set, spec_genes),
                nrow = nrow(controlled_bootstrap_set),
                ncol = reps
            )
        } else {
            idx_mat <- replicate(reps, sample.int(n_genes, n_hits))
            if (!is.matrix(idx_mat)) {
                idx_mat <- matrix(idx_mat, nrow = n_hits, ncol = reps)
            }
        }
        storage.mode(idx_mat) <- "integer"
        spec_dense <- as.matrix(spec)
        storage.mode(spec_dense) <- "double"

        fast_res <- .Call(ewce_bootstrap_sum_props, spec_dense, idx_mat)
        bootstrap_data <- fast_res$bootstrap_data
        rownames(bootstrap_data) <- paste0("rep", seq_len(reps))
        colnames(bootstrap_data) <- colnames(spec)

        if (isTRUE(store_gene_data)) {
            messager("Computing gene scores.", v = verbose)
            messager("Resampling random genes.", v = verbose)
            sort_idx_mat <- replicate(reps, sample.int(n_genes, n_hits))
            if (!is.matrix(sort_idx_mat)) {
                sort_idx_mat <- matrix(sort_idx_mat, nrow = n_hits, ncol = reps)
            }
            storage.mode(sort_idx_mat) <- "integer"
            mean_sorted <- .Call(ewce_bootstrap_mean_sorted, spec_dense, sort_idx_mat)
            colnames(mean_sorted) <- colnames(spec)

            hit_exp <- spec[hits, , drop = FALSE]
            celltypes <- colnames(spec)
            gene_data <- lapply(stats::setNames(celltypes, celltypes), function(cc) {
                hv <- as.numeric(hit_exp[, cc])
                ord <- order(hv)
                hit_exp2 <- hv[ord]
                hit_exp_names <- rownames(hit_exp)[ord]
                data.table::data.table(
                    gene = hit_exp_names,
                    boot = mean_sorted[, cc] * 100,
                    hit = hit_exp2 * 100,
                    rank = order(hit_exp2, decreasing = TRUE)
                )
            }) |> data.table::rbindlist(use.names = TRUE, idcol = "CellType")
            data.table::setorderv(
                gene_data,
                cols = c("CellType", "hit"),
                order = c(1, -1)
            )
            gene_data[, rank := factor(rank,
                levels = rev(unique(sort(rank))),
                ordered = TRUE
            )]
            gene_data[, p := sum(hit < boot) / .N, by = c("CellType", "rank")]
            gene_data[, q := stats::p.adjust(p, method = "bonf"), by = c("CellType", "rank")]

            gc_vec <- fast_res$gene_counts
            nz <- which(gc_vec > 0L)
            gene_counts <- data.table::data.table(
                gene = spec_genes[nz],
                count = as.integer(gc_vec[nz]),
                reps = reps,
                proportion_reps = gc_vec[nz] / reps
            )
            gene_data <- data.table::merge.data.table(
                gene_data,
                gene_counts,
                all.x = TRUE,
                by = "gene"
            )
        } else {
            gene_data <- NULL
        }
    } else {
        #### Parallelise bootstrapping ####
        bootstrap_list <- get_summed_proportions_iterate(
            reps=reps,
            geneSizeControl=geneSizeControl,
            control_network=control_network,
            controlledCT=controlledCT,
            controlled_bootstrap_set=controlled_bootstrap_set,
            combinedGenes=combinedGenes,
            hits=hits,
            sct_data=sct_data,
            annotLevel=annotLevel,
            no_cores=no_cores)
        #### Get gene scores #####
        if(isTRUE(store_gene_data)){
          gene_data <- compute_gene_scores(sct_data = sct_data, 
                                           annotLevel = annotLevel, 
                                           bootstrap_list = bootstrap_list, 
                                           hits = hits, 
                                           combinedGenes = combinedGenes,
                                           verbose = verbose)
        } else {
          gene_data <- NULL
        } 
        #### Get celltypes scores ####
        bootstrap_data <- as.matrix(
            lapply(bootstrap_list,function(x){x$celltypes}) |>
                data.table::rbindlist(),
            rownames = paste0("rep",seq_len(reps)))
    }
    return(list(
        hit.cells = hit.cells,
        gene_data = gene_data,
        bootstrap_data = bootstrap_data,
        controlledCT = controlledCT
    ))
}
