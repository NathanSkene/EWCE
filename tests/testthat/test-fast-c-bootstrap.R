test_that("fast C bootstrap and sparse CTD helpers match reference semantics", {
    set.seed(123)
    n_genes <- 200L
    n_ct <- 8L
    genes <- paste0("G", seq_len(n_genes))
    cts <- paste0("CT", seq_len(n_ct))
    exp_mat <- Matrix::sparseMatrix(
        i = sample.int(n_genes, 1200L, replace = TRUE),
        j = sample.int(120L, 1200L, replace = TRUE),
        x = as.numeric(sample.int(10L, 1200L, replace = TRUE)),
        dims = c(n_genes, 120L),
        dimnames = list(genes, paste0("C", seq_len(120L)))
    )
    annot <- sample(cts, 120L, replace = TRUE)

    # Sparse mean_exp and specificity parity against dense/reference calculation
    lvl <- EWCE:::calculate_meanexp_for_level(
        list(annot = annot), exp_mat, as_sparse = TRUE, verbose = FALSE
    )
    mm <- stats::model.matrix(~ 0 + annot)
    colnames(mm) <- names(table(annot))
    ref_mean <- as.matrix(exp_mat %*% mm)
    cc <- table(annot)
    for (i in seq_len(ncol(ref_mean))) ref_mean[, i] <- ref_mean[, i] / cc[i]
    expect_equal(as.matrix(lvl$mean_exp), ref_mean, tolerance = 1e-12)

    lvl <- EWCE:::calculate_specificity_for_level(
        lvl, matrix_name = "mean_exp", as_sparse = TRUE, verbose = FALSE
    )
    norm_ref <- t(t(ref_mean) * (1 / colSums(ref_mean)))
    ref_spec <- norm_ref / (rowSums(norm_ref, na.rm = TRUE) + 1e-12)
    expect_equal(as.matrix(lvl$specificity), ref_spec, tolerance = 1e-12)

    # Bootstrap parity against pure-R iterate helper (including gene_data)
    sct_data <- list(lvl)
    hits <- genes[seq_len(15L)]
    set.seed(99)
    res_fast <- EWCE:::get_summed_proportions(
        hits = hits,
        sct_data = sct_data,
        annotLevel = 1L,
        reps = 40L,
        no_cores = 1L,
        geneSizeControl = FALSE,
        controlledCT = NULL,
        store_gene_data = TRUE,
        verbose = FALSE
    )
    set.seed(99)
    bl <- EWCE:::get_summed_proportions_iterate(
        reps = 40L,
        geneSizeControl = FALSE,
        control_network = NULL,
        controlledCT = NULL,
        controlled_bootstrap_set = NULL,
        combinedGenes = genes,
        hits = hits,
        sct_data = sct_data,
        annotLevel = 1L,
        no_cores = 1L
    )
    ref_boot <- as.matrix(
        data.table::rbindlist(lapply(bl, function(x) x$celltypes)),
        rownames = paste0("rep", seq_len(40L))
    )
    expect_identical(res_fast$bootstrap_data, ref_boot)
    expect_identical(dimnames(res_fast$bootstrap_data), dimnames(ref_boot))
    expect_true(data.table::is.data.table(res_fast$gene_data))
    expect_equal(nrow(res_fast$gene_data), length(hits) * n_ct)

    # Exact bit-for-bit gene_data$boot parity against pure-R compute_gene_scores()
    set.seed(99)
    res_gene_fast <- EWCE:::get_summed_proportions(
        hits = hits,
        sct_data = sct_data,
        annotLevel = 1L,
        reps = 40L,
        no_cores = 1L,
        geneSizeControl = FALSE,
        controlledCT = NULL,
        store_gene_data = TRUE,
        verbose = FALSE
    )
    rng_fast <- .Random.seed
    set.seed(99)
    bl_gene <- EWCE:::get_summed_proportions_iterate(
        reps = 40L,
        geneSizeControl = FALSE,
        control_network = NULL,
        controlledCT = NULL,
        controlled_bootstrap_set = NULL,
        combinedGenes = genes,
        hits = hits,
        sct_data = sct_data,
        annotLevel = 1L,
        no_cores = 1L
    )
    ref_gene_data <- EWCE:::compute_gene_scores(
        sct_data = sct_data,
        annotLevel = 1L,
        bootstrap_list = bl_gene,
        hits = hits,
        combinedGenes = genes,
        verbose = FALSE
    )
    rng_ref <- .Random.seed
    expect_identical(as.data.frame(res_gene_fast$gene_data), as.data.frame(ref_gene_data))
    expect_identical(rng_fast, rng_ref)

    # Duplicate-gene deduplication parity (matches geneSizeControl sampling with replacement)
    set.seed(7)
    ctrl_net <- matrix(
        sample(genes[seq_len(10L)], 40L * 15L, replace = TRUE),
        nrow = 40L,
        ncol = 15L
    )
    res_dup <- EWCE:::get_summed_proportions(
        hits = hits,
        sct_data = sct_data,
        annotLevel = 1L,
        reps = 40L,
        no_cores = 1L,
        geneSizeControl = TRUE,
        control_network = ctrl_net,
        controlledCT = NULL,
        store_gene_data = FALSE,
        verbose = FALSE
    )
    bl_dup <- EWCE:::get_summed_proportions_iterate(
        reps = 40L,
        geneSizeControl = TRUE,
        control_network = ctrl_net,
        controlledCT = NULL,
        controlled_bootstrap_set = NULL,
        combinedGenes = genes,
        hits = hits,
        sct_data = sct_data,
        annotLevel = 1L,
        no_cores = 1L
    )
    ref_dup <- as.matrix(
        data.table::rbindlist(lapply(bl_dup, function(x) x$celltypes)),
        rownames = paste0("rep", seq_len(40L))
    )
    expect_identical(res_dup$bootstrap_data, ref_dup)

    # Controlled bootstrap geneset and list network return valid shapes
    set.seed(11)
    cset <- EWCE:::generate_controlled_bootstrap_geneset(
        hits = hits, sct_data = sct_data, annotLevel = 1L,
        reps = 20L, controlledCT = cts[1L], verbose = FALSE
    )
    expect_equal(dim(cset), c(length(hits), 20L))

    df_q <- data.frame(
        HGNC.symbol = genes,
        uniq_quad = paste0("q", sample.int(4L, n_genes, replace = TRUE)),
        stringsAsFactors = FALSE
    )
    lnet <- EWCE:::create_list_network(df_q, hits, reps = 25L, no_cores = 1L)
    expect_equal(dim(lnet), c(25L, length(hits)))
})
