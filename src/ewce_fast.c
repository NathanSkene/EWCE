#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <stddef.h>

/*
 * Fast bootstrap enrichment summed specificities and gene occurrence counts.
 *
 * spec_mat : dense numeric matrix (n_genes x n_ct), column-major
 * idx_mat  : integer matrix (n_hits x reps), 1-based row indices into spec_mat
 *
 * Matches EWCE's cell_list_dist() duplicate semantics: a gene appearing more
 * than once in a replicate column is counted once in bootstrap_data (matching
 * `rownames(spec) %in% hits`), while gene_counts counts every valid draw
 * (matching `unlist(genes) |> table()`).
 */
SEXP ewce_bootstrap_sum_props(SEXP spec_mat, SEXP idx_mat) {
    if (!Rf_isMatrix(spec_mat) || TYPEOF(spec_mat) != REALSXP) {
        Rf_error("spec_mat must be a dense numeric matrix.");
    }
    if (!Rf_isMatrix(idx_mat) || TYPEOF(idx_mat) != INTSXP) {
        Rf_error("idx_mat must be an integer matrix.");
    }

    const int n_genes = Rf_nrows(spec_mat);
    const int n_ct = Rf_ncols(spec_mat);
    const int n_hits = Rf_nrows(idx_mat);
    const int reps = Rf_ncols(idx_mat);

    const double *spec = REAL(spec_mat);
    const int *idx = INTEGER(idx_mat);

    SEXP out_list = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP boot_mat = PROTECT(Rf_allocMatrix(REALSXP, reps, n_ct));
    SEXP gene_counts = PROTECT(Rf_allocVector(INTSXP, n_genes));

    double *boot = REAL(boot_mat);
    int *gcnt = INTEGER(gene_counts);
    for (int g = 0; g < n_genes; ++g) {
        gcnt[g] = 0;
    }

    int *seen = (int *)R_Calloc((size_t)(n_genes > 0 ? n_genes : 1), int);
    int *u_idx = (int *)R_Calloc((size_t)(n_hits > 0 ? n_hits : 1), int);

    for (int r = 0; r < reps; ++r) {
        const int stamp = r + 1;
        const int *col_idx = idx + (size_t)r * (size_t)n_hits;
        int n_u = 0;

        for (int k = 0; k < n_hits; ++k) {
            const int gi1 = col_idx[k];
            if (gi1 == NA_INTEGER || gi1 < 1 || gi1 > n_genes) {
                continue;
            }
            const int gi = gi1 - 1;
            gcnt[gi] += 1;
            if (seen[gi] != stamp) {
                seen[gi] = stamp;
                u_idx[n_u++] = gi;
            }
        }

        for (int c = 0; c < n_ct; ++c) {
            const double *scol = spec + (size_t)c * (size_t)n_genes;
            double acc = 0.0;
            for (int k = 0; k < n_u; ++k) {
                acc += scol[u_idx[k]];
            }
            boot[(size_t)r + (size_t)c * (size_t)reps] = acc;
        }
    }

    R_Free(u_idx);
    R_Free(seen);

    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(nms, 0, Rf_mkChar("bootstrap_data"));
    SET_STRING_ELT(nms, 1, Rf_mkChar("gene_counts"));
    Rf_setAttrib(out_list, R_NamesSymbol, nms);

    SET_VECTOR_ELT(out_list, 0, boot_mat);
    SET_VECTOR_ELT(out_list, 1, gene_counts);

    UNPROTECT(4);
    return out_list;
}

/*
 * Fast mean of sorted replicate specificities without materializing the full
 * n_ct x reps x n_hits array.
 *
 * Returns a numeric matrix (n_hits x n_ct) whose column c is the column-mean
 * of sorted specificity vectors across all replicates.
 */
SEXP ewce_bootstrap_mean_sorted(SEXP spec_mat, SEXP idx_mat) {
    if (!Rf_isMatrix(spec_mat) || TYPEOF(spec_mat) != REALSXP) {
        Rf_error("spec_mat must be a dense numeric matrix.");
    }
    if (!Rf_isMatrix(idx_mat) || TYPEOF(idx_mat) != INTSXP) {
        Rf_error("idx_mat must be an integer matrix.");
    }

    const int n_genes = Rf_nrows(spec_mat);
    const int n_ct = Rf_ncols(spec_mat);
    const int n_hits = Rf_nrows(idx_mat);
    const int reps = Rf_ncols(idx_mat);

    const double *spec = REAL(spec_mat);
    const int *idx = INTEGER(idx_mat);

    SEXP out_mat = PROTECT(Rf_allocMatrix(REALSXP, n_hits, n_ct));
    double *out = REAL(out_mat);
    const size_t total_out = (size_t)n_hits * (size_t)n_ct;
    for (size_t i = 0; i < total_out; ++i) {
        out[i] = 0.0;
    }

    if (reps > 0 && n_hits > 0 && n_ct > 0) {
        double *buf = (double *)R_Calloc((size_t)n_hits, double);
        int *seen = (int *)R_Calloc((size_t)(n_genes > 0 ? n_genes : 1), int);
        int *u_idx = (int *)R_Calloc((size_t)n_hits, int);

        for (int r = 0; r < reps; ++r) {
            const int stamp = r + 1;
            const int *col_idx = idx + (size_t)r * (size_t)n_hits;
            int n_u = 0;
            for (int k = 0; k < n_hits; ++k) {
                const int gi1 = col_idx[k];
                if (gi1 == NA_INTEGER || gi1 < 1 || gi1 > n_genes) {
                    continue;
                }
                const int gi = gi1 - 1;
                if (seen[gi] != stamp) {
                    seen[gi] = stamp;
                    u_idx[n_u++] = gi;
                }
            }
            if (n_u != n_hits) {
                R_Free(u_idx);
                R_Free(seen);
                R_Free(buf);
                Rf_error("Expected %d unique valid indices in replicate %d, got %d.",
                         n_hits, r + 1, n_u);
            }

            for (int c = 0; c < n_ct; ++c) {
                const double *scol = spec + (size_t)c * (size_t)n_genes;
                for (int k = 0; k < n_hits; ++k) {
                    buf[k] = scol[u_idx[k]];
                }
                R_rsort(buf, n_hits);
                double *ocol = out + (size_t)c * (size_t)n_hits;
                for (int k = 0; k < n_hits; ++k) {
                    ocol[k] += buf[k];
                }
            }
        }

        const double inv_reps = 1.0 / (double)reps;
        for (size_t i = 0; i < total_out; ++i) {
            out[i] *= inv_reps;
        }

        R_Free(u_idx);
        R_Free(seen);
        R_Free(buf);
    }

    UNPROTECT(1);
    return out_mat;
}
