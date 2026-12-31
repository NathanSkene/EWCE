#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP ewce_bootstrap_sum_props(SEXP spec_mat, SEXP idx_mat);
extern SEXP ewce_bootstrap_mean_sorted(SEXP spec_mat, SEXP idx_mat);

static const R_CallMethodDef CallEntries[] = {
    {"ewce_bootstrap_sum_props",   (DL_FUNC) &ewce_bootstrap_sum_props,   2},
    {"ewce_bootstrap_mean_sorted", (DL_FUNC) &ewce_bootstrap_mean_sorted, 2},
    {NULL, NULL, 0}
};

void R_init_EWCE(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
