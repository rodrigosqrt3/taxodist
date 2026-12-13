/*
 * Pairwise taxonomic distances from the MRCA index of a set of lineages.
 *
 * The lineages are sorted lexicographically by the identifiers of their
 * nodes (see .mrca_index() in R/distance.R). In that order the MRCA depth of
 * two lineages is the minimum of the common-prefix lengths of all adjacent
 * pairs between them, so the depths from one lineage to all others follow
 * from two running minima. The distance of every pair is then computed from
 * the MRCA depth and the depths of the two lineages, with the formulas of
 * .metric_values() (R/distance.R), which this code must reproduce exactly.
 */

#include <limits.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include "taxodist.h"

/* Metric codes: the position of the metric in .distance_metrics, from 0. */
#define METRIC_RECIPROCAL 0
#define METRIC_PATH 1
#define METRIC_WU_PALMER 2
#define METRIC_RANKED 3

static double metric_value(int metric, int h, int da, int db)
{
    if (h > 0 && h == da && h == db) return 0.0;
    switch (metric) {
    case METRIC_RECIPROCAL:
        return 1.0 / h;
    case METRIC_PATH:
        return h == 0 ? R_PosInf : (double) (da + db) - 2.0 * h;
    case METRIC_WU_PALMER:
        return 1.0 - 2.0 * h / (double) (da + db);
    default: /* METRIC_RANKED */
        return h == 0 ? R_PosInf : ((double) (da + db) - 2.0 * h) / 2.0;
    }
}

/*
 * adj:     common prefix of sorted neighbours (integer, length n - 1)
 * pos:     sorted position of each lineage, from 1 (integer, length n)
 * lens:    number of nodes of each lineage (integer, length n)
 * missing: lineages that could not be resolved (logical, length n)
 * metric:  metric code (integer)
 *
 * Returns the lower triangle in `dist` storage order (column by column),
 * NA for pairs with a missing lineage.
 */
SEXP taxodist_pairwise(SEXP adj, SEXP pos, SEXP lens, SEXP missing, SEXP metric)
{
    const int n = LENGTH(pos);
    const int *a = INTEGER(adj);
    const int *p = INTEGER(pos);
    const int *len = INTEGER(lens);
    const int *miss = LOGICAL(missing);
    const int code = asInteger(metric);

    SEXP out = PROTECT(allocVector(REALSXP, (R_xlen_t) n * (n - 1) / 2));
    double *values = REAL(out);
    int *depth = (int *) R_alloc(n, sizeof(int));
    R_xlen_t k = 0;

    for (int j = 0; j < n - 1; j++) {
        const int pj = p[j] - 1;
        int run = INT_MAX;
        depth[pj] = len[j];
        for (int q = pj + 1; q < n; q++) {
            if (a[q - 1] < run) run = a[q - 1];
            depth[q] = run;
        }
        run = INT_MAX;
        for (int q = pj - 1; q >= 0; q--) {
            if (a[q] < run) run = a[q];
            depth[q] = run;
        }
        for (int i = j + 1; i < n; i++) {
            values[k++] = (miss[i] || miss[j])
                ? NA_REAL
                : metric_value(code, depth[p[i] - 1], len[i], len[j]);
        }
    }
    UNPROTECT(1);
    return out;
}

static const R_CallMethodDef call_entries[] = {
    {"taxodist_pairwise", (DL_FUNC) &taxodist_pairwise, 5},
    {"taxodist_dmp_read", (DL_FUNC) &taxodist_dmp_read, 2},
    {"taxodist_dmp_names", (DL_FUNC) &taxodist_dmp_names, 2},
    {"taxodist_block_strings", (DL_FUNC) &taxodist_block_strings, 2},
    {"taxodist_find_names", (DL_FUNC) &taxodist_find_names, 3},
    {NULL, NULL, 0}
};

void R_init_taxodist(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_entries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}