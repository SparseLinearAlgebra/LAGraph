#define LG_FREE_WORK                                                         \
{                                                                            \
    GrB_free (&identity_matrix);                                             \
    GrB_free (&final_column);                                                \
    GrB_free (&row_block);                                                   \
    GrB_free (&delta);                                                       \
    GrB_free (&DeltaM);                                                      \
    GrB_free (&adj_work);                                                    \
    GrB_free (&false_scalar);                                                \
    GrB_free (&Closure);                                                     \
    GrB_free (&Frontier);                                                    \
    GrB_free (&NextFrontier);                                                \
    if (final_sel != NULL)                                                   \
    {                                                                        \
        for (int64_t k = 0; k < nt_count; ++k)                               \
        {                                                                    \
            GrB_free (&final_sel [k]);                                       \
        }                                                                    \
    }                                                                        \
    LAGraph_Free ((void **) &final_sel, NULL);                               \
}

#define LG_FREE_ALL                                                          \
{                                                                            \
    LG_FREE_WORK;                                                            \
    for (int64_t k = 0; outputs != NULL && k < nt_count; ++k)                \
    {                                                                        \
        GrB_free (&outputs [k]);                                             \
    }                                                                        \
    if (M_intersect_out != NULL) GrB_free (M_intersect_out);                 \
}

#include "LAGraph_CFL_Kronecker_internal.h"
#include "LG_internal.h"
#include <LAGraphX.h>

GrB_Info LAGraph_CFL_AllPaths_Kronecker_incr
(
    GrB_Matrix* M_intersect_out,
    GrB_Matrix* outputs,
    const GrB_Matrix* adj_matrices,
    int64_t terms_count,
    const RSM *rsm,
    char* msg
)
{
#if LAGRAPH_SUITESPARSE

    GrB_Matrix identity_matrix = NULL, final_column = NULL;
    GrB_Matrix adj_work = NULL, DeltaM = NULL, Closure = NULL; // DeltaM: new
                                                               // Kronecker
                                                               // transitions of
                                                               // the current sweep
    GrB_Matrix Frontier = NULL, NextFrontier = NULL;
    GrB_Matrix row_block = NULL, delta = NULL; // delta: new (v -> v') pairs of
                                               // one nonterminal in a sweep
    GrB_Matrix* final_sel = NULL;
    GrB_Scalar false_scalar = NULL; // identity of OR: makes GxB_eWiseUnion
                                    // behave as a pure pattern union
    int64_t nt_count = 0;
    GrB_Index g_dim = 0, r_dim = 0, kronecker_dim = 0;
    LG_CLEAR_MSG;

    LG_ASSERT_MSG(M_intersect_out != NULL, GrB_NULL_POINTER,
        "The output matrix pointer cannot be null.");
    *M_intersect_out = NULL;

    LG_TRY(LAGraph_CFL_Kronecker_setup(outputs, &nt_count, &g_dim, &r_dim,
        &kronecker_dim, &identity_matrix, &adj_work, &row_block, &delta,
        &final_column, &final_sel, adj_matrices, terms_count, rsm, msg));

    GRB_TRY(GrB_Scalar_new(&false_scalar, GrB_BOOL));
    GRB_TRY(GrB_Scalar_setElement_BOOL(false_scalar, false));

    GRB_TRY(GrB_Matrix_new(&Closure, GrB_BOOL, kronecker_dim, kronecker_dim));
    GRB_TRY(GrB_Matrix_new(&Frontier, GrB_BOOL, kronecker_dim, kronecker_dim));
    GRB_TRY(GrB_Matrix_new(&NextFrontier, GrB_BOOL, kronecker_dim,
        kronecker_dim));
    GRB_TRY(GrB_Matrix_dup(&DeltaM, adj_work));

    while (true)
    {
        GRB_TRY(GrB_assign(Frontier, Closure, NULL, DeltaM, GrB_ALL,
            kronecker_dim, GrB_ALL, kronecker_dim, GrB_DESC_RSC));
        GRB_TRY(GrB_mxm(Frontier, Closure, GxB_ANY_BOOL, GxB_ANY_PAIR_BOOL,
            Closure, DeltaM, GrB_DESC_SC));
        GRB_TRY(GxB_eWiseUnion(Closure, NULL, NULL, GxB_ANY_BOOL, Closure,
            false_scalar, Frontier, false_scalar, NULL));

        GrB_Index frontier_nvals;
        GRB_TRY(GrB_Matrix_nvals(&frontier_nvals, Frontier));
        while (frontier_nvals > 0)
        {
            GRB_TRY(GrB_mxm(NextFrontier, Closure, NULL, GxB_ANY_PAIR_BOOL,
                Frontier, Closure, GrB_DESC_RSC));
            GRB_TRY(GxB_eWiseUnion(Closure, NULL, NULL, GxB_ANY_BOOL, Closure,
                false_scalar, NextFrontier, false_scalar, NULL));

            GrB_Matrix temp = Frontier;
            Frontier = NextFrontier;
            NextFrontier = temp;
            GRB_TRY(GrB_Matrix_nvals(&frontier_nvals, Frontier));
        }

        GRB_TRY(GrB_Matrix_clear(DeltaM));
        for (int64_t nt = 0; nt < nt_count; ++nt)
        {
            GrB_Index s = rsm->start_states[nt];
            GrB_Index rows[2] = { s * g_dim, (s + 1) * g_dim - 1 };
            GRB_TRY(GrB_Matrix_extract(row_block, NULL, NULL, Closure, rows,
                GxB_RANGE, GrB_ALL, kronecker_dim, NULL));

            GRB_TRY(GrB_mxm(delta, outputs[nt], NULL, GxB_ANY_PAIR_BOOL,
                row_block, final_sel[nt], GrB_DESC_RSC));

            GrB_Index delta_nvals;
            GRB_TRY(GrB_Matrix_nvals(&delta_nvals, delta));
            if (delta_nvals > 0)
            {
                GRB_TRY(GxB_eWiseUnion(outputs[nt], NULL, NULL, GxB_ANY_BOOL,
                    outputs[nt], false_scalar, delta, false_scalar, NULL));
                GRB_TRY(GrB_kronecker(DeltaM, NULL, GxB_ANY_BOOL,
                    GxB_PAIR_BOOL, rsm->nonterminal_matrices[nt], delta,
                    NULL));
            }
        }

        GrB_Index new_edges;
        GRB_TRY(GrB_Matrix_nvals(&new_edges, DeltaM));
        if (new_edges == 0) break;

        GRB_TRY(GxB_eWiseUnion(adj_work, NULL, NULL, GxB_ANY_BOOL, adj_work,
            false_scalar, DeltaM, false_scalar, NULL));
    }

    *M_intersect_out = adj_work;
    adj_work = NULL;
    LG_FREE_WORK;
    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
