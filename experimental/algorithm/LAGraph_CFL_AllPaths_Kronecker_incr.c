//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_Kronecker_incr.c: Context-Free Language All Paths via
// Kronecker Product (incremental transitive closure)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Arthur Kulik (@Mamontyonok), South Ural State University;
// Ilhom Kombaev (@homka122), Semyon Grigoriev (@gsvgit), St. Petersburg State
// University.

//------------------------------------------------------------------------------

// Code is based on the "A matrix-based CFPQ algorithm" described in the
// following paper: * Rustam Azimov, Semyon Grigorev, "Context-Free Path
// Querying Using Linear Algebra", URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

//------------------------------------------------------------------------------
// Algorithm overview
//
// Same Kronecker-product formulation as LAGraph_CFL_AllPaths_Kronecker (see
// that file for the combined-state space, the setup, and the ANY/PAIR
// semiring), but the search is organized as an incremental transitive
// closure instead of a multi-source BFS:
//
//   - Closure is the transitive closure of the combined transitions (the
//     terminal transitions plus every macro-transition discovered so far).
//   - Each outer iteration:
//     1. Frontier = DeltaM \ Closure, plus the compositions Closure * DeltaM
//        not yet in Closure (GrB_DESC_RSC / GrB_DESC_SC); Closure |= Frontier.
//        Then close Closure under the new transitions by repeatedly
//        computing NextFrontier = Frontier * Closure \ Closure until the
//        frontier is empty.
//     2. for every nonterminal nt, extract the rows of Closure belonging to
//        nt's start state (row_block) and compute delta = row_block *
//        final_sel[nt] masked against outputs[nt] (GrB_DESC_RSC): the new
//        (v -> v') pairs accepted by nt. Add delta to outputs[nt] and the
//        macro-transitions kron(nonterminal_matrices[nt], delta) to DeltaM.
//     3. stop when DeltaM is empty; otherwise merge DeltaM into adj_work and
//        repeat.
//
// Because Closure is transitively closed, the rows of nt's start state
// already contain every combined state reachable from it, so the accepted
// pairs are read off directly from Closure (all source vertices at once).
//
// Example:
//
// Graph:          0 --a--> 1 --b--> 2
// RSM for S -> aSb | ab:  q0 --a--> q1, q1 --S--> q1, q1 --b--> q2 (final).
// Query from source 0: the combined states (q0, 0) -> (q1, 1) -> (q2, 2)
// are reached, so outputs[S] = {(0, 2)} (the word "ab").
//
//------------------------------------------------------------------------------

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
        for (GrB_Index k = 0; k < nt_count; ++k)                               \
        {                                                                    \
            GrB_free (&final_sel [k]);                                       \
        }                                                                    \
    }                                                                        \
    LAGraph_Free ((void **) &final_sel, NULL);                               \
}

#define LG_FREE_ALL                                                          \
{                                                                            \
    LG_FREE_WORK;                                                            \
    for (GrB_Index k = 0; outputs != NULL && k < nt_count; ++k)                \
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
    GrB_Index terms_count,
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
    GrB_Scalar false_scalar = NULL; // Used with GxB_LOR_BOOL in the
                                    // GxB_eWiseUnion calls below: LOR with the
                                    // false (additive identity) weights makes
                                    // the union a pure pattern union that
                                    // preserves values. GxB_ANY_BOOL must not
                                    // be used there: it returns its second
                                    // operand, so the positions present only
                                    // in the first operand would be written as
                                    // explicit false.
    GrB_Index nt_count = 0;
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
        // Step 1: bring the new transitions (DeltaM) into the closure.
        // Frontier = DeltaM \ Closure (RSC = replace + structure of the mask
        // + complement of the mask), plus the compositions Closure * DeltaM
        // not yet in Closure (SC = structure of the mask + complement of the
        // mask, accumulating into Frontier).
        GRB_TRY(GrB_assign(Frontier, Closure, NULL, DeltaM, GrB_ALL,
            kronecker_dim, GrB_ALL, kronecker_dim, GrB_DESC_RSC));
        GRB_TRY(GrB_mxm(Frontier, Closure, GxB_ANY_BOOL, GxB_ANY_PAIR_BOOL,
            Closure, DeltaM, GrB_DESC_SC));
        GRB_TRY(GxB_eWiseUnion(Closure, NULL, NULL, GxB_LOR_BOOL, Closure,
            false_scalar, Frontier, false_scalar, NULL));

        // Close Closure under the new transitions: repeatedly extend it by
        // one multiplication with the current frontier until nothing new is
        // found.
        GrB_Index frontier_nvals;
        GRB_TRY(GrB_Matrix_nvals(&frontier_nvals, Frontier));
        while (frontier_nvals > 0)
        {
            GRB_TRY(GrB_mxm(NextFrontier, Closure, NULL, GxB_ANY_PAIR_BOOL,
                Frontier, Closure, GrB_DESC_RSC));
            GRB_TRY(GxB_eWiseUnion(Closure, NULL, NULL, GxB_LOR_BOOL, Closure,
                false_scalar, NextFrontier, false_scalar, NULL));

            GrB_Matrix temp = Frontier;
            Frontier = NextFrontier;
            NextFrontier = temp;
            GRB_TRY(GrB_Matrix_nvals(&frontier_nvals, Frontier));
        }

        // Step 2: read off the (v -> v') pairs each nonterminal accepts in
        // this iteration, and turn them into new macro-transitions.
        GRB_TRY(GrB_Matrix_clear(DeltaM));
        for (GrB_Index nt = 0; nt < nt_count; ++nt)
        {
            // row_block: the rows of Closure belonging to nt's start state
            // (one row per source vertex); because Closure is transitively
            // closed, they contain every combined state reachable from
            // (start_states[nt], v).
            GrB_Index s = rsm->start_states[nt];
            GrB_Index rows[2] = { s * g_dim, (s + 1) * g_dim - 1 };
            GRB_TRY(GrB_Matrix_extract(row_block, NULL, NULL, Closure, rows,
                GxB_RANGE, GrB_ALL, kronecker_dim, NULL));

            // delta = row_block * final_sel[nt]: the (v -> v') pairs
            // accepted by nt; RSC keeps only pairs not yet in outputs[nt].
            GRB_TRY(GrB_mxm(delta, outputs[nt], NULL, GxB_ANY_PAIR_BOOL,
                row_block, final_sel[nt], GrB_DESC_RSC));

            GrB_Index delta_nvals;
            GRB_TRY(GrB_Matrix_nvals(&delta_nvals, delta));
            if (delta_nvals > 0)
            {
                // Remember the accepted pairs and add the corresponding
                // macro-transitions to DeltaM.
                GRB_TRY(GxB_eWiseUnion(outputs[nt], NULL, NULL, GxB_LOR_BOOL,
                    outputs[nt], false_scalar, delta, false_scalar, NULL));
                GRB_TRY(GrB_kronecker(DeltaM, NULL, GxB_ANY_BOOL,
                    GxB_PAIR_BOOL, rsm->nonterminal_matrices[nt], delta,
                    NULL));
            }
        }

        // Step 3: stop when no new macro-transitions appeared; otherwise
        // merge them into adj_work and repeat.
        GrB_Index new_edges;
        GRB_TRY(GrB_Matrix_nvals(&new_edges, DeltaM));
        if (new_edges == 0) break;

        GRB_TRY(GxB_eWiseUnion(adj_work, NULL, NULL, GxB_LOR_BOOL, adj_work,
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
