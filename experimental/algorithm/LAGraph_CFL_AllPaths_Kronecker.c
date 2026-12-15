//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_Kronecker.c: Context-Free Language All Paths via
// Kronecker Product (multi-source BFS)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Arthur Kulik (@Mamontyonok), South Ural State University;
// Ilhom Kombaev (@homka122), Semyon Grigorev (@gsvgit), St. Petersburg State
// University.

//------------------------------------------------------------------------------

// Code is based on the matrix-based CFPQ algorithm described in the
// following dissertation: * Rustam Azimov, "Context-Free Path Querying
// Using Linear Algebra", Saint Petersburg State University, 2022, URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

//------------------------------------------------------------------------------
// Algorithm overview
//
// The query is answered on the Kronecker (tensor) product of the RSM state
// space and the graph vertex space: a combined state is a pair (q, v) of an
// RSM state q and a graph vertex v, stored as row q*g_dim + v of a
// kronecker_dim-by-kronecker_dim matrix (kronecker_dim = r_dim * g_dim).
//
// The combined transition matrix adj_work is built in the setup as the sum
// over terminals t of kron(rsm->terminal_matrices[t], adj_matrices[t]): a
// terminal transition q -> q' labeled t moves (q, v) to (q', v') whenever
// v -> v' is a t-edge of the graph. Nonterminals are not in adj_work
// initially; they are added as the query discovers the pairs they accept
// (below). A nonterminal whose start state is final accepts the empty word,
// so its transitions kron(nonterminal_matrices[nt], I) are added to adj_work
// up front and outputs[nt] starts as the identity.
//
// The main loop is a multi-source BFS over combined states. Frontier and
// Reach have one row per (nonterminal, source vertex) pair; row nt*g_dim + s
// tracks the combined states reached from the initial configuration
// (start_states[nt], s). Each sweep:
//   1. for every nonterminal nt, extract the frontier rows of nt (row_block)
//      and compute delta = row_block * final_sel[nt] under ANY/PAIR, masked
//      against outputs[nt] (GrB_DESC_RSC): the new (v -> v') pairs accepted
//      by nt in this sweep. Add delta to outputs[nt] and the macro-
//      transitions kron(nonterminal_matrices[nt], delta) to DeltaM: an entry
//      (q, v) -> (q', v') means "call nt at (q, v), accept v -> v', return
//      to q' at v'".
//   2. advance the frontier along the known transitions:
//      NextFrontier = (Frontier * adj_work) restricted to states not in
//      Reach (GrB_DESC_RSC), then add (Reach * DeltaM) restricted to states
//      not in Reach (GrB_DESC_SC): a new macro-transition may be entered
//      from any already-reached state, not only from the current frontier.
//   3. Reach |= NextFrontier; swap Frontier and NextFrontier.
// Sweeps stop when the frontier is empty.
//
// All operations use the Boolean ANY/PAIR semiring: ANY (OR) combines the
// alternative ways to reach a combined state, PAIR (AND) combines the two
// factors of a concatenation.
//
// Example:
//
// Graph:          0 --a--> 1 --b--> 2
// RSM for S -> aSb | ab:  q0 --a--> q1, q1 --S--> q1, q1 --b--> q2 (final).
// Query from source 0: the combined states (q0, 0) -> (q1, 1) -> (q2, 2)
// are reached, so outputs[S] = {(0, 2)} (the word "ab").
//
//------------------------------------------------------------------------------

// Variant-specific workspace: start_matrix (the initial frontier seed) and
// Reach (the multi-source BFS reached set), in addition to the shared
// workspace released by LG_FREE_KRONECKER_WORK.
#define LG_FREE_WORK                                                         \
{                                                                            \
    GrB_free (&start_matrix);                                                \
    GrB_free (&Reach);                                                       \
    LG_FREE_KRONECKER_WORK;                                                  \
}

#include "LAGraph_CFL_Kronecker_internal.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_maxdim.h"
#include <LAGraphX.h>

//------------------------------------------------------------------------------
// LAGraph_CFL_Kronecker_setup: shared setup for LAGraph_CFL_AllPaths_Kronecker
// and LAGraph_CFL_AllPaths_Kronecker_incr
//------------------------------------------------------------------------------

GrB_Info LAGraph_CFL_Kronecker_setup
(
    // In/out
    GrB_Matrix *outputs,
    // Out
    GrB_Index *nt_count,
    GrB_Index *g_dim,
    GrB_Index *r_dim,
    GrB_Index *kronecker_dim,
    GrB_Matrix *identity_matrix,
    GrB_Matrix *adj_work,
    GrB_Matrix *row_block,
    GrB_Matrix *delta,
    GrB_Matrix *final_column,
    GrB_Matrix **final_sel,
    // In
    const GrB_Matrix *adj_matrices,
    GrB_Index terms_count,
    const RSM *rsm,
    char *msg
)
{
#if LAGRAPH_SUITESPARSE

    *nt_count = 0;
    *g_dim = 0;
    *r_dim = 0;
    *kronecker_dim = 0;
    *identity_matrix = NULL;
    *adj_work = NULL;
    *row_block = NULL;
    *delta = NULL;
    *final_column = NULL;
    *final_sel = NULL;
    GrB_Vector ones_diag = NULL;
    GrB_Matrix *sel = NULL; // local alias for *final_sel (the array of
                            // per-nonterminal selection matrices)

    // The shared LG_FREE_ALL references the entry function's locals, so
    // the helper manages its own workspace with a local FREE_INNER hook.
#undef FREE_INNER
#define FREE_INNER()                                                   \
    {                                                                        \
        GrB_free (&ones_diag);                                               \
        GrB_free (identity_matrix);                                          \
        GrB_free (adj_work);                                                 \
        GrB_free (row_block);                                                \
        GrB_free (delta);                                                    \
        GrB_free (final_column);                                             \
        if (sel != NULL)                                                     \
        {                                                                    \
            for (GrB_Index k = 0; k < *nt_count; ++k)                          \
            {                                                                \
                GrB_free (&sel [k]);                                         \
            }                                                                \
        }                                                                    \
        LAGraph_Free ((void **) &sel, NULL);                                 \
        for (GrB_Index k = 0; k < *nt_count; ++k)                              \
        {                                                                    \
            GrB_free (&outputs [k]);                                         \
        }                                                                    \
    }

    ASSERT_INNER_MSG (outputs != NULL, GrB_NULL_POINTER,
        "The outputs array cannot be null.");

    // Shared strong validators: the RSM struct and the adjacency matrices.
    // check_adj_matrices derives the vertex count g_dim from adj_matrices[0].
    TRY_INNER (LAGraph_CFL_check_rsm (rsm, msg));
    // The RSM and the graph must describe the same terminal alphabet.
    ASSERT_INNER_MSG (rsm->terminal_count == (GrB_Index)terms_count,
        GrB_INVALID_VALUE, "terms_count must equal rsm->terminal_count.");
    TRY_INNER (LAGraph_CFL_check_adj_matrices (adj_matrices, terms_count, g_dim, msg));

    // The flattened Kronecker workspace (Q x V) must fit in a GraphBLAS matrix.
    ASSERT_INNER_MSG (product_fits (rsm->state_count, *g_dim), GrB_INVALID_VALUE,
        "Kronecker dimension exceeds the GraphBLAS limit.");

    *nt_count = rsm->nonterminal_count;
    for (GrB_Index nt = 0; nt < *nt_count; ++nt)
    {
        outputs [nt] = NULL;
    }

    *r_dim = rsm->state_count;
    *kronecker_dim = *r_dim * *g_dim;

    TRY_INNER (GrB_Vector_new (&ones_diag, GrB_BOOL, *g_dim));
    TRY_INNER (GrB_Vector_assign_BOOL (ones_diag, NULL, NULL, true, GrB_ALL,
        *g_dim, NULL));
    TRY_INNER (GrB_Matrix_diag (identity_matrix, ones_diag, 0));
    TRY_INNER (GrB_free (&ones_diag));

    TRY_INNER (GrB_Matrix_new (adj_work, GrB_BOOL, *kronecker_dim,
        *kronecker_dim));
    TRY_INNER (GrB_Matrix_new (row_block, GrB_BOOL, *g_dim, *kronecker_dim));
    TRY_INNER (GrB_Matrix_new (delta, GrB_BOOL, *g_dim, *g_dim));
    TRY_INNER (GrB_Matrix_new (final_column, GrB_BOOL, *r_dim, 1));
    TRY_INNER (LAGraph_Calloc ((void **) &sel, *nt_count,
        sizeof (GrB_Matrix), msg));

    for (GrB_Index t = 0; t < terms_count; ++t)
    {
        TRY_INNER (GrB_kronecker (*adj_work, NULL, GxB_ANY_BOOL, GxB_PAIR_BOOL,
            rsm->terminal_matrices [t], adj_matrices [t], NULL));
    }

    for (GrB_Index nt = 0; nt < *nt_count; ++nt)
    {
        GrB_Index s = rsm->start_states [nt];

        bool is_final = false;
        GrB_Info info = GrB_Vector_extractElement_BOOL (&is_final,
            rsm->final_states [nt], s);
        // GrB_NO_VALUE means the start state is not marked final; it is not
        // an error. It is handled explicitly because GRB_TRY only catches
        // negative codes and would silently let GrB_NO_VALUE through.
        if (info == GrB_NO_VALUE)
        {
            is_final = false;
        }
        else if (info < GrB_SUCCESS)
        {
            FREE_INNER ();
            return (info);
        }

        if (is_final)
        {
            TRY_INNER (GrB_Matrix_dup (&outputs [nt], *identity_matrix));
            TRY_INNER (GrB_kronecker (*adj_work, NULL, GxB_ANY_BOOL,
                GxB_PAIR_BOOL, rsm->nonterminal_matrices [nt],
                *identity_matrix, NULL));
        }
        else
        {
            TRY_INNER (GrB_Matrix_new (&outputs [nt], GrB_BOOL, *g_dim,
                *g_dim));
        }

        TRY_INNER (GrB_Col_assign (*final_column, NULL, NULL,
            rsm->final_states [nt], GrB_ALL, *r_dim, 0, NULL));
        TRY_INNER (GrB_Matrix_new (&sel [nt], GrB_BOOL, *kronecker_dim,
            *g_dim));
        TRY_INNER (GrB_kronecker (sel [nt], NULL, NULL, GxB_PAIR_BOOL,
            *final_column, *identity_matrix, NULL));
    }

    *final_sel = sel;

#undef FREE_INNER

    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// LAGraph_CFL_Kronecker_extract_pairs: shared per-nonterminal pair extraction
// (see the declaration in LAGraph_CFL_Kronecker_internal.h for the contract).
GrB_Info LAGraph_CFL_Kronecker_extract_pairs
(
    GrB_Matrix DeltaM,
    GrB_Matrix *outputs,
    GrB_Matrix src,
    GrB_Matrix row_block,
    GrB_Matrix delta,
    GrB_Matrix *final_sel,
    GrB_Scalar false_scalar,
    const GrB_Index *row_start,
    const RSM *rsm,
    GrB_Index nt_count,
    GrB_Index g_dim,
    GrB_Index kronecker_dim,
    char *msg
)
{
#if LAGRAPH_SUITESPARSE

    // No local allocations: FREE_INNER is the no-op. (setup #undefs its own
    // hook, so re-establish the default here.)
    #undef FREE_INNER
    #define FREE_INNER()

    for (GrB_Index nt = 0; nt < nt_count; ++nt)
    {
        GrB_Index rs = (row_start != NULL) ? row_start [nt] : nt;
        GrB_Index rows [2] = { rs * g_dim, (rs + 1) * g_dim - 1 };
        TRY_INNER (GrB_Matrix_extract (row_block, NULL, NULL, src, rows,
            GxB_RANGE, GrB_ALL, kronecker_dim, NULL));

        // delta = row_block * final_sel[nt]: the (v -> v') pairs accepted by
        // nt; RSC keeps only pairs not yet in outputs[nt].
        TRY_INNER (GrB_mxm (delta, outputs [nt], NULL, GxB_ANY_PAIR_BOOL,
            row_block, final_sel [nt], GrB_DESC_RSC));

        GrB_Index delta_nvals;
        TRY_INNER (GrB_Matrix_nvals (&delta_nvals, delta));
        if (delta_nvals > 0)
        {
            // Remember the accepted pairs and add the corresponding
            // macro-transitions to DeltaM.
            TRY_INNER (GxB_eWiseUnion (outputs [nt], NULL, NULL, GxB_LOR_BOOL,
                outputs [nt], false_scalar, delta, false_scalar, NULL));
            TRY_INNER (GrB_kronecker (DeltaM, NULL, GxB_ANY_BOOL,
                GxB_PAIR_BOOL, rsm->nonterminal_matrices [nt], delta,
                NULL));
        }
    }

    #undef FREE_INNER
    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths_Kronecker
(
    GrB_Matrix *M_intersect_out,
    GrB_Matrix *outputs,
    const GrB_Matrix *adj_matrices,
    GrB_Index terms_count,
    const RSM *rsm,
    char *msg
)
{
#if LAGRAPH_SUITESPARSE

    GrB_Matrix identity_matrix = NULL, start_matrix = NULL, final_column = NULL;
    GrB_Matrix adj_work = NULL, DeltaM = NULL; // DeltaM: new Kronecker
                                               // transitions of the current sweep
    GrB_Matrix Reach = NULL;
    GrB_Matrix Frontier = NULL, NextFrontier = NULL;
    GrB_Matrix row_block = NULL, delta = NULL; // delta: new (v -> v') pairs of
                                               // one nonterminal in a sweep
    GrB_Matrix *final_sel = NULL;
    GrB_Index nt_count = 0;
    GrB_Index g_dim = 0, r_dim = 0, kronecker_dim = 0;
    KRONECKER_FALSE_SCALAR (false_scalar);
    LG_CLEAR_MSG;

    LG_ASSERT_MSG (M_intersect_out != NULL, GrB_NULL_POINTER,
        "The output matrix pointer cannot be null.");
    *M_intersect_out = NULL;

    LG_TRY (LAGraph_CFL_Kronecker_setup (outputs, &nt_count, &g_dim, &r_dim,
        &kronecker_dim, &identity_matrix, &adj_work, &row_block, &delta,
        &final_column, &final_sel, adj_matrices, terms_count, rsm, msg));

    GrB_Index sources_count = (GrB_Index)nt_count * g_dim;

    GRB_TRY (GrB_Matrix_new (&start_matrix, GrB_BOOL, nt_count, r_dim));
    for (GrB_Index nt = 0; nt < nt_count; ++nt)
    {
        GRB_TRY (GrB_Matrix_setElement_BOOL (start_matrix, true, nt,
            rsm->start_states [nt]));
    }
    GRB_TRY (GrB_Matrix_new (&DeltaM, GrB_BOOL, kronecker_dim, kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&Frontier, GrB_BOOL, sources_count,
        kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&NextFrontier, GrB_BOOL, sources_count,
        kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&Reach, GrB_BOOL, sources_count, kronecker_dim));

    GRB_TRY (GrB_kronecker (Frontier, NULL, NULL, GxB_PAIR_BOOL, start_matrix,
        identity_matrix, NULL));
    GRB_TRY (GrB_Matrix_dup (&Reach, Frontier));

    GrB_Index frontier_nvals;
    GRB_TRY (GrB_Matrix_nvals (&frontier_nvals, Frontier));
    while (frontier_nvals > 0)
    {
        // Step 1: discover the (v -> v') pairs each nonterminal accepts in
        // this sweep, and turn them into macro-transitions.
        GRB_TRY (GrB_Matrix_clear (DeltaM));
        LG_TRY (LAGraph_CFL_Kronecker_extract_pairs (DeltaM, outputs, Frontier,
            row_block, delta, final_sel, false_scalar, NULL, rsm, nt_count,
            g_dim, kronecker_dim, msg));

        // Step 2: advance the frontier along the known transitions, keeping
        // only combined states not in Reach (RSC = replace + structure of
        // the mask + complement of the mask).
        GRB_TRY (GrB_mxm (NextFrontier, Reach, NULL, GxB_ANY_PAIR_BOOL,
            Frontier, adj_work, GrB_DESC_RSC));

        GrB_Index new_edges;
        GRB_TRY (GrB_Matrix_nvals (&new_edges, DeltaM));
        if (new_edges > 0)
        {
            // Also advance along the new macro-transitions, from any reached
            // state (SC = structure of the mask + complement of the mask,
            // accumulating into NextFrontier). Merge them into adj_work so
            // later sweeps can traverse them as ordinary transitions.
            GRB_TRY (GrB_mxm (NextFrontier, Reach, GxB_ANY_BOOL,
                GxB_ANY_PAIR_BOOL, Reach, DeltaM, GrB_DESC_SC));
            GRB_TRY (GxB_eWiseUnion (adj_work, NULL, NULL, GxB_LOR_BOOL,
                adj_work, false_scalar, DeltaM, false_scalar, NULL));
        }

        // Step 3: mark the new states as reached and make them the frontier.
        GRB_TRY (GxB_eWiseUnion (Reach, NULL, NULL, GxB_LOR_BOOL, Reach,
            false_scalar, NextFrontier, false_scalar, NULL));

        GrB_Matrix temp = Frontier;
        Frontier = NextFrontier;
        NextFrontier = temp;
        GRB_TRY (GrB_Matrix_nvals (&frontier_nvals, Frontier));
    }

    *M_intersect_out = adj_work;
    adj_work = NULL;
    LG_FREE_WORK;
    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
