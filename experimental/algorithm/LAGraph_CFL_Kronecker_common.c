//------------------------------------------------------------------------------
// LAGraph_CFL_Kronecker_common.c: shared helpers for the Kronecker AllPaths
// family (LAGraph_CFL_AllPaths_Kronecker and
// LAGraph_CFL_AllPaths_Kronecker_incr)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

// Contributed by Arthur Kulik, South Ural State University;
// Ilhom Kombaev, Semyon Grigorev, St. Petersburg State
// University.

//------------------------------------------------------------------------------

// Code is based on the Kronecker-product CFPQ algorithm described in:
// Egor Orachev, Ilya Epelbaum, Rustam Azimov, Semyon Grigorev,
// "Context-Free Path Querying by Kronecker Product", Advances in Databases
// and Information Systems (ADBIS 2020), Lecture Notes in Computer Science,
// Springer, 2020, DOI: 10.1007/978-3-030-54832-2_6.

//------------------------------------------------------------------------------

#include "LAGraph_CFL_Kronecker_internal.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_maxdim.h"
#include "LAGraph_CFL_common.h"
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
    GrB_Matrix *sel = NULL; // local alias for *final_sel (the array of
                            // per-nonterminal selection matrices)

    // The shared LG_FREE_ALL references the entry function's locals, so
    // the helper manages its own workspace with a local FREE_INNER hook.
#undef FREE_INNER
#define FREE_INNER()                                                   \
    {                                                                        \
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
    TRY_INNER (LAGraph_CFL_check_adj_matrices (adj_matrices, rsm->terminal_count, g_dim, msg));

    // The flattened Kronecker workspace (Q x V) must fit in a GraphBLAS matrix.
    ASSERT_INNER_MSG (product_fits (rsm->state_count, *g_dim), GrB_INVALID_VALUE,
        "Kronecker dimension exceeds the GraphBLAS limit.");

    *nt_count = rsm->nonterminal_count;
    // The multi-source BFS variant's frontier/reached matrices have
    // nt_count * g_dim rows; that product must fit as well.
    ASSERT_INNER_MSG (product_fits (*nt_count, *g_dim), GrB_INVALID_VALUE,
        "Kronecker dimension exceeds the GraphBLAS limit.");
    for (GrB_Index nt = 0; nt < *nt_count; ++nt)
    {
        outputs [nt] = NULL;
    }

    *r_dim = rsm->state_count;
    *kronecker_dim = *r_dim * *g_dim;

    TRY_INNER (LAGraph_CFL_identity_matrix (identity_matrix, *g_dim));

    TRY_INNER (GrB_Matrix_new (adj_work, GrB_BOOL, *kronecker_dim,
        *kronecker_dim));
    TRY_INNER (GrB_Matrix_new (row_block, GrB_BOOL, *g_dim, *kronecker_dim));
    TRY_INNER (GrB_Matrix_new (delta, GrB_BOOL, *g_dim, *g_dim));
    TRY_INNER (GrB_Matrix_new (final_column, GrB_BOOL, *r_dim, 1));
    TRY_INNER (LAGraph_Calloc ((void **) &sel, *nt_count,
        sizeof (GrB_Matrix), msg));

    for (GrB_Index t = 0; t < rsm->terminal_count; ++t)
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

    // No local allocations: redefine the hook as the no-op (the previous
    // helper's FREE_INNER frees its own locals, which do not exist here).
    #undef FREE_INNER
    #define FREE_INNER()

    // An empty graph has no pairs to extract. Returning early also keeps
    // the row-block range below well-defined: with g_dim == 0 the upper
    // bound (rs + 1) * g_dim - 1 would underflow.
    if (g_dim == 0)
    {
        return (GrB_SUCCESS);
    }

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

    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
