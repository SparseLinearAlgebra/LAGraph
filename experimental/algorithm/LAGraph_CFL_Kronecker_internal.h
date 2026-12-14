//------------------------------------------------------------------------------
// LAGraph_CFL_Kronecker_internal.h: internal helpers shared by the
// LAGraph_CFL_AllPaths_Kronecker variants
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

#ifndef LAGRAPH_CFL_KRONECKER_INTERNAL_H
#define LAGRAPH_CFL_KRONECKER_INTERNAL_H

#include <LAGraphX.h>

// LAGraph_CFL_Kronecker_setup: shared setup for
// LAGraph_CFL_AllPaths_Kronecker and LAGraph_CFL_AllPaths_Kronecker_incr.
//
// Validates the inputs (the adjacency matrices are square and conformant, the
// RSM is complete and well-formed, and both describe the same terminal
// alphabet), builds the g_dim x g_dim identity matrix, accumulates the
// terminal Kronecker transitions into adj_work, and initializes outputs[nt]
// and the per-nonterminal selection matrices final_sel[nt].
//
// The matrix out parameters are addresses of the caller's NULL-initialized
// GrB_Matrix variables; this function creates the matrices they point to.
// final_sel is allocated by this function. On success, everything created is
// owned by the caller. On error, everything created is freed and the out
// parameters are left NULL (outputs[nt] is set to NULL for all nt before
// validation).
GrB_Info LAGraph_CFL_Kronecker_setup
(
    // In/out
    GrB_Matrix *outputs, // outputs[nt] is initialized for nt in [0, nt_count)
    // Out
    GrB_Index *nt_count, // Number of nonterminals (rsm->nonterminal_count)
    GrB_Index *g_dim, // Number of vertices of the graph
    GrB_Index *r_dim, // Number of RSM states (rsm->state_count)
    GrB_Index *kronecker_dim, // r_dim * g_dim
    GrB_Matrix *identity_matrix, // address of a GrB_Matrix: g_dim x g_dim
                                 // identity matrix
    GrB_Matrix *adj_work, // address of a GrB_Matrix: kronecker_dim x
                          // kronecker_dim, accumulated Kronecker transitions
                          // of the product automaton
    GrB_Matrix *row_block, // address of a GrB_Matrix: g_dim x kronecker_dim,
                           // workspace for the row block of the
                           // frontier/closure of one nonterminal
    GrB_Matrix *delta, // address of a GrB_Matrix: g_dim x g_dim, workspace
                       // for the new (v -> v') pairs of one nonterminal in a
                       // single sweep
    GrB_Matrix *final_column, // address of a GrB_Matrix: r_dim x 1,
                              // final-state column of one nonterminal
    GrB_Matrix **final_sel, // final_sel[nt] = kron(final_states[nt], I_g),
                            // kronecker_dim x g_dim; allocated here
    // In
    const GrB_Matrix *adj_matrices, // Adjacency matrices of the terminals
    GrB_Index terms_count, // Number of terminal symbols
    const RSM *rsm, // The RSM of the CFG
    char *msg // Message string for error reporting
);

#endif
