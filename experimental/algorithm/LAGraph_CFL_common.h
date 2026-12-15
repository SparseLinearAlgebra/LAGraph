//------------------------------------------------------------------------------
// LAGraph_CFL_common.h: shared helpers for the CFL-r algorithm family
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

#ifndef LAGRAPH_CFL_COMMON_H
#define LAGRAPH_CFL_COMMON_H

#include <LAGraphX.h>

// LAGraph_CFL_identity_matrix: create the n x n Boolean identity matrix.
//
// Builds an all-true diagonal vector and converts it with GrB_Matrix_diag.
// *I must be NULL on entry; on return it owns the newly created matrix,
// which the caller must free.
GrB_Info LAGraph_CFL_identity_matrix (GrB_Matrix *I, GrB_Index n) ;

// LAGraph_CFL_nvals: generic CFL_reachability_get_nvals callback returning
// the number of entries of a matrix (emptiness decided by nnz). The context
// is unused. Used by the Boolean reachability variants (single-source and
// multiple-source) and by the single-path algorithm.
GrB_Info LAGraph_CFL_nvals (GrB_Index *nvals, const GrB_Matrix A, void *context) ;

// LAGraph_CFL_bool_semiring: fill in the Boolean reachability CFL_Semiring
// (ANY/PAIR over GrB_BOOL) shared by the single-source and multiple-source
// reachability algorithms.
//
// The bundle's bottom_scalar is created here and stored in
// semiring->bottom_scalar; the caller owns it and must free it (e.g. in
// LG_FREE_WORK). On failure semiring->bottom_scalar is NULL, so freeing it
// unconditionally is safe.
GrB_Info LAGraph_CFL_bool_semiring (CFL_Semiring *semiring, char *msg) ;

#endif
