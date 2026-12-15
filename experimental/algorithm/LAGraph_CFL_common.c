//------------------------------------------------------------------------------
// LAGraph_CFL_common.c: shared helpers for the CFL-r algorithm family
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

// Contributed by Ekaterina Tenyaeva, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

#include "LAGraphX.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_common.h"

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_identity_matrix (GrB_Matrix *I, GrB_Index n)
{
    GrB_Vector v = NULL;
    #undef FREE_INNER
    #define FREE_INNER() { GrB_free (&v); }
    TRY_INNER_NOMSG (GrB_Vector_new (&v, GrB_BOOL, n));
    TRY_INNER_NOMSG (GrB_Vector_assign_BOOL (v, GrB_NULL, GrB_NULL, true, GrB_ALL, n, GrB_NULL));
    TRY_INNER_NOMSG (GrB_Matrix_diag (I, v, 0));
    GrB_free (&v);
    #undef FREE_INNER
    #define FREE_INNER()
    return GrB_SUCCESS;
}

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_nvals (GrB_Index *nvals, const GrB_Matrix A, void *context)
{
    (void)context;
    return GrB_Matrix_nvals (nvals, A);
}

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_bool_semiring (CFL_Semiring *semiring, char *msg)
{
#if LAGRAPH_SUITESPARSE
    semiring->type = GrB_BOOL;
    semiring->semiring = GxB_ANY_PAIR_BOOL;
    semiring->add = GxB_ANY_BOOL;
    semiring->mult = GxB_PAIR_BOOL;
    semiring->init_path = GxB_PAIR_BOOL;
    semiring->bottom_scalar = NULL;
    semiring->get_nvals = LAGraph_CFL_nvals;
    GRB_TRY (GrB_Scalar_new (&semiring->bottom_scalar, GrB_BOOL));
    GRB_TRY (GrB_Scalar_setElement_BOOL (semiring->bottom_scalar, false));
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
