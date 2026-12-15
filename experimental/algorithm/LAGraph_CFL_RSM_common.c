//------------------------------------------------------------------------------
// LAGraph_CFL_RSM_common.c: shared helpers for the RSM reachability family
// (LAGraph_CFL_reachability_RSM and LAGraph_CFL_reachability_RSM_blocked)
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

// Contributed by Viacheslav Davletshin, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

#include "LAGraphX.h"
#include "LG_internal.h"
#include "LAGraph_CFL_RSM_internal.h"

// See the documentation in LAGraph_CFL_RSM_internal.h for details.
GrB_Info cfl_rsm_extract_reachable(GrB_Vector *reachable, GrB_Matrix summary,
                                   const GrB_Index *sources, GrB_Index num_sources,
                                   char *msg)
{
    GrB_Index V;
    GrB_Vector mask = GrB_NULL;
    bool *vals = NULL;
    #undef FREE_INNER
    #define FREE_INNER() { LAGraph_Free ((void **)&vals, NULL); GrB_free (&mask); }
    TRY_INNER (GrB_Matrix_nrows (&V, summary));
    TRY_INNER (GrB_Vector_new (&mask, GrB_BOOL, V));
    TRY_INNER (LAGraph_Malloc ((void **)&vals, num_sources, sizeof (bool), msg));
    for (GrB_Index i = 0; i < num_sources; ++i)
        vals[i] = true;
    TRY_INNER (GrB_Vector_build_BOOL (mask, sources, vals, num_sources, GrB_LOR));
    TRY_INNER (GrB_mxv (*reachable, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, summary, mask,
                       GrB_DESC_T0));
    // Success: release the temporary source indicator (FREE_INNER covers errors).
    LAGraph_Free ((void **)&vals, NULL);
    GrB_free (&mask);
    #undef FREE_INNER
    #define FREE_INNER()   // restore the default no-op from LAGraph_CFL_inner_try.h
    return GrB_SUCCESS;
}
