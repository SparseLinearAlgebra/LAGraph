//----------------------------------------------------------------------------
// LAGraph_CFL_RSM_internal.h: shared helpers for the RSM reachability family
// (LAGraph_CFL_reachability_RSM and LAGraph_CFL_reachability_RSM_blocked)
//----------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

#ifndef LAGRAPH_CFL_RSM_INTERNAL_H
#define LAGRAPH_CFL_RSM_INTERNAL_H

#include <GraphBLAS.h>
#include "LAGraph_CFL_inner_try.h"

// cfl_rsm_extract_reachable: compute the reachable-vertex result shared by the
// RSM reachability family.
//
//     *reachable = summary^T (x) source_indicator(sources)     (Boolean OR-AND)
//
// where summary is the V x V (entry, exit) summary matrix of the start
// nonterminal, and source_indicator(sources) is the size-V vector that is true
// exactly at the given sources. *reachable must already be allocated (size V)
// by the caller; this helper only fills it. The source indicator is built as a
// temporary and released on every path.
GrB_Info cfl_rsm_extract_reachable(GrB_Vector *reachable, GrB_Matrix summary,
                                   const GrB_Index *sources, GrB_Index num_sources,
                                   char *msg);

#endif
