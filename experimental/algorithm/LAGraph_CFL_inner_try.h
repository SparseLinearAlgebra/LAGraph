//----------------------------------------------------------------------------
// LAGraph_CFL_inner_try.h: shared TRY_INNER error-handling macro for CFL-r
// helper functions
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

#ifndef LAGRAPH_CFL_INNER_TRY_H
#define LAGRAPH_CFL_INNER_TRY_H

#include "LG_internal.h"   // for LG_ERROR_MSG

// Checks the return value of a GraphBLAS/LAGraph call inside a helper function.
// On failure, records the error in msg (if provided), invokes FREE_INNER() to
// release any resources allocated within the current function, and returns the
// error code.
//
// FREE_INNER() must be defined by the caller before using this macro, e.g.:
//
//     #define FREE_INNER() { LAGraph_Free(&a); GrB_free(&M); }
//
// Note: use GRB_TRY instead when the function is not a helper (i.e., it has
// its own top-level LG_FREE_ALL cleanup).
#define TRY_INNER(GrB_method)                                                            \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            LG_ERROR_MSG("LAGraph failure (file %s, line %d): info: %d", __FILE__,       \
                         __LINE__, LG_GrB_Info);                                         \
            FREE_INNER();                                                                \
            return (LG_GrB_Info);                                                        \
        }                                                                                \
    }

#endif
