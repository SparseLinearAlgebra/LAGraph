//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_common.h: shared element algebra for the AllPaths
// (WCNF) and AllPaths_adv (two-phase) CFL algorithms.
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Daniil Litvyakov (@DanyaLitva), South Ural State University;
// Ilhom Kombaev (@homka122), Semyon Grigorev (@gsvgit), St. Petersburg State
// University.

//------------------------------------------------------------------------------

// The AllPathsElem element algebra shared by LAGraph_CFL_AllPaths (WCNF,
// built on the CFPQ core) and LAGraph_CFL_AllPaths_advanced (two-phase variant).
// Both algorithms store, at each (i, j), an AllPathsElem: the sorted list of
// intermediate vertices of the witness paths from i to j. These helpers
// implement the set-union "add", the "multiply", the "set", and the cleanup
// of those elements. They are the single source of truth for that algebra;
// the per-family string templates used to serialize the UDT operators stay
// with their call sites.

#ifndef LAGRAPH_CFL_ALLPATHS_COMMON_H
#define LAGRAPH_CFL_ALLPATHS_COMMON_H

#include <LAGraphX.h>

// Merge two sorted arrays of intermediate vertices into one sorted array.
// Ownership: consumes its inputs. Frees a and b and returns a freshly
// allocated merged array; the caller transfers ownership of a and b here.
// Invariant: na >= 1 and nb >= 1 (the first elements a[0]/b[0] are read
// unconditionally below).
GrB_Index *merge_all_paths (GrB_Index *n, GrB_Index *a, const GrB_Index na,
                            GrB_Index *b, const GrB_Index nb) ;

// Insert value into the sorted array arr, keeping it sorted.
// Ownership: grows arr in place via realloc, or returns it unchanged when
// value is already present. The caller transfers ownership of arr here.
// Handles len == 0 (produces a one-element array).
GrB_Index *insert_all_paths (GrB_Index *n, GrB_Index *arr, const GrB_Index len,
                             const GrB_Index value) ;

// The additive operator of the AllPaths semiring: the set union of the two
// intermediate-vertex lists.
void add_all_paths (AllPathsElem *z, AllPathsElem *x, AllPathsElem *y) ;

// Multiplication operator of the CFPQ-core variant: AllPathsElem x AllPathsElem.
void mult_all_paths (AllPathsElem *z, const AllPathsElem *x, GrB_Index ix,
                     GrB_Index jx, const AllPathsElem *y, GrB_Index iy,
                     GrB_Index jy, const void *theta) ;

// Multiplication operator of the postprocessing/two-phase variant: one operand
// is an AllPathsElem and the other is a BOOL reachability entry, so both
// operand types are void* in the index-op signature. The _post suffix
// distinguishes it from the CFPQ-core mult (AllPathsElem x AllPathsElem).
void mult_all_paths_post (AllPathsElem *z, const void *x, GrB_Index ix,
                          GrB_Index jx, const void *y, GrB_Index iy,
                          GrB_Index jy, const void *theta) ;

// The set operator: marks a path coming from a terminal (A->t) or epsilon
// (A->eps) rule with the GrB_INDEX_MAX sentinel.
void set_all_paths (AllPathsElem *z, const AllPathsElem *x,
                    const bool *edge_exist) ;

// Iterate a matrix of AllPathsElem and free each element's middle array, then
// free the matrix itself.
void free_AllPaths_matrix (GrB_Matrix *ptr_output) ;

#endif
