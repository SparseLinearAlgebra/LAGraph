//------------------------------------------------------------------------------
// LAGraph_RPQMatrix: regular path query algortithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2024 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Rodion Suvorov, Semyon Grigoriev, St. Petersburg State
// University.

//------------------------------------------------------------------------------

// Code is based on the algorithm described in the following paper:
//  * Diego Arroyuelo, Adrián Gómez-Brandón & Gonzalo Navarro "Evaluating
//    regular path queries on compressed adjacency matrices"
//  * URL: https://link.springer.com/article/10.1007/s00778-024-00885-6

//------------------------------------------------------------------------------
// LAGraph_RPQMatrix: regular path query algortithm
//
// For an edge-labelled directed graph the algorithm computes the nubmer of
// nonzero elements in its reachability matrix.
// The reachability matrix created by following rules:
// * A[i,j] = True if node with index j is reachable from node with index i
//   and concatenation of labels over path between these two labels is a word
//   from specified regular language.
// * A[i,j] = False in other cases.
//
// The algorithm is based on the idea of ​​considering a regular constraint as
// an abstract syntax tree, the leaves of which are matrices of adjacency matrix
// decomposition of the graph, and the internal nodes are the operations of
// conjunction, concatenation, etc.
//
// Example of adjacency matrix decomposition:
//
// Graph:
// (0) --[a]-> (1)
//  |           ^
// [b]    [c]--/
//  |  --/
//  v /
// (2) --[b]-> (3)
//
// Adjacency matrix decomposition of this graph consists of:
// * Adjacency matrix for the label a:
//       0   1   2   3
//   0 |   | T |   |   |
//   1 |   |   |   |   |
//   2 |   |   |   |   |
//   3 |   |   |   |   |
// * Adjacency matrix for the label b:
//       0   1   2   3
//   0 |   |   | T |   |
//   1 |   |   |   |   |
//   2 |   |   |   | T |
//   3 |   |   |   |   |
// * Adjacency matrix for the label c:
//       0   1   2   3
//   0 |   |   |   |   |
//   1 |   |   |   |   |
//   2 |   | T |   |   |
//   3 |   |   |   |   |
//
// The algorithm recursively starts from the root of the given tree and
// performs the operations corresponding to each node on the children of that
// node. As a result of the algorithm's execution, the reachability
// matrix will be stored at the root.
//
// Example of regular expression and its corresponding AST:
//
// Regular expression:
// a/(b|c)*
//
// Abstract syntax tree:
//    ┌─┐
//    │/| (3)
//    └┬┘
// ┌─┬─┴─┬─┐
// │a│   │*│ (2)
// └─┘   └┬┘
//       ┌┴┐
//       │|│ (1)
//       └┬┘
//    ┌─┬─┴─┬─┐
//    │b│   │c│
//    └─┘   └─┘
// The numbers next to the graph nodes show the order in which operations are
// executed. For the decomposition and AST specified above, the resulting
// matrix will have the following structure (Note, that * represents the
// reflexive-transitive closure):
//
//      0   1   2   3
//  0 |   | T |   |   |
//  1 |   |   |   |   |
//  2 |   |   |   |   |
//  3 |   |   |   |   |
//
// So for this example LAGraph_RPQMatrix will return 1.
//
// Full description available at:
//   https://arxiv.org/pdf/2307.14930

#define LG_FREE_WORK \
    {                \
    }

#define LG_FREE_ALL   \
    {                 \
        LG_FREE_WORK ; \
    }

#include "LG_internal.h"
#include "LAGraphX.h"
#include <time.h>
#include <assert.h>

#define OK(s)                                           \
{                                                       \
    GrB_Info info = (s) ;                               \
    if (info != GrB_SUCCESS)                            \
    {                                                   \
        printf("Message: %s\n", msg) ;                  \
        fprintf(stderr, "GraphBLAS error: %d (%s, %d)\n", info, __FILE__, __LINE__) ; \
        return info ;                                   \
    }                                                   \
}

char msg[LAGRAPH_MSG_LEN] ;

#include <stdbool.h>
#include <stdio.h>

GrB_Info LAGraph_RPQMatrix_check(RPQMatrixPlan *plan, GrB_Index *dimension, char *msg)
{
    if (plan == NULL)
    {
        return GrB_SUCCESS ;
    }
    if (plan->op == RPQ_MATRIX_OP_LABEL)
    {
        LG_ASSERT(plan->mat != NULL, GrB_NULL_POINTER) ;
        GrB_Index nrows, ncols ;
        OK(GrB_Matrix_nrows(&nrows, plan->mat)) ;
        OK(GrB_Matrix_ncols(&ncols, plan->mat)) ;
        if (*dimension == -1)
        {
            LG_ASSERT_MSG(nrows == ncols, GrB_INVALID_VALUE,
                          "all the matrices in the graph adjacency matrix decomposition "
                          "should have the same dimensions and be square") ;
            *dimension = ncols ;
        }
        else
        {
            LG_ASSERT_MSG(nrows == *dimension && ncols == *dimension, GrB_INVALID_VALUE,
                          "all the matrices in the graph adjacency matrix decomposition "
                          "should have the same dimensions and be square") ;
        }

        return GrB_SUCCESS ;
    }
    GrB_Info lstatus = LAGraph_RPQMatrix_check(plan->lhs, dimension, msg) ;
    GrB_Info rstatus = LAGraph_RPQMatrix_check(plan->rhs, dimension, msg) ;
    if (rstatus || lstatus)
    {
        return GrB_INVALID_VALUE ;
    }
    return GrB_SUCCESS ;
}

static GrB_Semiring sr = GrB_NULL ;
static GrB_Monoid op = GrB_NULL ;

GrB_Info LAGraph_RPQMatrix_Free(GrB_Matrix *mat) {
    OK(GrB_Matrix_free(mat));
    return GrB_SUCCESS ;
}

static GrB_Info LAGraph_RPQMatrix_storage_to_orientation(RPQMatrixStorage storage, int32_t *orientation)
{
    switch (storage)
    {
    case RPQ_MATRIX_STORAGE_CSC:
        *orientation = GrB_COLMAJOR ;
        return GrB_SUCCESS ;
    case RPQ_MATRIX_STORAGE_CSR:
        *orientation = GrB_ROWMAJOR ;
        return GrB_SUCCESS ;
    default:
        return GrB_INVALID_VALUE ;
    }
}

GrB_Info LAGraph_RPQMatrix_SetGlobalStorageOrientation(RPQMatrixStorage storage)
{
    int32_t orientation = 0 ;
    OK(LAGraph_RPQMatrix_storage_to_orientation(storage, &orientation)) ;
    OK(GrB_Global_set_INT32(GrB_GLOBAL, orientation, GrB_STORAGE_ORIENTATION_HINT)) ;
    return GrB_SUCCESS ;
}

GrB_Info LAGraph_RPQMatrix_SetStorageOrientation(GrB_Matrix mat, RPQMatrixStorage storage)
{
    LG_ASSERT(mat != NULL, GrB_NULL_POINTER) ;
    int32_t orientation = 0 ;
    OK(LAGraph_RPQMatrix_storage_to_orientation(storage, &orientation)) ;
    OK(GrB_Matrix_set_INT32(mat, orientation, GrB_STORAGE_ORIENTATION_HINT)) ;
    OK(GrB_Matrix_wait(mat, GrB_MATERIALIZE)) ;
    return GrB_SUCCESS ;
}

GrB_Info LAGraph_RPQMatrix_DupWithStorageOrientation( GrB_Matrix *dst, GrB_Matrix src, RPQMatrixStorage storage)
{
    LG_ASSERT(dst != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT(src != NULL, GrB_NULL_POINTER) ;
    OK(GrB_Matrix_dup(dst, src)) ;
    OK(LAGraph_RPQMatrix_SetStorageOrientation(*dst, storage)) ;
    return GrB_SUCCESS ;
}

GrB_Info LAGraph_RPQMatrix_label(GrB_Matrix *mat, GrB_Index x, GrB_Index i, GrB_Index j)
{
    OK(GrB_Matrix_new(mat, GrB_BOOL, i, j)) ;
    OK(GrB_Matrix_setElement(*mat, true, x, x)) ;
    return (GrB_SUCCESS) ;
}
GrB_Info LAGraph_DestroyRpqMatrixPlan(RPQMatrixPlan *plan)
{
    if (plan == NULL)
    {
        return GrB_SUCCESS ;
    }
    if (plan->res_mat != NULL && plan->mat != plan->res_mat)
    {
        OK(GrB_Matrix_free(&(plan->res_mat))) ;
    }
    GrB_Info lstatus = LAGraph_DestroyRpqMatrixPlan(plan->lhs) ;
    GrB_Info rstatus = LAGraph_DestroyRpqMatrixPlan(plan->rhs) ;
    if (rstatus || lstatus)
    {
        return GrB_INVALID_VALUE ;
    }
    return GrB_SUCCESS ;
} ;

GrB_Info LAGraph_RPQMatrix_solver(RPQMatrixPlan *plan, char *msg) ;

GrB_Info LAGraph_RPQMatrix_reduce(GrB_Index *res, GrB_Matrix mat, uint8_t reduce_type)
{
    GrB_Index nvals ;
    GrB_Vector reduce = GrB_NULL ;

    GrB_Index nrows, ncols ;
    OK(GrB_Matrix_nrows(&nrows, mat)) ;
    OK(GrB_Matrix_ncols(&ncols, mat)) ;

    if (reduce_type == 0)
    {
        OK(GrB_Vector_new(&reduce, GrB_BOOL, nrows)) ;
        OK(GrB_reduce(reduce, GrB_NULL, GrB_NULL, GxB_ANY_BOOL_MONOID, mat, GrB_NULL)) ;
    }
    else if (reduce_type == 1)
    {
        OK(GrB_Vector_new(&reduce, GrB_BOOL, ncols)) ;
        OK(GrB_reduce(reduce, GrB_NULL, GrB_NULL, GxB_ANY_BOOL_MONOID, mat, GrB_DESC_T0)) ;
    }
    else
    {
        OK(GrB_Vector_free(&reduce)) ;
        return GrB_INVALID_VALUE ;
    }

    OK(GrB_Vector_nvals(&nvals, reduce)) ;
    *res = nvals ;

    OK(GrB_Vector_free(&reduce)) ;
    return (GrB_SUCCESS) ;
}

static GrB_Info LAGraph_RPQMatrixLor(RPQMatrixPlan *plan, char *msg)
{
    LG_ASSERT(plan != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT_MSG(plan->op == RPQ_MATRIX_OP_LOR, GrB_INVALID_VALUE, "operator is not lor") ;
    LG_ASSERT_MSG(plan->res_mat == NULL, GrB_INVALID_VALUE, "resulting matrix is already set as lor result") ;

    RPQMatrixPlan *lhs = plan->lhs ;
    RPQMatrixPlan *rhs = plan->rhs ;

    LG_ASSERT(lhs != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT(rhs != NULL, GrB_NULL_POINTER) ;

    OK(LAGraph_RPQMatrix_solver(lhs, msg)) ;
    OK(LAGraph_RPQMatrix_solver(rhs, msg)) ;

    LG_ASSERT(rhs->res_mat != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT(lhs->res_mat != NULL, GrB_NULL_POINTER) ;

    GrB_Matrix lhs_mat = lhs->res_mat ;
    GrB_Matrix rhs_mat = rhs->res_mat ;

    GrB_Index dimension ;
    GrB_Matrix_ncols(&dimension, lhs_mat) ;
    GrB_Matrix res ;
    GrB_Matrix_new(&res, GrB_BOOL, dimension, dimension) ;
    GRB_TRY(GrB_eWiseAdd(res, GrB_NULL, GrB_NULL,
                         GxB_ANY_BOOL, lhs_mat, rhs_mat, GrB_DESC_R)) ;
    plan->res_mat = res ;

    return (GrB_SUCCESS) ;
}

static GrB_Info LAGraph_RPQMatrixConcat(RPQMatrixPlan *plan, char *msg)
{

    LG_ASSERT(plan != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT_MSG(plan->res_mat == NULL, GrB_INVALID_VALUE, "resulting matrix is already set as concat result") ;

    RPQMatrixPlan *lhs = plan->lhs ;
    RPQMatrixPlan *rhs = plan->rhs ;

    LG_ASSERT(lhs != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT(rhs != NULL, GrB_NULL_POINTER) ;

    OK(LAGraph_RPQMatrix_solver(lhs, msg)) ;
    OK(LAGraph_RPQMatrix_solver(rhs, msg)) ;

    GrB_Matrix lhs_mat = lhs->res_mat ;
    GrB_Matrix rhs_mat = rhs->res_mat ;

    GrB_Index dimension ;
    GrB_Matrix_ncols(&dimension, lhs_mat) ;
    GrB_Matrix *res = &plan->res_mat ;
    GRB_TRY(GrB_Matrix_new(res, GrB_BOOL, dimension, dimension)) ;
    GRB_TRY(GrB_mxm(*res, NULL, NULL, sr, lhs_mat, rhs_mat, NULL)) ;
    // Multiply the cores. Each implicit I also copies the opposite core.
    if (plan->op == RPQ_MATRIX_OP_CONCAT_LEFT_ID || plan->op == RPQ_MATRIX_OP_CONCAT_BOTH_ID)
    {
        GRB_TRY(GrB_eWiseAdd(*res, NULL, NULL, GrB_LOR, *res, rhs_mat, NULL)) ;
    }
    if (plan->op == RPQ_MATRIX_OP_CONCAT_RIGHT_ID || plan->op == RPQ_MATRIX_OP_CONCAT_BOTH_ID)
    {
        GRB_TRY(GrB_eWiseAdd(*res, NULL, NULL, GrB_LOR, *res, lhs_mat, NULL)) ;
    }
    return (GrB_SUCCESS) ;
}

// Materialize the empty paths once, preserving all pairs already in core.
static GrB_Info add_identity(GrB_Matrix *out, GrB_Matrix core)
{
    GrB_Index n ;
    GrB_Vector diagonal = NULL ;
    GrB_Info info = GrB_Matrix_nrows(&n, core) ;
    if (info == GrB_SUCCESS) info = GrB_Vector_new(&diagonal, GrB_BOOL, n) ;
    if (info == GrB_SUCCESS) info = GrB_Vector_assign_BOOL(diagonal, NULL, NULL, true, GrB_ALL, n, NULL) ;
    if (info == GrB_SUCCESS) info = GrB_Matrix_diag(out, diagonal, 0) ;
    if (info == GrB_SUCCESS) info = GrB_eWiseAdd(*out, NULL, NULL, GrB_LOR, *out, core, NULL) ;
    GrB_Vector_free(&diagonal) ;
    if (info != GrB_SUCCESS) GrB_Matrix_free(out) ;
    return info ;
}

static GrB_Info LAGraph_RPQMatrixKleene(RPQMatrixPlan *plan, bool reflexive, char *msg)
{
    LG_ASSERT(plan != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT_MSG(plan->op == (reflexive ? RPQ_MATRIX_OP_KLEENE : RPQ_MATRIX_OP_KLEENE_PLUS),
                  GrB_INVALID_VALUE, "operator is not the requested closure") ;
    LG_ASSERT_MSG(plan->res_mat == NULL, GrB_INVALID_VALUE, "resulting matrix is already set for kleene") ;
    LG_ASSERT_MSG(plan->lhs == NULL, GrB_INVALID_VALUE, "lhs is expected to be NULL for kleene") ;
    LG_ASSERT(plan->rhs != NULL, GrB_NULL_POINTER) ;

    OK(LAGraph_RPQMatrix_solver(plan->rhs, msg)) ;
    GrB_Matrix B = plan->rhs->res_mat ;
    // Start from positive paths, including loops and cycle-derived diagonal pairs.
    GRB_TRY(GrB_Matrix_dup(&plan->res_mat, B)) ;
    GrB_Matrix S = plan->res_mat ;

    GrB_Index previous ;
    GRB_TRY(GrB_Matrix_nvals(&previous, S)) ;
    while (true)
    {
        // S stores paths of lengths 1..k. Squaring extends the bound to 2k.
        // The complemented structural mask keeps all pairs already in S.
        GRB_TRY(GrB_mxm(S, S, GrB_NULL, sr, S, S, GrB_DESC_SC)) ;
        GrB_Index current ;
        GRB_TRY(GrB_Matrix_nvals(&current, S)) ;
        if (current == previous)
        {
            break ;
        }
        previous = current ;
    }
    if (reflexive)
    {
        GrB_Matrix full = NULL ;
        GRB_TRY(add_identity(&full, S)) ;
        GrB_Matrix_free(&plan->res_mat) ;
        plan->res_mat = full ;
    }
    return GrB_SUCCESS ;
}

// this function need to handle special case where some optimization
// are available.
//
// consider following AST:
//    ┌─┐
//    │/|
//    └┬┘
// ┌─┬─┴─┬─┐
// │*│   │b│
// └┬┘   └─┘
// ┌┴┐
// │a│
// └─┘
// If matrix B is sparse and A is dense, then instead of naive
// way:
//
// (I + A + A x A + ...) x B
//
// we can do:
//
// (B + A x B + A x A x B + ...)
//
// and AST should be rewritten in the following way:
//   ┌───┐
//   │L^*│
//   └─┬─┘
// ┌─┬─┴─┬─┐
// │a│   │b│
// └─┘   └─┘
static GrB_Info LAGraph_RPQMatrixKleene_L(RPQMatrixPlan *plan, char *msg)
{
    LG_ASSERT(plan != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT_MSG(plan->op == RPQ_MATRIX_OP_KLEENE_L || plan->op == RPQ_MATRIX_OP_KLEENE_L_SEED_ID, GrB_INVALID_VALUE, "different operator is not expected left-kleene") ;
    LG_ASSERT_MSG(plan->res_mat == NULL, GrB_INVALID_VALUE, "resulting matrix is already set for left-kleene") ;

    RPQMatrixPlan *lhs = plan->lhs ; // A
    RPQMatrixPlan *rhs = plan->rhs ; // B

    LG_ASSERT(lhs != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT(rhs != NULL, GrB_NULL_POINTER) ;

    OK(LAGraph_RPQMatrix_solver(lhs, msg)) ;
    OK(LAGraph_RPQMatrix_solver(rhs, msg)) ;

    GrB_Matrix A = lhs->res_mat ;
    GrB_Matrix B = rhs->res_mat ;

    GRB_TRY(GrB_Matrix_dup(&plan->res_mat, B)) ;
    GrB_Matrix S = plan->res_mat ;
    if (plan->op == RPQ_MATRIX_OP_KLEENE_L_SEED_ID)
    {
        // The implicit empty path in the seed reaches every one-step body pair.
        GRB_TRY(GrB_eWiseAdd(S, NULL, NULL, GrB_LOR, A, B, NULL)) ;
    }

    bool changed = true ;
    GrB_Index nnz_S, nnz_Sold ;
    GRB_TRY(GrB_Matrix_nvals(&nnz_Sold, S)) ;

    while (changed)
    {
        // S <- (A + I) x S
        GRB_TRY(GrB_mxm(S, S, NULL, sr, A, S, GrB_DESC_C)) ;

        GRB_TRY(GrB_Matrix_nvals(&nnz_S, S)) ;
        if (nnz_S != nnz_Sold)
        {
            changed = true ;
            nnz_Sold = nnz_S ;
        }
        else
        {
            changed = false ;
        }
    }

    plan->res_mat = S ;
    return GrB_SUCCESS ;
}
// this function need to handle special case where some optimization
// are available.
// consider following AST:
//    ┌─┐
//    │/|
//    └┬┘
// ┌─┬─┴─┬─┐
// │a│   │*│
// └─┘   └┬┘
//       ┌┴┐
//       │b│
//       └─┘
// If matrix A is sparse and B is dense, then instead of naive
// way:
//
// A x (I + B + B x B + ...)
//
// we can do:
//
// (A + A x B + A x B x B + ...)
//
// and AST should be rewritten in the following way:
//   ┌───┐
//   │R^*│
//   └─┬─┘
// ┌─┬─┴─┬─┐
// │a│   │b│
// └─┘   └─┘

static GrB_Info LAGraph_RPQMatrixKleene_R(RPQMatrixPlan *plan, char *msg)
{
    LG_ASSERT(plan != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT_MSG(plan->op == RPQ_MATRIX_OP_KLEENE_R || plan->op == RPQ_MATRIX_OP_KLEENE_R_SEED_ID, GrB_INVALID_VALUE, "different operator is not expected right-kleene") ;
    LG_ASSERT_MSG(plan->res_mat == NULL, GrB_INVALID_VALUE, "resulting matrix is already set for right-kleene") ;

    RPQMatrixPlan *lhs = plan->lhs ; // A
    RPQMatrixPlan *rhs = plan->rhs ; // B

    LG_ASSERT(lhs != NULL, GrB_NULL_POINTER) ;
    LG_ASSERT(rhs != NULL, GrB_NULL_POINTER) ;

    OK(LAGraph_RPQMatrix_solver(lhs, msg)) ;
    OK(LAGraph_RPQMatrix_solver(rhs, msg)) ;

    GrB_Matrix A = lhs->res_mat ;
    GrB_Matrix B = rhs->res_mat ;

    GRB_TRY(GrB_Matrix_dup(&plan->res_mat, A)) ;
    GrB_Matrix S = plan->res_mat ;
    if (plan->op == RPQ_MATRIX_OP_KLEENE_R_SEED_ID)
    {
        // The implicit empty path in the seed reaches every one-step body pair.
        GRB_TRY(GrB_eWiseAdd(S, NULL, NULL, GrB_LOR, A, B, NULL)) ;
    }

    bool changed = true ;
    GrB_Index nnz_S, nnz_Sold ;
    GRB_TRY(GrB_Matrix_nvals(&nnz_Sold, S)) ;

    while (changed)
    {
        // S <- S x (B + I)
        GRB_TRY(GrB_mxm(S, S, NULL, sr, S, B, GrB_DESC_C)) ;

        GRB_TRY(GrB_Matrix_nvals(&nnz_S, S)) ;
        if (nnz_S != nnz_Sold)
        {
            changed = true ;
            nnz_Sold = nnz_S ;
        }
        else
        {
            changed = false ;
        }
    }

    plan->res_mat = S ;
    return GrB_SUCCESS ;
}

GrB_Info LAGraph_RPQMatrix_solver(RPQMatrixPlan *plan, char *msg)
{
    if (plan->res_mat != NULL)
    {
        return (GrB_SUCCESS) ;
    }

    switch (plan->op)
    {
    case RPQ_MATRIX_OP_LABEL:
        LG_ASSERT_MSG(plan->lhs == NULL && plan->rhs == NULL,
                      GrB_INVALID_VALUE, "label node should not have any children nodes") ;
        plan->res_mat = plan->mat ;
        return (GrB_SUCCESS) ;
    case RPQ_MATRIX_OP_LOR:
        return LAGraph_RPQMatrixLor(plan, msg) ;
    case RPQ_MATRIX_OP_CONCAT_LEFT_ID:
    case RPQ_MATRIX_OP_CONCAT_RIGHT_ID:
    case RPQ_MATRIX_OP_CONCAT_BOTH_ID:
    case RPQ_MATRIX_OP_CONCAT:
        return LAGraph_RPQMatrixConcat(plan, msg) ;
    case RPQ_MATRIX_OP_KLEENE:
        return LAGraph_RPQMatrixKleene(plan, true, msg) ;
    case RPQ_MATRIX_OP_ADD_ID:
        LG_ASSERT(plan->rhs != NULL, GrB_NULL_POINTER) ;
        OK(LAGraph_RPQMatrix_solver(plan->rhs, msg)) ;
        return add_identity(&plan->res_mat, plan->rhs->res_mat) ;
    case RPQ_MATRIX_OP_KLEENE_PLUS:
        return LAGraph_RPQMatrixKleene(plan, false, msg) ;
    case RPQ_MATRIX_OP_KLEENE_L_SEED_ID:
    case RPQ_MATRIX_OP_KLEENE_L:
        return LAGraph_RPQMatrixKleene_L(plan, msg) ;
    case RPQ_MATRIX_OP_KLEENE_R_SEED_ID:
    case RPQ_MATRIX_OP_KLEENE_R:
        return LAGraph_RPQMatrixKleene_R(plan, msg) ;
    default:
        LG_ASSERT_MSG(false, GrB_INVALID_VALUE, "invalid graph node type") ;
    }
    return (GrB_SUCCESS) ;
}

GrB_Info LAGraph_RPQMatrix_initialize(void)
{
    if (sr != GrB_NULL)
    {
        return GrB_SUCCESS ;
    }
    sr = GxB_ANY_PAIR_BOOL ;
    op = GxB_ANY_BOOL_MONOID ;
    srand(time(NULL)) ;
    return GrB_SUCCESS ;
}

GrB_Info LAGraph_RPQMatrix(
    // output:
    GrB_Index *nnz, // number of nonzero values in
                    // result reachability matrix

    // input:
    RPQMatrixPlan *plan, // root of abstarct syntax tree of
                         // regular expression
    char *msg            // LAGraph output message
)
{

    //--------------------------------------------------------------------------
    // check inputs
    //--------------------------------------------------------------------------

    LG_CLEAR_MSG ;
    LG_ASSERT(plan != NULL, GrB_NULL_POINTER) ;
    GrB_Index dimension = -1 ;
    GrB_Info info = LAGraph_RPQMatrix_check(plan, &dimension, msg) ;
    LG_ASSERT_MSG(info == GrB_SUCCESS, info, msg) ;

    //--------------------------------------------------------------------------
    // initialize
    //--------------------------------------------------------------------------

    LAGraph_RPQMatrix_initialize() ;

    //--------------------------------------------------------------------------
    // run solver
    //--------------------------------------------------------------------------

    info = LAGraph_RPQMatrix_solver(plan, msg) ;
    LG_ASSERT_MSG(info == GrB_SUCCESS, info, msg) ;
    GrB_Matrix_nvals(nnz, plan->res_mat) ;
    return GrB_SUCCESS ;
}
