//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths.c: Context-Free Language All Paths Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Daniil Litvyakov (@DanyaLitva), South Ural State University;
// Ilhom Kombaev (@homka122), Semyon Grigoriev (@gsvgit), St. Petersburg State
// University.

//------------------------------------------------------------------------------

// Code is based on the "A matrix-based CFPQ algorithm" described in the
// following paper: * Rustam Azimov, Semyon Grigorev, "Context-Free Path
// Querying Using Linear Algebra", URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

#define LG_FREE_WORK \
{ \
    if (mode == LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING) { \
        if (outputs_reachability != NULL) { \
            for (size_t i = 0; i < nonterms_count; i++) { \
                GrB_free(&outputs_reachability[i]); \
            } \
        } \
        LAGraph_Free((void**)&outputs_reachability, NULL); \
        LAGraph_Free((void **)&nonterm_matrices, NULL); \
        LAGraph_Free((void **)&t_empty_flags, NULL); \
        LAGraph_Free((void **)&eps_rules, NULL); \
        LAGraph_Free((void **)&term_rules, NULL); \
        LAGraph_Free((void **)&bin_rules, NULL); \
    } \
    GrB_free(&AllPaths_semiring); \
    GrB_free(&AllPaths_monoid); \
    GrB_free(&AllPaths_monoid_get_nvals); \
    GrB_free(&bottom_scalar); \
    GrB_free(&IAllPaths_mult); \
    GrB_free(&AllPaths_set); \
    GrB_free(&AllPaths_mult); \
    GrB_free(&AllPaths_add); \
    GrB_free(&AllPaths_add_get_nvals); \
    GrB_free(&Theta); \
}

// Frees the per-nonterminal result matrices on error. On success they are
// transferred to outputs and freed by the caller.
#define LG_FREE_ALL \
{ \
    if (nonterm_matrices != NULL) { \
        for (size_t i = 0; i < nonterms_count; i++) { \
            GrB_free(&nonterm_matrices[i]); \
        } \
    } \
    LG_FREE_WORK; \
}

#define ADD_TO_MSG_ALL_PATHS(...)                                                   \
    {                                                                     \
        if (msg_len == 0)                                                 \
        {                                                                 \
            msg_len +=                                                    \
                snprintf(msg, LAGRAPH_MSG_LEN,                            \
                         "LAGraph failure (file %s, line %d): ",          \
                         __FILE__, __LINE__);                             \
        }                                                                 \
        if (msg_len < LAGRAPH_MSG_LEN)                                    \
        {                                                                 \
            msg_len += snprintf(msg + msg_len, LAGRAPH_MSG_LEN - msg_len, \
                                __VA_ARGS__);                             \
        }                                                                 \
    }

#include "LAGraph_CFL_cfpq_internal.h"
#include "LG_internal.h"
#include <LAGraphX.h>

//Merging two ordered arrays of internal vertices in the add function.
// Ownership: consumes its inputs. Frees a and b and returns a freshly
// allocated merged array; the caller transfers ownership of a and b here.
// Invariant: na >= 1 and nb >= 1 (the first elements a[0]/b[0] are read
// unconditionally below).
static GrB_Index* merge_all_paths(size_t* n, GrB_Index* a, const size_t na, GrB_Index* b, const size_t nb)
{
    GrB_Index *tmp = malloc((na + nb) * sizeof(GrB_Index));

    size_t ia = 0, ib = 0, outn = 0;
    // Handle the first elements of both arrays to initialize tmp and avoid checking if tmp is empty in the loop
    if (a[0] < b[0]) {
        tmp[outn++] = a[ia++];
    } else if (b[0] < a[0]) {
        tmp[outn++] = b[ib++];
    } else {
        tmp[outn++] = a[ia++];
        ib++;
    }

    while (ia < na && ib < nb) {
        GrB_Index va = a[ia];
        GrB_Index vb = b[ib];
        if (va < vb) {
            tmp[outn++] = va;
            ia++;
        } else if (vb < va) {
            tmp[outn++] = vb;
            ib++;
        } else {
            tmp[outn++] = va;
            ia++; ib++;
        }
    }

    if (ia < na) {
        if (tmp[outn-1] != a[ia]) {
            tmp[outn++] = a[ia];
        }
        ++ia;
        size_t rem = na - ia;
        if (rem > 0) {
            memcpy(tmp + outn, a + ia, rem * sizeof(GrB_Index));
            outn += rem;
        }
    }
    if (ib < nb) {
        if (tmp[outn-1] != b[ib]) {
            tmp[outn++] = b[ib];
        }
        ++ib;
        size_t rem = nb - ib;
        if (rem > 0) {
            memcpy(tmp + outn, b + ib, rem * sizeof(GrB_Index));
            outn += rem;
        }
    }
    free(a);
    free(b);

    tmp = realloc(tmp, outn * sizeof(GrB_Index));
    *n = outn;

    return tmp;
}

// Inserts value into the ordered array arr, keeping it sorted.
// Ownership: grows arr in place via realloc, or returns it unchanged when
// value is already present. The caller transfers ownership of arr here.
// Handles len == 0 (produces a one-element array).
static GrB_Index* insert_all_paths(size_t* n, GrB_Index* arr, const size_t len, const GrB_Index value)
{
    size_t l = 0, r = len, m = 0;
    while (l < r) {
        m = l + (r - l) / 2;
        if (arr[m] < value) l = m + 1;
        else r = m;
    }

    if (l < len && arr[l] == value) {
        *n = len;
        return arr;
    }

    GrB_Index *tmp = realloc(arr, (len + 1) * sizeof(GrB_Index));
    memmove(tmp + l + 1, tmp + l, (len - l) * sizeof(GrB_Index));
    tmp[l] = value;

    *n = len + 1;
    return tmp;
}

static void add_all_paths(AllPathsElem *z, AllPathsElem *x, AllPathsElem *y)
{
    // temp is needed to avoid freeing the memory of z in case z == x or z == y
    AllPathsElem temp;
    temp.n = 0;
    temp.data.middle = NULL;

    // The bottom element (n == 0) is the additive identity: the result is the
    // other operand. Take ownership of its array (no copy) to match the
    // ownership-transfer model used by merge_all_paths/insert_all_paths.
    if (x->n == 0) {
        temp = *y;
    } else if (y->n == 0) {
        temp = *x;
    } else if (x->n == 1 && y->n == 1) {
        if (x->data.single_elem == y->data.single_elem) {
            temp.n = 1;
            temp.data.single_elem = x->data.single_elem;
        } else {
            temp.n = 2;
            temp.data.middle = malloc(2 * sizeof(GrB_Index));
            if (x->data.single_elem < y->data.single_elem) {
                temp.data.middle[0] = x->data.single_elem;
                temp.data.middle[1] = y->data.single_elem;
            } else {
                temp.data.middle[0] = y->data.single_elem;
                temp.data.middle[1] = x->data.single_elem;
            }
        }
    } else if (x->n == 1) {
        temp.data.middle = insert_all_paths(&temp.n, y->data.middle, y->n, x->data.single_elem);
    } else if (y->n == 1) {
        temp.data.middle = insert_all_paths(&temp.n, x->data.middle, x->n, y->data.single_elem);
    } else {
        temp.data.middle = merge_all_paths(&temp.n, x->data.middle, x->n, y->data.middle, y->n);
    }
    *z = temp;
}

static void mult_all_paths(AllPathsElem *z,
                           const AllPathsElem *x, GrB_Index ix, GrB_Index jx,
                           const AllPathsElem *y, GrB_Index iy, GrB_Index jy,
                           const void *theta)
{
    z->data.single_elem = jx;
    z->n = 1;
}

static void mult_all_paths_post(AllPathsElem *z,
                                const void *x, GrB_Index ix, GrB_Index jx,
                                const void *y, GrB_Index iy, GrB_Index jy,
                                const void *theta)
{
    z->data.single_elem = jx;
    z->n = 1;
}

static void set_all_paths(AllPathsElem *z, const AllPathsElem *x, const bool *edge_exist)
{
    z->data.single_elem = GrB_INDEX_MAX; // A special value to indicate that this path corresponds to a terminal rule (A->t) or an epsilon rule (A->eps)
    z->n = 1;
}

#define MULT_ALL_PATHS_DEFN                                                        \
"static void mult_all_paths(AllPathsElem *z, \n"      \
"                     const AllPathsElem *x, GrB_Index ix, GrB_Index jx, \n"      \
"                     const AllPathsElem *y, GrB_Index iy, GrB_Index jy, \n"      \
"                     const void *theta) \n"      \
"{ \n"      \
"  z->data.single_elem = jx; \n"      \
"  z->n = 1; \n"      \
"}"

#define MULT_ALL_PATHS_POST_DEFN                                                   \
"static void mult_all_paths_post(AllPathsElem *z, \n"      \
"                     const void *x, GrB_Index ix, GrB_Index jx, \n"      \
"                     const void *y, GrB_Index iy, GrB_Index jy, \n"      \
"                     const void *theta) \n"      \
"{ \n"      \
"  z->data.single_elem = jx; \n"      \
"  z->n = 1; \n"      \
"}"

//Adding the count of all internal vertices in a reduction
static void add_get_nvals_all_paths(AllPathsElem *z, const AllPathsElem *x, const AllPathsElem *y)
{
    z->n = x->n + y->n;
}

// Context for get_nvals_all_paths: the element type and the reduction
// monoid used to sum the counts of internal vertices over all entries of a
// matrix. Held by the caller (the LAGraph_CFL_AllPaths frame) and passed
// through CFL_Semiring.context, so the callback needs no global state.
typedef struct {
    GrB_Type type;
    GrB_Monoid monoid;
} AllPaths_nvals_context;

// Change detector for the AllPaths fixpoint loop (passed as CFL_Semiring.get_nvals).
//
// Unlike the PathIndex case, a plain entry count (GrB_Matrix_nvals) is NOT a
// valid change detector here: AllPathsElem elements are sets of witness paths,
// so an existing entry can grow (gain new intermediate vertices) without the
// matrix gaining a new entry. This function instead sums the per-entry path
// counts (the "n" field) over the whole matrix via a GrB_reduce, so any value
// growth is observed as a change.
//
// Cost: one full GrB_reduce per call, i.e. O(nnz) per binary rule per sweep.
// This is paid only while the fixpoint is still changing, and is the price of
// correct convergence detection for set-valued elements.
static GrB_Info get_nvals_all_paths(GrB_Index *nvals, const GrB_Matrix A, void *context)
{
    AllPaths_nvals_context *ctx = (AllPaths_nvals_context *)context;
    GrB_Scalar s = NULL;
    GrB_Scalar_new(&s, ctx->type);
    GrB_Info info = GrB_reduce(s, NULL, ctx->monoid, A, NULL);

    if (info != GrB_SUCCESS)
    {
        GrB_free(&s);
        return info;
    }

    AllPathsElem result = {0};
    info = GrB_Scalar_extractElement_UDT(&result, s);
    if (info == GrB_NO_VALUE)
    {
        result.n = 0;
    }
    else if (info != GrB_SUCCESS)
    {
        GrB_free(&s);
        return info;
    }

    *nvals = result.n;
    GrB_free(&s);
    return GrB_SUCCESS;
}

// LAGraph_CFL_AllPaths: All-Pairs Context-Free Language Path Information
//
// Computes, for every nonterminal, the matrix of all witness paths whose edge
// labels form a word derivable from that nonterminal.
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab
//
// outputs[S](1, 3) holds the witness path 1 -> 2 -> 3 (intermediate vertex 2),
// and outputs[S](1, 2) holds 1 -> 5 -> 2 (intermediate vertex 5): both spell
// "ab", which is in the language. (1, 4) is absent because "abb"/"abbb" are
// not. For a recursive rule such as S -> aSb, the stored intermediates capture
// every nesting level of the derivation.
GrB_Info LAGraph_CFL_AllPaths(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to nonterms_count.
                         // Matrix elements are ordered arrays of intermediate vertices type AllPathsElem.
                         // Before free outputs[k], you need to free arrays from all matrix elements.
                         // For all values of M from the array of the matrix element
                         // outputs[k] on the I row of the J column:
                         // There are paths from I to M by nonterminal N1 and from M to J by nonterminal N2,
                         // and A->N1 N2 where outputs[k] corresponds to nonterminal A.
                         // GrB_INDEX_MAX in the array is a special value for A->eps and A->t.
    // AllPaths type - elements of the output matrices.
    GrB_Type *all_paths_ptr_t,      // Pass a pointer to GrB_Type.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    GrB_Index terms_count,            // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count,         // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    char *msg,                      // Message string for error reporting.
    int8_t mode                     // LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING (prefer)
                                    // or LAGRAPH_CFL_ALLPATHS_MODE_CORE
)
{
    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting
    GrB_Matrix* nonterm_matrices = NULL;
    GrB_Matrix* outputs_reachability = NULL;
    bool* t_empty_flags = NULL; // t_empty_flags[i] == true <=> nonterm_matrices[i] is empty
    // Arrays for processing rules
    size_t* eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    size_t* term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    size_t* bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

#if !LAGRAPH_SUITESPARSE || GxB_IMPLEMENTATION < GxB_VERSION(9, 4, 5)
    return (GrB_NOT_IMPLEMENTED);
#else
    // Create a semiring for the CFPQ core and postprocessing modes
    GrB_Type AllPaths_type = NULL;
    GrB_BinaryOp AllPaths_add = NULL;
    GrB_BinaryOp AllPaths_add_get_nvals = NULL;
    GrB_Monoid AllPaths_monoid = NULL;
    GrB_Monoid AllPaths_monoid_get_nvals = NULL;
    GxB_IndexBinaryOp IAllPaths_mult = NULL;
    GrB_BinaryOp AllPaths_mult = NULL;
    GrB_Semiring AllPaths_semiring = NULL;
    GrB_BinaryOp AllPaths_set = NULL;
    GrB_Scalar Theta = NULL;
    GrB_Scalar bottom_scalar = NULL;

    GrB_free(all_paths_ptr_t);
    GRB_TRY(GxB_Type_new(all_paths_ptr_t, sizeof(AllPathsElem), "AllPathsElem",
    "typedef struct{size_t n;union{GrB_Index single_elem;GrB_Index* middle;}data;}AllPathsElem;"));
    AllPaths_type = *all_paths_ptr_t;

    GRB_TRY(GrB_Scalar_new(&Theta, GrB_BOOL));
    GRB_TRY(GrB_Scalar_setElement_BOOL(Theta, false));

    AllPathsElem bottom = { 0 };
    GRB_TRY(GrB_Scalar_new(&bottom_scalar, AllPaths_type));
    GRB_TRY(GrB_Scalar_setElement_UDT(bottom_scalar, (void*)(&bottom)));

    GRB_TRY(GrB_BinaryOp_new(
        &AllPaths_add,
        (void*)add_all_paths,
        AllPaths_type,
        AllPaths_type,
        AllPaths_type));

    GRB_TRY(GrB_Monoid_new_UDT(
        &AllPaths_monoid,
        AllPaths_add,
        (void*)(&bottom)));
    //CFPQ core
    if (mode == LAGRAPH_CFL_ALLPATHS_MODE_CORE) {
        GRB_TRY(GxB_IndexBinaryOp_new(
            &IAllPaths_mult,
            (void*)mult_all_paths,
            AllPaths_type,
            AllPaths_type,
            AllPaths_type,
            GrB_BOOL,
            "mult_all_paths",
            MULT_ALL_PATHS_DEFN));
    }
    //postprocessing
    else if (mode == LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING) {
        GRB_TRY(GxB_IndexBinaryOp_new(
            &IAllPaths_mult,
            (void*)mult_all_paths_post,
            AllPaths_type,
            GrB_BOOL,
            GrB_BOOL,
            GrB_BOOL,
            "mult_all_paths_post",
            MULT_ALL_PATHS_POST_DEFN));
    }
    else {
        ADD_TO_MSG_ALL_PATHS("Mode must be 0(postprocessing) or 1(CFPQ Core)");
        LG_FREE_WORK;
        return GrB_INVALID_VALUE;
    }

    GRB_TRY(GxB_BinaryOp_new_IndexOp(
        &AllPaths_mult,
        IAllPaths_mult,
        Theta));

    GRB_TRY(GrB_Semiring_new(
        &AllPaths_semiring,
        AllPaths_monoid,
        AllPaths_mult));

    GRB_TRY(GrB_BinaryOp_new(
        &AllPaths_set,
        (void*)set_all_paths,
        AllPaths_type,
        AllPaths_type,
        GrB_BOOL));

    GRB_TRY(GrB_BinaryOp_new(
        &AllPaths_add_get_nvals,
        (void*)add_get_nvals_all_paths,
        AllPaths_type,
        AllPaths_type,
        AllPaths_type));

    GRB_TRY(GrB_Monoid_new(
        &AllPaths_monoid_get_nvals,
        AllPaths_add_get_nvals,
        (void*)(&bottom)));

    AllPaths_nvals_context nvals_context = {
        .type = AllPaths_type,
        .monoid = AllPaths_monoid_get_nvals };

    CFL_Semiring semiring = {
        .type = AllPaths_type,
        .semiring = AllPaths_semiring,
        .add = AllPaths_add,
        .mult = AllPaths_mult,
        .init_path = AllPaths_set,
        .bottom_scalar = bottom_scalar,
        .get_nvals = get_nvals_all_paths,
        .context = &nvals_context };

    // CFPQ core mode
    if (mode == LAGRAPH_CFL_ALLPATHS_MODE_CORE) {
        LG_TRY(LAGraph_CFPQ_core(outputs, adj_matrices, terms_count, nonterms_count, rules, rules_count, &semiring, msg));
    }
    // postprocessing mode
    else if (mode == LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING) {
        LG_ASSERT_MSG(outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");
        LG_CLEAR_MSG;
        msg_len = 0;

        LG_TRY(LAGraph_Calloc((void**)&outputs_reachability, nonterms_count, sizeof(GrB_Matrix), msg));
        LG_TRY(LAGraph_CFL_reachability(outputs_reachability, adj_matrices, terms_count, \
          nonterms_count, rules, rules_count, \
          msg));

        LG_TRY(LAGraph_Calloc((void**)&nonterm_matrices, nonterms_count, sizeof(GrB_Matrix), msg));
        LG_TRY(LAGraph_Calloc((void**)&t_empty_flags, nonterms_count, sizeof(bool), msg));
        LG_TRY(LAGraph_Calloc((void**)&eps_rules, rules_count, sizeof(GrB_Index), msg));
        LG_TRY(LAGraph_Calloc((void**)&term_rules, rules_count, sizeof(GrB_Index), msg));
        LG_TRY(LAGraph_Calloc((void**)&bin_rules, rules_count, sizeof(GrB_Index), msg));

        LG_TRY(LAGraph_CFL_cfpq_setup_seeded(nonterm_matrices, t_empty_flags,
          eps_rules, &eps_rules_count,
          term_rules, &term_rules_count,
          bin_rules, &bin_rules_count,
          adj_matrices, terms_count, nonterms_count,
          rules, rules_count, &semiring, msg));

        // Mark non-empty matrices based on the reachability closure: a
        // nonterminal with a non-empty reachability matrix can produce paths, so
        // its result matrix must accumulate (rather than overwrite) in the
        // binary-rule pass below.
        for (size_t i = 0; i < nonterms_count; i++)
        {
            GrB_Index temp_nvals = 0;
            GRB_TRY(GrB_Matrix_nvals(&temp_nvals, outputs_reachability[i]));
            if (temp_nvals != 0) {
                t_empty_flags[i] = false;
            }
        }

        // Rule [Variable -> A B]
        for (size_t i = 0; i < bin_rules_count; i++)
        {
            LAGraph_rule_WCNF bin_rule = rules[bin_rules[i]];

            // If one of matrices is empty then their product will be empty
            if (t_empty_flags[bin_rule.prod_A] || t_empty_flags[bin_rule.prod_B]) continue;

            GrB_BinaryOp acc_op = t_empty_flags[bin_rule.nonterm] ? GrB_NULL : semiring.add;
            GRB_TRY(GrB_mxm(nonterm_matrices[bin_rule.nonterm], GrB_NULL, acc_op,
                semiring.semiring, outputs_reachability[bin_rule.prod_A], outputs_reachability[bin_rule.prod_B],
                GrB_NULL))
        }

        for (size_t i = 0; i < nonterms_count; i++)
        {
            outputs[i] = nonterm_matrices[i];
            // Materialize before handing the matrices to the caller: the
            // fixpoint loop leaves them with possibly-deferred operations
            // pending, and each AllPathsElem owns a dynamically allocated
            // array that the caller will read by iterating the matrix. Waiting
            // to MATERIALIZE guarantees every element is in its final state.
            GrB_Matrix_wait(outputs[i], GrB_MATERIALIZE);
        }
    } // End of postprocessing mode
    LG_FREE_WORK;
    return GrB_SUCCESS;
#endif
}

// Helper function to free the output matrix of LAGraph_CFL_AllPaths, which contains elements of type AllPathsElem with dynamically allocated arrays of intermediate vertices.
static void free_AllPaths_matrix(GrB_Matrix* ptr_output)
{
    GxB_Iterator iterator = NULL;
    GrB_Info info = GxB_Iterator_new(&iterator);
    if (info == GrB_SUCCESS) {
        info = GxB_Matrix_Iterator_attach(iterator, *ptr_output, NULL);
    }
    if (info == GrB_SUCCESS) {
        info = GxB_Matrix_Iterator_seek(iterator, 0);
    }
    if (info != GrB_SUCCESS && info != GxB_EXHAUSTED) {
        // The iterator is unusable: skip the element cleanup and free what we have.
        GrB_free(&iterator);
        GrB_free(ptr_output);
        return;
    }
    AllPathsElem val;

    while (info != GxB_EXHAUSTED)
    {
        GxB_Iterator_get_UDT(iterator, (void*)&val);
        if (val.n > 1 && val.data.middle != NULL) {
            free(val.data.middle);
        }
        info = GxB_Matrix_Iterator_next(iterator);
    }

    GrB_free(&iterator);
    GrB_free(ptr_output);
}

// Free outputs and all_paths_ptr_t after you have finished working with the output matrices from LAGraph_CFL_AllPaths.
// do outputs = NULL, all_paths_ptr_t = NULL after LAGraph_CFL_AllPaths_free_outputs
GrB_Info LAGraph_CFL_AllPaths_free_outputs(GrB_Matrix* outputs, GrB_Index nonterms_count, GrB_Type* all_paths_ptr_t)
{
#if !LAGRAPH_SUITESPARSE || GxB_IMPLEMENTATION < GxB_VERSION(9, 4, 5)
    return (GrB_NOT_IMPLEMENTED);
#else
    if (outputs) {
        for (size_t i = 0; i < nonterms_count; i++) {
            if (outputs[i] == NULL)
                continue;
            free_AllPaths_matrix(&outputs[i]);
            outputs[i] = NULL;
        }
        LAGraph_Free((void**)&outputs, NULL);
    }
    GrB_free(all_paths_ptr_t);
    return GrB_SUCCESS;
#endif
}
