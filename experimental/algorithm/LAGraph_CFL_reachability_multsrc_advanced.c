//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_multsrc_advanced.c: Optimized Multiple-Source
// Context-Free Language Reachability Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Vlasenco Daniel, Semyon Grigoriev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the "multiple-source CFPQ", described in the following paper:
//  * Arseny Terekhov et al., "Multiple-Source Context-Free Path Querying in Terms of Linear Algebra"
//  * URL: https://openproceedings.org/2021/conf/edbt/p48.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        for (size_t i = 0; i < new_symbols_amount; i++) {                                \
            if (reach_matrices != NULL) CFL_matrix_free(&reach_matrices[i]);                                       \
            if (Adj != NULL) CFL_matrix_free(&Adj[i]);                                   \
            if (src_reach_matrices != NULL) CFL_matrix_free(&src_reach_matrices[i]);                                 \
        }                                                                                \
        CFL_matrix_free(&iden);                                                          \
        CFL_matrix_free(&MSrc);                                                          \
        CFL_matrix_free(&MSrc2);                                                         \
        CFL_matrix_free(&M);                                                             \
        CFL_matrix_free(&M2);                                                            \
        CFL_matrix_free(&M_vec);                                                         \
        CFL_matrix_free(&M2_vec);                                                        \
        CFL_matrix_free(&A);                                                             \
        LAGraph_Free((void **) &nnzs_T, msg);                                            \
        LAGraph_Free((void **) &nnzs_TSrc, msg);                                         \
        LAGraph_Free((void **) &reach_matrices, msg);                                                 \
        LAGraph_Free((void **) &src_reach_matrices, msg);                                              \
        LAGraph_Free((void **) &Adj, msg);                                               \
        LAGraph_Free((void **) &new_rules, msg);                                         \
        LAGraph_Free((void **) &to_new_symbols_map, msg);                                \
        LAGraph_Free((void **) &eps_rules, msg);                                         \
        LAGraph_Free((void **) &term_rules, msg);                                        \
        LAGraph_Free((void **) &unit_rules, msg);                                        \
        LAGraph_Free((void **) &bin_rules, msg);                                         \
        LAGraph_Free((void **) &is_nonterm, msg);                                        \
        /* with OPT_BLOCK the adjacency matrices are rebuilt, otherwise aliased */       \
        if (new_adj_matrices != NULL && new_adj_matrices != adj_matrices) {              \
            for (size_t i = 0; i < new_symbols_amount; i++) {                            \
                GrB_Matrix_free(&new_adj_matrices[i]);                                   \
            }                                                                            \
            LAGraph_Free((void **) &new_adj_matrices, msg);                              \
        }                                                                                \
        GrB_Vector_free(&ones_vec);                                                      \
        GrB_Vector_free(&a);                                                             \
        GrB_Vector_free(&a_vec);                                                         \
        GrB_free(&true_scalar);                                                          \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        LG_FREE_WORK;                                                                    \
    }

#include "LAGraph_CFL_EWCNF_expand.h"
#include "LG_internal.h"
#include "LAGraph_CFL_optimized_matrix_opt.h"
#include <LAGraphX.h>

#define ADD_TO_MSG(...)                                                                  \
    {                                                                                    \
        if (msg_len == 0) {                                                              \
            msg_len +=                                                                   \
                snprintf(msg, LAGRAPH_MSG_LEN,                                           \
                         "LAGraph failure (file %s, line %d): ", __FILE__, __LINE__);    \
        }                                                                                \
        if (msg_len < LAGRAPH_MSG_LEN) {                                                 \
            msg_len += snprintf(msg + msg_len, LAGRAPH_MSG_LEN - msg_len, __VA_ARGS__);  \
        }                                                                                \
    }

#define TRY(GrB_method)                                                                  \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            fprintf(stderr, "LAGraph failure (file %s, line %d): \n", __FILE__,          \
                    __LINE__);                                                           \
            LG_FREE_ALL;                                                                 \
            return (LG_GrB_Info);                                                        \
        }                                                                                \
    }

// Checks the return value of a GraphBLAS/LAGraph call inside a helper function.
// On failure, logs the error location to stderr, invokes FREE_INNER() to release
// any resources allocated within the current function, and returns the error code.
//
// FREE_INNER() must be defined by the caller before using this macro:
//
//   #define FREE_INNER()       \
//       {                      \
//           LAGraph_Free(&a)   \
//           GrB_free(&M)       \
//       }
//
// Note: use TRY() instead when the function is not a helper (i.e., it has
// its own top-level FREE_ALL cleanup).
#define TRY_INNER(GrB_method)                                                            \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            fprintf(stderr, "LAGraph failure (file %s, line %d): \n", __FILE__,          \
                    __LINE__);                                                           \
            FREE_INNER();                                                                \
            return (LG_GrB_Info);                                                        \
        }                                                                                \
    }



// Folds a block vector into a single vector: a[j] = OR over the blocks i of
// a_vec[i * n + j]
static GrB_Info fold_block_vector(GrB_Vector a, GrB_Vector a_vec, GrB_Index n) {
    GrB_Index *indices = NULL;
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free((void **)&indices, NULL);                                           \
    }

    GrB_Index nvals = 0;
    TRY_INNER(GrB_Vector_nvals(&nvals, a_vec));
    TRY_INNER(LAGraph_Calloc((void **)&indices, nvals + 1, sizeof(GrB_Index), NULL));
    TRY_INNER(GrB_Vector_extractTuples_BOOL(indices, NULL, &nvals, a_vec));

    TRY_INNER(GrB_Vector_clear(a));
    for (GrB_Index k = 0; k < nvals; k++) {
        TRY_INNER(GrB_Vector_setElement_BOOL(a, true, indices[k] % n));
    }

    FREE_INNER();
    return GrB_SUCCESS;
}

// `LAGraph_CFL_reachability_multsrc_adv`: Optimized Multiple-Source Context-Free
// Language Reachability Matrix-Based Algorithm
//
// This function determines the set of vertex pairs (u, v) in a graph (represented by
// `adj_matrices`) such that u is in the given set of source vertices `src`, and
// there is a path from u to v, where the edge labels form a word from the language
// generated by the context-free grammar (represented by `rules`).
//
// Terminals and non-terminals are enumerated by integers starting from zero.
// The start non-terminal is the non-terminal with index 0.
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
// Src: { 0 }
//
// There are paths from node [1] to node [3] and from node [1] to node [2] that form
// the word "ab" ([1]-a->[2]-b->[3] and [1]-a->[5]-b->[2]). The word "ab" is in the
// language generated by our context-free grammar, so the pairs (1, 3) and (1, 2) will
// be included in the result.
//
// Note: It doesn't matter how many paths exist from node [A] to node [B] that form a
// word in the language. If at least one path exists, the pair ([A], [B]) will be
// included in the result.
//
// In contrast, the path from node [1] to node [4] forms the word "abb"
// ([1]-a->[2]-b->[3]-b->[4]) and the word "abbb" ([1]-a->[5]-b->[2]-b->[3]-b->[4]).
// The words "aab" and "abbb" are not in the language, so the pair (1, 4) will not be
// included in the result.
//
// With this graph, this grammar and these sources, we obtain the following results:
// (0, 4) - because there exists a path (0-1-2-3-4) that forms the word "aabb"
// and starts from 0
// (0, 3) - because there exists a path (0-1-5-2-3) that forms the word "aabb"
// and starts from 0
GrB_Info LAGraph_CFL_reachability_multsrc_adv
(
    // Output
    GrB_Matrix *output, // A handle for the matrix containing results.
                        //
                        // output: (i, j) = true if and only if there is a path
                        // from node i to node j whose edge labels form a word
                        // derivable from the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // symbols (symbols_amount).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, symbols_amount - 1]).
    const GrB_Index *src,           // Array of source vertices
    size_t src_count,                // The total number of source vertices
    size_t symbols_amount,           // The total number of terminals and nonterminals
    const LAGraph_rule_EWCNF *rules, // The rules of the CFG.
    size_t rules_count,              // The total number of rules in the CFG.
    char *msg,                       // Message string for error reporting.
    int8_t opt_mask                  // Optimizations mask
)
{
    CFL_Matrix **reach_matrices = NULL;
    CFL_Matrix **Adj = NULL;
    CFL_Matrix **src_reach_matrices = NULL;
    CFL_Matrix *MSrc = NULL;
    CFL_Matrix *MSrc2 = NULL;
    CFL_Matrix *M = NULL;
    CFL_Matrix *M2 = NULL;
    CFL_Matrix *M_vec = NULL;  // the products with a block vector, n x nk
    CFL_Matrix *M2_vec = NULL;
    CFL_Matrix *iden = NULL;
    CFL_Matrix *A = NULL;
    GrB_Vector a = NULL;
    GrB_Vector a_vec = NULL;
    GrB_Matrix identity_matrix = NULL;
    GrB_Index *nnzs_T = NULL;
    GrB_Index *nnzs_TSrc = NULL;
    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting
    GrB_Scalar true_scalar = NULL;
    GrB_Vector ones_vec = NULL;

    // for OPT_BLOCK optimization
    size_t new_symbols_amount = 0;
    GrB_Matrix *new_adj_matrices = NULL;
    LAGraph_rule_EWCNF *new_rules = NULL;
    size_t new_rules_count = 0;
    CFL_Symbol *to_new_symbols_map = NULL;

    // Arrays for processing rules
    size_t *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    size_t *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    size_t *unit_rules = NULL, unit_rules_count = 0; // [Variable -> Variable]
    size_t *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]
    bool *is_nonterm = NULL;

    LG_ASSERT_MSG(symbols_amount > 0, GrB_INVALID_VALUE,
            "symbols_amount must be greater than zero.");
    LG_ASSERT_MSG(rules_count > 0, GrB_INVALID_VALUE,
            "rules_count must be greater than zero.");
    LG_ASSERT_MSG(src_count > 0, GrB_INVALID_VALUE,
            "src_count must be greater than zero.");
    LG_ASSERT_MSG(output != NULL, GrB_NULL_POINTER,
            "output must not be NULL.");
    LG_ASSERT_MSG(rules != NULL, GrB_NULL_POINTER,
            "rules must not be NULL.");
    LG_ASSERT_MSG(adj_matrices != NULL, GrB_NULL_POINTER,
            "adj_matrices must not be NULL.");
    LG_ASSERT_MSG(src != NULL, GrB_NULL_POINTER,
            "src must not be NULL.");

    // Find null adjacency matrices
    bool found_null = false;
    for (size_t i = 0; i < symbols_amount; i++) {
        if (adj_matrices[i] != NULL)
            continue;

        if (!found_null) {
            ADD_TO_MSG("Adjacency matrices with these indices are null: ");
            ADD_TO_MSG("%zu", i);
        } else {
            ADD_TO_MSG(", %zu", i);
        }

        found_null = true;
    }
    if (found_null) {
        return GrB_NULL_POINTER;
    }

    // Validate original rules before grouping symbols or expanding indexed rules.
    for (size_t i = 0; i < rules_count; i++) {
        LAGraph_rule_EWCNF rule = rules[i];
        LG_ASSERT_MSGF(rule.prod_A != -1 || rule.prod_B == -1, GrB_INVALID_VALUE,
                       "Rule with index %zu has an invalid [Variable -> _ B] form.", i);

        int32_t prods[3] = {rule.nonterm, rule.prod_A, rule.prod_B};
        int bitmasks[3] = {LAGraph_EWNCF_INDEX_NONTERM, LAGraph_EWNCF_INDEX_PROD_A,
                           LAGraph_EWNCF_INDEX_PROD_B};

        for (size_t j = 0; j < 3; j++) {
            if (j != 0 && prods[j] == -1) {
                continue;
            }

            LG_ASSERT_MSGF(prods[j] >= 0 && (size_t)prods[j] < symbols_amount,
                           GrB_INVALID_VALUE,
                           "Rule with index %zu has an invalid symbol index %d.",
                           i, prods[j]);

            if (rule.indexed & bitmasks[j]) {
                LG_ASSERT_MSGF(rule.indexed_count <= symbols_amount - (size_t)prods[j],
                               GrB_INVALID_VALUE,
                               "Rule with index %zu has an indexed group outside the "
                               "symbol range.", i);
            }
        }
    }

    int64_t mixed;
    TRY(LAGraph_CFL_EWCNF_find_mixed_symbol(rules, rules_count, symbols_amount, &mixed, msg));
    LG_ASSERT_MSGF(mixed < 0, GrB_INVALID_VALUE,
                   "Symbol %lld is used both in an indexed family and alone.",
                   (long long)mixed);

    GrB_Index n;
    TRY(GrB_Matrix_ncols(&n, adj_matrices[0]));

    // Every source vertex must be in the graph
    for (size_t i = 0; i < src_count; i++) {
        LG_ASSERT_MSGF(src[i] < n, GrB_INVALID_VALUE,
                       "Source vertex %" PRIu64 " is out of range [0, %" PRIu64 ").",
                       src[i], n);
    }

    TRY(LAGraph_CFL_EWCNF_get_new_symbols_map(rules, rules_count, symbols_amount, &to_new_symbols_map,
                            &new_symbols_amount, msg, opt_mask));
    TRY(LAGraph_CFL_EWCNF_get_new_adj_matrices(adj_matrices, to_new_symbols_map, new_symbols_amount,
                             &new_adj_matrices, msg, opt_mask));
    TRY(LAGraph_CFL_EWCNF_get_new_rules(rules, rules_count, to_new_symbols_map, new_symbols_amount,
                      &new_rules, &new_rules_count, msg, opt_mask));

    int32_t new_S = to_new_symbols_map[0].base_index;

    TRY(LAGraph_Calloc((void **)&eps_rules, new_rules_count, sizeof(size_t), msg));
    TRY(LAGraph_Calloc((void **)&term_rules, new_rules_count, sizeof(size_t), msg));
    TRY(LAGraph_Calloc((void **)&unit_rules, new_rules_count, sizeof(size_t), msg));
    TRY(LAGraph_Calloc((void **)&bin_rules, new_rules_count, sizeof(size_t), msg));

    // Classify the mapped rules. They are guaranteed well-formed: the original
    // rules were validated above and the symbol mapping preserves rule structure.
    for (size_t i = 0; i < new_rules_count; i++) {
        LAGraph_rule_EWCNF rule = new_rules[i];

        if (rule.prod_A == -1) {
            // [Variable -> eps]
            eps_rules[eps_rules_count++] = i;
        } else if (rule.prod_B == -1) {
            // [Variable -> term]
            term_rules[term_rules_count++] = i;
        } else {
            // [Variable -> A B]
            bin_rules[bin_rules_count++] = i;
        }
    }

    // A term rule whose symbol is produced by some rule is a unit rule [Variable -> Variable]
    TRY(LAGraph_Calloc((void **)&is_nonterm, new_symbols_amount, sizeof(bool), msg));
    for (size_t i = 0; i < new_rules_count; i++) {
        is_nonterm[new_rules[i].nonterm] = true;
    }
    for (size_t i = 0; i < term_rules_count; i++) {
        if (is_nonterm[new_rules[term_rules[i]].prod_A]) {
            unit_rules[unit_rules_count++] = term_rules[i];
        }
    }

    TRY(GrB_Scalar_new(&true_scalar, GrB_BOOL));
    TRY(GrB_Scalar_setElement_BOOL(true_scalar, true));

    TRY(LAGraph_Calloc((void **) &reach_matrices, new_symbols_amount, sizeof(CFL_Matrix), msg));
    TRY(LAGraph_Calloc((void **) &Adj, new_symbols_amount, sizeof(CFL_Matrix), msg));
    TRY(LAGraph_Calloc((void **) &src_reach_matrices, new_symbols_amount, sizeof(CFL_Matrix), msg));

    TRY(LAGraph_Calloc((void **) &nnzs_T, new_symbols_amount, sizeof(GrB_Index), msg));
    TRY(LAGraph_Calloc((void **) &nnzs_TSrc, new_symbols_amount, sizeof(GrB_Index), msg));

    TRY(GrB_Vector_new(&ones_vec, GrB_BOOL, n));
    TRY(GrB_Vector_assign_BOOL(ones_vec, GrB_NULL, GrB_NULL, true, GrB_ALL, n, NULL));

    TRY(GrB_Matrix_diag(&identity_matrix, ones_vec, 0));
    TRY(CFL_matrix_from_base(&iden, identity_matrix));

    // Create nonterms matrices
    for (size_t i = 0; i < new_symbols_amount; i++) {
        GrB_Matrix new_adj_matrix;
        TRY(GrB_Matrix_dup(&new_adj_matrix, new_adj_matrices[i]));
        TRY(CFL_matrix_from_base(&Adj[i], new_adj_matrix));

        TRY(GrB_Matrix_dup(&new_adj_matrix, new_adj_matrices[i]));
        if (opt_mask & OPT_LAZY) {
            // CFL_matrix_from_base_lazy takes ownership of new_adj_matrix on
            // every path (frees it on failure), so TRY's cleanup is safe.
            TRY(CFL_matrix_from_base_lazy(&reach_matrices[i], new_adj_matrix));
        } else {
            CFL_matrix_from_base(&reach_matrices[i], new_adj_matrix);
        }

        TRY(CFL_matrix_create(&src_reach_matrices[i], n, n));
    }

    for (size_t i = 0; i < src_count; i++) {
        TRY(GrB_Matrix_setElement(src_reach_matrices[new_S]->base, true, src[i], src[i]));
    }
    TRY(CFL_matrix_update(src_reach_matrices[new_S]));

    TRY(CFL_matrix_create(&MSrc, n, n));
    TRY(CFL_matrix_create(&MSrc2, n, n));
    TRY(CFL_matrix_create(&M, n, n));
    TRY(CFL_matrix_create(&M2, n, n));
    TRY(CFL_matrix_create(&A, n, n));
    TRY(CFL_dup(MSrc, src_reach_matrices[new_S], opt_mask));
    TRY(GrB_Vector_new(&a, GrB_BOOL, n));

    // reach_matrices of an indexed symbol is a block vector nk x n, so its products are n x nk
    GrB_Index block_width = n;
    for (size_t i = 0; i < new_symbols_amount; i++) {
        TRY(CFL_matrix_update(reach_matrices[i]));
        if (reach_matrices[i]->nrows > block_width) {
            block_width = reach_matrices[i]->nrows;
        }
    }
    if (block_width > n) {
        TRY(CFL_matrix_create(&M_vec, n, block_width));
        TRY(CFL_matrix_create(&M2_vec, n, block_width));
        TRY(GrB_Vector_new(&a_vec, GrB_BOOL, block_width));
    }

    // Rule [Variable -> term]
    for (size_t i = 0; i < term_rules_count; i++) {
        LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];

        GRB_TRY(CFL_wise(reach_matrices[term_rule.nonterm], reach_matrices[term_rule.nonterm], Adj[term_rule.prod_A], true, opt_mask));
    }

    // Rule [Variable -> eps]
    for (size_t i = 0; i < eps_rules_count; i++) {
        LAGraph_rule_EWCNF eps_rule = new_rules[eps_rules[i]];

        GRB_TRY(CFL_wise(reach_matrices[eps_rule.nonterm], reach_matrices[eps_rule.nonterm], iden, true, opt_mask));
    }

    // Rule [Variable -> Variable1 Variable2]
    bool changed = true;
    long iter = 0;
    while (changed) {
        iter++;

        changed = false;

        for (size_t i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];

            // A product with a block vector stays a block vector, so the blocks are not mixed
            CFL_Matrix *M_rule = reach_matrices[bin_rule.prod_A]->block_type == CELL ? M : M_vec;
            CFL_Matrix *M2_rule = reach_matrices[bin_rule.nonterm]->block_type == CELL ? M2 : M2_vec;

            TRY(CFL_mxm(M_rule, reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.nonterm], false, true, opt_mask));

            // Update source vertices matrix to find appropriate paths only
            // M[i, j] == 1 => A[j, j] == 1
            if (M_rule == M) {
                TRY(GrB_vxm(a, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, ones_vec, M->base, GrB_NULL));
            } else {
                TRY(GrB_vxm(a_vec, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, ones_vec, M_vec->base, GrB_NULL));
                TRY(fold_block_vector(a, a_vec, n));
            }
            TRY(GxB_Matrix_diag(A->base, a, 0, GrB_NULL));
            TRY(CFL_matrix_update(A));

            TRY(CFL_mxm(M2_rule, reach_matrices[bin_rule.prod_B], M_rule, false, true, opt_mask));

            // Keep only the new pairs, so the nvals of a lazy reach_matrices counts no duplicates
            TRY(CFL_rsub(M2_rule, reach_matrices[bin_rule.nonterm], opt_mask));
            TRY(CFL_wise(reach_matrices[bin_rule.nonterm], reach_matrices[bin_rule.nonterm], M2_rule, false, opt_mask));

            TRY(CFL_wise(src_reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.nonterm], false, opt_mask));
            TRY(CFL_wise(src_reach_matrices[bin_rule.prod_B], src_reach_matrices[bin_rule.prod_B], A, false, opt_mask));
        }

        // Rule [Variable -> Variable]: the paths of the produced symbol from the sources
        for (size_t i = 0; i < unit_rules_count; i++) {
            LAGraph_rule_EWCNF unit_rule = new_rules[unit_rules[i]];

            CFL_Matrix *M2_rule = reach_matrices[unit_rule.nonterm]->block_type == CELL ? M2 : M2_vec;

            TRY(CFL_mxm(M2_rule, reach_matrices[unit_rule.prod_A], src_reach_matrices[unit_rule.nonterm], false, true, opt_mask));
            TRY(CFL_rsub(M2_rule, reach_matrices[unit_rule.nonterm], opt_mask));
            TRY(CFL_wise(reach_matrices[unit_rule.nonterm], reach_matrices[unit_rule.nonterm], M2_rule, false, opt_mask));

            TRY(CFL_wise(src_reach_matrices[unit_rule.prod_A], src_reach_matrices[unit_rule.prod_A], src_reach_matrices[unit_rule.nonterm], false, opt_mask));
        }

        // Check if any of the matrices changed. If not, job is done
        for (size_t i = 0; i < new_symbols_amount; i++) {
            GrB_Index nnz_T, nnz_TSrc;

            TRY(CFL_matrix_update(reach_matrices[i]));
            TRY(CFL_matrix_update(src_reach_matrices[i]));

            nnz_T = reach_matrices[i]->nvals;
            nnz_TSrc = src_reach_matrices[i]->nvals;

            changed = changed || (nnzs_T[i] != nnz_T);
            changed = changed || (nnzs_TSrc[i] != nnz_TSrc);

            nnzs_T[i] = nnz_T;
            nnzs_TSrc[i] = nnz_TSrc;
        }
    }

    GRB_TRY(CFL_mxm(MSrc2, reach_matrices[new_S], MSrc, false, true, opt_mask));

    // Get outputs matrix
    if (MSrc2->base_matrices_count == 0) {
        TRY(GrB_Matrix_dup(output, MSrc2->base));
    } else {
        CFL_Matrix *res = NULL;
        TRY(CFL_matrix_to_base(&res, MSrc2, opt_mask));
        GrB_Info info = GrB_Matrix_dup(output, res->base);
        // res is not covered by LG_FREE_WORK; release it before the cleanup.
        CFL_matrix_free(&res);
        if (info < GrB_SUCCESS) {
            LG_FREE_ALL;
            return info;
        }
    }

    LG_FREE_ALL;
    return GrB_SUCCESS;
}
