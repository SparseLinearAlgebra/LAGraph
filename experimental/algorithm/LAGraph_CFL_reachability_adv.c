//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_adv.c: Context-Free Language Reachability
// Matrix-Based Algorithm
// ------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigoriev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the "A matrix-based CFPQ algorithm" described in the
// following paper: * Rustam Azimov, Semyon Grigorev, "Context-Free Path
// Querying Using Linear Algebra", URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        TRY_INNER(CFL_matrix_free(&iden));                                               \
        TRY_INNER(GrB_free(&identity_matrix));                                           \
        TRY_INNER(GrB_free(&v_diag));                                                    \
        TRY_INNER(GrB_free(&new_adj_matrix));                                            \
        TRY_INNER(LAGraph_Free((void **)&to_new_symbols_map, NULL));                     \
        TRY_INNER(LAGraph_Free((void **)&new_rules, NULL));                              \
        TRY_INNER(LAGraph_Free((void **)&used_symbols, NULL));                           \
        TRY_INNER(LAGraph_Free((void **)&nonterm_symbols, NULL));                        \
        TRY_INNER(LAGraph_Free((void **)&active_symbols, NULL));                         \
        TRY_INNER(LAGraph_Free((void **)&eps_rules, NULL));                              \
        TRY_INNER(LAGraph_Free((void **)&term_rules, NULL));                             \
        TRY_INNER(LAGraph_Free((void **)&bin_rules, NULL));                              \
        for (size_t i = 0; i < new_symbols_amount; i++) {                                \
            if (temp_matrices != NULL)                                                  \
                TRY_INNER(CFL_matrix_free(&temp_matrices[i]));                           \
            if (delta_matrices != NULL)                                                 \
                TRY_INNER(CFL_matrix_free(&delta_matrices[i]));                          \
            if (matrices != NULL)                                                       \
                TRY_INNER(CFL_matrix_free(&matrices[i]));                                \
            if (new_adj_matrices != NULL && new_adj_matrices != adj_matrices) {         \
                TRY_INNER(GrB_free(&new_adj_matrices[i]));                               \
            }                                                                            \
        }                                                                                \
        if (new_adj_matrices != adj_matrices) {                                          \
            TRY_INNER(LAGraph_Free((void **)&new_adj_matrices, NULL));                   \
        }                                                                                \
        TRY_INNER(LAGraph_Free((void **)&delta_matrices, NULL));                         \
        TRY_INNER(LAGraph_Free((void **)&matrices, NULL));                               \
        TRY_INNER(LAGraph_Free((void **)&temp_matrices, NULL));                          \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        LG_FREE_WORK;                                                                    \
        if (outputs_initialized) {                                                       \
            for (size_t k = 0; k < symbols_amount; k++) {                                \
                TRY_INNER(GrB_free(&outputs[k]));                                        \
            }                                                                            \
        }                                                                                \
    }

#include "LAGraph_CFL_EWCNF_expand.h"
#include "LAGraph_CFL_optimized_matrix_opt.h"
#include "LG_internal.h"
#include <LAGraphX.h>

#define ADD_TO_MSG(...)                                                                  \
    {                                                                                    \
        if (msg != NULL && msg_len == 0) {                                               \
            msg_len +=                                                                   \
                snprintf(msg, LAGRAPH_MSG_LEN,                                           \
                         "LAGraph failure (file %s, line %d): ", __FILE__, __LINE__);    \
        }                                                                                \
        if (msg != NULL && msg_len < LAGRAPH_MSG_LEN) {                                  \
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

#define TRY_I(GrB_method)                                                                \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            fprintf(stderr,                                                              \
                    "LAGraph failure (file %s, line %d) (Iteration: %zu, i: %zu): \n",   \
                    __FILE__, __LINE__, iteration, i);                                   \
            LG_FREE_ALL;                                                                \
            return (LG_GrB_Info);                                                        \
        }                                                                                \
    }

// LAGraph_CFL_reachability_adv: Context-Free Language Reachability Matrix-Based
// Algorithm
//
// This function determines the set of vertex pairs (u, v) in a graph (represented by
// adjacency matrices) such that there is a path from u to v, where the edge labels
// form a word from the language generated by the context-free grammar (represented by
// `rules`).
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
// With this graph and grammar, we obtain the following results:
// (0, 4) - because there exists a path (0-1-2-3-4) that forms the word "aabb"
// (1, 3) - because there exists a path (1-2-3) that forms "ab"
// (1, 2) - because there exists a path (1-5-2) that forms the word "ab"
// (0, 3) - because there exists a path (0-1-5-2-3) that forms the word "aabb"
GrB_Info LAGraph_CFL_reachability_adv(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to the count
                         // of symbols (symbols_amount).
                         //
                         // Each matrix is square, with size equal to the number of
                         // vertices in the graph. Matrices are allocated by this
                         // method, the caller must free them.
                         //
                         // outputs[k]: (i, j) = true if and only if there is a path
                         // from node i to node j whose edge labels form a word
                         // derivable from the nonterminal 'k' of the specified CFG.
                         //
                         // Note: outputs[t] is NULL if the symbol 't' is not a
                         // nonterminal, i.e. it is not on the left side of any rule
                         // (terminals and symbols unused by rules).
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // symbols (symbols_amount).
                                    //
                                    // Each matrix is square, with size equal to the
                                    // number of vertices in the graph.
                                    //
                                    // adj_matrices[i]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the symbol corresponding to index 'i' (where i is
                                    // in the range [0, symbols_amount - 1]).
                                    //
                                    // Note: adj_matrices[N], where N is the index of a
                                    // nonterminal, must be initialized as an empty square
                                    // matrix of size symbols_amount.
    size_t symbols_amount,          // Count of terminal and nonterminals
    const LAGraph_rule_EWCNF *rules, // The rules of the CFG.
                                     // Warning: now not ready for N -> A rules, where
                                     // is N and A are nonterminals.
    size_t rules_count,              // The total number of rules in the CFG.
    char *msg,                       // Message string for error reporting.
    int8_t optimizations             // Optimizations flags
) {
#undef FREE_INNER

#define FREE_INNER()

    // Declare workspace and clear the msg string, if not NULL
    CFL_Matrix **delta_matrices = NULL, **matrices = NULL, **temp_matrices = NULL;
    CFL_Matrix *iden = NULL;
    GrB_Matrix identity_matrix = NULL;
    GrB_Vector v_diag = NULL;
    GrB_Matrix new_adj_matrix = NULL;

    // for OPT_BLOCK optimization
    size_t new_symbols_amount = 0;
    GrB_Matrix *new_adj_matrices = NULL;
    LAGraph_rule_EWCNF *new_rules = NULL;
    size_t new_rules_count = 0;
    CFL_Symbol *to_new_symbols_map = NULL;

    // Arrays for processing rules
    size_t *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    size_t *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    size_t *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

    // Symbols that appear in no rule never change, so the main loop skips them
    bool *used_symbols = NULL;
    // Only nonterminals (symbols on the left side of a rule) are given to the caller
    bool *nonterm_symbols = NULL;
    bool outputs_initialized = false;
    size_t *active_symbols = NULL;
    size_t active_symbols_count = 0;

    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting

    TRY(LAGraph_Calloc((void **)&delta_matrices, symbols_amount, sizeof(CFL_Matrix *),
                       msg));
    TRY(LAGraph_Calloc((void **)&matrices, symbols_amount, sizeof(CFL_Matrix *), msg));
    TRY(LAGraph_Calloc((void **)&temp_matrices, symbols_amount, sizeof(CFL_Matrix *),
                       msg));

    LG_ASSERT_MSG(symbols_amount > 0, GrB_INVALID_VALUE,
                  "The number of symbols must be greater than zero.");
    LG_ASSERT_MSG(rules_count > 0, GrB_INVALID_VALUE,
                  "The number of rules must be greater than zero.");
    LG_ASSERT_MSG(outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");
    LG_ASSERT_MSG(rules != NULL, GrB_NULL_POINTER, "The rules array cannot be null.");
    LG_ASSERT_MSG(adj_matrices != NULL, GrB_NULL_POINTER,
                  "The adjacency matrices array cannot be null.");

    for (size_t i = 0; i < symbols_amount; i++) {
        outputs[i] = NULL;
    }
    outputs_initialized = true;

    // Find null adjacency matrices
    bool found_null = false;
    for (size_t i = 0; i < symbols_amount; i++) {
        if (adj_matrices[i] != NULL)
            continue;

        if (!found_null) {
            ADD_TO_MSG("Adjacency matrices with these indexes are null: ");
            ADD_TO_MSG("%zu", i);
        } else {
            ADD_TO_MSG(", %zu", i);
        }

        found_null = true;
    }

    if (found_null) {
        LG_FREE_ALL;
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

    TRY(LAGraph_CFL_EWCNF_get_new_symbols_map(rules, rules_count, symbols_amount, &to_new_symbols_map,
                            &new_symbols_amount, msg, optimizations));
    TRY(LAGraph_CFL_EWCNF_get_new_adj_matrices(adj_matrices, to_new_symbols_map, new_symbols_amount,
                             &new_adj_matrices, msg, optimizations));
    TRY(LAGraph_CFL_EWCNF_get_new_rules(rules, rules_count, to_new_symbols_map, new_symbols_amount,
                      &new_rules, &new_rules_count, msg, optimizations));

    TRY(LAGraph_Calloc((void **)&eps_rules, new_rules_count, sizeof(size_t), msg));
    TRY(LAGraph_Calloc((void **)&term_rules, new_rules_count, sizeof(size_t), msg));
    TRY(LAGraph_Calloc((void **)&bin_rules, new_rules_count, sizeof(size_t), msg));

    // Process rules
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

    // Collect symbols used by rules. An unused symbol is never read or written
    // by the algorithm, so its output is just a copy of its adjacency matrix.
    TRY(LAGraph_Calloc((void **)&used_symbols, new_symbols_amount, sizeof(bool), msg));
    TRY(LAGraph_Calloc((void **)&active_symbols, new_symbols_amount, sizeof(size_t),
                       msg));
    TRY(LAGraph_Calloc((void **)&nonterm_symbols, new_symbols_amount, sizeof(bool),
                       msg));

    for (size_t i = 0; i < new_rules_count; i++) {
        LAGraph_rule_EWCNF rule = new_rules[i];
        used_symbols[rule.nonterm] = true;
        nonterm_symbols[rule.nonterm] = true;
        if (rule.prod_A != -1)
            used_symbols[rule.prod_A] = true;
        if (rule.prod_B != -1)
            used_symbols[rule.prod_B] = true;
    }

    for (size_t i = 0; i < new_symbols_amount; i++) {
        if (used_symbols[i])
            active_symbols[active_symbols_count++] = i;
    }

    // Create symbol matrices
    for (size_t k = 0; k < active_symbols_count; k++) {
        size_t i = active_symbols[k];
        GrB_Index nrows;
        TRY(GrB_Matrix_nrows(&nrows, new_adj_matrices[i]));
        GrB_Index ncols;
        TRY(GrB_Matrix_ncols(&ncols, new_adj_matrices[i]));

        TRY(GrB_Matrix_dup(&new_adj_matrix, new_adj_matrices[i]));
        TRY(CFL_matrix_from_base(&delta_matrices[i], new_adj_matrix));
        new_adj_matrix = NULL; // Ownership transferred to delta_matrices[i].

        if (optimizations & OPT_LAZY) {
            TRY(CFL_matrix_create_lazy(&matrices[i], nrows, ncols));
        } else {
            TRY(CFL_matrix_create(&matrices[i], nrows, ncols));
        }

        TRY(CFL_matrix_create(&temp_matrices[i], nrows, ncols));
    }

    // Rule [Variable -> term]
    for (size_t i = 0; i < term_rules_count; i++) {
        LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];
        CFL_Matrix *nonterm_matrix = delta_matrices[term_rule.nonterm];
        CFL_Matrix *term_matrix = delta_matrices[term_rule.prod_A];

        TRY(CFL_wise(nonterm_matrix, nonterm_matrix, term_matrix, true, optimizations));
    }

    TRY(GrB_Vector_new(&v_diag, GrB_BOOL, n));
    TRY(GrB_Vector_assign_BOOL(v_diag, GrB_NULL, GrB_NULL, true, GrB_ALL, n, NULL));
    TRY(GrB_Matrix_diag(&identity_matrix, v_diag, 0));
    TRY(GrB_Vector_free(&v_diag));
    TRY(CFL_matrix_from_base(&iden, identity_matrix));
    identity_matrix = NULL; // Ownership transferred to iden.

    // Rule [Variable -> eps]
    for (size_t i = 0; i < eps_rules_count; i++) {
        LAGraph_rule_EWCNF eps_rule = new_rules[eps_rules[i]];
        CFL_Matrix *nonterm_matrix = delta_matrices[eps_rule.nonterm];

        TRY(CFL_wise(nonterm_matrix, nonterm_matrix, iden, true, optimizations));
    }

    // Rule [Variable -> Variable1 Variable2]
    bool changed = true;
    size_t iteration = 0;
    while (changed) {
        iteration++;
        changed = false;

        for (size_t k = 0; k < active_symbols_count; k++) {
            size_t i = active_symbols[k];
            TRY_I(CFL_matrix_free(&temp_matrices[i]));
            TRY_I(CFL_matrix_create(&temp_matrices[i], matrices[i]->nrows,
                                    matrices[i]->ncols));
        }

        for (size_t i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];
            CFL_Matrix *A = matrices[bin_rule.prod_A];
            CFL_Matrix *B = delta_matrices[bin_rule.prod_B];
            CFL_Matrix *C = temp_matrices[bin_rule.nonterm];

            TRY_I(CFL_mxm(C, A, B, true, false, optimizations));
        }

        for (size_t k = 0; k < active_symbols_count; k++) {
            size_t i = active_symbols[k];
            CFL_Matrix *A = delta_matrices[i];
            CFL_Matrix *C = matrices[i];

            TRY_I(CFL_wise(C, C, A, false, optimizations));
        }

        for (size_t i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];
            CFL_Matrix *A = matrices[bin_rule.prod_B];
            CFL_Matrix *B = delta_matrices[bin_rule.prod_A];
            CFL_Matrix *C = temp_matrices[bin_rule.nonterm];

            TRY(CFL_mxm(C, A, B, true, true, optimizations));
        }

        // Rule [Variable -> term]
        for (size_t i = 0; i < term_rules_count; i++) {
            LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];
            CFL_Matrix *A = temp_matrices[term_rule.nonterm];
            CFL_Matrix *B = delta_matrices[term_rule.prod_A];

            TRY_I(CFL_wise(A, A, B, true, optimizations));
        }

        for (size_t k = 0; k < active_symbols_count; k++) {
            size_t i = active_symbols[k];
            TRY_I(CFL_dup(delta_matrices[i], temp_matrices[i], optimizations));
        }

        for (size_t k = 0; k < active_symbols_count; k++) {
            size_t i = active_symbols[k];
            CFL_Matrix *A = matrices[i];
            CFL_Matrix *C = delta_matrices[i];

            TRY_I(CFL_rsub(C, A, optimizations));
        }

        size_t new_nnz = 0;
        for (size_t k = 0; k < active_symbols_count; k++) {
            size_t i = active_symbols[k];
            TRY(CFL_matrix_update(delta_matrices[i]));
            new_nnz += delta_matrices[i]->nvals;
        }

        if (new_nnz != 0) {
            changed = true;
        }
    }

    // get outputs matrices
    // Nonterminal matrices are moved to the caller, outputs of other symbols stay NULL
    for (size_t i = 0; i < new_symbols_amount; i++) {
        if (!nonterm_symbols[i]) {
            continue;
        }

        CFL_Symbol sym = to_new_symbols_map[i];
        TRY(LAGraph_CFL_EWCNF_split_CFL_matrix(outputs + sym.base_index, matrices[i], optimizations));
    }

    LG_FREE_WORK;
    return GrB_SUCCESS;
}
