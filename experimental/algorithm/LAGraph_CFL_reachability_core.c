//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_core.c: Core Context-Free Path Querying Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ekaterina Tenyaeva (@b08lsoai), Ilhom Kombaev (@homka122),
// Semyon Grigoriev (@gsvgit), St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the "A matrix-based CFPQ algorithm" described in the
// following paper: * Rustam Azimov, Semyon Grigorev, "Context-Free Path
// Querying Using Linear Algebra", URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        LAGraph_Free((void **)&nnzs, NULL);                                              \
        LAGraph_Free((void **)&nonterm_matrices, NULL);                                  \
        LAGraph_Free((void **)&t_empty_flags, NULL);                                     \
        LAGraph_Free((void **)&eps_rules, NULL);                                         \
        LAGraph_Free((void **)&term_rules, NULL);                                        \
        LAGraph_Free((void **)&bin_rules, NULL);                                         \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        if (nonterm_matrices != NULL) {                                                  \
            for (GrB_Index i = 0; i < nonterms_count; i++) {                               \
                GrB_free(&nonterm_matrices[i]);                                          \
            }                                                                            \
        }                                                                                \
                                                                                         \
        LG_FREE_WORK;                                                                    \
    }

#include "LAGraph_CFL_reachability_internal.h"
#include "LG_internal.h"
#include <LAGraphX.h>

// LAGraph_CFL_reachability_nvals: generic CFL_reachability_get_nvals callback that returns the
// number of entries of a matrix. Used by the Boolean reachability variants
// (single-source and multiple-source), where emptiness is decided by nnz.
GrB_Info LAGraph_CFL_reachability_nvals(GrB_Index *nvals, const GrB_Matrix A, void *context) {
    (void)context;
    return GrB_Matrix_nvals(nvals, A);
}

// LAGraph_CFL_reachability_setup_seeded: shared WCNF setup for LAGraph_CFL_reachability_core and
// LAGraph_CFL_AllPaths (mode 0).
//
// Creates the per-nonterminal result matrices, classifies the rules, and seeds
// the terminal and epsilon rules into the matrices. See
// LAGraph_CFL_reachability_internal.h for the full contract.
GrB_Info LAGraph_CFL_reachability_setup_seeded(
    GrB_Matrix *nonterm_matrices,
    bool *t_empty_flags,
    GrB_Index *eps_rules, GrB_Index *eps_rules_count,
    GrB_Index *term_rules, GrB_Index *term_rules_count,
    GrB_Index *bin_rules, GrB_Index *bin_rules_count,
    const GrB_Matrix *adj_matrices,
    GrB_Index terms_count,
    GrB_Index nonterms_count,
    const LAGraph_rule_WCNF *rules,
    GrB_Index rules_count,
    const CFL_Semiring *semiring,
    char *msg)
{
#if !LAGRAPH_SUITESPARSE || GxB_IMPLEMENTATION < GxB_VERSION(9, 4, 5)
    return (GrB_NOT_IMPLEMENTED);
#else
    GrB_Scalar false_scalar = NULL;
    GrB_Matrix identity_matrix = NULL;
    GrB_Vector v_diag = NULL;
    GrB_Index n = 0;
    GrB_Info info;

// Frees the helper's own temporaries. The caller-owned arrays
// (nonterm_matrices, t_empty_flags, rule-index arrays, including any
// partially created nonterm_matrices[i] matrices) are freed by the caller.
#define FREE_SETUP_WORK()                                                                \
    {                                                                                    \
        GrB_free(&false_scalar);                                                         \
        GrB_free(&identity_matrix);                                                      \
        GrB_free(&v_diag);                                                               \
    }

#define SETUP_TRY(expr)                                                                  \
    do {                                                                                 \
        info = (expr);                                                                   \
        if (info != GrB_SUCCESS) {                                                       \
            FREE_SETUP_WORK();                                                           \
            return info;                                                                 \
        }                                                                                \
    } while (0)

    SETUP_TRY(GrB_Scalar_new(&false_scalar, GrB_BOOL));
    SETUP_TRY(GrB_Scalar_setElement_BOOL(false_scalar, false));
    SETUP_TRY(GrB_Matrix_ncols(&n, adj_matrices[0]));

    // Create nonterms matrices
    for (GrB_Index i = 0; i < nonterms_count; i++) {
        SETUP_TRY(GrB_Matrix_new(&nonterm_matrices[i], semiring->type, n, n));
        t_empty_flags[i] = true;
    }

    LAGraph_CFL_classify_rules(eps_rules, eps_rules_count, term_rules, term_rules_count,
                               bin_rules, bin_rules_count, rules, rules_count);

    // Rule [Variable -> term]
    for (GrB_Index i = 0; i < *term_rules_count; i++) {
        LAGraph_rule_WCNF term_rule = rules[term_rules[i]];
        GrB_Index adj_matrix_nnz = 0;
        SETUP_TRY(GrB_Matrix_nvals(&adj_matrix_nnz, adj_matrices[term_rule.prod_A]));

        if (adj_matrix_nnz == 0) {
            continue;
        }
        // The init_path index-op is invoked over the UNION of the sparsity
        // patterns of nonterm_matrices and the adjacency matrix. At positions
        // where nonterm_matrices already has an entry but this rule's edge does
        // not exist, the op would write the bottom value; accumulating with the
        // semiring's add keeps the existing entry (bottom is the additive
        // identity). Without this, a nonterminal with several terminal rules
        // would lose the entries of the rules seeded earlier.
        GrB_BinaryOp acc_op =
            t_empty_flags[term_rule.nonterm] ? GrB_NULL : semiring->add;
        GxB_eWiseUnion(nonterm_matrices[term_rule.nonterm], GrB_NULL, acc_op,
                       semiring->init_path, nonterm_matrices[term_rule.nonterm],
                       semiring->bottom_scalar, adj_matrices[term_rule.prod_A],
                       false_scalar, GrB_NULL);

        t_empty_flags[term_rule.nonterm] = false;
    }

    SETUP_TRY(GrB_Vector_new(&v_diag, GrB_BOOL, n));
    SETUP_TRY(GrB_Vector_assign_BOOL(v_diag, GrB_NULL, GrB_NULL, true, GrB_ALL, n, NULL));
    SETUP_TRY(GrB_Matrix_diag(&identity_matrix, v_diag, 0));
    GrB_free(&v_diag);

    // Rule [Variable -> eps]
    for (GrB_Index i = 0; i < *eps_rules_count; i++) {
        LAGraph_rule_WCNF eps_rule = rules[eps_rules[i]];
        GrB_BinaryOp acc_op = t_empty_flags[eps_rule.nonterm] ? GrB_NULL : semiring->add;
        GxB_eWiseUnion(nonterm_matrices[eps_rule.nonterm], GrB_NULL, acc_op,
                       semiring->init_path, nonterm_matrices[eps_rule.nonterm],
                       semiring->bottom_scalar, identity_matrix, false_scalar,
                       GrB_NULL);

        t_empty_flags[eps_rule.nonterm] = false;
    }

    FREE_SETUP_WORK();
#undef FREE_SETUP_WORK
#undef SETUP_TRY
    return GrB_SUCCESS;
#endif
}

// LAGraph_CFL_reachability_core: Context-Free Path Querying Matrix-Based Algorithm
//
// Internal core function for context-free language path finding.
// Computes path information for all non-terminals using matrix operations defined by the
// input semiring. The semiring determines the specific problem variant being solved.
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
// The paths from node [1] to node [3] and from node [1] to node [2] form the
// word "ab" ([1]-a->[2]-b->[3] and [1]-a->[5]-b->[2]). Since "ab" is in the
// language generated by the grammar, outputs[S] will contain the semiring value
// for the pairs (1, 3) and (1, 2). The path from node [1] to node [4] forms
// "abb" or "abbb", neither of which is in the language, so (1, 4) is absent.
//
// The concrete values stored depend on the semiring: the PathIndex semiring
// stores the minimum derivation height, the AllPaths semiring stores the set of
// witness paths, and the Boolean reachability semiring stores true.
GrB_Info LAGraph_CFL_reachability_core(
    // Output
    GrB_Matrix
        *outputs, // Array of matrices containing results.
                  // The size of the array must be equal to nonterms_count.
                  //
                  // outputs[k]: (i, j) contains a corresponding semiring value if and
                  // only if there is a path from node i to node j whose edge labels form
                  // a word derivable from the non-terminal 'k' of the specified CFG.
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
    GrB_Index nonterms_count, // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    const CFL_Semiring *semiring,   // The algebraic structure that defines operations on
                                    // matrices for a specific problem
    char *msg                       // Message string for error reporting.
) {

#if !LAGRAPH_SUITESPARSE || GxB_IMPLEMENTATION < GxB_VERSION(9, 4, 5)
    return (GrB_NOT_IMPLEMENTED);
#else
    // Declare workspace and clear the msg string, if not NULL
    GrB_Matrix *nonterm_matrices = NULL;
    bool *t_empty_flags = NULL; // t_empty_flags[i] == true <=> nonterm_matrices[i] is empty
    uint64_t *nnzs = NULL;
    LG_CLEAR_MSG;

    // Arrays for processing rules
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

    LG_TRY(LAGraph_Calloc((void **)&nonterm_matrices, nonterms_count, sizeof(GrB_Matrix), msg));
    LG_TRY(LAGraph_Calloc((void **)&t_empty_flags, nonterms_count, sizeof(bool), msg));
    LG_TRY(LAGraph_Calloc((void **)&eps_rules, rules_count, sizeof(GrB_Index), msg));
    LG_TRY(LAGraph_Calloc((void **)&term_rules, rules_count, sizeof(GrB_Index), msg));
    LG_TRY(LAGraph_Calloc((void **)&bin_rules, rules_count, sizeof(GrB_Index), msg));

    LG_TRY(LAGraph_CFL_check_base_inputs(adj_matrices, terms_count, nonterms_count,
                                         rules_count, rules, msg));
    LG_ASSERT_MSG(outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");
    LG_ASSERT_MSG(semiring != NULL, GrB_NULL_POINTER, "The semiring cannot be null.");

    LG_TRY(LAGraph_CFL_reachability_setup_seeded(nonterm_matrices, t_empty_flags,
                                         eps_rules, &eps_rules_count,
                                         term_rules, &term_rules_count,
                                         bin_rules, &bin_rules_count,
                                         adj_matrices, terms_count, nonterms_count,
                                         rules, rules_count, semiring, msg));

    // Rule [Variable -> Variable1 Variable2]
    //
    // Convergence is detected by semiring->get_nvals: a sweep that leaves every
    // result matrix's get_nvals value unchanged is the last one. For the
    // min-height PathIndex semiring (used by LAGraph_CFL_single_path, where
    // get_nvals is GrB_Matrix_nvals) this is sound, because every entry is
    // created exactly once, at its minimum derivation height, and is never
    // updated afterwards:
    //
    //   Claim (induction on sweeps; sweep 0 is the terminal/epsilon seeding):
    //   at the end of sweep t, an entry (N, i, j) exists iff some derivation of
    //   height <= t+1 yields a path from i to j, and its stored value is the
    //   minimum height among such derivations.
    //     - Base: seeding creates exactly the height-1 entries, valued 1.
    //     - Step: a binary-rule candidate for split k is
    //       max(val(A, i, k), val(B, k, j)) + 1, the minimum height of a
    //       derivation whose two subtrees have height <= t+1; combining it with
    //       the previous value under the min-addition yields exactly the
    //       minimum over derivations of height <= t+2.
    //
    //   Consequence: an entry first created in sweep t stores a value <= t+1,
    //   while every derivation not yet reflected has height >= t+2, so the
    //   first-creation value is the global minimum. Later candidates are the
    //   heights of real derivations and can only be larger, so no value update
    //   ever occurs. The loop therefore stops precisely when no pair has its
    //   global minimum at the next height bound, and since values never change
    //   after creation, nnz-based change detection cannot miss an update.
    //
    // Cross-checked against a brute-force oracle in
    // test_CFL_single_path_convergence.c.
    LG_TRY(LAGraph_Calloc((void **)&nnzs, nonterms_count, sizeof(uint64_t), msg));
    bool changed = true;
    while (changed) {
        changed = false;
        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_WCNF bin_rule = rules[bin_rules[i]];

            // If one of matrices is empty then their product will be empty
            if (t_empty_flags[bin_rule.prod_A] || t_empty_flags[bin_rule.prod_B]) {
                continue;
            }

            GrB_BinaryOp acc_op =
                t_empty_flags[bin_rule.nonterm] ? GrB_NULL : semiring->add;
            GRB_TRY(GrB_mxm(nonterm_matrices[bin_rule.nonterm], GrB_NULL, acc_op,
                            semiring->semiring, nonterm_matrices[bin_rule.prod_A],
                            nonterm_matrices[bin_rule.prod_B], GrB_NULL))

            GrB_Index new_nnz;
            GRB_TRY(semiring->get_nvals(&new_nnz, nonterm_matrices[bin_rule.nonterm],
                                        semiring->context));
            if (new_nnz != 0) {
                t_empty_flags[bin_rule.nonterm] = false;
            }

            changed = changed || (nnzs[bin_rule.nonterm] != new_nnz);
            nnzs[bin_rule.nonterm] = new_nnz;
        }
    }

    for (GrB_Index i = 0; i < nonterms_count; i++) {
        outputs[i] = nonterm_matrices[i];
    }

    LG_FREE_WORK;
    return GrB_SUCCESS;
#endif
}