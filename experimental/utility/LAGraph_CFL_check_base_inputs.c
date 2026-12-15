//------------------------------------------------------------------------------
// LAGraph_CFL_check_base_inputs.c: Input Validation for CFL-r Algorithms
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ekaterina Tenyaeva (@b08lsoai), Ilhom Kombaev (@homka122),
// Semyon Grigorev (@gsvgit), St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the matrix-based CFPQ algorithm described in the
// following dissertation: * Rustam Azimov, "Context-Free Path Querying
// Using Linear Algebra", Saint Petersburg State University, 2022, URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

//------------------------------------------------------------------------------
// Shared input validation for the CFL-r algorithm family. Every family
// (WCNF, EWCNF/adv, RSM, Kronecker) validates its inputs through these shared,
// strong validators, so the checks are uniform across families and cannot
// drift:
//   - LAGraph_CFL_check_adj_matrices: the per-symbol adjacency matrices
//     (array non-NULL, every matrix non-NULL, square, mutually conformant);
//     also derives the vertex count V from adj_matrices[0];
//   - LAGraph_CFL_check_grammar_input: a WCNF grammar (rule array, symbol
//     counts, rule well-formedness);
//   - LAGraph_CFL_check_grammar_input_ewcnf: an EWCNF grammar (rule array,
//     symbol count, rule well-formedness, indexed-family consistency);
//   - LAGraph_CFL_check_rsm: an RSM struct (state/nonterminal counts, the
//     terminal/nonterminal transition matrices, start/final states);
//   - LAGraph_CFL_check_base_inputs: the WCNF convenience (adjacency matrices
//     + WCNF grammar).
// Errors are reported through the msg buffer (ADD_TO_MSG).
//------------------------------------------------------------------------------

#include "LAGraph_CFL_rule_error.h"
#include "LAGraph_CFL_EWCNF_expand.h"
#include "LAGraph_CFL_maxdim.h"
#include "LG_internal.h"
#include <LAGraphX.h>

// LAGraph_CFL_check_grammar_input: Checks the input CFL grammar
//
// Checks:
//   - The rule array is not NULL
//   - Valid number of terms/non-terms/rules (> 0)
//   - Correctly formed grammar rules in WCNF format
//
// If an error occurs: adds a message using ADD_TO_MSG,
// returns the corresponding GrB_Info

GrB_Info
LAGraph_CFL_check_grammar_input(GrB_Index terms_count,    // Number of terminal symbols
                                GrB_Index nonterms_count, // Number of non-terminal symbols
                                const LAGraph_rule_WCNF *rules, // Array of rules
                                GrB_Index rules_count,    // Number of rules in the grammar
                                char *msg // Message string for error reporting
) {
    LG_CLEAR_MSG;
    size_t msg_len = 0;
    LG_ASSERT_MSG(terms_count > 0, GrB_INVALID_VALUE,
                  "The number of terminals must be greater than zero.");
    LG_ASSERT_MSG(nonterms_count > 0, GrB_INVALID_VALUE,
                  "The number of non-terminals must be greater than zero.");
    LG_ASSERT_MSG(rules_count > 0, GrB_INVALID_VALUE,
                  "The number of rules must be greater than zero.");
    LG_ASSERT_MSG(rules != NULL, GrB_NULL_POINTER, "The rules array cannot be null.");

    LAGraph_rule_error_s term_err = {0};
    LAGraph_rule_error_s nonterm_err = {0};
    LAGraph_rule_error_s invalid_err = {0};

    for (GrB_Index i = 0; i < rules_count; i++) {
        LAGraph_rule_WCNF rule = rules[i];

        bool is_rule_eps = (rule.prod_A == -1 && rule.prod_B == -1);
        bool is_rule_term = (rule.prod_A != -1 && rule.prod_B == -1);
        bool is_rule_bin = (rule.prod_A != -1 && rule.prod_B != -1);

        // Check that all rules are well-formed
        if (rule.nonterm < 0 || (GrB_Index) rule.nonterm >= nonterms_count) {
            ADD_INDEX_TO_ERROR_RULE(nonterm_err, i);
        }

        // [Variable -> eps]
        if (is_rule_eps) {
            continue;
        }

        // [Variable -> term]
        if (is_rule_term) {
            if (rule.prod_A < -1 || (GrB_Index) rule.prod_A >= terms_count) {
                ADD_INDEX_TO_ERROR_RULE(term_err, i);
            }
            continue;
        }

        // [Variable -> A B]
        if (is_rule_bin) {
            if (rule.prod_A < -1 || (GrB_Index) rule.prod_A >= nonterms_count ||
                rule.prod_B < -1 || (GrB_Index) rule.prod_B >= nonterms_count) {
                ADD_INDEX_TO_ERROR_RULE(nonterm_err, i);
            }
            continue;
        }

        // [Variable -> _ B]
        ADD_INDEX_TO_ERROR_RULE(invalid_err, i);
    }

    if (term_err.count + nonterm_err.count + invalid_err.count > 0) {
        ADD_TO_MSG(msg_len, "Count of invalid rules: %" PRId64 ".\n",
                   (int64_t)(term_err.count + nonterm_err.count + invalid_err.count));

        if (nonterm_err.count > 0) {
            ADD_TO_MSG(msg_len, "Non-terminals must be in range [0, nonterms_count). ");
            ADD_TO_MSG(msg_len, "Indexes of invalid rules: %s\n",
                       nonterm_err.indices_str);
        }
        if (term_err.count > 0) {
            ADD_TO_MSG(msg_len, "Terminals must be in range [0, terms_count). ");
            ADD_TO_MSG(msg_len, "Indexes of invalid rules: %s\n", term_err.indices_str);
        }
        if (invalid_err.count > 0) {
            ADD_TO_MSG(msg_len, "[Variable -> _ B] type of rule is not acceptable. ");
            ADD_TO_MSG(msg_len, "Indexes of invalid rules: %.120s\n",
                       invalid_err.indices_str);
        }
        return GrB_INVALID_VALUE;
    }
    return GrB_SUCCESS;
}

// LAGraph_CFL_check_grammar_input_ewcnf: Checks an EWCNF grammar
//
// Checks:
//   - The rule array is not NULL
//   - Valid number of symbols/rules (> 0)
//   - Correctly formed grammar rules in EWCNF format (symbol ranges, indexed
//     groups in range, and no symbol used both in an indexed family and alone)
//
// If an error occurs: adds a message using ADD_TO_MSG,
// returns the corresponding GrB_Info

GrB_Info
LAGraph_CFL_check_grammar_input_ewcnf(GrB_Index symbols_amount, // Total number of symbols
                                      const LAGraph_rule_EWCNF *rules, // Array of rules
                                      GrB_Index rules_count,    // Number of rules
                                      char *msg // Message string for error reporting
) {
    LG_CLEAR_MSG;
    LG_ASSERT_MSG(symbols_amount > 0, GrB_INVALID_VALUE,
                  "The number of symbols must be greater than zero.");
    LG_ASSERT_MSG(rules_count > 0, GrB_INVALID_VALUE,
                  "The number of rules must be greater than zero.");
    LG_ASSERT_MSG(rules != NULL, GrB_NULL_POINTER, "The rules array cannot be null.");

    for (GrB_Index i = 0; i < rules_count; i++) {
        LAGraph_rule_EWCNF rule = rules[i];
        LG_ASSERT_MSGF(rule.prod_A != -1 || rule.prod_B == -1, GrB_INVALID_VALUE,
                       "Rule with index %" PRIu64 " has an invalid [Variable -> _ B] form.", i);

        int32_t prods[3] = {rule.nonterm, rule.prod_A, rule.prod_B};
        int bitmasks[3] = {LAGraph_EWNCF_INDEX_NONTERM, LAGraph_EWNCF_INDEX_PROD_A,
                           LAGraph_EWNCF_INDEX_PROD_B};

        for (GrB_Index j = 0; j < 3; j++) {
            if (j != 0 && prods[j] == -1) {
                continue;
            }

            LG_ASSERT_MSGF(prods[j] >= 0 && (GrB_Index)prods[j] < symbols_amount,
                           GrB_INVALID_VALUE,
                           "Rule with index %" PRIu64 " has an invalid symbol index %d.",
                           i, prods[j]);

            if (rule.indexed & bitmasks[j]) {
                LG_ASSERT_MSGF(rule.indexed_count <= symbols_amount - (GrB_Index)prods[j],
                               GrB_INVALID_VALUE,
                               "Rule with index %" PRIu64 " has an indexed group outside the "
                               "symbol range.", i);
            }
        }
    }

    int64_t mixed;
    GRB_TRY(LAGraph_CFL_EWCNF_find_mixed_symbol(rules, rules_count, symbols_amount, &mixed, msg));
    LG_ASSERT_MSGF(mixed < 0, GrB_INVALID_VALUE,
                   "Symbol %lld is used both in an indexed family and alone.",
                   (long long)mixed);
    return GrB_SUCCESS;
}

// LAGraph_CFL_check_adj_matrices: Checks the per-symbol adjacency matrices
//
// The graph is given as an array of adjacency matrices, one per symbol. This
// validator enforces the invariants that hold for every CFL-r family:
//   - the array is not NULL and has at least one matrix;
//   - every matrix is non-NULL;
//   - adj_matrices[0] is square, and its dimension is the vertex count V;
//   - every matrix is V x V (mutually conformant).
// On success *out_V (if non-NULL) receives the vertex count V.
//
// If an error occurs: adds a message using ADD_TO_MSG,
// returns the corresponding GrB_Info

GrB_Info LAGraph_CFL_check_adj_matrices(
    const GrB_Matrix *adj_matrices, // Adjacency matrix array
    GrB_Index count,                // Number of adjacency matrices (>= 1)
    GrB_Index *out_V,               // [out] vertex count, or NULL
    char *msg                       // Message string for error reporting
) {
    LG_CLEAR_MSG;
    size_t msg_len = 0;
    LG_ASSERT_MSG(adj_matrices != NULL, GrB_NULL_POINTER,
                  "The adjacency matrices array cannot be null.");
    LG_ASSERT_MSG(count > 0, GrB_INVALID_VALUE,
                  "At least one adjacency matrix is required.");

    // Find null adjacency matrices
    bool found_null = false;
    for (GrB_Index i = 0; i < count; i++) {
        if (adj_matrices[i] != NULL)
            continue;

        if (!found_null) {
            ADD_TO_MSG(msg_len, "Adjacency matrices with these indexes are null: ");
            ADD_TO_MSG(msg_len, "%" PRId64, i);
        } else {
            ADD_TO_MSG(msg_len, ", %" PRId64, i);
        }

        found_null = true;
    }

    if (found_null) {
        return GrB_NULL_POINTER;
    }

    // Derive the vertex count from the first matrix and require it to be
    // square.
    GrB_Index rows, cols;
    GRB_TRY(GrB_Matrix_nrows(&rows, adj_matrices[0]));
    GRB_TRY(GrB_Matrix_ncols(&cols, adj_matrices[0]));
    LG_ASSERT_MSG(rows == cols, GrB_DIMENSION_MISMATCH,
                  "The first adjacency matrix must be square.");
    GrB_Index V = cols;
    if (out_V != NULL)
        *out_V = V;

    // Every matrix must be V x V.
    for (GrB_Index i = 1; i < count; i++) {
        GRB_TRY(GrB_Matrix_nrows(&rows, adj_matrices[i]));
        GRB_TRY(GrB_Matrix_ncols(&cols, adj_matrices[i]));
        LG_ASSERT_MSGF(rows == V && cols == V, GrB_DIMENSION_MISMATCH,
                       "Adjacency matrix with index %" PRId64 " must be %" PRId64
                       " x %" PRId64 ".", i, V, V);
    }
    return GrB_SUCCESS;
}

// LAGraph_CFL_check_rsm: Checks an RSM struct
//
// Enforces the invariants that hold for every RSM-based family (RSM and
// Kronecker):
//   - the struct is not NULL;
//   - state_count > 0 and nonterminal_count > 0;
//   - the terminal_matrices and nonterminal_matrices arrays are non-NULL and
//     every element is non-NULL and Q x Q (Q = state_count);
//   - start_states is non-NULL and every start_states[nt] < Q;
//   - final_states is non-NULL and every final_states[nt] is non-NULL with
//     size Q.
// (The RSM family additionally checks start_nonterminal and the sources; the
// Kronecker family additionally checks terminal_count == terms_count.)
//
// If an error occurs: adds a message using ADD_TO_MSG,
// returns the corresponding GrB_Info

GrB_Info LAGraph_CFL_check_rsm(const RSM *rsm, char *msg)
{
    LG_CLEAR_MSG;
    LG_ASSERT(rsm != NULL, GrB_NULL_POINTER);
    GrB_Index Q = rsm->state_count;
    LG_ASSERT_MSG(Q > 0, GrB_INVALID_VALUE, "The RSM state count must be positive.");
    LG_ASSERT_MSG(rsm->nonterminal_count > 0, GrB_INVALID_VALUE,
                  "The RSM nonterminal count must be positive.");
    LG_ASSERT(rsm->terminal_matrices != NULL, GrB_NULL_POINTER);
    LG_ASSERT(rsm->nonterminal_matrices != NULL, GrB_NULL_POINTER);
    LG_ASSERT(rsm->start_states != NULL, GrB_NULL_POINTER);
    LG_ASSERT(rsm->final_states != NULL, GrB_NULL_POINTER);

    for (GrB_Index t = 0; t < rsm->terminal_count; t++)
    {
        LG_ASSERT_MSGF(rsm->terminal_matrices[t] != NULL, GrB_NULL_POINTER,
                       "Terminal matrix with index %" PRId64 " is null.", t);
        GrB_Index r, c;
        GRB_TRY(GrB_Matrix_nrows(&r, rsm->terminal_matrices[t]));
        GRB_TRY(GrB_Matrix_ncols(&c, rsm->terminal_matrices[t]));
        LG_ASSERT_MSGF(r == Q && c == Q, GrB_DIMENSION_MISMATCH,
                       "Terminal matrix with index %" PRId64 " must be %" PRId64
                       " x %" PRId64 ".", t, Q, Q);
    }
    for (GrB_Index nt = 0; nt < rsm->nonterminal_count; nt++)
    {
        LG_ASSERT_MSGF(rsm->nonterminal_matrices[nt] != NULL, GrB_NULL_POINTER,
                       "Nonterminal matrix with index %" PRId64 " is null.", nt);
        GrB_Index r, c;
        GRB_TRY(GrB_Matrix_nrows(&r, rsm->nonterminal_matrices[nt]));
        GRB_TRY(GrB_Matrix_ncols(&c, rsm->nonterminal_matrices[nt]));
        LG_ASSERT_MSGF(r == Q && c == Q, GrB_DIMENSION_MISMATCH,
                       "Nonterminal matrix with index %" PRId64 " must be %" PRId64
                       " x %" PRId64 ".", nt, Q, Q);
        LG_ASSERT_MSGF(rsm->start_states[nt] < Q, GrB_INVALID_INDEX,
                       "Start state of nonterminal %" PRId64 " is out of range [0, %"
                       PRId64 ").", nt, Q);
        LG_ASSERT_MSGF(rsm->final_states[nt] != NULL, GrB_NULL_POINTER,
                       "Final-state vector of nonterminal %" PRId64 " is null.", nt);
        GrB_Index size;
        GRB_TRY(GrB_Vector_size(&size, rsm->final_states[nt]));
        LG_ASSERT_MSGF(size == Q, GrB_DIMENSION_MISMATCH,
                       "Final-state vector of nonterminal %" PRId64 " must have "
                       "length %" PRId64 ".", nt, Q);
    }
    return GrB_SUCCESS;
}

// LAGraph_CFL_check_rsm_sources: Checks the RSM sources and the flattened
// workspace dimension for the source-based RSM reachability family
//
// Validates the RSM-specific invariants that depend on the source list and the
// vertex count V (which the caller derives via LAGraph_CFL_check_adj_matrices):
//   - start_nonterminal < nonterminal_count;
//   - num_sources > 0 and sources is non-NULL;
//   - num_sources <= V;
//   - the flattened QV x V workspace fits in a GraphBLAS matrix
//     (product_fits(V, V) and product_fits(Q, V), where Q = state_count);
//   - every sources[i] < V.
//
// Must be called after LAGraph_CFL_check_rsm and LAGraph_CFL_check_adj_matrices
// (the latter derives V). If an error occurs: adds a message using ADD_TO_MSG,
// returns the corresponding GrB_Info.

GrB_Info LAGraph_CFL_check_rsm_sources(
    const RSM *rsm,             // RSM struct to validate
    const GrB_Index *sources,   // source vertices
    GrB_Index num_sources,      // number of sources
    GrB_Index V,                // vertex count (derived by check_adj_matrices)
    char *msg                   // Message string for error reporting
)
{
    LG_CLEAR_MSG;
    GrB_Index Q = rsm->state_count;
    LG_ASSERT(rsm->start_nonterminal < rsm->nonterminal_count, GrB_INVALID_VALUE);
    LG_ASSERT(num_sources > 0, GrB_INVALID_VALUE);
    LG_ASSERT(sources != NULL, GrB_NULL_POINTER);
    LG_ASSERT(num_sources <= V, GrB_INVALID_VALUE);
    LG_ASSERT_MSG(product_fits(V, V) && product_fits(Q, V), GrB_INVALID_VALUE,
                  "flattened matrix dimension exceeds the GraphBLAS limit");
    for (GrB_Index i = 0; i < num_sources; ++i)
        LG_ASSERT_MSG(sources[i] < V, GrB_INVALID_INDEX, "source vertex out of range");
    return GrB_SUCCESS;
}

// LAGraph_CFL_check_base_inputs: Checks the input graph and CFL grammar for
// algorithms working with it. Equivalent to calling
// LAGraph_CFL_check_adj_matrices + LAGraph_CFL_check_grammar_input. See those
// two functions for details.
GrB_Info LAGraph_CFL_check_base_inputs(
    const GrB_Matrix *adj_matrices, // Adjacency matrix array for terminals
    GrB_Index terms_count,            //  Number of terminal symbols
    GrB_Index nonterms_count,         // Number of non-terminal symbols
    const LAGraph_rule_WCNF *rules, // Array of rules
    GrB_Index rules_count,            // Number of rules in the grammar
    char *msg                       // Message string for error reporting
) {
    LG_CLEAR_MSG;
    LG_TRY(LAGraph_CFL_check_adj_matrices(adj_matrices, terms_count, NULL, msg));
    LG_TRY(LAGraph_CFL_check_grammar_input(terms_count, nonterms_count, rules,
                                           rules_count, msg));
    return GrB_SUCCESS;
}