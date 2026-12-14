//------------------------------------------------------------------------------
// LAGraph_CFL_check_base_inputs.c: Input Validation for CFL-r Algorithms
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

//------------------------------------------------------------------------------
// Shared input validation for the CFL-r algorithm family:
//   - LAGraph_CFL_check_grammar_input: validates a WCNF grammar (rule array,
//     symbol counts, rule well-formedness);
//   - LAGraph_CFL_check_graph_input: validates the per-symbol adjacency
//     matrices (square, compatible dimensions);
//   - LAGraph_CFL_check_base_inputs: runs both checks.
// Errors are reported through the msg buffer (ADD_TO_MSG).
//------------------------------------------------------------------------------

#include "LAGraph_CFL_rule_error.h"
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

// LAGraph_CFL_check_graph_input: Checks the input graph for CFL algorithms
//
// Checks:
//   - The adjacency matrix array is not NULL
//   - There are no entries equal to NULL in the adjacency matrix array
//
// If an error occurs: adds a message using ADD_TO_MSG,
// returns the corresponding GrB_NULL_POINTER

GrB_Info LAGraph_CFL_check_graph_input(
    const GrB_Matrix *adj_matrices, // Adjacency matrix array for terminals
    GrB_Index terms_count,            //  Number of terminal symbols
    char *msg                       // Message string for error reporting
) {
    LG_CLEAR_MSG;
    size_t msg_len = 0;
    LG_ASSERT_MSG(adj_matrices != NULL, GrB_NULL_POINTER,
                  "The adjacency matrices array cannot be null.");

    // Find null adjacency matrices
    bool found_null = false;
    for (GrB_Index i = 0; i < terms_count; i++) {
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
    return GrB_SUCCESS;
}

// LAGraph_CFL_check_base_inputs: Checks the input graph and CFL grammar for algorithms
// working with it Equivalent to calling LAGraph_CFL_check_graph_input +
// LAGraph_CFL_check_grammar_input See LAGraph_CFL_check_graph_input and
// LAGraph_CFL_check_grammar_input for details
GrB_Info LAGraph_CFL_check_base_inputs(
    const GrB_Matrix *adj_matrices, // Adjacency matrix array for terminals
    GrB_Index terms_count,            //  Number of terminal symbols
    GrB_Index nonterms_count,         // Number of non-terminal symbols
    const LAGraph_rule_WCNF *rules, // Array of rules
    GrB_Index rules_count,            // Number of rules in the grammar
    char *msg                       // Message string for error reporting
) {
    LG_CLEAR_MSG;
    LG_TRY(LAGraph_CFL_check_graph_input(adj_matrices, terms_count, msg));
    LG_TRY(LAGraph_CFL_check_grammar_input(terms_count, nonterms_count, rules,
                                           rules_count, msg));
    return GrB_SUCCESS;
}