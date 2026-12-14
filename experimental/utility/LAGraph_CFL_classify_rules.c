//------------------------------------------------------------------------------
// LAGraph_CFL_classify_rules.c: Rule Classification for CFL-r Algorithms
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
// LAGraph_CFL_classify_rules: groups the rules of a WCNF grammar by type
// (epsilon / terminal / binary) into caller-allocated index arrays. The rules
// are assumed to be validated (e.g., by LAGraph_CFL_check_grammar_input).
//------------------------------------------------------------------------------

#include "LG_internal.h"
#include <LAGraphX.h>

// This function groups rules of a context-free grammar in Weak Chomsky Normal Form
// (represented by LAGraph_rule_WCNF structure) by their type:
//   - epsilon rules (prod_A == -1 && prod_B == -1)
//   - terminal rules (prod_A != -1 && prod_B == -1)
//   - binary rules   (prod_A != -1 && prod_B != -1)
//
// It also counts the number of rules of each type.
//
// Important: This function does not validate the rules.
// It assumes prior validation (e.g., by LAGraph_CFL_check_grammar_input).
// The caller must allocate the three index arrays with at least rules_count
// elements each; on return, the count outputs hold the number of rules of
// each type, and their sum equals rules_count.

void LAGraph_CFL_classify_rules(
    // Output
    GrB_Index *eps_rules,  // Array of eps-rules
    GrB_Index *eps_count,  // Number of epsilon rules
    GrB_Index *term_rules, // Array of term-rules
    GrB_Index *term_count, // Number of terminal rules
    GrB_Index *bin_rules,  // Array of bin-rules
    GrB_Index *bin_count,  // Number of binary rules
    // Input
    const LAGraph_rule_WCNF *rules, // Array of all rules
    GrB_Index rules_count             // Number of rules
) {
    for (GrB_Index i = 0; i < rules_count; i++) {
        LAGraph_rule_WCNF rule = rules[i];

        bool is_rule_eps = rule.prod_A == -1 && rule.prod_B == -1;
        bool is_rule_term = rule.prod_A != -1 && rule.prod_B == -1;
        bool is_rule_bin = rule.prod_A != -1 && rule.prod_B != -1;

        // [Variable -> eps]
        if (is_rule_eps) {
            eps_rules[(*eps_count)++] = i;
            continue;
        }

        // [Variable -> term]
        if (is_rule_term) {
            term_rules[(*term_count)++] = i;
            continue;
        }

        // [Variable -> A B]
        if (is_rule_bin) {
            bin_rules[(*bin_count)++] = i;
        }
    }
}