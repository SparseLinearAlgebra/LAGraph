//------------------------------------------------------------------------------
// LAGraph_CFL_extract_single_path_internal.c: Context-Free Language Single Path
// Extraction (internal recursive helper)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ekaterina Tenyaeva (@b08lsoai), Ilhom Kombaev (@homka122),
// Semyon Grigorev (@gsvgit), St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the "A matrix-based CFPQ algorithm" described in the
// following paper: * Rustam Azimov, Semyon Grigorev, "Context-Free Path
// Querying Using Linear Algebra", URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        LAGraph_Free((void **)&eps_rules, NULL);                                         \
        LAGraph_Free((void **)&term_rules, NULL);                                        \
        LAGraph_Free((void **)&bin_rules, NULL);                                         \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        LAGraph_Free((void **)&output->edges, NULL);                                     \
        output->len = 0;                                                                 \
        LG_FREE_WORK;                                                                    \
    }

#include "LG_internal.h"
#include <LAGraphX.h>

// Internal helper for LAGraph_CFL_extract_single_path.
// Extracts a path for a fixed (start, end) vertex pair.
GrB_Info LAGraph_CFL_extract_single_path_internal(
    // Output
    Path *output, // A path extracted from a graph that forms a word produced by the rules
                  // of the grammar.
                  //
                  // If the path is not found, it is equal to the empty path: len = 0,
                  // path = NULL and GrB_NO_VALUE is returned. If the path is empty, i.e.,
                  // formed by the rule: nonterminal -> eps, then the empty path: len = 0,
                  // path = NULL and GrB_SUCCESS is returned. If the path_index_matrices
                  // are inconsistent with the grammar/graph (an entry exists but no rule
                  // explains it), GrB_INVALID_VALUE is returned.
    // Input
    GrB_Index start,                // Source vertex of a graph path.
    GrB_Index end,                  // Destination vertex of a graph path.
    GrB_Index nonterm,                // Non-terminal symbol to derive paths for.
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    const GrB_Matrix
        *path_index_matrices, // Matrices containing information about existing paths for
                              // each non-terminal
                              //
                              // outputs[k]: (i, j) contains a PathIndex structure if and
                              // only if there is a path from node i to node j whose edge
                              // labels form a word derivable from the non-terminal 'k' of
                              // the specified CFG.
    GrB_Index terms_count,    // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count, // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
) {
    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting
    output->len = 0;
    output->edges = NULL;
    // Arrays for processing rules
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

    LG_TRY(LAGraph_Calloc((void **)&eps_rules, rules_count, sizeof(GrB_Index), msg));
    LG_TRY(LAGraph_Calloc((void **)&term_rules, rules_count, sizeof(GrB_Index), msg));
    LG_TRY(LAGraph_Calloc((void **)&bin_rules, rules_count, sizeof(GrB_Index), msg));

    LAGraph_CFL_classify_rules(eps_rules, &eps_rules_count, term_rules, &term_rules_count,
                               bin_rules, &bin_rules_count, rules, rules_count);

    // Internal function: assumes all inputs have been validated by the public wrapper

    PathIndex index;
    GrB_Info info =
        GrB_Matrix_extractElement_UDT(&index, path_index_matrices[nonterm], start, end);
    if (info == GrB_SUCCESS) // Such a path exists
    {
        if (index.height == 1) {
            // A height-1 path from a vertex to itself may come from an eps rule
            // or from a terminal rule on a self-loop; check the eps rules first.
            if (start == end) {
                for (GrB_Index i = 0; i < eps_rules_count; i++) {
                    LAGraph_rule_WCNF eps_rule = rules[eps_rules[i]];
                    if ((GrB_Index) eps_rule.nonterm == nonterm) {
                        LG_FREE_WORK;
                        return GrB_SUCCESS;
                    }
                }
            }
            // Height = 1 and no eps-path found - check for a term-path
            for (GrB_Index i = 0; i < terms_count; i++) {
                bool edge_exist;
                if (GrB_Matrix_extractElement_BOOL(&edge_exist, adj_matrices[i], start,
                                                   end) == GrB_SUCCESS) {
                    for (GrB_Index j = 0; j < term_rules_count; j++) {
                        LAGraph_rule_WCNF term_rule = rules[term_rules[j]];
                        if ((GrB_Index) term_rule.nonterm == nonterm &&
                            (GrB_Index) term_rule.prod_A == i) {
                            LG_TRY(LAGraph_Calloc((void **)&output->edges, 1,
                                                  sizeof(Edge), msg));
                            output->len = 1;
                            output->edges[0] = (Edge){start, i, end};
                            LG_FREE_WORK;
                            return GrB_SUCCESS;
                        }
                    }
                }
            }
            // If couldn't find rules for outputting an empty or terminal path,
            // then the input graph or grammar differs from those used to construct the
            // path_index_matrices. This is a hard error (not "no path"): the matrices
            // are inconsistent with the grammar/graph.
            LG_FREE_WORK;
            ADD_TO_MSG(msg_len, "Path information matrices were constructed with "
                                "different grammar/graph.");
            return GrB_INVALID_VALUE;
        }
        // Rules of the form Nonterm -> Nonterm * Nonterm are traversed recursively and
        // merged
        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_WCNF bin_rule = rules[bin_rules[i]];
            if ((GrB_Index) bin_rule.nonterm != nonterm) {
                continue;
            }
            PathIndex indexB, indexC;
            if ((info = GrB_Matrix_extractElement_UDT(
                     &indexB, path_index_matrices[bin_rule.prod_A], start,
                     index.middle)) != GrB_SUCCESS) {
                // If haven't found such a piece of the path, then continue.
                if (info != GrB_NO_VALUE) {
                    LG_FREE_WORK;
                    return info;
                }

                continue;
            }
            if ((info = GrB_Matrix_extractElement_UDT(
                     &indexC, path_index_matrices[bin_rule.prod_B], index.middle, end)) !=
                GrB_SUCCESS) {
                if (info != GrB_NO_VALUE) {
                    LG_FREE_WORK;
                    return info;
                }
                continue;
            }

            // Height compliance check
            GrB_Index max_height =
                (indexB.height > indexC.height ? indexB.height : indexC.height);
            if (index.height != max_height + 1) {
                continue;
            }

            // Recursion-depth bound: the height-compliance check above enforces
            // index.height == max(indexB.height, indexC.height) + 1, so each
            // recursive call descends to a strictly smaller derivation height.
            // The depth therefore equals the minimum derivation-tree height for
            // (nonterm, start, end): finite and well-founded, but potentially
            // large for grammars with tall derivations (deep recursion follows).
            Path left, right;
            // If didn't find the path, try the other rules.
            if ((info = LAGraph_CFL_extract_single_path_internal(
                     &left, start, index.middle, bin_rule.prod_A, adj_matrices,
                     path_index_matrices, terms_count, nonterms_count, rules, rules_count,
                     msg)) != GrB_SUCCESS) {
                if (info == GrB_NO_VALUE) {
                    continue;
                }
                LG_FREE_WORK;
                return info;
            }
            if ((info = LAGraph_CFL_extract_single_path_internal(
                     &right, index.middle, end, bin_rule.prod_B, adj_matrices,
                     path_index_matrices, terms_count, nonterms_count, rules, rules_count,
                     msg)) != GrB_SUCCESS) {
                if (info == GrB_NO_VALUE) {
                    LG_TRY(LAGraph_Free((void **)&left.edges, NULL));
                    continue;
                }
                LG_TRY(LAGraph_Free((void **)&left.edges, NULL));
                LG_FREE_WORK;
                return info;
            }

            output->len = left.len + right.len;

            // An empty result (both halves are eps paths) keeps edges == NULL per the
            // documented contract; LAGraph_Calloc would clamp nitems to 1 and leave a
            // dangling non-NULL pointer for a zero-length path.
            if (output->len > 0) {
                GrB_Info calloc_info =
                    LAGraph_Calloc((void **)&output->edges, output->len, sizeof(Edge), msg);
                if (calloc_info < GrB_SUCCESS) {
                    // Calloc failed: release the sub-path edges before bailing out.
                    LAGraph_Free((void **)&left.edges, NULL);
                    LAGraph_Free((void **)&right.edges, NULL);
                    LG_FREE_WORK;
                    return calloc_info;
                }

                memcpy(output->edges, left.edges, left.len * sizeof(Edge));
                memcpy(output->edges + left.len, right.edges, right.len * sizeof(Edge));
            }
            // Release the sub-path edges (simple frees that effectively cannot fail).
            LAGraph_Free((void **)&left.edges, NULL);
            LAGraph_Free((void **)&right.edges, NULL);
            LG_FREE_WORK;
            return GrB_SUCCESS;
        }

        // If no binary rule explains the stored path index, then the input graph or
        // grammar differs from those used to construct the path_index_matrices. This
        // is a hard error (not "no path"): the matrices are inconsistent.
        LG_FREE_WORK;
        ADD_TO_MSG(
            msg_len,
            "Path information matrices were constructed with different grammar/graph.");
        return GrB_INVALID_VALUE;
    }
    // Such a path doesn't exists - return an empty path and GrB_NO_VALUE
    else if (info == GrB_NO_VALUE) {
        LG_FREE_WORK;
        return GrB_NO_VALUE;
    }
    // Return some other error
    LG_FREE_WORK;
    return info;
}