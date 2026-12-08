//------------------------------------------------------------------------------
// LG_CFL_test: shared test infrastructure for the CFL-r (CFPQ) algorithms
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// A small, dependency-free layer shared by ALL CFL-r test files. It mirrors
// the unified adapter pattern proven in CFG_bench (src/adapters/
// adapter_CFL_common.h): build the per-terminal adjacency matrices and the
// grammar/RSM from a compact shared specification (see LG_CFL_test_data.h),
// allocate the per-nonterminal output array, run the algorithm under test,
// compare the result against an expected pair set / nnz, and release
// everything. Test files should not redefine graph/grammar fixtures or
// output lifecycle helpers locally; they reference the shared database and
// call these functions.
//
// The layer is intentionally thin: it owns only the construction and
// comparison mechanics. Each test file keeps its own algorithm-specific
// "run" call and any result encoding that is genuinely algorithm-specific
// (e.g. the set-valued path-index strings of LAGraph_CFL_AllPaths).

#ifndef LG_CFL_TEST_H
#define LG_CFL_TEST_H

#include <GraphBLAS.h>
#include <LAGraph.h>
#include <LAGraphX.h>
#include <stdbool.h>
#include <stddef.h>

//------------------------------------------------------------------------------
// compact specifications
//------------------------------------------------------------------------------

// A labeled directed edge.
typedef struct
{
    GrB_Index from;
    GrB_Index to;
    int32_t label; // terminal/label index in [0, n_labels)
} LG_CFL_edge;

// A labeled directed graph: n vertices, n_labels labels, an edge list.
// adj_matrices[t] (built by LG_CFL_build_adj_matrices) is the n x n Boolean
// matrix of edges whose label is t.
typedef struct
{
    GrB_Index n;
    int32_t n_labels;
    const LG_CFL_edge *edges;
    size_t n_edges;
} LG_CFL_graph;

// A grammar in (Weak) Chomsky Normal Form.
typedef struct
{
    int32_t terms_count;
    int32_t nonterms_count;
    const LAGraph_rule_WCNF *rules;
    size_t rules_count;
} LG_CFL_grammar_wcnf;

// A grammar in Extended WCNF, where terminals and nonterminals are numbered
// jointly in [0, symbols_amount). The adv-family algorithms infer which
// symbols are nonterminals from the rules (a symbol is a nonterminal iff it
// appears on the left side of some rule), so the numbering is arbitrary as
// long as it is consistent with the graph layout. nonterms_count is the
// number of distinct rule-left-side symbols (informational; it sizes the
// per-nonterminal output arrays in some tests).
typedef struct
{
    int32_t symbols_amount; // total number of symbols
    int32_t nonterms_count; // number of distinct rule-left-side symbols
    const LAGraph_rule_EWCNF *rules;
    size_t rules_count;
} LG_CFL_grammar_ewcnf;

// One RSM transition: it either consumes a terminal (kind 0) or calls another
// nonterminal (kind 1). from/to are GLOBAL state indices (see LG_CFL_rsm).
typedef struct
{
    int32_t kind; // 0 = terminal, 1 = nonterminal
    int32_t sym;  // terminal label (kind 0) or nonterminal index (kind 1)
    GrB_Index from;
    GrB_Index to;
} LG_CFL_rsm_transition;

// A recursive state machine (RSM), in the LAGraphX.h RSM form.
//
// State indices are GLOBAL: the machines of the nonterminals are laid out in
// one state space, nonterminal nt occupying a contiguous range of
// state_count_total states (as produced by CFG_bench's
// rsm_convert_to_lagraph). start_states[nt] and final_masks[nt] use the same
// global indices. final_masks[nt] is a bit mask of the accepting states of
// nonterminal nt (requires state_count <= 64).
//
// The terminal indices (sym of kind-0 transitions) must match the label
// indices of the graph the RSM is run against.
typedef struct
{
    GrB_Index state_count; // total number of states over all nonterminals
    int32_t terminal_count;
    int32_t nonterminal_count;
    GrB_Index start_nonterminal;
    const LG_CFL_rsm_transition *transitions;
    size_t n_transitions;
    const GrB_Index *start_states; // [nonterminal_count], global indices
    const uint64_t *final_masks;   // [nonterminal_count], global state bits
} LG_CFL_rsm;

//------------------------------------------------------------------------------
// builders / lifecycle
//------------------------------------------------------------------------------

// Build graph->n_labels adjacency matrices (each n x n, GrB_BOOL) from a
// graph spec, placing the edges of label t into adj_matrices[t]. This is the
// WCNF layout (label t = terminal t) and the general "label = index" layout
// (set n_labels to the total symbol count for jointly numbered graphs).
// *adj_matrices is allocated here (LAGraph_Calloc); free with
// LG_CFL_free_adj_matrices.
GrB_Info LG_CFL_build_adj_matrices(const LG_CFL_graph *graph, GrB_Matrix **adj_matrices,
                                   char *msg);

// Build total_matrices adjacency matrices (each n x n, GrB_BOOL) from a graph
// spec, placing the edges of label t into adj_matrices[term_offset + t]. This
// is the adv-family "joint" layout: the first term_offset slots (the
// nonterminal symbols) are created empty, then the terminal matrices follow.
// total_matrices must be >= term_offset + graph->n_labels. Free with
// LG_CFL_free_adj_matrices(adj, total_matrices).
GrB_Info LG_CFL_build_adj_matrices_joint(const LG_CFL_graph *graph, int32_t term_offset,
                                         int32_t total_matrices, GrB_Matrix **adj_matrices,
                                         char *msg);
void LG_CFL_free_adj_matrices(GrB_Matrix *adj_matrices, int32_t n_matrices);

// Allocate a zero-initialized array of nonterms_count GrB_Matrix handles
// (all NULL). Every CFL-r algorithm creates the result matrices itself and
// fills the slots (the adv family leaves non-nonterminal slots NULL).
// *outputs is allocated here; free with LG_CFL_free_outputs.
GrB_Info LG_CFL_init_outputs(GrB_Matrix **outputs, int32_t nonterms_count, char *msg);
void LG_CFL_free_outputs(GrB_Matrix *outputs, int32_t nonterms_count);

// Build an RSM (the LAGraphX.h struct) from a spec. *rsm is allocated here;
// free with LG_CFL_free_rsm.
GrB_Info LG_CFL_build_rsm(const LG_CFL_rsm *spec, RSM **rsm, char *msg);
void LG_CFL_free_rsm(RSM *rsm);

//------------------------------------------------------------------------------
// result checkers
//------------------------------------------------------------------------------

// True iff the Boolean matrix M contains exactly the expected (row, col)
// pairs (no more, no fewer). On failure, msg is left describing the first
// discrepancy for the caller to surface via TEST_MSG.
bool LG_CFL_check_pairs(GrB_Matrix M, const GrB_Index *rows, const GrB_Index *cols,
                        size_t n_expected, char *msg);

// True iff the Boolean matrix M has exactly n_expected entries.
bool LG_CFL_check_nnz(GrB_Matrix M, GrB_Index n_expected, char *msg);

// Format a Boolean matrix as "(r, c) (r, c) ..." in row-major order (the
// order of GrB_Matrix_extractTuples). The returned string is allocated with
// LAGraph_Malloc; free it with LAGraph_Free. Returns NULL on failure.
char *LG_CFL_bool_matrix_to_str(GrB_Matrix M, char *msg);

#endif
