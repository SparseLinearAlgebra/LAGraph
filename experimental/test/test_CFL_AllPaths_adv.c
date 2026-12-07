#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_Xtest.h>
#include <LG_test.h>
#include <acutest.h>
#include <inttypes.h>
#include <stdio.h>

char msg[LAGRAPH_MSG_LEN];

void setup() { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

//------------------------------------------------------------------------------
// Regression: a nonterminal with two terminal rules (EWCNF).
//
// Symbols: 0 = a, 1 = b (terminals), 2 = A (nonterminal).
// Rules:   A -> a, A -> b.
// Graph:   0 -a-> 1, 1 -b-> 0.
//
// Expected: A(0,1) = {INDEX_MAX}, A(1,0) = {INDEX_MAX} (single-edge paths
// carry no middle vertex). Before the terminal-rule seeding fix, the second
// GxB_eWiseUnion (acc = GrB_NULL) invoked the position-dependent set op at
// positions where only the first rule had an entry and overwrote it with the
// bottom value, so A(0,1) was lost.
//------------------------------------------------------------------------------

void test_CFL_AllPaths_adv_two_terminal_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const size_t n = 2, symbols_amount = 3, rules_count = 2;
    LAGraph_rule_EWCNF rules[] = {
        {2, 0, -1, 0, 0}, // A -> a
        {2, 1, -1, 0, 0}, // A -> b
    };

    GrB_Matrix adj_a = NULL, adj_b = NULL, adj_A = NULL;
    OK(GrB_Matrix_new(&adj_a, GrB_BOOL, n, n));
    OK(GrB_Matrix_new(&adj_b, GrB_BOOL, n, n));
    OK(GrB_Matrix_new(&adj_A, GrB_BOOL, n, n));
    OK(GrB_Matrix_setElement_BOOL(adj_a, true, 0, 1));
    OK(GrB_Matrix_setElement_BOOL(adj_b, true, 1, 0));
    const GrB_Matrix adj_matrices[3] = {adj_a, adj_b, adj_A};

    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LAGraph_Calloc((void **)&outputs, symbols_amount, sizeof(GrB_Matrix), msg));

    GrB_Info info = LAGraph_CFL_AllPaths_adv(outputs, &all_paths_t, adj_matrices,
                                             symbols_amount, rules, rules_count,
                                             msg, 0);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS) {
        // All slots are allocated; terminal slots stay empty (no rule has a
        // terminal on the left-hand side).
        TEST_CHECK(outputs[0] != NULL && outputs[1] != NULL);
        TEST_CHECK(outputs[2] != NULL);
        if (outputs[0] != NULL && outputs[1] != NULL && outputs[2] != NULL) {
            GrB_Index nnz = 0;
            OK(GrB_Matrix_nvals(&nnz, outputs[0]));
            TEST_CHECK(nnz == 0);
            nnz = 0;
            OK(GrB_Matrix_nvals(&nnz, outputs[1]));
            TEST_CHECK(nnz == 0);
            nnz = 0;
            OK(GrB_Matrix_nvals(&nnz, outputs[2]));
            TEST_CHECK(nnz == 2);
            if (nnz == 2) {
                GrB_Index row[2], col[2];
                AllPathsElem vals[2];
                OK(GrB_Matrix_extractTuples_UDT(row, col, vals, &nnz, outputs[2]));
                for (GrB_Index e = 0; e < nnz; e++) {
                    TEST_CHECK(vals[e].n == 1 &&
                               vals[e].data.single_elem == GrB_INDEX_MAX);
                    if (!(vals[e].n == 1 &&
                          vals[e].data.single_elem == GrB_INDEX_MAX)) {
                        TEST_MSG("two_terminal_rules: A(%" PRIu64 ",%" PRIu64
                                 ") n=%" PRIu64 " (entry destroyed by second "
                                 "terminal-rule seeding?)",
                                 (uint64_t) row[e], (uint64_t) col[e],
                                 (uint64_t) vals[e].n);
                    }
                }
            }
        }
    }
    else {
        TEST_MSG("two_terminal_rules: AllPaths_adv failed: %s", msg);
    }

    // Frees the element arrays, the matrices, the handle array, and the type.
    OK(LAGraph_CFL_AllPaths_adv_free_outputs(outputs, symbols_amount, &all_paths_t));
    outputs = NULL;
    all_paths_t = NULL;
    GrB_free(&adj_a);
    GrB_free(&adj_b);
    GrB_free(&adj_A);
    teardown();
#endif
}

TEST_LIST = {
    {"CFL_AllPaths_adv_two_terminal_rules",
     test_CFL_AllPaths_adv_two_terminal_rules},
    {NULL, NULL}};
