#include "LAGraph.h"
#include "LAGraphX.h"
#include "LAGraph_test.h"
#include <GraphBLAS.h>
#include <stddef.h>

char msg[LAGRAPH_MSG_LEN];

static RSM *rsm = NULL;
static GrB_Matrix *adj_matrices = NULL;
static size_t terms_count = 0;

//==============================================================================
// test setup / teardown
//==============================================================================

static void setup(void)
{
    LAGraph_Init(msg);
}

static void teardown(void)
{
    LAGraph_Finalize(msg);
}

static RSM *alloc_rsm(GrB_Index state_count, GrB_Index term_count, GrB_Index nonterm_count,
                      GrB_Index start_nonterm)
{
    RSM *r = NULL;
    LAGraph_Malloc((void **)&r, 1, sizeof(RSM), msg);
    if (r == NULL)
        return NULL;

    r->state_count = state_count;
    r->terminal_count = term_count;
    r->nonterminal_count = nonterm_count;
    r->start_nonterminal = start_nonterm;

    LAGraph_Calloc((void **)&r->terminal_matrices, term_count, sizeof(GrB_Matrix), msg);
    LAGraph_Calloc((void **)&r->nonterminal_matrices, nonterm_count, sizeof(GrB_Matrix), msg);
    LAGraph_Calloc((void **)&r->start_states, nonterm_count, sizeof(GrB_Index), msg);
    LAGraph_Calloc((void **)&r->final_states, nonterm_count, sizeof(GrB_Vector), msg);

    for (size_t i = 0; i < term_count; ++i)
        GrB_Matrix_new(&r->terminal_matrices[i], GrB_BOOL, state_count, state_count);

    for (size_t i = 0; i < nonterm_count; ++i)
    {
        GrB_Matrix_new(&r->nonterminal_matrices[i], GrB_BOOL, state_count, state_count);
        GrB_Vector_new(&r->final_states[i], GrB_BOOL, state_count);
    }

    return r;
}

static void free_rsm(void)
{
    if (rsm == NULL)
        return;

    if (rsm->terminal_matrices != NULL)
    {
        for (size_t i = 0; i < rsm->terminal_count; ++i)
            GrB_free(&rsm->terminal_matrices[i]);
        LAGraph_Free((void **)&rsm->terminal_matrices, msg);
    }
    if (rsm->nonterminal_matrices != NULL)
    {
        for (size_t i = 0; i < rsm->nonterminal_count; ++i)
            GrB_free(&rsm->nonterminal_matrices[i]);
        LAGraph_Free((void **)&rsm->nonterminal_matrices, msg);
    }

    if (rsm->final_states != NULL)
    {
        for (size_t i = 0; i < rsm->nonterminal_count; ++i)
        {
            GrB_free(&rsm->final_states[i]);
        }
        LAGraph_Free((void **)&rsm->final_states, msg);
    }

    LAGraph_Free((void **)&rsm->start_states, msg);
    LAGraph_Free((void **)&rsm, msg);
}

// RSM for S -> a S b | a b (the same machine as in test_CFPQ_RSM.c):
// 0 -a-> 1, 1 -S-> 2, 1 -b-> 3, 2 -b-> 3; start 0, final 3.
static void init_rsm_aSb_ab(void)
{
    GrB_Index Q = 4;
    rsm = alloc_rsm(Q, /*term_count=*/2, /*nonterm_count=*/1, /*start_nonterm=*/0);
    TEST_CHECK(rsm != NULL);

    OK(GrB_Matrix_setElement_BOOL(rsm->terminal_matrices[0], true, 0, 1));    // 0 -a-> 1
    OK(GrB_Matrix_setElement_BOOL(rsm->terminal_matrices[1], true, 1, 3));    // 1 -b-> 3
    OK(GrB_Matrix_setElement_BOOL(rsm->terminal_matrices[1], true, 2, 3));    // 2 -b-> 3
    OK(GrB_Matrix_setElement_BOOL(rsm->nonterminal_matrices[0], true, 1, 2)); // 1 -S-> 2
    rsm->start_states[0] = 0;
    OK(GrB_Vector_setElement_BOOL(rsm->final_states[0], true, 3));
}

// Graph: 0-a->1; 1-a->2; 2-a->0; 0-b->3; 3-b->0
static void init_graph(void)
{
    terms_count = 2;
    LAGraph_Calloc((void **)&adj_matrices, terms_count, sizeof(GrB_Matrix), msg);
    TEST_CHECK(adj_matrices != NULL);

    OK(GrB_Matrix_new(&adj_matrices[0], GrB_BOOL, 4, 4));
    OK(GrB_Matrix_new(&adj_matrices[1], GrB_BOOL, 4, 4));

    OK(GrB_Matrix_setElement_BOOL(adj_matrices[0], true, 0, 1));
    OK(GrB_Matrix_setElement_BOOL(adj_matrices[0], true, 1, 2));
    OK(GrB_Matrix_setElement_BOOL(adj_matrices[0], true, 2, 0));
    OK(GrB_Matrix_setElement_BOOL(adj_matrices[1], true, 0, 3));
    OK(GrB_Matrix_setElement_BOOL(adj_matrices[1], true, 3, 0));
}

static void free_workspace(void)
{
    free_rsm();
    if (adj_matrices != NULL)
    {
        for (size_t i = 0; i < terms_count; ++i)
            GrB_free(&adj_matrices[i]);
        LAGraph_Free((void **)&adj_matrices, msg);
        terms_count = 0;
    }
}

//==============================================================================
// running the algorithm
//==============================================================================

// which: 0 = LAGraph_CFL_AllPaths_Kronecker, 1 = LAGraph_CFL_AllPaths_Kronecker_incr
static GrB_Info run_variant(int which, GrB_Matrix *M_intersect, GrB_Matrix *outputs)
{
    if (which == 0)
        return LAGraph_CFL_AllPaths_Kronecker(M_intersect, outputs, adj_matrices,
                                              (int64_t)terms_count, rsm, msg);
    return LAGraph_CFL_AllPaths_Kronecker_incr(M_intersect, outputs, adj_matrices,
                                               (int64_t)terms_count, rsm, msg);
}

// Runs both Kron variants against the current (possibly invalid) global inputs
// and checks that both return `expected`. The outputs array is caller-allocated
// per the output contract; on error the algorithm frees every matrix it
// allocated itself, so the leftover slots are already NULL.
static void check_both_variants(size_t nt_count, GrB_Info expected)
{
    GrB_Matrix M_intersect = NULL;
    GrB_Matrix *outputs = NULL;
    LAGraph_Calloc((void **)&outputs, nt_count, sizeof(GrB_Matrix), msg);
    TEST_CHECK(outputs != NULL);

    for (int which = 0; which <= 1; ++which)
    {
        M_intersect = NULL;
        GrB_Info info = run_variant(which, &M_intersect, outputs);
        TEST_CHECK(info == expected);
        TEST_MSG("variant %d: expected %d, got %d (%s)", which, (int)expected, (int)info,
                 msg);
        TEST_CHECK(M_intersect == NULL);
        TEST_MSG("variant %d: M_intersect must be NULL after an error", which);
    }

    for (size_t i = 0; i < nt_count; ++i)
        GrB_free(&outputs[i]);
    LAGraph_Free((void **)&outputs, msg);
}

//==============================================================================
// D5: input validation of the shared Kron setup. Every case below must be
// rejected by BOTH Kron variants with the documented error code.
//==============================================================================

void test_Kron_null_M_intersect(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    GrB_Matrix *outputs = NULL;
    LAGraph_Calloc((void **)&outputs, rsm->nonterminal_count, sizeof(GrB_Matrix), msg);
    TEST_CHECK(outputs != NULL);

    for (int which = 0; which <= 1; ++which)
    {
        GrB_Info info = run_variant(which, NULL, outputs);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("variant %d: expected GrB_NULL_POINTER, got %d (%s)", which, (int)info, msg);
    }

    for (size_t i = 0; i < rsm->nonterminal_count; ++i)
        GrB_free(&outputs[i]);
    LAGraph_Free((void **)&outputs, msg);

    free_workspace();
    teardown();
}

void test_Kron_null_outputs(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    GrB_Matrix M_intersect = NULL;
    for (int which = 0; which <= 1; ++which)
    {
        M_intersect = NULL;
        GrB_Info info = run_variant(which, &M_intersect, NULL);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("variant %d: expected GrB_NULL_POINTER, got %d (%s)", which, (int)info, msg);
        TEST_CHECK(M_intersect == NULL);
    }

    free_workspace();
    teardown();
}

void test_Kron_null_adj_matrices(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    GrB_Matrix *temp = adj_matrices;
    adj_matrices = NULL;
    check_both_variants(rsm->nonterminal_count, GrB_NULL_POINTER);
    adj_matrices = temp;

    free_workspace();
    teardown();
}

void test_Kron_null_rsm(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    RSM *temp = rsm;
    rsm = NULL;
    check_both_variants(/*nt_count=*/1, GrB_NULL_POINTER);
    rsm = temp;

    free_workspace();
    teardown();
}

// terms_count must equal rsm->terminal_count
void test_Kron_terms_count_mismatch(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    // Grow the adjacency array to 3 matrices (the extra one is empty) so that
    // the per-matrix NULL check passes; the terminal-count equality check
    // (rsm->terminal_count == terms_count) must still fail: 2 != 3.
    GrB_Matrix extra = NULL;
    OK(GrB_Matrix_new(&extra, GrB_BOOL, 4, 4));
    GrB_Matrix *grown = NULL;
    LAGraph_Calloc((void **)&grown, 3, sizeof(GrB_Matrix), msg);
    TEST_CHECK(grown != NULL);
    grown[0] = adj_matrices[0];
    grown[1] = adj_matrices[1];
    grown[2] = extra;
    LAGraph_Free((void **)&adj_matrices, msg);
    adj_matrices = grown;
    terms_count = 3;

    check_both_variants(rsm->nonterminal_count, GrB_INVALID_VALUE);

    free_workspace(); // frees all 3 matrices via terms_count
    teardown();
}

// The RSM terminal matrices array must not be NULL
void test_Kron_null_rsm_arrays(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    GrB_Matrix *temp = rsm->terminal_matrices;
    rsm->terminal_matrices = NULL;
    check_both_variants(rsm->nonterminal_count, GrB_NULL_POINTER);
    rsm->terminal_matrices = temp;

    free_workspace();
    teardown();
}

// The adjacency matrices must be square
void test_Kron_non_square_graph(void)
{
    setup();
    init_rsm_aSb_ab();
    init_graph();

    // Replace the first adjacency matrix with a 4 x 3 one.
    GrB_Matrix temp = adj_matrices[0];
    GrB_Matrix nonsquare = NULL;
    OK(GrB_Matrix_new(&nonsquare, GrB_BOOL, 4, 3));
    adj_matrices[0] = nonsquare;

    check_both_variants(rsm->nonterminal_count, GrB_INVALID_VALUE);

    GrB_free(&adj_matrices[0]);
    adj_matrices[0] = temp;

    free_workspace();
    teardown();
}

TEST_LIST = {{"Kron_null_M_intersect", test_Kron_null_M_intersect},
             {"Kron_null_outputs", test_Kron_null_outputs},
             {"Kron_null_adj_matrices", test_Kron_null_adj_matrices},
             {"Kron_null_rsm", test_Kron_null_rsm},
             {"Kron_terms_count_mismatch", test_Kron_terms_count_mismatch},
             {"Kron_null_rsm_arrays", test_Kron_null_rsm_arrays},
             {"Kron_non_square_graph", test_Kron_non_square_graph},
             {NULL, NULL}};
