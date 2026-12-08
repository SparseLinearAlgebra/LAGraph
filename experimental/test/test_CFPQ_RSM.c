//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFPQ_RSM.c: test cases for the RSM-based
// CFL path querying algorithms (LAGraph_CFPQ_RSM / LAGraph_CFPQ_RSM_blocked)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

//------------------------------------------------------------------------------
//
// LAGraph_CFPQ_RSM and LAGraph_CFPQ_RSM_blocked compute the same reachable
// set with different internal architectures (per-configuration boxes vs
// blocked frontier matrices); LAGraph_CFPQ_RSM additionally offers the
// batch_terminal_transitions hint, which groups terminal transitions into
// families. Every functional test below therefore runs the query with all
// three implementations and expects the same reachable set from each.
//
//------------------------------------------------------------------------------

#include <LAGraph.h>
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_CFL_test.h>
#include <LG_CFL_test_data.h>
#include <GraphBLAS.h>
#include <acutest.h>
#include <stddef.h>
#include <stdio.h>

char msg[LAGRAPH_MSG_LEN];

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

static void check_reachable(GrB_Vector result, GrB_Index V, const GrB_Index *expected,
                            GrB_Index n_expected, const char *test_name)
{
    GrB_Index nvals = 0;
    OK(GrB_Vector_nvals(&nvals, result));

    bool *got = (bool *)calloc(V, sizeof(bool));
    TEST_CHECK(got != NULL);

    GrB_Index *idx = GrB_NULL;
    bool *val = GrB_NULL;

    if (nvals > 0)
    {
        idx = (GrB_Index *)malloc(nvals * sizeof(GrB_Index));
        val = (bool *)malloc(nvals * sizeof(bool));
        if (!TEST_CHECK(idx != NULL && val != NULL))
        {
            free(got);
            free(idx);
            free(val);
            return;
        }
        OK(GrB_Vector_extractTuples_BOOL(idx, val, &nvals, result));
        for (GrB_Index k = 0; k < nvals; ++k)
            if (val[k])
                got[idx[k]] = true;
        free(idx);
        free(val);
    }

    // every expected vertex must be reachable
    for (GrB_Index k = 0; k < n_expected; ++k)
    {
        TEST_CHECK(got[expected[k]]);
        TEST_MSG("%s: vertex %llu should be reachable", test_name,
                 (unsigned long long)expected[k]);
    }

    GrB_Index actual_count = 0;
    for (GrB_Index v = 0; v < V; ++v)
        if (got[v])
            actual_count++;

    TEST_CHECK(actual_count == n_expected);
    TEST_MSG("%s: expected %llu reachable vertices, got %llu", test_name,
             (unsigned long long)n_expected, (unsigned long long)actual_count);

    free(got);
}

// Run the query with all three implementations - LAGraph_CFPQ_RSM without
// batching (impl 0), LAGraph_CFPQ_RSM with batch_terminal_transitions (impl
// 1), and LAGraph_CFPQ_RSM_blocked (impl 2) - and check the reachable set
// against the expectation for each.
static void check_all_impls(const char *name, RSM *rsm, GrB_Matrix *graph_term,
                            GrB_Index V, const GrB_Index *sources, size_t n_sources,
                            const GrB_Index *expected, size_t n_expected)
{
    for (int impl = 0; impl < 3; impl++)
    {
        GrB_Vector result = GrB_NULL;
        GrB_Info info = (impl == 2)
            ? LAGraph_CFPQ_RSM_blocked(&result, rsm, graph_term, sources, n_sources,
                                       V, msg)
            : LAGraph_CFPQ_RSM(&result, rsm, graph_term, sources, n_sources, V,
                               impl == 1, msg);
        char tname[32];
        snprintf(tname, sizeof(tname), "%s/impl%d", name, impl);
        if (info == GrB_SUCCESS)
        {
            check_reachable(result, V, expected, n_expected, tname);
        }
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("%s: RSM failed: %s", tname, msg);
        GrB_free(&result);
    }
}

//==============================================================================
// test cases
//==============================================================================

//------------------------------------------------------------------------------
// TC1: S -> a S b | a b
// Graph: 0-a->1; 1-a->2; 2-a->0; 0-b->3; 3-b->0
// Source: 1   Expected: {0, 3}
//------------------------------------------------------------------------------
void test_TC1_cyclic_ab(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {0, 3};
    check_all_impls("TC1", rsm, graph_term, graph->n, sources, 1, expected, 2);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC2: S -> a S b | a b
// Graph: 0-a->0; 0-a->1; 1-b->1
// Source: 0   Expected: {1}
//------------------------------------------------------------------------------
void test_TC2_self_loops(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_self_loops;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {1};
    check_all_impls("TC2", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC3: S -> a S b | a b
// Graph: 0-a->0; 0-b->0
// Source: 0   Expected: {0}
//------------------------------------------------------------------------------
void test_TC3_single_node(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_single_node;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {0};
    check_all_impls("TC3", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC4: S -> a S b | c
// Graph: 0-a->0; 0-c->1; 1-b->1
// Source: 0   Expected: {1}
//------------------------------------------------------------------------------
void test_TC4_aSb_c_loops(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {1};
    check_all_impls("TC4", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC5: S -> a S b | c
// Graph: 0-a->1; 1-a->0; 0-c->2; 2-b->3; 3-b->2
// Source: 1   Expected: {3}
//------------------------------------------------------------------------------
void test_TC5_aSb_c_cycle1(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc_1;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {3};
    check_all_impls("TC5", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC6: S -> a S b | c
// Graph: 0-a->1; 1-a->0; 0-c->2; 2-b->2
// Source: 1   Expected: {2}
//------------------------------------------------------------------------------
void test_TC6_aSb_c_cycle2(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_tc6;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {2};
    check_all_impls("TC6", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC7: S -> a S b | c
// Graph: 0-a->1; 1-a->0; 0-c->2; 2-b->3; 3-b->4; 4-b->2
// Source: 0   Expected: {2, 3, 4}
//------------------------------------------------------------------------------
void test_TC7_aSb_c_cycle3(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc_2;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {2, 3, 4};
    check_all_impls("TC7", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC8: S -> a S b | c
// same graph, different source vertex
// Source: 1   Expected: {2, 3, 4}
//------------------------------------------------------------------------------
void test_TC8_aSb_c_cycle4(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc_2;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {2, 3, 4};
    check_all_impls("TC8", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

void test_TC9_mult_recursive_cycles(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_multi_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {2, 3, 5};
    check_all_impls("TC9", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC11: c_alias_rsm
// Graph: 65536 -d-> 0, 0 -d_r-> 65536
// Source: 0   Expected: {0}
//------------------------------------------------------------------------------
void test_TC10_c_alias_overflow(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_c_alias_big;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_c_alias_overflow;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));
    GrB_Vector result = GrB_NULL;

    GrB_Index sources[] = {0};
    GrB_Info info = LAGraph_CFPQ_RSM(&result, rsm, graph_term, sources, /*num_sources=*/1,
                                     graph->n, false, msg);
    if (info == GrB_SUCCESS)
    {
        GrB_Index expected[] = {0};
        check_reachable(result, graph->n, expected, /*n_expected=*/1, "TC10");
    }
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("TC10: RSM failed: %s", msg);

    GrB_free(&result);
    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC12: zero sources is rejected (C2) for BOTH RSM variants.
// A query with no source vertices is ill-posed; both entry points must return
// GrB_INVALID_VALUE before doing any work. The sources array is non-NULL so
// that the count check (not the pointer check) is what fires: the two
// variants order these two checks differently.
//------------------------------------------------------------------------------
void test_TC12_zero_sources(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm(spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices(graph, &graph_term, msg));
    GrB_Vector result = GrB_NULL;

    GrB_Index sources[] = {0};

    // LAGraph_CFPQ_RSM: num_sources = 0 -> GrB_INVALID_VALUE
    GrB_Info info = LAGraph_CFPQ_RSM(&result, rsm, graph_term, sources, 0, graph->n, false,
                                     msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("LAGraph_CFPQ_RSM: expected GrB_INVALID_VALUE for 0 sources, got %d (%s)",
             (int)info, msg);

    // LAGraph_CFPQ_RSM_blocked: num_sources = 0 -> GrB_INVALID_VALUE
    info = LAGraph_CFPQ_RSM_blocked(&result, rsm, graph_term, sources, 0, graph->n, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("LAGraph_CFPQ_RSM_blocked: expected GrB_INVALID_VALUE for 0 sources, got %d (%s)",
             (int)info, msg);

    GrB_free(&result);
    LG_CFL_free_rsm(rsm);
    LG_CFL_free_adj_matrices(graph_term, graph->n_labels);
    teardown();
}

TEST_LIST = {{"TC1_cyclic_ab", test_TC1_cyclic_ab},
             {"TC2_self_loops", test_TC2_self_loops},
             {"TC3_single_node", test_TC3_single_node},
             {"TC4_aSb_c_loops", test_TC4_aSb_c_loops},
             {"TC5_aSb_c_cycle1", test_TC5_aSb_c_cycle1},
             {"TC6_aSb_c_cycle2", test_TC6_aSb_c_cycle2},
             {"TC7_aSb_c_cycle3", test_TC7_aSb_c_cycle3},
             {"TC8_aSb_c_cycle4", test_TC8_aSb_c_cycle4},
             {"TC9_mult_recursive_cycles", test_TC9_mult_recursive_cycles},
             //{"TC10_c_alias_overflow", test_TC10_c_alias_overflow},
             {"TC12_zero_sources", test_TC12_zero_sources},
             {NULL, NULL}};
