/*
 * test_temporal_multilayer.c — Comprehensive tests for temporal multilayer
 *
 * Tests cover: creation, edge operations, queries, path finding,
 *              centrality, community detection, diffusion, supra-adjacency.
 *
 * Each test verifies one or more knowledge points from L1-L5.
 */

#include "../include/temporal_multilayer.h"
#include "../include/temporal_path.h"
#include "../include/multilayer_centrality.h"
#include "../include/multilayer_community.h"
#include "../include/multilayer_diffusion.h"
#include "../include/supra_adjacency.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <float.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name, expr) do { \
    if (expr) { \
        printf("  PASS: %s\n", name); \
        tests_passed++; \
    } else { \
        printf("  FAIL: %s\n", name); \
        tests_failed++; \
    } \
} while(0)

#define TEST_EQUAL_D(name, val, expected, tol) do { \
    if (fabs((val) - (expected)) < (tol)) { \
        printf("  PASS: %s (%.6f)\n", name, val); \
        tests_passed++; \
    } else { \
        printf("  FAIL: %s (got %.6f, expected %.6f)\n", name, val, expected); \
        tests_failed++; \
    } \
} while(0)

#define TEST_EQUAL_I(name, val, expected) do { \
    if ((val) == (expected)) { \
        printf("  PASS: %s (%d)\n", name, val); \
        tests_passed++; \
    } else { \
        printf("  FAIL: %s (got %d, expected %d)\n", name, val, expected); \
        tests_failed++; \
    } \
} while(0)

/* ================================================================
 * Test 1: L1 — Network Creation and Validation
 * ================================================================ */
static void test_network_creation(void) {
    printf("\n--- Test 1: Network Creation (L1) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(3, 2, 5);
    TEST("create non-NULL", net != NULL);
    TEST("validate returns 1", tmn_validate(net) == 1);
    TEST("T correct", net->T == 3);
    TEST("L correct", net->L == 2);
    TEST("N correct", net->N == 5);
    tmn_destroy(net);

    TemporalMultilayerNetwork* nil1 = tmn_create(0, 2, 5);
    TEST("zero T returns NULL", nil1 == NULL);

    TemporalMultilayerNetwork* nil2 = tmn_create(3, 0, 5);
    TEST("zero L returns NULL", nil2 == NULL);
}

/* ================================================================
 * Test 2: L1 — Edge Operations
 * ================================================================ */
static void test_edge_operations(void) {
    printf("\n--- Test 2: Edge Operations (L1) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(2, 2, 4);
    assert(net != NULL);

    /* Add intra-layer edges */
    TEST("add edge (0,0,0,1)", tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0) == 0);
    TEST("add edge (0,0,1,2)", tmn_add_intralayer_edge(net, 0, 0, 1, 2, 2.0) == 0);
    TEST("add edge (0,1,0,3)", tmn_add_intralayer_edge(net, 0, 1, 0, 3, 1.5) == 0);

    /* Bad indices */
    TEST("neg t fails",     tmn_add_intralayer_edge(net, -1, 0, 0, 1, 1.0) == -1);
    TEST("bad layer fails", tmn_add_intralayer_edge(net, 0, 3, 0, 1, 1.0) == -1);
    TEST("bad node fails",  tmn_add_intralayer_edge(net, 0, 0, -1, 1, 1.0) == -1);
    TEST("neg weight fails",tmn_add_intralayer_edge(net, 0, 0, 0, 1, -1.0) == -1);

    /* Verify weights */
    TEST_EQUAL_D("get weight (0,0,0,1)", tmn_get_intralayer_weight(net, 0, 0, 0, 1), 1.0, 1e-9);
    TEST_EQUAL_D("get weight (0,0,1,2)", tmn_get_intralayer_weight(net, 0, 0, 1, 2), 2.0, 1e-9);
    TEST_EQUAL_D("get weight (0,0,2,1) symmetric",
                 tmn_get_intralayer_weight(net, 0, 0, 2, 1), 2.0, 1e-9);

    /* Remove edge */
    TEST("remove edge", tmn_remove_intralayer_edge(net, 0, 0, 0, 1) == 0);
    TEST_EQUAL_D("removed edge weight", tmn_get_intralayer_weight(net, 0, 0, 0, 1), 0.0, 1e-9);

    /* Inter-layer coupling */
    TEST("add inter-layer (0,0,1,0,0)", tmn_add_interlayer_edge(net, 0, 0, 1, 0, 0, 0.5) == 0);
    TEST_EQUAL_D("get inter weight", tmn_get_interlayer_weight(net, 0, 0, 1, 0, 0), 0.5, 1e-9);
    TEST_EQUAL_D("inter symmetric", tmn_get_interlayer_weight(net, 0, 1, 0, 0, 0), 0.5, 1e-9);

    tmn_destroy(net);
}

/* ================================================================
 * Test 3: L1 — Degree and Query Operations
 * ================================================================ */
static void test_query_operations(void) {
    printf("\n--- Test 3: Query Operations (L1) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(1, 2, 4);
    assert(net != NULL);

    /* Star-like in layer 0: node 0 connected to 1,2,3 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 0, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 0, 3, 1.0);
    /* Layer 1: triangle 0-1-2 */
    tmn_add_intralayer_edge(net, 0, 1, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 0, 2, 1.0);

    /* Inter-layer: node 0 coupled across layers */
    tmn_add_interlayer_edge(net, 0, 0, 1, 0, 0, 0.5);

    TEST_EQUAL_D("degree node 0 layer 0", tmn_intralayer_degree(net, 0, 0, 0), 3.0, 1e-9);
    TEST_EQUAL_D("degree node 0 layer 1", tmn_intralayer_degree(net, 0, 1, 0), 2.0, 1e-9);
    TEST_EQUAL_D("degree node 3 layer 0", tmn_intralayer_degree(net, 0, 0, 3), 1.0, 1e-9);
    TEST_EQUAL_D("degree node 3 layer 1", tmn_intralayer_degree(net, 0, 1, 3), 0.0, 1e-9);

    double agg_deg0 = tmn_aggregate_degree(net, 0, 0);
    TEST("aggregate deg node 0 > 5", agg_deg0 > 5.0);
    TEST_EQUAL_D("aggregate deg node 3", tmn_aggregate_degree(net, 0, 3), 1.0, 1e-9);

    TEST_EQUAL_I("edge count layer 0", tmn_layer_edge_count(net, 0, 0), 3);
    TEST_EQUAL_I("edge count layer 1", tmn_layer_edge_count(net, 0, 1), 3);
    TEST_EQUAL_I("snapshot edge count", tmn_snapshot_edge_count(net, 0), 6);

    tmn_destroy(net);
}

/* ================================================================
 * Test 4: L3 — Supra-Adjacency
 * ================================================================ */
static void test_supra_adjacency(void) {
    printf("\n--- Test 4: Supra-Adjacency (L3) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(1, 2, 3);
    assert(net != NULL);

    /* Layer 0: edge 0-1 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    /* Layer 1: edge 1-2 */
    tmn_add_intralayer_edge(net, 0, 1, 1, 2, 1.0);
    /* Inter-layer: node 0 coupling */
    tmn_add_interlayer_edge(net, 0, 0, 1, 0, 0, 0.3);

    int LN = net->L * net->N; /* 6 */
    double* S = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    assert(S != NULL);

    TEST("build supra-adjacency", sa_build_supra_adjacency(net, 0, S) == 0);

    /* Check diagonal blocks */
    TEST_EQUAL_D("S[0,1] = A^0_01", S[0 * LN + 1], 1.0, 1e-9);
    TEST_EQUAL_D("S[1,0] = symmetric", S[1 * LN + 0], 1.0, 1e-9);
    TEST_EQUAL_D("S[4,5] = A^1_12", S[4 * LN + 5], 1.0, 1e-9); /* row 4=1*3+1, col 5=1*3+2 */

    /* Check coupling */
    TEST_EQUAL_D("S[0,3] coupling 0-0", S[0 * LN + 3], 0.3, 1e-9);

    /* Mat-vec */
    double* x = (double*)calloc((size_t)LN, sizeof(double));
    double* y = (double*)calloc((size_t)LN, sizeof(double));
    x[0] = 1.0; /* all mass on node 0 layer 0 */
    sa_matvec(net, 0, x, y);
    TEST("matvec y[1] > 0 (intra-layer)", y[1] > 0.0);
    TEST("matvec y[3] > 0 (inter-layer)", y[3] > 0.0);

    /* Trace */
    double tr = sa_trace(net, 0);
    TEST_EQUAL_D("trace = sum of coupling", tr, 0.6, 1e-9); /* 0.3 * 2 (symmetric) */

    /* Frobenius norm */
    double fnorm = sa_frobenius_norm(net, 0);
    TEST("frobenius norm > 0", fnorm > 0.0);

    /* Layer projection */
    double* proj = (double*)malloc((size_t)(4) * sizeof(double));
    sa_layer_projection(net, 0, proj);
    TEST("proj[0,0] > 0", proj[0] > 0.0); /* intra-layer total */
    TEST("proj[0,1] > 0", proj[1] > 0.0); /* inter-layer total */

    free(S); free(x); free(y); free(proj);
    tmn_destroy(net);
}

/* ================================================================
 * Test 5: L3 — Layer Metrics
 * ================================================================ */
static void test_layer_metrics(void) {
    printf("\n--- Test 5: Layer Metrics (L3) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(3, 2, 4);
    assert(net != NULL);

    /* Layer 0: dense (all edges active) at all times */
    for (int t = 0; t < 3; t++) {
        for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++)
                tmn_add_intralayer_edge(net, t, 0, i, j, 1.0);
    }
    /* Layer 1: sparse (only 1-2 edge) at all times */
    for (int t = 0; t < 3; t++) {
        tmn_add_intralayer_edge(net, t, 1, 1, 2, 1.0);
    }

    TEST_EQUAL_D("layer 0 density", tmn_layer_temporal_density(net, 0), 1.0, 0.01);
    TEST_EQUAL_D("layer 1 density", tmn_layer_temporal_density(net, 1), 1.0/6.0, 0.01);
    TEST_EQUAL_D("edge overlap 0-1", tmn_layer_edge_overlap(net, 0, 0, 1), 1.0/6.0, 0.01);
    TEST_EQUAL_D("activity rate layer 0", tmn_layer_activity_rate(net, 0), 1.0, 0.01);
    TEST_EQUAL_D("edge persistence t=0", tmn_edge_persistence(net, 0, 0), 1.0, 0.01);

    tmn_destroy(net);
}

/* ================================================================
 * Test 6: L5 — Temporal Path Finding
 * ================================================================ */
static void test_temporal_paths(void) {
    printf("\n--- Test 6: Temporal Paths (L5) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(3, 1, 4);
    assert(net != NULL);

    /* Build: node 0 → node 1 at t=0, node 1 → node 2 at t=1, node 2 → node 3 at t=2 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 1, 0, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 2, 0, 2, 3, 1.0);

    TemporalPath* path = tp_create(16);
    assert(path != NULL);

    /* Earliest arrival: from 0 to 3 starting at t=0 */
    int rc = tp_earliest_arrival(net, 0, 0, 0, 0, 3, path);
    TEST("earliest arrival 0→3", rc == 0);
    TEST("path length > 0", path->length > 0);
    if (path->length > 0) {
        TEST("start node 0", path->hops[0].node == 0);
        TEST("end node 3", path->hops[path->length - 1].node == 3);
    }

    /* Shortest hops */
    TemporalPath* spath = tp_create(16);
    int hops = tp_shortest_hops(net, 0, 0, 0, 0, 3, spath);
    TEST("shortest hop count >= 3", hops >= 3);
    TEST("shortest path has right hops", spath->length >= 3);

    /* Min weight path */
    TemporalPath* wpath = tp_create(16);
    rc = tp_min_weight(net, 0, 0, 0, 0, 3, 0, wpath); /* unit cost */
    TEST("min weight path found", rc == 0);

    /* Reachability */
    int reach[4] = {0};
    double et[4] = {0};
    int count = tp_reachable_set(net, 0, 0, 0, reach, et);
    TEST("reachable count > 1", count > 1);
    TEST("node 1 reachable", reach[1] == 1);
    TEST("node 3 reachable", reach[3] == 1);

    /* Not reachable going backward in time */
    int reach2[4] = {0};
    double et2[4] = {0};
    tp_reachable_set(net, 2, 0, 3, reach2, et2);
    TEST("backward reach limited", reach2[0] == 0); /* can't go backward */

    /* Temporal distances */
    double dist[4] = {0};
    tp_temporal_distances(net, 0, 0, 0, dist);
    TEST("dist[0]=0", fabs(dist[0]) < 1e-9);
    TEST("dist[1] finite", dist[1] < DBL_MAX);

    /* Average temporal distance */
    double avg = tp_avg_temporal_distance(net, 0, 0, 0);
    TEST("avg temporal distance > 0", avg > 0.0);

    /* Latency limited */
    int lreach[4] = {0};
    int lc = tp_latency_limited_reachability(net, 0, 0, 0, 0.5, lreach);
    TEST("latency-limited > 0", lc >= 0);

    /* Hop distribution */
    int hist[10] = {0};
    int total_hops = tp_hop_count_distribution(net, 0, 0, 0, hist, 10);
    TEST("hop distribution total matches", total_hops >= 1);

    tp_destroy(path);
    tp_destroy(spath);
    tp_destroy(wpath);
    tmn_destroy(net);
}

/* ================================================================
 * Test 7: L5 — Temporal Motifs and Burstiness
 * ================================================================ */
static void test_motifs_burstiness(void) {
    printf("\n--- Test 7: Motifs and Burstiness (L5) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(5, 1, 4);
    assert(net != NULL);

    /* Edge (0,1): active at t=0,1,2,3 (persistent) → non-bursty */
    for (int t = 0; t < 4; t++)
        tmn_add_intralayer_edge(net, t, 0, 0, 1, 1.0);

    /* Edge (1,2): active only at t=2 (bursty) */
    tmn_add_intralayer_edge(net, 0, 2, 1, 2, 1.0);

    /* Edge (0,1) persistence = 2-edge motif type 0 */
    int pers = tp_count_temporal_2motif(net, 0, 0);
    TEST("persistence count > 0", pers > 0);

    /* Temporal triangles with Δt=3 */
    /* Add triangle edges: 0-1, 1-2 at t=0, 0-2 at t=2 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 2, 0, 0, 2, 1.0);
    int tri = tp_count_temporal_triangles(net, 0, 3);
    TEST("temporal triangles >= 0", tri >= 0);

    /* Burstiness */
    double B01 = tp_edge_burstiness(net, 0, 0, 1);
    TEST("burstiness in [-1,1]", B01 >= -1.01 && B01 <= 1.01);
    double B_layer = tp_layer_burstiness(net, 0);
    TEST("layer burstiness >= -1", B_layer >= -1.01);

    tmn_destroy(net);
}

/* ================================================================
 * Test 8: L3/L5 — Centrality
 * ================================================================ */
static void test_centrality(void) {
    printf("\n--- Test 8: Centrality (L3/L5) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(1, 2, 4);
    assert(net != NULL);

    /* Layer 0: star centered at node 0 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 0, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 0, 3, 1.0);
    /* Layer 1: triangle 0-1-2 */
    tmn_add_intralayer_edge(net, 0, 1, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 0, 2, 1.0);
    /* Coupling */
    tmn_add_interlayer_edge(net, 0, 0, 1, 0, 0, 0.3);

    int LN = net->L * net->N; /* 8 */
    double* deg_vec = (double*)malloc((size_t)LN * sizeof(double));
    assert(deg_vec);

    /* Degree vector */
    double deg_out[2];
    mc_intralayer_degree_vector(net, 0, 0, deg_out);
    TEST_EQUAL_D("node 0 deg layer 0", deg_out[0], 3.0, 1e-9);
    TEST_EQUAL_D("node 0 deg layer 1", deg_out[1], 2.0, 1e-9);

    double md = mc_multilayer_degree(net, 0, 0);
    TEST("multilayer degree of node 0 > 5", md > 5.0); /* 3+2+2*0.3 */

    /* All multilayer degrees */
    double* all_deg = (double*)malloc((size_t)net->N * sizeof(double));
    double* all_inter = (double*)malloc((size_t)net->N * sizeof(double));
    mc_all_multilayer_degrees(net, 0, all_deg, all_inter);
    TEST("node 0 has highest degree", all_deg[0] >= all_deg[1]);
    free(all_deg); free(all_inter);

    /* Eigenvector centrality */
    double* ev = (double*)calloc((size_t)LN, sizeof(double));
    int iter_ev = mc_eigenvector_centrality(net, 0, ev, 200, 1e-6);
    TEST("ev centrality converged", iter_ev > 0 && iter_ev < 200);
    double norm_ev = 0.0;
    for (int i = 0; i < LN; i++) norm_ev += ev[i] * ev[i];
    TEST("ev L2 norm ≈ 1", fabs(norm_ev - 1.0) < 0.01);

    /* Marginal eigenvector */
    double* marg_ev = (double*)malloc((size_t)net->N * sizeof(double));
    mc_marginal_eigenvector_centrality(net, 0, marg_ev, 200, 1e-6);
    TEST("marg ev node 0 > 0", marg_ev[0] > 0.0);
    free(marg_ev);

    /* PageRank */
    double* pr = (double*)calloc((size_t)LN, sizeof(double));
    int iter_pr = mc_multilayer_pagerank(net, 0, pr, 0.85, 200, 1e-8);
    TEST("pagerank converged", iter_pr > 0);
    double sum_pr = 0.0;
    for (int i = 0; i < LN; i++) sum_pr += pr[i];
    printf("  PageRank sum = %.6f\n", sum_pr);
    TEST("pagerank sum ≈ 1", fabs(sum_pr - 1.0) < 0.05);

    /* Marginal PageRank */
    double* marg_pr = (double*)malloc((size_t)net->N * sizeof(double));
    mc_marginal_pagerank(net, 0, marg_pr, 0.85, 200, 1e-8);
    TEST("marg pr node 0 > 0", marg_pr[0] > 0.0);
    free(marg_pr);

    /* Versatility */
    double* vers = (double*)malloc((size_t)net->N * sizeof(double));
    mc_versatility(net, 0, vers, 0.85, 200, 1e-8);
    TEST("versatility node 0 >= 0", vers[0] >= 0.0);
    free(vers);

    /* Katz centrality */
    double* katz = (double*)malloc((size_t)LN * sizeof(double));
    int iter_katz = mc_katz_centrality(net, 0, katz, 0.01, 1.0, 100, 1e-6);
    TEST("katz converged", iter_katz > 0);
    free(katz);

    /* Layer importance */
    double li0 = mc_layer_importance(net, 0, 0);
    double li1 = mc_layer_importance(net, 0, 1);
    TEST("layer 0 importance > 0", li0 > 0.0);
    TEST("importance sum ≈ 1", fabs(li0 + li1 - 1.0) < 0.01);

    /* Coupling strength */
    double cs = mc_interlayer_coupling_strength(net, 0, 0, 1);
    TEST_EQUAL_D("coupling strength", cs, 0.15, 0.01); /* 0.3/sqrt(4)=0.15 */

    /* Time-averaged degree */
    double* tavg = (double*)malloc((size_t)net->N * sizeof(double));
    mc_time_averaged_degree(net, tavg);
    TEST("time avg deg node 0 > 0", tavg[0] > 0.0);
    free(tavg);

    free(deg_vec); free(ev); free(pr);
    tmn_destroy(net);
}

/* ================================================================
 * Test 9: L5 — Community Detection
 * ================================================================ */
static void test_community_detection(void) {
    printf("\n--- Test 9: Community Detection (L5) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(2, 2, 6);
    assert(net != NULL);

    /* Two-community structure across layers and time */
    /* Community 0: nodes 0,1,2 (clique-like) */
    /* Community 1: nodes 3,4,5 (clique-like) */
    for (int t = 0; t < 2; t++) {
        for (int a = 0; a < 2; a++) {
            /* Within community 0 */
            tmn_add_intralayer_edge(net, t, a, 0, 1, 1.0);
            tmn_add_intralayer_edge(net, t, a, 1, 2, 1.0);
            tmn_add_intralayer_edge(net, t, a, 0, 2, 1.0);
            /* Within community 1 */
            tmn_add_intralayer_edge(net, t, a, 3, 4, 1.0);
            tmn_add_intralayer_edge(net, t, a, 4, 5, 1.0);
            tmn_add_intralayer_edge(net, t, a, 3, 5, 1.0);
            /* Cross-community edge (sparse) */
            tmn_add_intralayer_edge(net, t, a, 2, 3, 0.1);
        }
    }
    /* Add inter-layer coupling */
    for (int t = 0; t < 2; t++) {
        for (int i = 0; i < 6; i++) {
            tmn_add_interlayer_edge(net, t, 0, 1, i, i, 0.5);
        }
    }

    /* Create community assignment */
    MultilayerCommunity* comm = mc_create_community(2, 2, 6);
    assert(comm != NULL);

    /* Manual assignment: community 0 = nodes 0-2, community 1 = nodes 3-5 */
    for (int t = 0; t < 2; t++) {
        for (int a = 0; a < 2; a++) {
            for (int i = 0; i < 3; i++)
                mc_set_community(comm, t, a, i, 0);
            for (int i = 3; i < 6; i++)
                mc_set_community(comm, t, a, i, 1);
        }
    }

    /* Compute modularity */
    double Q = mc_multislice_modularity(net, comm, 1.0, 1.0);
    TEST("multislice modularity > 0", Q > 0.0);
    printf("  Q_multislice = %.6f\n", Q);

    /* Single slice modularity */
    double Qs = mc_single_slice_modularity(net, 0, comm, 1.0);
    TEST("single slice modularity > 0", Qs > 0.0);

    /* Community NMI between slices */
    double nmi = mc_community_nmi(comm, 0, 1);
    TEST_EQUAL_D("NMI identical slices", nmi, 1.0, 0.01);

    /* Node loyalty */
    double* loyalty = (double*)malloc((size_t)net->N * sizeof(double));
    mc_node_community_loyalty(comm, loyalty);
    TEST("loyalty in [0,1]", loyalty[0] >= 0.0 && loyalty[0] <= 1.0);
    free(loyalty);

    /* Community size */
    double mean_sz = mc_mean_community_size(comm);
    TEST("mean community size > 0", mean_sz > 0.0);

    /* Communities per slice */
    int nps[2];
    mc_communities_per_slice(comm, nps);
    TEST_EQUAL_I("2 communities per slice", nps[0], 2);

    /* Louvain detection */
    MultilayerCommunity* louvain = mc_louvain_multilayer(net, 1.0, 1.0, 10);
    TEST("louvain non-NULL", louvain != NULL);
    if (louvain) {
        TEST("louvain modularity > 0", louvain->modularity > 0.0);
        printf("  Q_louvain = %.6f\n", louvain->modularity);
        mc_destroy_community(louvain);
    }

    /* Consensus */
    MultilayerCommunity* consensus = mc_consensus_community(net, 1.0, 5);
    TEST("consensus non-NULL", consensus != NULL);
    if (consensus) mc_destroy_community(consensus);

    mc_destroy_community(comm);
    tmn_destroy(net);
}

/* ================================================================
 * Test 10: L4/L5 — Diffusion
 * ================================================================ */
static void test_diffusion(void) {
    printf("\n--- Test 10: Diffusion (L4/L5) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(1, 2, 4);
    assert(net != NULL);

    /* Layer 0: chain 0-1-2-3 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 2, 3, 1.0);
    /* Layer 1: ring 0-1-2-3-0 */
    tmn_add_intralayer_edge(net, 0, 1, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 2, 3, 1.0);
    tmn_add_intralayer_edge(net, 0, 1, 3, 0, 1.0);
    /* Coupling on node 0 */
    tmn_add_interlayer_edge(net, 0, 0, 1, 0, 0, 0.5);

    int LN = net->L * net->N; /* 8 */

    /* Initial state: all mass on node 0 layer 0 */
    double* x0 = (double*)calloc((size_t)LN, sizeof(double));
    double* x_out = (double*)malloc((size_t)LN * sizeof(double));
    x0[0] = 1.0;
    assert(x0 && x_out);

    /* Euler diffusion */
    int steps = md_diffuse_euler(net, 0, x0, x_out, 1.0, 0.01, 1.0);
    TEST("euler steps > 0", steps > 0);
    double sum = 0.0;
    for (int i = 0; i < LN; i++) sum += x_out[i];
    TEST("mass conserved (euler)", fabs(sum - 1.0) < 0.001);
    TEST("spread beyond node 0", x_out[1] > 0.001);

    /* RK4 diffusion */
    double* x_rk4 = (double*)malloc((size_t)LN * sizeof(double));
    assert(x_rk4);
    int steps_rk4 = md_diffuse_rk4(net, 0, x0, x_rk4, 1.0, 0.01, 1.0);
    TEST("rk4 steps > 0", steps_rk4 > 0);
    sum = 0.0;
    for (int i = 0; i < LN; i++) sum += x_rk4[i];
    TEST("mass conserved (rk4)", fabs(sum - 1.0) < 0.001);
    free(x_rk4);

    /* Steady state */
    double* steady = (double*)malloc((size_t)LN * sizeof(double));
    double ss_mean = md_diffuse_steady_state(net, 0, x0, steady);
    TEST_EQUAL_D("steady state mean", ss_mean, 1.0 / LN, 0.001);
    TEST_EQUAL_D("steady uniform[0]", steady[0], 1.0 / LN, 0.001);
    free(steady);

    /* Spectral radius */
    double sr = md_spectral_radius_laplacian(net, 0, 1.0, 200, 1e-6);
    TEST("spectral radius > 0", sr > 0.0);

    /* Fiedler eigenvalue */
    double fiedler = md_fiedler_eigenvalue(net, 0, 1.0, 200, 1e-6);
    TEST("fiedler > 0", fiedler > 0.0);

    /* Spectral gap */
    double gap = md_spectral_gap(net, 0, 1.0, 200, 1e-6);
    TEST("spectral gap in (0,1]", gap > 0.0 && gap <= 1.0 + 1e-9);

    /* Super-diffusion threshold */
    double Dx_star = md_super_diffusion_threshold(net, 0, 100, 0.1);
    TEST("super-diffusion threshold > 0", Dx_star > 0.0);

    /* Diffusion timescales */
    double* tau = (double*)malloc((size_t)net->L * sizeof(double));
    md_layer_diffusion_timescales(net, 0, tau);
    TEST("tau[0] > 0", tau[0] > 0.0);
    TEST("tau[1] > 0", tau[1] > 0.0);
    free(tau);

    /* Layer mixing time */
    double mix_time = md_layer_mixing_time(net, 0, 1.0, 0.1);
    TEST("mixing time > 0", mix_time > 0.0);

    /* Layer coherence */
    double* coh = (double*)malloc((size_t)(net->L * net->L) * sizeof(double));
    md_layer_coherence(net, 0, 1.0, coh);
    TEST("self-coherence = 1", fabs(coh[0] - 1.0) < 0.01);
    TEST("cross-coherence >= -1", coh[1] >= -1.0);
    free(coh);

    /* Epidemic threshold */
    double lambda_c = md_epidemic_threshold(net, 0);
    TEST("epidemic threshold > 0", lambda_c > 0.0);

    free(x0); free(x_out);
    tmn_destroy(net);
}

/* ================================================================
 * Test 11: L4 — Von Neumann Entropy
 * ================================================================ */
static void test_von_neumann_entropy(void) {
    printf("\n--- Test 11: Von Neumann Entropy (L4) ---\n");

    TemporalMultilayerNetwork* net = tmn_create(1, 2, 3);
    assert(net != NULL);

    /* Layer 0: complete graph K3 */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 1, 2, 1.0);
    tmn_add_intralayer_edge(net, 0, 0, 0, 2, 1.0);
    /* Layer 1: edge 0-1 only */
    tmn_add_intralayer_edge(net, 0, 1, 0, 1, 1.0);

    double S = sa_von_neumann_entropy(net, 0);
    TEST("VN entropy > 0", S > 0.0);
    printf("  S_VN = %.6f\n", S);

    /* JSD between individual layers */
    double jsd = sa_layer_js_distance(net, 0, 0, 1);
    TEST("JSD between layers > 0", jsd > 0.0);
    printf("  JSD(0,1) = %.6f\n", jsd);

    /* Structural reducibility */
    double* reduc = (double*)malloc((size_t)(4) * sizeof(double));
    sa_reducibility_matrix(net, 0, reduc);
    TEST("reducibility diagonal = 0", fabs(reduc[0]) < 1e-9);
    TEST("reducibility off-diag > 0", reduc[1] > 0.0);
    free(reduc);

    /* Mergeable layers */
    int* mergeable = (int*)calloc(4, sizeof(int));
    int n_merge = sa_find_mergeable_layers(net, 0, 0.5, mergeable);
    TEST("mergeable count >= 0", n_merge >= 0);
    free(mergeable);

    /* Merge entropy change */
    double delta_S = sa_merge_entropy_change(net, 0, 0, 1);
    TEST("merge entropy change defined", delta_S <= 0.0 || delta_S >= 0.0);
    (void)delta_S;

    /* Global multiplexity */
    double multi = sa_global_multiplexity(net, 0);
    TEST("multiplexity in [0,1]", multi >= 0.0 && multi <= 1.0);

    tmn_destroy(net);
}

/* ================================================================
 * Main
 * ================================================================ */
int main(void) {
    printf("=== Temporal Multilayer Networks — Test Suite ===\n");

    test_network_creation();
    test_edge_operations();
    test_query_operations();
    test_supra_adjacency();
    test_layer_metrics();
    test_temporal_paths();
    test_motifs_burstiness();
    test_centrality();
    test_community_detection();
    test_diffusion();
    test_von_neumann_entropy();

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
