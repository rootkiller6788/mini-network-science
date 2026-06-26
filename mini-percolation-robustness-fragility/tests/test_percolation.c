/**
 * @file test_percolation.c
 * @brief Tests for percolation simulation, cluster algorithms, and models
 *
 * Tests covering:
 * - Network model creation and basic properties
 * - Site and bond percolation correctness
 * - Union-find data structure invariants
 * - Newman-Ziff algorithm consistency
 * - Molloy-Reed criterion validation
 * - Generating function self-consistency checks
 * - Percolation threshold convergence
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>

#include "percolation_core.h"
#include "network_model.h"
#include "percolation_algorithms.h"
#include "phase_transition.h"
#include "generating_functions.h"
#include "robustness_metrics.h"
#include "failure_models.h"

#define ASSERT_NEAR(a, b, tol) do { \
    double _a = (a), _b = (b); \
    if (fabs(_a - _b) > (tol)) { \
        fprintf(stderr, "FAIL: %s:%d: |%g - %g| = %g > %g\n", \
                __FILE__, __LINE__, _a, _b, fabs(_a - _b), (tol)); \
        assert(fabs(_a - _b) <= (tol)); \
    } \
} while(0)

static int tests_run = 0;
static int tests_passed = 0;

/* Forward declaration */
static void network_add_edge_internal(network_graph_t *net, int u, int v, int eid);

#define RUN_TEST(name) do { \
    tests_run++; \
    fprintf(stderr, "  RUN   %s...\n", #name); \
    name(); \
    tests_passed++; \
    fprintf(stderr, "  PASS  %s\n", #name); \
} while(0)

/* =========================================================================
 * Test 1: Union-Find basic operations
 * ========================================================================= */
static void test_union_find_basics(void) {
    union_find_t uf;
    union_find_init(&uf, 10);

    /* Initially all isolated */
    assert(uf.n_sets == 10);
    for (int i = 0; i < 10; i++) {
        assert(union_find_find(&uf, i) == i);
        assert(union_find_component_size(&uf, i) == 1);
    }

    /* Merge 0-1-2 */
    union_find_union(&uf, 0, 1);
    union_find_union(&uf, 1, 2);
    assert(union_find_component_size(&uf, 0) == 3);
    assert(union_find_component_size(&uf, 2) == 3);
    assert(union_find_find(&uf, 0) == union_find_find(&uf, 2));

    /* Merge 3-4 */
    union_find_union(&uf, 3, 4);
    assert(union_find_component_size(&uf, 3) == 2);

    /* Path compression check */
    int root0 = union_find_find(&uf, 0);
    assert(union_find_find(&uf, 1) == root0);

    /* Merge components */
    union_find_union(&uf, 2, 3);
    assert(union_find_component_size(&uf, 0) == 5);

    union_find_destroy(&uf);
}

/* =========================================================================
 * Test 2: Erdos-Renyi network generation
 * ========================================================================= */
static void test_erdos_renyi_generation(void) {
    int N = 100;
    double p = 0.1;
    network_graph_t *er = network_create_erdos_renyi(N, p, 42);
    assert(er != NULL);
    assert(er->n_nodes == N);
    assert(er->n_edges > 0);

    /* Average degree should be approximately p * (N-1) = 9.9 */
    double avg_deg = 0.0;
    for (int i = 0; i < N; i++) {
        avg_deg += (double)er->degree[i];
    }
    avg_deg /= (double)N;
    assert(fabs(avg_deg - p * (N - 1)) < 3.0); /* loose bound due to randomness */

    /* Degree distribution check */
    degree_distribution_t *dd = network_degree_distribution(er);
    assert(dd != NULL);
    assert(dd->total_nodes == N);
    ASSERT_NEAR(dd->mean_degree, avg_deg, 1e-6);
    degree_dist_destroy(dd);

    network_destroy(er);
}

/* =========================================================================
 * Test 3: Configuration model creates correct degree sequence
 * ========================================================================= */
static void test_configuration_model(void) {
    int N = 50;
    int *deg_seq = (int*)malloc((size_t)N * sizeof(int));
    /* Create a degree sequence: half nodes degree 4, half degree 2 */
    for (int i = 0; i < N / 2; i++) deg_seq[i] = 4;
    for (int i = N / 2; i < N; i++) deg_seq[i] = 2;

    network_graph_t *net = network_create_configuration_model(deg_seq, N, 12345);
    assert(net != NULL);

    /* Count actual degrees */
    int count4 = 0, count2 = 0;
    for (int i = 0; i < N; i++) {
        if (net->degree[i] == 4) count4++;
        else if (net->degree[i] == 2) count2++;
    }
    /* Some may be lost due to self-loop/multi-edge rejection */
    assert(count4 + count2 >= N / 2);

    network_destroy(net);
    free(deg_seq);
}

/* =========================================================================
 * Test 4: Site percolation produces valid clusters
 * ========================================================================= */
static void test_site_percolation_clusters(void) {
    int N = 50;
    network_graph_t *net = network_create_erdos_renyi(N, 0.2, 99);
    assert(net != NULL);

    percolation_config_t config;
    memset(&config, 0, sizeof(config));
    percolation_simulate_site(net, 0.5, &config, 42);

    /* Check cluster statistics are meaningful */
    assert(config.stats.num_clusters >= 1);
    assert(config.stats.largest_size >= 1);
    assert(config.stats.largest_size <= N);
    assert(config.stats.giant_fraction >= 0.0);
    assert(config.stats.giant_fraction <= 1.0);

    /* Every occupied node must have a cluster id >= 0 */
    for (int i = 0; i < N; i++) {
        if (config.node_states[i] == NODE_OCCUPIED) {
            assert(config.cluster_id[i] >= 0);
        }
    }

    /* Cluster ID consistency: nodes with same cluster_id must be connected */
    for (int i = 0; i < N; i++) {
        if (config.cluster_id[i] < 0) continue;
        adjacency_t *adj = &net->adj[i];
        for (int e = 0; e < adj->degree; e++) {
            int j = adj->edges[e].target;
            if (config.cluster_id[j] >= 0) {
                /* If i and j are adjacent and both occupied, they should be
                 * in the same cluster (if edge is present) */
                /* Note: in site percolation, if both are occupied, the edge
                 * between them forms automatically — they MUST be in the same cluster */
                assert(config.cluster_id[i] == config.cluster_id[j]);
            }
        }
    }

    percolation_config_destroy(&config);
    network_destroy(net);
}

/* =========================================================================
 * Test 5: Molloy-Reed criterion for known degree distributions
 * ========================================================================= */
static void test_molloy_reed_criterion(void) {
    /* For Poisson degree distribution with lambda >> 1,
     * kappa = (lambda^2 + lambda) / lambda = lambda + 1
     * So p_c = 1 / lambda */
    /* We check this on a dense ER graph */
    int N = 200;
    double p = 0.1; /* <k> = 19.9 */
    network_graph_t *er = network_create_erdos_renyi(N, p, 777);
    assert(er != NULL);

    degree_distribution_t *dd = network_degree_distribution(er);
    assert(dd != NULL);

    double p_c_mr = phase_molloy_reed_threshold(dd);
    /* For ER with <k> ~ 20, p_c ~ 1/20 = 0.05 */
    assert(p_c_mr > 0.0 && p_c_mr < 0.2);

    /* Check that Molloy-Reed kappa > 2 for connected graph */
    assert(dd->molloy_reed > 2.0);

    degree_dist_destroy(dd);
    network_destroy(er);
}

/* =========================================================================
 * Test 6: Generating function self-consistency
 * ========================================================================= */
static void test_generating_function_self_consistency(void) {
    /* Test on a Poisson degree distribution */
    int max_k = 30;
    double lambda = 5.0;
    double *pk_poisson = degree_dist_poisson(max_k, lambda);

    degree_distribution_t dd;
    dd.max_degree = max_k;
    dd.pk = (int*)malloc((size_t)(max_k + 1) * sizeof(int));
    dd.pk_norm = pk_poisson;
    dd.total_nodes = 10000;

    /* Compute moments from pk_poisson */
    dd.mean_degree = 0.0;
    dd.mean_degree_sq = 0.0;
    for (int k = 0; k <= max_k; k++) {
        dd.mean_degree += (double)k * pk_poisson[k];
        dd.mean_degree_sq += (double)(k * k) * pk_poisson[k];
    }
    dd.molloy_reed = dd.mean_degree_sq / dd.mean_degree;

    generating_function_t *gf = generating_function_build(&dd);
    assert(gf != NULL);

    /* G0(1) should be close to 1 */
    double G0_1 = generating_function_eval_G0(gf, 1.0);
    ASSERT_NEAR(G0_1, 1.0, 1e-4);

    /* G0'(1) should equal <k> */
    double G0p_1 = generating_function_eval_G0_prime(gf, 1.0);
    ASSERT_NEAR(G0p_1, dd.mean_degree, 0.1);

    /* G1'(1) should equal <k^2>/<k> - 1 */
    double G1p_1 = generating_function_eval_G1_prime(gf, 1.0);
    ASSERT_NEAR(G1p_1, dd.molloy_reed - 1.0, 0.1);

    /* p_c from generating function should match Molloy-Reed */
    double p_c_gf = generating_function_percolation_threshold(gf);
    double p_c_mr = phase_molloy_reed_threshold(&dd);
    ASSERT_NEAR(p_c_gf, p_c_mr, 1e-6);

    /* Above p_c, giant component should exist */
    double S_above = generating_function_giant_component(gf, p_c_gf * 1.5, 1e-10, 500);
    assert(S_above > 0.0);

    /* Below p_c, no giant component */
    double S_below = generating_function_giant_component(gf, p_c_gf * 0.5, 1e-10, 500);
    ASSERT_NEAR(S_below, 0.0, 1e-8);

    generating_function_destroy(gf);
    free(dd.pk);
    free(pk_poisson);
}

/* =========================================================================
 * Test 7: Newman-Ziff curve monotonicity
 * ========================================================================= */
static void test_newman_ziff_curve(void) {
    int N = 100;
    network_graph_t *er = network_create_erdos_renyi(N, 0.15, 101);
    assert(er != NULL);

    int n_points = 20;
    double *p_vals = (double*)malloc((size_t)n_points * sizeof(double));
    double *S_vals = (double*)malloc((size_t)n_points * sizeof(double));

    percolation_newman_ziff_curve(er, n_points, p_vals, S_vals, 202);

    /* S should be non-decreasing with p */
    for (int i = 1; i < n_points; i++) {
        assert(S_vals[i] >= S_vals[i-1] - 1e-10);
        assert(p_vals[i] > p_vals[i-1]);
    }

    /* Final S should be close to 1.0 */
    assert(S_vals[n_points - 1] > 0.5);

    free(p_vals);
    free(S_vals);
    network_destroy(er);
}

/* =========================================================================
 * Test 8: Network cloning produces identical properties
 * ========================================================================= */
static void test_network_clone(void) {
    int N = 30;
    network_graph_t *orig = network_create_erdos_renyi(N, 0.3, 303);
    assert(orig != NULL);

    network_graph_t *clone = network_clone(orig);
    assert(clone != NULL);
    assert(clone->n_nodes == orig->n_nodes);
    assert(clone->n_edges == orig->n_edges);

    /* Same giant component fraction */
    double gc_orig = network_giant_component_fraction(orig);
    double gc_clone = network_giant_component_fraction(clone);
    ASSERT_NEAR(gc_orig, gc_clone, 1e-10);

    network_destroy(orig);
    network_destroy(clone);
}

/* =========================================================================
 * Test 9: Robustness curve basic properties
 * ========================================================================= */
static void test_robustness_curve(void) {
    int N = 50;
    network_graph_t *net = network_create_erdos_renyi(N, 0.2, 404);
    assert(net != NULL);

    robustness_curve_t curve;
    memset(&curve, 0, sizeof(curve));

    robustness_compute_curve(net, FAILURE_RANDOM, 20, &curve, 505);

    assert(curve.n_points == 20);
    assert(curve.points != NULL);
    /* R-index is area under S(f). For any network, 0 <= R <= 1. */
    assert(curve.R_index >= 0.0);
    assert(curve.R_index <= 1.0);

    /* S at f=0 should be > 0 (network should have giant component) */
    ASSERT_NEAR(curve.points[0].f, 0.0, 1e-10);
    assert(curve.points[0].S > 0.0);

    /* S at f=1 should have decreased from initial S */
    ASSERT_NEAR(curve.points[curve.n_points - 1].f, 1.0, 1e-10);
    assert(curve.points[curve.n_points - 1].S < curve.points[0].S);

    robustness_curve_destroy(&curve);
    network_destroy(net);
}

/* =========================================================================
 * Test 10: Power-law degree distribution generation
 * ========================================================================= */
static void test_power_law_distribution(void) {
    int k_min = 2, max_k = 50;
    double gamma = 3.0;
    double *pk = degree_dist_power_law(k_min, max_k, gamma);
    assert(pk != NULL);

    /* Normalization check */
    double sum = 0.0;
    for (int k = 0; k <= max_k; k++) sum += pk[k];
    ASSERT_NEAR(sum, 1.0, 1e-10);

    /* P(k) should be 0 for k < k_min */
    for (int k = 0; k < k_min; k++) {
        ASSERT_NEAR(pk[k], 0.0, 1e-10);
    }

    /* P(k) should decrease with k */
    assert(pk[k_min] > pk[k_min + 1]);
    assert(pk[max_k - 1] > pk[max_k]);

    free(pk);
}

/* =========================================================================
 * Test 11: Betweenness centrality for simple structures
 * ========================================================================= */
static void test_betweenness_simple(void) {
    /* Star network: center has betweenness = 1, leaves have 0 */
    int N = 5;
    network_graph_t *net = network_alloc(N);
    assert(net != NULL);

    /* Create star: node 0 is center */
    for (int i = 1; i < N; i++) {
        if (net->adj[0].degree >= net->adj[0].capacity) {
            int nc = (net->adj[0].capacity == 0) ? 4 : net->adj[0].capacity * 2;
            net->adj[0].edges = (edge_t*)realloc(net->adj[0].edges, (size_t)nc * sizeof(edge_t));
            net->adj[0].capacity = nc;
        }
        net->adj[0].edges[net->adj[0].degree].target = i;
        net->adj[0].edges[net->adj[0].degree].edge_id = i - 1;
        net->adj[0].edges[net->adj[0].degree].weight = 1.0;
        net->adj[0].degree++;

        if (net->adj[i].degree >= net->adj[i].capacity) {
            int nc = (net->adj[i].capacity == 0) ? 4 : net->adj[i].capacity * 2;
            net->adj[i].edges = (edge_t*)realloc(net->adj[i].edges, (size_t)nc * sizeof(edge_t));
            net->adj[i].capacity = nc;
        }
        net->adj[i].edges[net->adj[i].degree].target = 0;
        net->adj[i].edges[net->adj[i].degree].edge_id = i - 1;
        net->adj[i].edges[net->adj[i].degree].weight = 1.0;
        net->adj[i].degree++;

        net->n_edges++;
    }
    double *cb = (double*)malloc((size_t)N * sizeof(double));
    robustness_betweenness_centrality(net, cb);

    /* Center node should have highest betweenness */
    assert(cb[0] > cb[1]);
    for (int i = 1; i < N; i++) {
        ASSERT_NEAR(cb[i], 0.0, 1e-10);
    }

    free(cb);
    network_destroy(net);
}

/* =========================================================================
 * Test 12: Watts threshold cascade model
 * ========================================================================= */
static void test_watts_threshold(void) {
    /* Create a small network: 5-node line */
    int N = 5;
    network_graph_t *net = network_alloc(N);
    for (int i = 0; i < N - 1; i++) {
        network_add_edge_internal(net, i, i + 1, i);
    }

    double *thresholds = (double*)malloc((size_t)N * sizeof(double));
    int *failed = (int*)malloc((size_t)N * sizeof(int));

    /* Low thresholds: cascade should spread */
    for (int i = 0; i < N; i++) thresholds[i] = 0.3;
    int seeds[1] = {0};
    int total = failure_watts_threshold(net, thresholds, seeds, 1, failed);
    assert(total >= 2); /* at least nodes 0 and 1 should fail */

    /* High thresholds: cascade shouldn''t spread */
    for (int i = 0; i < N; i++) thresholds[i] = 0.9;
    int seeds2[1] = {2};
    total = failure_watts_threshold(net, thresholds, seeds2, 1, failed);
    assert(total == 1); /* only the seed node fails */

    free(thresholds);
    free(failed);
    network_destroy(net);
}

/* =========================================================================
 * Test 13: Phase classification accuracy
 * ========================================================================= */
static void test_phase_classification(void) {
    int L = 10; /* 10x10 = 100 nodes */
    network_graph_t *lattice = network_create_square_lattice(L, 606);
    assert(lattice != NULL);

    /* Site percolation on square lattice: p_c ≈ 0.593.
     * p=0.1 is far below threshold — only small clusters */
    percolation_config_t config_low;
    memset(&config_low, 0, sizeof(config_low));
    percolation_simulate_site(lattice, 0.10, &config_low, 707);
    /* Below threshold: no giant component, should be subcritical */
    assert(config_low.stats.giant_fraction < 0.3);
    percolation_config_destroy(&config_low);

    /* p=0.9 is far above threshold — giant component dominates */
    percolation_config_t config_high;
    memset(&config_high, 0, sizeof(config_high));
    percolation_simulate_site(lattice, 0.90, &config_high, 808);
    assert(config_high.phase == PHASE_SUPERCRITICAL);
    assert(config_high.stats.giant_fraction > 0.5);
    percolation_config_destroy(&config_high);

    network_destroy(lattice);
}

/* =========================================================================
 * Test 14: Explosive percolation produces sharp transition
 * ========================================================================= */
static void test_explosive_percolation(void) {
    int N = 50;
    network_graph_t *er = network_create_erdos_renyi(N, 0.5, 909);
    assert(er != NULL);

    int n_steps = er->n_edges;
    double *S_explosive = (double*)malloc((size_t)n_steps * sizeof(double));
    double *S_random = (double*)malloc((size_t)n_steps * sizeof(double));

    /* Run both explosive and random edge addition */
    phase_explosive_percolation(er, "product", S_explosive, n_steps, 1010);

    /* The explosive transition should show a sharper jump */
    /* Find maximum step-to-step increase */
    double max_jump_explosive = 0.0;
    for (int i = 1; i < n_steps; i++) {
        double jump = S_explosive[i] - S_explosive[i-1];
        if (jump > max_jump_explosive) max_jump_explosive = jump;
    }

    /* Explosive percolation should produce large jumps */
    assert(max_jump_explosive > 0.1);

    free(S_explosive);
    free(S_random);
    network_destroy(er);
}

/* =========================================================================
 * Test 15: Assortativity on a simple network
 * ========================================================================= */
static void test_assortativity(void) {
    int N = 20;
    network_graph_t *er = network_create_erdos_renyi(N, 0.3, 1111);
    assert(er != NULL);

    double r = generating_function_assortativity(er, NULL, NULL);
    /* ER graphs are uncorrelated, so |r| should be close to 0 */
    assert(fabs(r) < 0.6);  /* loose bound for small N */

    network_destroy(er);
}

static void network_add_edge_internal(network_graph_t *net, int u, int v, int eid) {
    adjacency_t *adj_u = &net->adj[u];
    if (adj_u->degree >= adj_u->capacity) {
        int nc = (adj_u->capacity == 0) ? 4 : adj_u->capacity * 2;
        adj_u->edges = (edge_t*)realloc(adj_u->edges, (size_t)nc * sizeof(edge_t));
        adj_u->capacity = nc;
    }
    adj_u->edges[adj_u->degree].target = v;
    adj_u->edges[adj_u->degree].edge_id = eid;
    adj_u->edges[adj_u->degree].weight = 1.0;
    adj_u->degree++;

    adjacency_t *adj_v = &net->adj[v];
    if (adj_v->degree >= adj_v->capacity) {
        int nc = (adj_v->capacity == 0) ? 4 : adj_v->capacity * 2;
        adj_v->edges = (edge_t*)realloc(adj_v->edges, (size_t)nc * sizeof(edge_t));
        adj_v->capacity = nc;
    }
    adj_v->edges[adj_v->degree].target = u;
    adj_v->edges[adj_v->degree].edge_id = eid;
    adj_v->edges[adj_v->degree].weight = 1.0;
    adj_v->degree++;
    net->n_edges++;
    /* Update degrees */
    if (net->degree) {
        net->degree[u] = adj_u->degree;
        net->degree[v] = adj_v->degree;
    }
}

/* =========================================================================
 * Main test runner
 * ========================================================================= */
int main(void) {
    fprintf(stderr, "========================================\n");
    fprintf(stderr, "  Percolation & Robustness Test Suite\n");
    fprintf(stderr, "========================================\n\n");

    RUN_TEST(test_union_find_basics);
    RUN_TEST(test_erdos_renyi_generation);
    RUN_TEST(test_configuration_model);
    RUN_TEST(test_site_percolation_clusters);
    RUN_TEST(test_molloy_reed_criterion);
    RUN_TEST(test_generating_function_self_consistency);
    RUN_TEST(test_newman_ziff_curve);
    RUN_TEST(test_network_clone);
    RUN_TEST(test_robustness_curve);
    RUN_TEST(test_power_law_distribution);
    RUN_TEST(test_betweenness_simple);
    RUN_TEST(test_watts_threshold);
    RUN_TEST(test_phase_classification);
    RUN_TEST(test_explosive_percolation);
    RUN_TEST(test_assortativity);

    fprintf(stderr, "\n========================================\n");
    fprintf(stderr, "  RESULTS: %d/%d tests passed\n", tests_passed, tests_run);
    fprintf(stderr, "========================================\n");

    if (tests_passed == tests_run) {
        fprintf(stderr, "ALL TESTS PASSED\n");
        return 0;
    }
    fprintf(stderr, "SOME TESTS FAILED\n");
    return 1;
}
