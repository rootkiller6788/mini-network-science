/**
 * @file test_erdos_renyi.c
 * @brief Comprehensive test suite for the Erdos-Renyi random graph module.
 *
 * Tests cover:
 *  - Graph creation and destruction
 *  - G(n,p) and G(n,M) generation
 *  - Edge counting and degree computation
 *  - Component decomposition and connectivity
 *  - Giant component detection
 *  - Degree distribution computation
 *  - Clustering coefficient computation
 *  - Shortest paths and diameter
 *  - Phase transition analysis
 *  - Theorems: connectivity threshold, giant component theory
 *  - Probabilistic method utilities
 *
 * All tests use standard assert() macros.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"
#include "random_graph_metrics.h"
#include "erdos_renyi_theorems.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %-50s ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)

/* ===========================================================
 * L1 Tests: Data Structure Creation
 * =========================================================== */

static void test_alloc_free(void) {
    TEST("Graph allocation and deallocation");
    erdos_renyi_graph_t *g = er_alloc(10, 42);
    assert(g != NULL);
    assert(g->n == 10);
    assert(g->m == 0);
    assert(g->degree_computed == false);
    assert(g->adj != NULL);
    assert(g->degree != NULL);
    /* Adjacency matrix should be initialized to zero */
    for (int i = 0; i < 10; i++) {
        for (int j = 0; j < 10; j++) {
            assert(g->adj[i][j] == 0);
        }
    }
    er_free(g);
    PASS();
}

static void test_alloc_null_on_bad_input(void) {
    TEST("Allocation returns NULL on invalid input");
    erdos_renyi_graph_t *g = er_alloc(0, 0);
    assert(g == NULL);
    g = er_alloc(-5, 0);
    assert(g == NULL);
    PASS();
}

static void test_clone(void) {
    TEST("Graph deep cloning");
    erdos_renyi_graph_t *g = er_alloc(8, 12345);
    er_generate_gnp(g, 0.3);
    er_compute_degrees(g);

    erdos_renyi_graph_t *c = er_clone(g);
    assert(c != NULL);
    assert(c->n == g->n);
    assert(c->m == g->m);
    assert(c->p == g->p);

    for (int i = 0; i < g->n; i++) {
        for (int j = 0; j < g->n; j++) {
            assert(c->adj[i][j] == g->adj[i][j]);
        }
        assert(c->degree[i] == g->degree[i]);
    }

    er_free(g);
    er_free(c);
    PASS();
}

/* ===========================================================
 * L2 Tests: G(n,p) and G(n,M) Generation
 * =========================================================== */

static void test_gnp_generation(void) {
    TEST("G(n,p) generation with p=0.5");
    int n = 50;
    erdos_renyi_graph_t *g = er_alloc(n, 42);
    er_generate_gnp(g, 0.5);

    /* Count edges */
    int m = er_count_edges(g);
    int max_edges = n * (n - 1) / 2;
    double expected_val = 0.5 * max_edges; (void)expected_val;

    assert(m >= 0 && m <= max_edges);
    /* With n=50, p=0.5, m should be within ~20% of expected with high prob */
    /* Expected = 612.5; typical range ~550-675 */
    assert(m > 0);
    assert(g->p == 0.5);
    assert(g->target_m == -1);

    er_free(g);
    PASS();
}

static void test_gnp_extreme_p(void) {
    TEST("G(n,p) with extreme probabilities");
    erdos_renyi_graph_t *g0 = er_alloc(10, 1);
    er_generate_gnp(g0, 0.0);
    assert(er_count_edges(g0) == 0);
    er_free(g0);

    erdos_renyi_graph_t *g1 = er_alloc(10, 2);
    er_generate_gnp(g1, 1.0);
    assert(er_count_edges(g1) == 10 * 9 / 2);
    er_free(g1);

    PASS();
}

static void test_gnm_generation(void) {
    TEST("G(n,M) generation with exact edge count");
    int n = 20;
    int M = 50;
    erdos_renyi_graph_t *g = er_alloc(n, 99);
    er_generate_gnm(g, M);

    assert(g->m == M);
    assert(er_count_edges(g) == M);
    assert(g->p < 0.0);  /* p is negative for G(n,M) */

    er_free(g);
    PASS();
}

static void test_gnm_all_edges(void) {
    TEST("G(n,M) with M=N (complete graph)");
    int n = 8;
    int N = n * (n - 1) / 2;
    erdos_renyi_graph_t *g = er_alloc(n, 7);
    er_generate_gnm(g, N);

    /* Should be complete graph */
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            assert(g->adj[i][j] == 1);
            assert(g->adj[j][i] == 1);
        }
    }
    er_free(g);
    PASS();
}

/* ===========================================================
 * L3 Tests: Degrees and Edge Lists
 * =========================================================== */

static void test_degree_computation(void) {
    TEST("Degree computation accuracy");
    erdos_renyi_graph_t *g = er_alloc(5, 100);
    /* Manually create a star graph */
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[0][2] = g->adj[2][0] = 1;
    g->adj[0][3] = g->adj[3][0] = 1;
    g->adj[0][4] = g->adj[4][0] = 1;
    g->m = 4;

    er_compute_degrees(g);
    assert(g->degree[0] == 4);
    assert(g->degree[1] == 1);
    assert(g->degree[2] == 1);
    assert(g->degree[3] == 1);
    assert(g->degree[4] == 1);
    assert(g->degree_computed == true);

    er_free(g);
    PASS();
}

static void test_edgelist(void) {
    TEST("Edge list extraction");
    erdos_renyi_graph_t *g = er_alloc(4, 0);
    /* Triangle + edge */
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[0][2] = g->adj[2][0] = 1;
    g->adj[1][2] = g->adj[2][1] = 1;
    g->adj[2][3] = g->adj[3][2] = 1;
    g->m = 4;

    int *u, *v, nedges;
    er_get_edgelist(g, &u, &v, &nedges);
    assert(nedges == 4);
    assert(u != NULL && v != NULL);

    free(u); free(v);
    er_free(g);
    PASS();
}

static void test_adjlist(void) {
    TEST("Adjacency list construction");
    erdos_renyi_graph_t *g = er_alloc(3, 0);
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[0][2] = g->adj[2][0] = 1;
    g->m = 2;

    int **neighbors, *degs;
    er_adjlist_build(g, &neighbors, &degs);
    assert(neighbors != NULL);
    assert(degs != NULL);
    assert(degs[0] == 2);
    assert(degs[1] == 1);
    assert(degs[2] == 1);

    for (int i = 0; i < 3; i++) free(neighbors[i]);
    free(neighbors); free(degs);
    er_free(g);
    PASS();
}

/* ===========================================================
 * L4 Tests: Components and Connectivity
 * =========================================================== */

static void test_connected_components(void) {
    TEST("BFS component decomposition");
    /* Disconnected graph: 3 components {0}, {1,2}, {3} */
    erdos_renyi_graph_t *g = er_alloc(4, 0);
    g->adj[1][2] = g->adj[2][1] = 1;

    component_info_t *ci = er_component_info(g, NULL);
    assert(ci != NULL);
    assert(ci->n_components == 3);
    assert(!ci->is_connected);
    assert(ci->largest_size == 2);
    assert(ci->largest_frac == 0.5);

    comp_info_free(ci);
    er_free(g);
    PASS();
}

static void test_connectivity_check(void) {
    TEST("Connectivity detection");
    /* Complete K4 is connected */
    erdos_renyi_graph_t *g = er_alloc(4, 0);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            if (i != j) g->adj[i][j] = 1;
    g->m = 6;

    assert(er_is_connected(g));
    er_free(g);
    PASS();
}

static void test_disconnected_check(void) {
    TEST("Disconnectivity detection");
    /* Two isolated vertices */
    erdos_renyi_graph_t *g = er_alloc(2, 0);
    assert(!er_is_connected(g));
    er_free(g);
    PASS();
}

static void test_isolated_vertices(void) {
    TEST("Isolated vertex detection");
    erdos_renyi_graph_t *g = er_alloc(5, 0);
    g->adj[1][2] = g->adj[2][1] = 1; /* Only edge connects 1-2 */
    er_compute_degrees(g);

    int n_isol;
    int *isol = er_find_isolated_vertices(g, &n_isol);
    assert(n_isol == 3);  /* Vertices 0, 3, 4 are isolated */
    assert(isol != NULL);
    free(isol);
    er_free(g);
    PASS();
}

static void test_giant_component(void) {
    TEST("Giant component detection in supercritical ER");
    /* Generate supercritical ER: n=100, p=0.05 -> lambda=5 */
    erdos_renyi_graph_t *g = er_alloc(100, 42);
    er_generate_gnp(g, 0.05);

    component_info_t *ci = er_component_info(g, NULL);
    assert(ci != NULL);

    /* With lambda=5, a giant component should exist */
    int giant_id;
    double gf = er_giant_component_frac(ci, &giant_id);
    assert(gf > 0.0);
    assert(giant_id >= 0);

    comp_info_free(ci);
    er_free(g);
    PASS();
}

/* ===========================================================
 * L5 Tests: Degree Distribution
 * =========================================================== */

static void test_degree_distribution(void) {
    TEST("Degree distribution computation");
    erdos_renyi_graph_t *g = er_alloc(10, 77);
    er_generate_gnp(g, 0.3);
    er_compute_degrees(g);

    degree_dist_t *dd = er_degree_distribution(g, NULL);
    assert(dd != NULL);
    assert(dd->n == 10);
    assert(dd->mean_degree > 0.0);
    assert(dd->histogram != NULL);
    assert(dd->pmf != NULL);

    /* Sum of PMF should be approximately 1 */
    double sum = 0.0;
    for (int k = 0; k <= dd->max_degree; k++) {
        sum += dd->pmf[k];
    }
    assert(fabs(sum - 1.0) < 1e-10);

    degree_dist_free(dd);
    er_free(g);
    PASS();
}

/* ===========================================================
 * L6 Tests: Clustering
 * =========================================================== */

static void test_clustering_coefficient(void) {
    TEST("Clustering coefficient computation");
    /* Triangle (0,1,2) + dangling edge (2,3) */
    erdos_renyi_graph_t *g = er_alloc(4, 0);
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[0][2] = g->adj[2][0] = 1;
    g->adj[1][2] = g->adj[2][1] = 1;
    g->adj[2][3] = g->adj[3][2] = 1;
    er_compute_degrees(g);

    clustering_coeff_t *cc = er_clustering_coefficient(g, NULL);
    assert(cc != NULL);
    assert(cc->ntri == 1);  /* One triangle */
    /* Vertex 0: degree 2, triangle neighbors (1,2): edge exists -> C0=1 */
    assert(cc->local[0] == 1.0);
    /* Vertex 1: degree 2, neighbors (0,2): edge exists -> C1=1 */
    assert(cc->local[1] == 1.0);
    /* Vertex 2: degree 3, pairs among {0,1,3}: only (0,1) connected -> T2=1, C2=2*1/(3*2)=1/3 */
    assert(fabs(cc->local[2] - 1.0/3.0) < 1e-10);
    /* Vertex 3: degree 1, < 2 neighbors -> C3=0 */
    assert(cc->local[3] == 0.0);

    cluster_free(cc);
    er_free(g);
    PASS();
}

static void test_global_clustering_isolated(void) {
    TEST("Global clustering for isolated vertex");
    /* Two isolated vertices -> both have degree 0, no triples, no triangles */
    erdos_renyi_graph_t *g = er_alloc(2, 0);
    double gc = er_global_clustering(g);
    assert(gc == 0.0);  /* No triples, defined as 0 */
    er_free(g);
    PASS();
}

/* ===========================================================
 * L7 Tests: Shortest Paths
 * =========================================================== */

static void test_path_lengths(void) {
    TEST("All-pairs shortest paths via Floyd-Warshall");
    /* Path graph: 0-1-2-3 */
    erdos_renyi_graph_t *g = er_alloc(4, 0);
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[1][2] = g->adj[2][1] = 1;
    g->adj[2][3] = g->adj[3][2] = 1;
    g->m = 3;

    path_length_t *pl = er_path_lengths(g, NULL);
    assert(pl != NULL);
    assert(pl->diameter == 3);   /* 0 to 3: distance 3 */
    /* Average: (0+1):1, (0+2):2, (0+3):3, (1+2):1, (1+3):2, (2+3):1 => sum=10, n_pairs=6 => 1.667 */
    assert(fabs(pl->avg_path - 10.0/6.0) < 1e-6);
    assert(pl->all_pairs == true);

    pathlen_free(pl);
    er_free(g);
    PASS();
}

static void test_dijkstra(void) {
    TEST("Dijkstra single-source shortest paths");
    /* Star: center 0 connected to 1,2,3 */
    erdos_renyi_graph_t *g = er_alloc(4, 0);
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[0][2] = g->adj[2][0] = 1;
    g->adj[0][3] = g->adj[3][0] = 1;

    int dist[4];
    er_dijkstra(g, 0, dist);
    assert(dist[0] == 0);
    assert(dist[1] == 1);
    assert(dist[2] == 1);
    assert(dist[3] == 1);

    er_dijkstra(g, 1, dist);
    assert(dist[1] == 0);
    assert(dist[0] == 1);
    assert(dist[2] == 2);  /* path: 1-0-2 */
    assert(dist[3] == 2);  /* path: 1-0-3 */

    er_free(g);
    PASS();
}

static void test_eccentricity(void) {
    TEST("Vertex eccentricities");
    /* Path 0-1-2 */
    erdos_renyi_graph_t *g = er_alloc(3, 0);
    g->adj[0][1] = g->adj[1][0] = 1;
    g->adj[1][2] = g->adj[2][1] = 1;

    int *ecc = er_eccentricities(g);
    assert(ecc != NULL);
    assert(ecc[0] == 2);  /* max distance from 0: to 2 is 2 */
    assert(ecc[1] == 1);  /* center: max distance 1 */
    assert(ecc[2] == 2);  /* max distance from 2: to 0 is 2 */

    free(ecc);
    er_free(g);
    PASS();
}

/* ===========================================================
 * L8 Tests: Theorems
 * =========================================================== */

static void test_connectivity_threshold(void) {
    TEST("Connectivity threshold formula p_c = log n / n");
    assert(fabs(er_connectivity_threshold(100) - log(100.0)/100.0) < 1e-10);
    assert(er_connectivity_threshold(1000) < er_connectivity_threshold(100));
    assert(er_connectivity_threshold(1) == 0.0);
    PASS();
}

static void test_connectivity_probability(void) {
    TEST("Connectivity probability double-exponential formula");
    /* At p >> log n / n, should be near 1 */
    double p_high = er_connectivity_probability(100, 0.5);
    assert(p_high > 0.99999);  /* Dense graph is almost surely connected */

    /* At p << log n / n, should be near 0 */
    double p_low = er_connectivity_probability(100, 0.001);
    assert(p_low < 1e-5);  /* Sparse graph is almost surely disconnected */

    /* At threshold, should be in (0, 1) */
    double p_c = log(100.0) / 100.0;
    double p_thresh = er_connectivity_probability(100, p_c);
    assert(p_thresh > 0.0 && p_thresh < 1.0);

    PASS();
}

static void test_giant_component_theory(void) {
    TEST("Giant component theory: solution of 1-y = exp(-c*y)");
    /* c <= 1 => y=0 */
    assert(er_giant_component_theory(0.5) == 0.0);
    assert(er_giant_component_theory(1.0) == 0.0);

    /* c > 1 => y > 0 */
    double y2 = er_giant_component_theory(2.0);
    assert(y2 > 0.0 && y2 < 1.0);

    /* Verify: 1 - y ? e^{-c*y} */
    double residual = fabs(1.0 - y2 - exp(-2.0 * y2));
    assert(residual < 1e-10);

    /* c -> infinity => y -> 1 */
    double y10 = er_giant_component_theory(10.0);
    assert(y10 > 0.99);

    PASS();
}

static void test_expected_isolated(void) {
    TEST("Expected number of isolated vertices");
    /* At p=0, all vertices isolated */
    assert(er_expected_isolated(10, 0.0) == 10.0);

    /* At p=1, no isolated vertices */
    assert(er_expected_isolated(10, 1.0) == 0.0);

    /* Check formula */
    double expected = 10.0 * pow(1.0 - 0.3, 9);
    assert(fabs(er_expected_isolated(10, 0.3) - expected) < 1e-10);

    PASS();
}

static void test_expected_triangles(void) {
    TEST("Expected number of triangles formula");
    /* C(5,3) * p^3 = 10 * p^3 */
    assert(fabs(er_expected_triangles(5, 1.0) - 10.0) < 1e-10);
    assert(fabs(er_expected_triangles(5, 0.5) - 10.0 * 0.125) < 1e-10);
    assert(er_expected_triangles(2, 0.5) == 0.0);  /* n < 3 */
    PASS();
}

static void test_expected_clustering(void) {
    TEST("Expected clustering = p for G(n,p)");
    assert(er_expected_clustering(0.5) == 0.5);
    assert(er_expected_clustering(0.0) == 0.0);
    assert(er_expected_clustering(1.0) == 1.0);
    PASS();
}

static void test_phase_identification(void) {
    TEST("Phase regime identification");
    /* Subcritical: p = 0.1/n with n=100 => lambda=0.1 */
    assert(er_phase_identify(100, 0.001) == PHASE_SUBCRITICAL);

    /* Critical: p = 1/n */
    assert(er_phase_identify(100, 0.01) == PHASE_CRITICAL);

    /* Supercritical: p = 3/n => lambda=3 */
    assert(er_phase_identify(100, 0.03) == PHASE_SUPERCRITICAL);

    /* Connected: p = 5 * log n / n */
    double p_conn = 5.0 * log(100.0) / 100.0;
    assert(er_phase_identify(100, p_conn) == PHASE_CONNECTED);

    /* Dense: p = 0.9 */
    assert(er_phase_identify(100, 0.9) == PHASE_DENSE);

    PASS();
}

static void test_phase_analysis(void) {
    TEST("Complete phase analysis of a generated graph");
    erdos_renyi_graph_t *g = er_alloc(100, 123);
    er_generate_gnp(g, 0.05);  /* Supercritical: lambda = 5 */

    phase_analysis_t *pa = er_phase_analysis(g, NULL);
    assert(pa != NULL);
    assert(pa->lambda > 4.0 && pa->lambda < 6.0);
    assert(pa->phase == PHASE_SUPERCRITICAL || pa->phase == PHASE_CONNECTED);
    assert(pa->giant_frac > 0.0);

    phase_analysis_free(pa);
    er_free(g);
    PASS();
}

/* ===========================================================
 * L9 Tests: Probabilistic Method Utilities
 * =========================================================== */

static void test_binomial_coeff(void) {
    TEST("Binomial coefficient C(n,k) computation");
    assert(er_binomial_coeff(5, 2) == 10);
    assert(er_binomial_coeff(10, 0) == 1);
    assert(er_binomial_coeff(10, 10) == 1);
    assert(er_binomial_coeff(52, 5) == 2598960);
    assert(er_binomial_coeff(5, 6) == 0);   /* k > n */
    assert(er_binomial_coeff(10, -1) == 0); /* k < 0 */
    PASS();
}

static void test_poisson_pmf(void) {
    TEST("Poisson PMF computation");
    /* Poi(0, 0) = 1 */
    assert(fabs(er_poisson_pmf(0.0, 0) - 1.0) < 1e-10);
    /* Poi(0, 1) = 0 */
    assert(er_poisson_pmf(0.0, 1) == 0.0);
    /* Poi(2, 0) = e^{-2} */
    assert(fabs(er_poisson_pmf(2.0, 0) - exp(-2.0)) < 1e-10);
    /* Poi(2, 1) = 2 * e^{-2} */
    assert(fabs(er_poisson_pmf(2.0, 1) - 2.0 * exp(-2.0)) < 1e-10);
    /* Poi(2, 2) = 4 * e^{-2} / 2 = 2 * e^{-2} */
    assert(fabs(er_poisson_pmf(2.0, 2) - 2.0 * exp(-2.0)) < 1e-10);
    PASS();
}

static void test_chernoff_bound(void) {
    TEST("Chernoff bound computation");
    /* For epsilon=0, bound should be 1 (trivial) */
    double b1 = er_chernoff_bound(100, 0.5, 0.0);
    assert(b1 >= 1.0);

    /* For large epsilon, bound should be small */
    double b2 = er_chernoff_bound(1000, 0.5, 0.5);
    assert(b2 < 1e-10);

    PASS();
}

static void test_poisson_degree_distribution(void) {
    TEST("Poisson degree distribution theory");
    int kmax = 20;
    double pk[21];
    er_poisson_degree_distribution(3.0, kmax, pk);

    /* Sum should be approximately 1 */
    double sum = 0.0;
    for (int k = 0; k <= kmax; k++) sum += pk[k];
    assert(sum < 1.0); /* Truncated, but should be close */
    assert(sum > 0.9);

    /* P(0) = e^{-3} */
    assert(fabs(pk[0] - exp(-3.0)) < 1e-10);
    PASS();
}

static void test_binomial_degree_distribution(void) {
    TEST("Binomial degree distribution theory");
    int kmax = 10;
    double pk[11];
    er_binomial_degree_distribution(9, 0.5, kmax, pk);

    /* P(0) = 0.5^9 */
    assert(fabs(pk[0] - pow(0.5, 9)) < 1e-10);

    /* Sum should be close to 1 */
    double sum = 0.0;
    for (int k = 0; k <= kmax; k++) sum += pk[k];
    assert(fabs(sum - 1.0) < 1e-10);
    PASS();
}

static void test_susceptibility(void) {
    TEST("Susceptibility divergence at critical point");
    /* Subcritical: ? = 1/(1-c) */
    double chi_05 = er_susceptibility(0.5);
    assert(fabs(chi_05 - 2.0) < 1e-10);

    /* Near critical: ? should be large */
    double chi_099 = er_susceptibility(0.99);
    assert(chi_099 > 50.0);  /* Large but not infinite (clamped) */

    PASS();
}

/* ===========================================================
 * Test Runner
 * =========================================================== */

int main(void) {
    printf("=== Erdos-Renyi Random Graph Model Test Suite ===\n\n");

    printf("--- L1: Data Structures ---\n");
    test_alloc_free();
    test_alloc_null_on_bad_input();
    test_clone();

    printf("\n--- L2: Graph Generation ---\n");
    test_gnp_generation();
    test_gnp_extreme_p();
    test_gnm_generation();
    test_gnm_all_edges();

    printf("\n--- L3: Degrees and Edge Lists ---\n");
    test_degree_computation();
    test_edgelist();
    test_adjlist();

    printf("\n--- L4: Components and Connectivity ---\n");
    test_connected_components();
    test_connectivity_check();
    test_disconnected_check();
    test_isolated_vertices();
    test_giant_component();

    printf("\n--- L5: Degree Distribution ---\n");
    test_degree_distribution();

    printf("\n--- L6: Clustering ---\n");
    test_clustering_coefficient();
    test_global_clustering_isolated();

    printf("\n--- L7: Shortest Paths ---\n");
    test_path_lengths();
    test_dijkstra();
    test_eccentricity();

    printf("\n--- L8: Theorems ---\n");
    test_connectivity_threshold();
    test_connectivity_probability();
    test_giant_component_theory();
    test_expected_isolated();
    test_expected_triangles();
    test_expected_clustering();
    test_phase_identification();
    test_phase_analysis();

    printf("\n--- L9: Probabilistic Method ---\n");
    test_binomial_coeff();
    test_poisson_pmf();
    test_chernoff_bound();
    test_poisson_degree_distribution();
    test_binomial_degree_distribution();
    test_susceptibility();

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);

    return (tests_failed > 0) ? 1 : 0;
}
