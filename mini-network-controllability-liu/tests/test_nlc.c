#include "nlc_core.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define EPS 1e-6

/* ============================================================
 * Test Suite: mini-network-controllability-liu
 * Tests cover graph operations, matrix algebra, maximum
 * matching, Kalman controllability, structural controllability,
 * driver node identification, and control centrality.
 * ============================================================ */

static int test_count = 0;
static int pass_count = 0;

#define TEST(name) do { test_count++; printf("  TEST %d: %s ... ", test_count, name); } while(0)
#define PASS() do { printf("PASS\n"); pass_count++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond) do { if (!(cond)) { FAIL(#cond); return; } } while(0)

/* ---- Graph Operations ---- */
static void test_graph_create(void) {
    TEST("digraph_create");
    NLCDigraph* g = nlc_digraph_create(10);
    CHECK(g != NULL);
    CHECK(g->n == 10);
    CHECK(g->m == 0);
    nlc_digraph_free(g);
    PASS();
}

static void test_graph_edges(void) {
    TEST("digraph_add_edge");
    NLCDigraph* g = nlc_digraph_create(5);
    CHECK(g != NULL);
    CHECK(nlc_digraph_add_edge(g, 0, 1, 1.0) == 0);
    CHECK(nlc_digraph_add_edge(g, 1, 2, 0.5) == 0);
    CHECK(nlc_digraph_add_edge(g, 2, 3, 2.0) == 0);
    CHECK(g->m == 3);
    CHECK(nlc_digraph_has_edge(g, 0, 1));
    CHECK(nlc_digraph_has_edge(g, 1, 2));
    CHECK(!nlc_digraph_has_edge(g, 0, 3));
    CHECK(nlc_digraph_remove_edge(g, 1, 2) == 0);
    CHECK(g->m == 2);
    CHECK(!nlc_digraph_has_edge(g, 1, 2));
    nlc_digraph_free(g);
    PASS();
}

static void test_graph_degrees(void) {
    TEST("digraph_degree_stats");
    NLCDigraph* g = nlc_digraph_create(4);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 0, 2, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);
    CHECK(g->out_degree[0] == 2);
    CHECK(g->in_degree[2] == 2);
    double avg = nlc_digraph_average_degree(g);
    CHECK(fabs(avg - 1.0) < EPS);
    CHECK(nlc_digraph_max_out_degree(g) == 2);
    int* out_seq = nlc_digraph_out_degree_sequence(g);
    CHECK(out_seq != NULL);
    CHECK(out_seq[0] == 2);
    free(out_seq);
    nlc_digraph_free(g);
    PASS();
}

static void test_graph_traversal(void) {
    TEST("digraph_bfs_dfs");
    NLCDigraph* g = nlc_digraph_create(6);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 0, 2, 1.0);
    nlc_digraph_add_edge(g, 1, 3, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);
    nlc_digraph_add_edge(g, 3, 4, 1.0);
    nlc_digraph_add_edge(g, 3, 5, 1.0);

    int* visited = (int*)calloc(6, sizeof(int));
    int* order = (int*)calloc(6, sizeof(int));
    nlc_digraph_bfs(g, 0, visited, order);
    CHECK(visited[0] && visited[3]);
    CHECK(order[0] == 0);

    memset(visited, 0, 6 * sizeof(int));
    nlc_digraph_dfs(g, 0, visited, order);
    CHECK(visited[5]);

    free(visited); free(order);
    nlc_digraph_free(g);
    PASS();
}

static void test_graph_scc(void) {
    TEST("digraph_strongly_connected");
    NLCDigraph* g = nlc_digraph_create(3);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    nlc_digraph_add_edge(g, 2, 0, 1.0);
    CHECK(nlc_digraph_is_strongly_connected(g));
    nlc_digraph_free(g);

    /* Non-strongly-connected */
    g = nlc_digraph_create(3);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    CHECK(!nlc_digraph_is_strongly_connected(g));
    nlc_digraph_free(g);
    PASS();
}

static void test_random_graphs(void) {
    TEST("erdos_renyi_scale_free");
    nlc_seed_rand(42);
    NLCDigraph* g = nlc_digraph_erdos_renyi(20, 0.15);
    CHECK(g != NULL);
    CHECK(g->n == 20);
    CHECK(g->m > 0);
    nlc_digraph_free(g);

    g = nlc_digraph_scale_free(30, 5, 2);
    CHECK(g != NULL);
    CHECK(g->n == 30);
    nlc_digraph_free(g);
    PASS();
}

/* ---- Matrix Operations ---- */
static void test_matrix_ops(void) {
    TEST("adjmat_arithmetic");
    NLCAdjMatrix* A = nlc_adjmat_create(3);
    NLCAdjMatrix* B = nlc_adjmat_create(3);
    nlc_adjmat_set(A, 0, 1, 2.0);
    nlc_adjmat_set(A, 1, 2, 3.0);
    nlc_adjmat_set(B, 0, 0, 1.0);
    nlc_adjmat_set(B, 1, 1, 1.0);

    NLCAdjMatrix* C = nlc_adjmat_add(A, B);
    CHECK(fabs(nlc_adjmat_get(C, 0, 0) - 1.0) < EPS);
    CHECK(fabs(nlc_adjmat_get(C, 0, 1) - 2.0) < EPS);
    nlc_adjmat_free(C);

    nlc_adjmat_identity(A);
    CHECK(fabs(nlc_adjmat_get(A, 0, 0) - 1.0) < EPS);
    CHECK(fabs(nlc_adjmat_trace(A) - 3.0) < EPS);
    CHECK(nlc_adjmat_rank(A) == 3);

    double det = nlc_adjmat_determinant(A);
    CHECK(fabs(det - 1.0) < EPS);

    nlc_adjmat_free(A); nlc_adjmat_free(B);
    PASS();
}

static void test_matrix_mul(void) {
    TEST("adjmat_multiplication");
    NLCAdjMatrix* A = nlc_adjmat_create(2);
    NLCAdjMatrix* B = nlc_adjmat_create(2);
    nlc_adjmat_set(A, 0, 0, 1.0); nlc_adjmat_set(A, 0, 1, 2.0);
    nlc_adjmat_set(A, 1, 0, 3.0); nlc_adjmat_set(A, 1, 1, 4.0);
    nlc_adjmat_set(B, 0, 0, 2.0); nlc_adjmat_set(B, 0, 1, 0.0);
    nlc_adjmat_set(B, 1, 0, 1.0); nlc_adjmat_set(B, 1, 1, 2.0);

    NLCAdjMatrix* C = nlc_adjmat_mul(A, B);
    CHECK(fabs(nlc_adjmat_get(C, 0, 0) - 4.0) < EPS);
    CHECK(fabs(nlc_adjmat_get(C, 0, 1) - 4.0) < EPS);
    CHECK(fabs(nlc_adjmat_get(C, 1, 0) - 10.0) < EPS);
    CHECK(fabs(nlc_adjmat_get(C, 1, 1) - 8.0) < EPS);

    nlc_adjmat_free(A); nlc_adjmat_free(B); nlc_adjmat_free(C);
    PASS();
}

static void test_matrix_spectral(void) {
    TEST("adjmat_spectral");
    NLCAdjMatrix* A = nlc_adjmat_create(3);
    nlc_adjmat_set(A, 0, 0, 2.0);
    nlc_adjmat_set(A, 1, 1, 3.0);
    nlc_adjmat_set(A, 2, 2, 5.0);

    double rho = nlc_adjmat_spectral_radius(A);
    CHECK(rho > 0.0);

    double* real = (double*)malloc(9 * sizeof(double));
    double* imag = (double*)malloc(9 * sizeof(double));
    nlc_adjmat_eigenvalues(A, real, imag);
    CHECK(fabs(real[0] - 5.0) < 0.1 || fabs(real[0] - 3.0) < 0.1 || fabs(real[0] - 2.0) < 0.1);
    free(real); free(imag);

    CHECK(nlc_adjmat_nullity(A) == 0);
    double frob = nlc_adjmat_norm_frobenius(A);
    CHECK(frob > 0.0);

    nlc_adjmat_free(A);
    PASS();
}

/* ---- Matching Algorithms ---- */
static void test_matching_basic(void) {
    TEST("matching_basic");
    NLCBipartite* bg = nlc_bipartite_create(4, 4);
    nlc_bipartite_add_edge(bg, 0, 0);
    nlc_bipartite_add_edge(bg, 0, 1);
    nlc_bipartite_add_edge(bg, 1, 1);
    nlc_bipartite_add_edge(bg, 1, 2);
    nlc_bipartite_add_edge(bg, 2, 2);
    nlc_bipartite_add_edge(bg, 2, 3);
    nlc_bipartite_add_edge(bg, 3, 3);

    NLCMatching* m = nlc_matching_create(4, 4);
    int size = nlc_matching_maximum_dfs(bg, m);
    CHECK(size == 4);
    CHECK(nlc_matching_is_valid(m, bg));
    CHECK(nlc_matching_is_perfect(m));

    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    PASS();
}

static void test_matching_hopcroft_karp(void) {
    TEST("matching_hopcroft_karp");
    NLCBipartite* bg = nlc_bipartite_create(5, 5);
    nlc_bipartite_add_edge(bg, 0, 1);
    nlc_bipartite_add_edge(bg, 0, 2);
    nlc_bipartite_add_edge(bg, 1, 0);
    nlc_bipartite_add_edge(bg, 1, 3);
    nlc_bipartite_add_edge(bg, 2, 1);
    nlc_bipartite_add_edge(bg, 2, 4);
    nlc_bipartite_add_edge(bg, 3, 2);
    nlc_bipartite_add_edge(bg, 3, 3);
    nlc_bipartite_add_edge(bg, 4, 0);

    NLCMatching* m1 = nlc_matching_create(5, 5);
    int size_hk = nlc_matching_maximum_hopcroft_karp(bg, m1);
    CHECK(size_hk >= 3);
    nlc_matching_free(m1);

    NLCMatching* m2 = nlc_matching_create(5, 5);
    int size_dfs = nlc_matching_maximum_dfs(bg, m2);
    CHECK(size_dfs == size_hk);
    nlc_matching_free(m2);

    nlc_bipartite_free(bg);
    PASS();
}

static void test_matching_vertex_cover(void) {
    TEST("matching_vertex_cover");
    NLCBipartite* bg = nlc_bipartite_create(3, 3);
    nlc_bipartite_add_edge(bg, 0, 0);
    nlc_bipartite_add_edge(bg, 0, 1);
    nlc_bipartite_add_edge(bg, 1, 1);
    nlc_bipartite_add_edge(bg, 2, 2);

    NLCMatching* m = nlc_matching_create(3, 3);
    nlc_matching_maximum_dfs(bg, m);
    CHECK(m->size >= 2);

    int* cover = nlc_matching_vertex_cover_min(bg, m);
    if (cover) {
        /* By Konig's theorem, |min vertex cover| = |max matching| */
        CHECK(cover[0] + cover[1] == m->size);
        free(cover);
    }
    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    PASS();
}

/* ---- Structural Controllability ---- */
static void test_structural_bipartite(void) {
    TEST("bipartite_from_digraph");
    NLCDigraph* g = nlc_digraph_create(4);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 0, 2, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);

    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    CHECK(bg != NULL);
    CHECK(bg->n_left == 4);
    CHECK(bg->n_right == 4);
    CHECK(nlc_bipartite_has_edge(bg, 0, 1));
    CHECK(nlc_bipartite_has_edge(bg, 0, 2));
    CHECK(!nlc_bipartite_has_edge(bg, 3, 0));

    nlc_bipartite_free(bg);
    nlc_digraph_free(g);
    PASS();
}

static void test_structural_driver_nodes(void) {
    TEST("structural_driver_nodes");
    /* Simple chain: 0->1->2->3. Driver node should be 0. */
    NLCDigraph* g = nlc_digraph_create(4);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);

    NLCDriverSet* ds = nlc_structural_driver_set(g);
    CHECK(ds != NULL);
    /* N_D = max{1, N - |M*|} = max{1, 4-3} = 1 */
    CHECK(ds->n_drivers == 1);
    /* In a chain, unmatched node is node 3 (no outgoing edge) */
    CHECK(ds->driver_nodes[0] == 3);

    nlc_driverset_free(ds);
    nlc_digraph_free(g);
    PASS();
}

static void test_structural_analysis(void) {
    TEST("structural_analyze");
    NLCDigraph* g = nlc_digraph_create(5);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);
    nlc_digraph_add_edge(g, 3, 4, 1.0);

    NLCControllabilityResult* cr = nlc_structural_analyze(g);
    CHECK(cr != NULL);
    CHECK(cr->n_driver_nodes >= 1);
    CHECK(cr->max_matching_size > 0);
    CHECK(cr->controllability_index > 0.0);

    int nd = nlc_structural_min_drivers(g);
    CHECK(nd == cr->n_driver_nodes);

    nlc_ctrl_result_free(cr);
    nlc_digraph_free(g);
    PASS();
}

/* ---- Control Centrality ---- */
static void test_control_centrality(void) {
    TEST("control_centrality");
    NLCDigraph* g = nlc_digraph_create(6);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 0, 2, 1.0);
    nlc_digraph_add_edge(g, 1, 3, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);
    nlc_digraph_add_edge(g, 3, 4, 1.0);
    nlc_digraph_add_edge(g, 3, 5, 1.0);

    NLCControlCentrality* cc = nlc_centrality_create(g->n);
    CHECK(cc != NULL);
    nlc_centrality_compute(cc, g);

    /* Node 0 should have high centrality (can reach all others) */
    CHECK(cc[0].control_centrality > 0.0);

    int* ranking = (int*)malloc((size_t)g->n * sizeof(int));
    int top = nlc_centrality_rank(cc, g->n, ranking);
    CHECK(top >= 0);
    CHECK(ranking[0] == 0);  /* Node 0 should be top-ranked */

    free(ranking);
    nlc_centrality_free(cc);
    nlc_digraph_free(g);
    PASS();
}

/* ---- Driver Node Operations ---- */
static void test_driver_set_ops(void) {
    TEST("driver_set_operations");
    NLCDigraph* g = nlc_digraph_create(3);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);

    NLCDriverSet* ds = nlc_structural_driver_set(g);
    CHECK(ds != NULL);
    double frac = nlc_driverset_fraction(ds);
    CHECK(frac > 0.0 && frac <= 1.0);

    int is_driver = nlc_driverset_is_node_driver(ds, ds->driver_nodes[0]);
    CHECK(is_driver == 1);

    nlc_driverset_free(ds);
    nlc_digraph_free(g);
    PASS();
}

/* ---- Application Networks ---- */
static void test_application_networks(void) {
    TEST("application_networks");
    NLCDigraph* gene = nlc_app_gene_regulatory_network();
    CHECK(gene != NULL);
    CHECK(gene->n == 20);
    int nd_gene = nlc_structural_min_drivers(gene);
    CHECK(nd_gene > 0);
    nlc_digraph_free(gene);

    NLCDigraph* neural = nlc_app_neural_network();
    CHECK(neural != NULL);
    int nd_neural = nlc_structural_min_drivers(neural);
    CHECK(nd_neural > 0);
    nlc_digraph_free(neural);

    NLCDigraph* power = nlc_app_power_grid_network();
    CHECK(power != NULL);
    int nd_power = nlc_structural_min_drivers(power);
    CHECK(nd_power > 0);
    nlc_digraph_free(power);

    NLCDigraph* social = nlc_app_social_network();
    CHECK(social != NULL);
    nlc_digraph_free(social);

    NLCDigraph* food = nlc_app_food_web_network();
    CHECK(food != NULL);
    nlc_digraph_free(food);

    PASS();
}

/* ---- LTI System ---- */
static void test_lti_system(void) {
    TEST("lti_system_from_digraph");
    NLCDigraph* g = nlc_digraph_create(3);
    nlc_digraph_add_edge(g, 0, 1, 2.0);
    nlc_digraph_add_edge(g, 1, 2, 3.0);

    int drivers[] = {0};
    NLCLTISystem* sys = nlc_lti_from_digraph(g, drivers, 1);
    CHECK(sys != NULL);
    CHECK(sys->n == 3);
    CHECK(sys->m == 1);

    double c_deg = nlc_ctrb_degree(sys);
    CHECK(c_deg > 0.0);

    nlc_lti_free(sys);
    nlc_digraph_free(g);
    PASS();
}

int main(void) {
    printf("=== mini-network-controllability-liu Test Suite ===\n\n");

    test_graph_create();
    test_graph_edges();
    test_graph_degrees();
    test_graph_traversal();
    test_graph_scc();
    test_random_graphs();

    test_matrix_ops();
    test_matrix_mul();
    test_matrix_spectral();

    test_matching_basic();
    test_matching_hopcroft_karp();
    test_matching_vertex_cover();

    test_structural_bipartite();
    test_structural_driver_nodes();
    test_structural_analysis();

    test_control_centrality();
    test_driver_set_ops();
    test_application_networks();
    test_lti_system();

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
