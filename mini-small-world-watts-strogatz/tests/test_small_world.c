/**
 * test_small_world.c ? Tests for Watts-Strogatz small-world model library
 *
 * Covers: graph data structures, WS model generation, clustering metrics,
 * path length computation, centrality measures, network comparison.
 */

#include "graph_core.h"
#include "ws_model.h"
#include "small_world.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)
#define ASSERT_EQ_INT(a, b, msg) do { if ((a) != (b)) { FAIL(msg); return; } } while(0)
#define ASSERT_NEAR(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { FAIL(msg); return; } } while(0)
#define ASSERT_TRUE(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)

/* L1: Adjacency matrix creation and basic operations */
static void test_adj_matrix_create(void) {
    TEST("adj_matrix_create");
    adj_matrix_t *mat = adj_matrix_create(10, GRAPH_UNDIRECTED);
    ASSERT_TRUE(mat != NULL, "matrix creation failed");
    ASSERT_EQ_INT(mat->n, 10, "n mismatch");
    ASSERT_EQ_INT(mat->m, 0, "initial edges not zero");
    adj_matrix_free(mat);
    PASS();
}

/* L1: Adjacency matrix edge operations */
static void test_adj_matrix_edges(void) {
    TEST("adj_matrix_edges");
    adj_matrix_t *mat = adj_matrix_create(5, GRAPH_UNDIRECTED);
    adj_matrix_set(mat, 0, 1, 1);
    ASSERT_EQ_INT(adj_matrix_get(mat, 0, 1), 1, "edge not set");
    ASSERT_EQ_INT(adj_matrix_get(mat, 1, 0), 1, "undirected symmetry broken");
    ASSERT_EQ_INT(adj_matrix_are_adjacent(mat, 0, 1), 1, "are_adjacent failed");
    ASSERT_EQ_INT(adj_matrix_are_adjacent(mat, 0, 2), 0, "false adjacent");
    ASSERT_EQ_INT(adj_matrix_degree(mat, 0), 1, "degree wrong");
    ASSERT_EQ_INT(adj_matrix_degree(mat, 1), 1, "degree symmetric wrong");
    adj_matrix_free(mat);
    PASS();
}

/* L1: Adjacency list operations */
static void test_adj_list_operations(void) {
    TEST("adj_list_operations");
    adj_list_t *list = adj_list_create(6, GRAPH_UNDIRECTED);
    ASSERT_TRUE(list != NULL, "list creation failed");
    int r = adj_list_add_edge(list, 0, 1, 1.0);
    ASSERT_EQ_INT(r, 0, "add edge failed");
    ASSERT_EQ_INT(adj_list_has_edge(list, 0, 1), 1, "has_edge missing");
    ASSERT_EQ_INT(adj_list_has_edge(list, 1, 0), 1, "undirected has_edge missing");
    ASSERT_EQ_INT(adj_list_degree(list, 0), 1, "degree wrong");
    r = adj_list_add_edge(list, 0, 2, 1.0);
    ASSERT_EQ_INT(r, 0, "second edge failed");
    ASSERT_EQ_INT(adj_list_degree(list, 0), 2, "degree after second edge wrong");
    ASSERT_EQ_INT(adj_list_count_edges(list), 2, "edge count wrong");
    adj_list_free(list);
    PASS();
}

/* L1: Graph conversion */
static void test_graph_conversion(void) {
    TEST("graph_conversion");
    adj_list_t *list = adj_list_create(4, GRAPH_UNDIRECTED);
    adj_list_add_edge(list, 0, 1, 1.0);
    adj_list_add_edge(list, 0, 2, 1.0);
    adj_list_add_edge(list, 1, 2, 1.0);
    adj_list_add_edge(list, 2, 3, 1.0);
    adj_matrix_t *mat = adj_list_to_matrix(list);
    ASSERT_TRUE(mat != NULL, "conversion failed");
    ASSERT_EQ_INT(adj_matrix_get(mat, 0, 1), 1, "matrix edge 0-1 missing");
    ASSERT_EQ_INT(adj_matrix_get(mat, 1, 2), 1, "matrix edge 1-2 missing");
    adj_list_t *recovered = adj_matrix_to_list(mat);
    ASSERT_TRUE(recovered != NULL, "reverse conversion failed");
    ASSERT_EQ_INT(adj_list_has_edge(recovered, 0, 1), 1, "recovered edge missing");
    adj_list_free(list);
    adj_matrix_free(mat);
    adj_list_free(recovered);
    PASS();
}

/* L2: Ring lattice construction */
static void test_ring_lattice(void) {
    TEST("ring_lattice");
    adj_list_t *ring = ring_lattice_create(20, 4);
    ASSERT_TRUE(ring != NULL, "ring lattice creation failed");
    ASSERT_EQ_INT(ring->n, 20, "node count wrong");
    /* With k=4, n=20, m = n*k/2 = 40 */
    ASSERT_EQ_INT(ring->m, 40, "edge count wrong");
    /* Each node should have degree 4 */
    for (int i = 0; i < 20; i++) {
        ASSERT_EQ_INT(adj_list_degree(ring, i), 4, "degree not equal to k");
    }
    /* Node 0 should connect to 1,2,18,19 */
    ASSERT_EQ_INT(adj_list_has_edge(ring, 0, 1), 1, "missing edge 0-1");
    ASSERT_EQ_INT(adj_list_has_edge(ring, 0, 2), 1, "missing edge 0-2");
    ASSERT_EQ_INT(adj_list_has_edge(ring, 0, 18), 1, "missing edge 0-18");
    ASSERT_EQ_INT(adj_list_has_edge(ring, 0, 19), 1, "missing edge 0-19");
    adj_list_free(ring);
    PASS();
}

/* L2: WS model generation (deterministic p=0 case) */
static void test_ws_model_p0(void) {
    TEST("ws_model_p0");
    ws_params_t params = { 20, 4, 0.0, 42 };
    ws_result_t *result = ws_generate(&params);
    ASSERT_TRUE(result != NULL, "WS generation failed");
    ASSERT_EQ_INT(result->num_rewired, 0, "rewired edges with p=0");
    ASSERT_EQ_INT(result->network->n, 20, "node count wrong");
    ASSERT_EQ_INT(result->network->m, 40, "edge count wrong at p=0");
    /* Should be pure ring lattice */
    ASSERT_EQ_INT(adj_list_has_edge(result->network, 0, 1), 1, "ring edge missing");
    ws_result_free(result);
    PASS();
}

/* L2: WS model generation (p=1 case) */
static void test_ws_model_p1(void) {
    TEST("ws_model_p1");
    ws_params_t params = { 20, 4, 1.0, 42 };
    ws_result_t *result = ws_generate(&params);
    ASSERT_TRUE(result != NULL, "WS generation p=1 failed");
    /* At p=1, most edges should be rewired */
    ASSERT_TRUE(result->actual_rewire_rate > 0.5, "too few rewired at p=1");
    ws_result_free(result);
    PASS();
}

/* L2: Local clustering coefficient computation */
static void test_local_clustering(void) {
    TEST("local_clustering");
    /* Ring lattice C(20,4) has known clustering */
    adj_list_t *ring = ring_lattice_create(20, 4);
    double c0 = local_clustering_coefficient_vertex(ring, 0);
    /* For k=4 ring: each node has 4 neighbors, among which exactly 2 edges exist
     * (between the 2 left neighbors and 2 right neighbors, but not across the vertex) */
    ASSERT_NEAR(c0, 0.5, 1e-6, "ring lattice clustering wrong");
    adj_list_free(ring);

    /* Complete graph K_5 has clustering 1.0 for all vertices */
    adj_list_t *k5 = adj_list_create(5, GRAPH_UNDIRECTED);
    for (int i = 0; i < 5; i++)
        for (int j = i+1; j < 5; j++)
            adj_list_add_edge(k5, i, j, 1.0);
    double c_k5 = local_clustering_coefficient_vertex(k5, 0);
    ASSERT_NEAR(c_k5, 1.0, 1e-6, "complete graph clustering not 1");
    adj_list_free(k5);
    PASS();
}

/* L2: Global clustering */
static void test_global_clustering(void) {
    TEST("global_clustering");
    adj_list_t *ring = ring_lattice_create(20, 4);
    double ws_mean = global_clustering_ws_mean(ring);
    ASSERT_NEAR(ws_mean, 0.5, 1e-6, "WS global clustering wrong for ring");
    double trans = global_clustering_triangle_count(ring);
    ASSERT_NEAR(trans, 0.5, 1e-6, "triangle-count clustering wrong for ring");
    adj_list_free(ring);
    PASS();
}

/* L2: Triangle counting */
static void test_triangle_counting(void) {
    TEST("triangle_counting");
    /* Triangle graph: 3 nodes, 3 edges */
    adj_list_t *tri = adj_list_create(3, GRAPH_UNDIRECTED);
    adj_list_add_edge(tri, 0, 1, 1.0);
    adj_list_add_edge(tri, 0, 2, 1.0);
    adj_list_add_edge(tri, 1, 2, 1.0);
    ASSERT_EQ_INT(count_triangles(tri), 1, "triangle count wrong");
    ASSERT_EQ_INT(count_connected_triples(tri), 3, "triple count wrong");
    adj_list_free(tri);
    PASS();
}

/* L5: Path length computation */
static void test_path_length(void) {
    TEST("path_length");
    adj_list_t *ring = ring_lattice_create(20, 4);
    path_length_stats_t *stats = compute_path_length_stats(ring);
    ASSERT_TRUE(stats != NULL, "path stats failed");
    ASSERT_TRUE(stats->characteristic_path > 0.0, "path length zero");
    ASSERT_TRUE(stats->diameter > 0, "diameter zero");
    /* For C(20,4), diameter ? 5 */
    ASSERT_TRUE(stats->diameter <= 6, "diameter too large for ring");
    path_length_stats_free(stats);
    adj_list_free(ring);
    PASS();
}

/* L4: Small-world sigma computation */
static void test_small_world_sigma(void) {
    TEST("small_world_sigma");
    ws_params_t params = { 30, 4, 0.1, 42 };
    adj_list_t *ws = ws_generate_simple(params.n, params.k, params.p, params.seed);
    ASSERT_TRUE(ws != NULL, "WS generation failed for sigma test");
    double sigma = small_world_sigma(ws, 3);
    /* At p=0.1, network should be small-world with sigma > 1 */
    ASSERT_TRUE(sigma > 0.0, "sigma computed incorrectly");
    adj_list_free(ws);
    PASS();
}

/* L5: BFS on adjacency list */
static void test_bfs(void) {
    TEST("bfs");
    adj_list_t *path = adj_list_create(5, GRAPH_UNDIRECTED);
    adj_list_add_edge(path, 0, 1, 1.0);
    adj_list_add_edge(path, 1, 2, 1.0);
    adj_list_add_edge(path, 2, 3, 1.0);
    adj_list_add_edge(path, 3, 4, 1.0);
    bfs_result_t *bfs = bfs_run_adjlist(path, 0);
    ASSERT_TRUE(bfs != NULL, "BFS failed");
    ASSERT_EQ_INT(bfs->dist[0], 0, "source distance not 0");
    ASSERT_EQ_INT(bfs->dist[4], 4, "distance to node 4 wrong");
    ASSERT_EQ_INT(bfs->visited, 5, "not all nodes visited");
    int path_len;
    int *recovered = bfs_get_path(bfs, 4, &path_len);
    ASSERT_TRUE(recovered != NULL, "path recovery failed");
    ASSERT_EQ_INT(path_len, 5, "path length wrong");
    free(recovered);
    bfs_result_free(bfs);
    adj_list_free(path);
    PASS();
}

/* L5: DFS */
static void test_dfs(void) {
    TEST("dfs");
    adj_list_t *graph = adj_list_create(4, GRAPH_UNDIRECTED);
    adj_list_add_edge(graph, 0, 1, 1.0);
    adj_list_add_edge(graph, 0, 2, 1.0);
    adj_list_add_edge(graph, 1, 3, 1.0);
    dfs_result_t *dfs = dfs_run_adjlist(graph);
    ASSERT_TRUE(dfs != NULL, "DFS failed");
    ASSERT_TRUE(dfs->time > 0, "DFS time not advanced");
    /* All nodes should be discovered */
    for (int i = 0; i < 4; i++) {
        ASSERT_TRUE(dfs->discovery[i] > 0, "node not discovered");
    }
    dfs_result_free(dfs);
    adj_list_free(graph);
    PASS();
}

/* L4: Theoretical ring lattice formulas */
static void test_theoretical_formulas(void) {
    TEST("theoretical_formulas");
    /* C(0) = 3(k-2)/(4(k-1)) for k=4: 3*2/(4*3)=6/12=0.5 */
    double c0 = ring_lattice_theoretical_clustering(100, 4);
    ASSERT_NEAR(c0, 0.5, 1e-9, "theoretical clustering wrong");
    /* C(0) for k=6: 3*4/(4*5)=12/20=0.6 */
    double c0_k6 = ring_lattice_theoretical_clustering(100, 6);
    ASSERT_NEAR(c0_k6, 0.6, 1e-9, "theoretical clustering k=6 wrong");
    PASS();
}

/* L2: Degree distribution */
static void test_degree_distribution(void) {
    TEST("degree_distribution");
    adj_list_t *ring = ring_lattice_create(10, 4);
    degree_seq_t *seq = degree_seq_from_adjlist(ring);
    ASSERT_TRUE(seq != NULL, "degree seq failed");
    ASSERT_EQ_INT(seq->min_deg, 4, "min degree wrong");
    ASSERT_EQ_INT(seq->max_deg, 4, "max degree wrong");
    ASSERT_NEAR(seq->mean_deg, 4.0, 1e-6, "mean degree wrong");
    degree_dist_t *dist = degree_dist_from_seq(seq);
    ASSERT_TRUE(dist != NULL, "degree dist failed");
    /* All nodes should have degree 4 */
    ASSERT_EQ_INT(dist->bin[4], 10, "degree distribution bin wrong");
    degree_seq_free(seq);
    degree_dist_free(dist);
    adj_list_free(ring);
    PASS();
}

/* L2: Degree assortativity */
static void test_assortativity(void) {
    TEST("assortativity");
    /* Regular graph: all degrees equal ? assortativity ? NaN or 0 */
    adj_list_t *ring = ring_lattice_create(10, 4);
    double r = degree_assortativity(ring);
    /* Regular graph: denominator ? 0 ? r defined as 0 */
    ASSERT_TRUE(fabs(r) < 1.0, "assortativity out of range");
    adj_list_free(ring);
    PASS();
}

int main(void) {
    printf("=== Small-World Watts-Strogatz Tests ===\n\n");

    test_adj_matrix_create();
    test_adj_matrix_edges();
    test_adj_list_operations();
    test_graph_conversion();
    test_ring_lattice();
    test_ws_model_p0();
    test_ws_model_p1();
    test_local_clustering();
    test_global_clustering();
    test_triangle_counting();
    test_path_length();
    test_small_world_sigma();
    test_bfs();
    test_dfs();
    test_theoretical_formulas();
    test_degree_distribution();
    test_assortativity();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
