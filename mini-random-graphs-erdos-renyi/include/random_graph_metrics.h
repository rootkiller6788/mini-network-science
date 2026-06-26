/**
 * @file random_graph_metrics.h
 * @brief Random Graph Metrics ? Clustering, Path Length, Spectral Properties
 *
 * This header provides the API for computing key graph-theoretic metrics
 * that characterize the structure of Erd?s?R?nyi random graphs:
 * clustering coefficients (local, global), shortest path statistics,
 * graph spectrum, and small-world property verification.
 *
 * Reference: Watts & Strogatz, "Collective dynamics of 'small-world' networks" (1998)
 * Reference: Newman, "Networks" (2018), Chapters 6?8
 * Reference: Chung & Lu, "Complex Graphs and Networks" (2006)
 * Reference: Bollob?s, "Modern Graph Theory" (1998), Chapter XIII
 *
 * Knowledge Coverage:
 *  L2 Core Concepts: clustering, small-world property, diameter scaling
 *  L3 Mathematical Structures: Laplacian spectrum, algebraic connectivity
 *  L5 Algorithms: Floyd-Warshall, Dijkstra, clustering computation
 */

#ifndef RANDOM_GRAPH_METRICS_H
#define RANDOM_GRAPH_METRICS_H

#include "erdos_renyi.h"

/*
 * ==========================================================================
 * Clustering Coefficients
 * ==========================================================================
 */

/**
 * Compute all clustering coefficients.
 *
 * Three definitions:
 *  1. Local clustering C_i = 2?T_i / (k_i?(k_i-1)), where T_i is
 *     the number of triangles through vertex i.
 *  2. Average local: ?C?  = (1/n) ?_i C_i
 *  3. Global (transitivity): C = 3?#triangles / #triples
 *
 * For G(n,p): E[C_global] = E[C_avg] = p (since edges are independent).
 * Real social networks have C >> p ? this discrepancy drives the
 * development of small-world and scale-free models.
 *
 * @param g        Graph.
 * @param coeff    Pre-allocated struct (or NULL to allocate).
 * @return         Clustering coefficients (caller frees via cluster_free).
 */
clustering_coeff_t *er_clustering_coefficient(const erdos_renyi_graph_t *g,
                                               clustering_coeff_t *coeff);

/**
 * Free a clustering_coeff_t structure.
 */
void cluster_free(clustering_coeff_t *coeff);

/**
 * Compute only the global (transitivity) clustering coefficient.
 * Faster than computing full local clustering ? O(n^2) vs O(n^3).
 */
double er_global_clustering(const erdos_renyi_graph_t *g);

/**
 * Compute the local clustering coefficient for a single vertex.
 *
 * C_i = 2?T_i / (k_i?(k_i-1))
 * where T_i counts triangles through vertex i.
 *
 * If k_i < 2, C_i is defined as 0 (no possible triangles).
 */
double er_local_clustering_vertex(const erdos_renyi_graph_t *g, int vertex);

/**
 * Print clustering coefficient statistics.
 */
void er_print_clustering(const clustering_coeff_t *coeff);

/*
 * ==========================================================================
 * Shortest Paths and Diameter
 * ==========================================================================
 */

/**
 * Compute all-pairs shortest paths using Floyd-Warshall algorithm.
 *
 * For dense graphs (ER with high p), O(n?) Floyd-Warshall is
 * appropriate since m = ?(n?) makes Dijkstra-from-each-vertex also O(n?).
 *
 * The diameter is the maximum shortest-path distance between any
 * two vertices in the same component.
 *
 * For G(n,p) in the connected regime (p > log n / n):
 *   diameter ? log n / log(np)   (small-world property).
 *
 * @param g        Graph.
 * @param pl       Pre-allocated path_length_t (or NULL to allocate).
 * @return         Path length statistics (caller frees via pathlen_free).
 */
path_length_t *er_path_lengths(const erdos_renyi_graph_t *g, path_length_t *pl);

/**
 * Free a path_length_t structure.
 */
void pathlen_free(path_length_t *pl);

/**
 * Compute shortest path distances from a single source using
 * Dijkstra's algorithm with a binary heap.
 *
 * For unweighted graphs (ER edges all weight 1), BFS is O(n+m) and
 * preferred. This function handles generic non-negative edge weights.
 *
 * @param g           Graph.
 * @param source      Source vertex.
 * @param dist        Output: distance array (length n, callers allocate).
 *                    dist[i] = INT_MAX if i is unreachable from source.
 *
 * Complexity: O((n+m) log n) with binary heap.
 */
void er_dijkstra(const erdos_renyi_graph_t *g, int source, int *dist);

/**
 * Compute the eccentricity of each vertex (max distance to any
 * other reachable vertex).
 *
 * For a connected graph, the radius = min_i ecc(i) and
 * diameter = max_i ecc(i).
 *
 * @param g            Graph.
 * @return             Array of length n with eccentricities (caller frees).
 */
int *er_eccentricities(const erdos_renyi_graph_t *g);

/**
 * Verify the small-world property by checking whether the average
 * shortest path length scales as O(log n).
 *
 * A graph is small-world if L ? log n (where L is average path length).
 * For G(n,p) with p > (log n)/n, this holds a.a.s.
 *
 * @param g        Graph.
 * @return         true if the graph exhibits the small-world property.
 */
bool er_is_small_world(const erdos_renyi_graph_t *g);

/*
 * ==========================================================================
 * Spectral Graph Properties
 * ==========================================================================
 */

/**
 * Compute the adjacency matrix spectrum via QR iteration.
 *
 * The eigenvalues ?? ? ?? ? ... ? ?_n of the adjacency matrix provide
 * crucial structural information. For G(n,p), the semi-circle law
 * (Wigner, 1955) governs the bulk spectrum.
 *
 * @param g              Graph.
 * @param eigenvalues    Output: array of n eigenvalues (caller frees).
 * @param eigenvectors   Output: n?n matrix, eigenvectors[i] is the ith
 *                       eigenvector (column vector). NULL if not needed.
 * @return               0 on success, -1 on failure.
 *
 * Complexity: O(n?) ? Householder reduction + QR iteration.
 */
int er_adjacency_spectrum(const erdos_renyi_graph_t *g,
                          double **eigenvalues, double ***eigenvectors);

/**
 * Compute the Laplacian matrix L = D - A.
 *
 * @param g        Graph.
 * @return         n?n Laplacian matrix (caller frees each row and the array).
 */
double **er_laplacian_matrix(const erdos_renyi_graph_t *g);

/**
 * Compute algebraic connectivity ? the second smallest eigenvalue ??
 * of the Laplacian matrix (Fiedler, 1973).
 *
 * ?? = 0 iff the graph is disconnected.
 * ?? > 0 measures how "well-connected" the graph is (larger = more robust).
 * For G(n,p) in the connected regime, ?? ? np with high probability.
 *
 * @param g        Graph.
 * @return         Algebraic connectivity ??.
 */
double er_algebraic_connectivity(const erdos_renyi_graph_t *g);

/**
 * Compute the spectral radius (largest eigenvalue of adjacency matrix).
 *
 * For ER graphs with mean degree ? = np:
 *   ?(A) ? ? + 1 (with high probability for large n).
 * The largest eigenvalue is well-separated from the bulk.
 *
 * @return Spectral radius.
 */
double er_spectral_radius(const erdos_renyi_graph_t *g);

/*
 * ==========================================================================
 * Motif Counting
 * ==========================================================================
 */

/**
 * Count the number of k-cycles for k=3,4,5 in the graph.
 *
 * In G(n,p), expected counts are:
 *   E[C?] = C(n,3)?p?  (triangles)
 *   E[C?] = C(n,4)?3?p??(1-p)?  (4-cycles)
 *
 * @param g        Graph.
 * @param cycles   Output: cycles[3], cycles[4], cycles[5] (array of length 6,
 *                 index 0,1,2 unused). Caller allocates.
 *
 * Complexity: O(n?) for triangles, O(n?) for 4-cycles, O(n?) for 5-cycles.
 */
void er_count_cycles(const erdos_renyi_graph_t *g, long long cycles[6]);

#endif /* RANDOM_GRAPH_METRICS_H */
