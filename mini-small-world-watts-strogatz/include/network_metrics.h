/**
 * network_metrics.h - Network analysis metrics for small-world networks
 *
 * Comprehensive set of network metrics beyond basic clustering and path length:
 *   - Global clustering coefficient (transitivity)
 *   - Local clustering coefficient distribution
 *   - Betweenness centrality
 *   - Closeness centrality
 *   - Degree assortativity
 *   - Modularity and community detection
 *   - Network resilience measures
 *   - Spectral properties of graph Laplacian
 *
 * Knowledge coverage: L2 Core Concepts, L5 Algorithms, L8 Advanced Topics
 *
 * Reference: Newman, M.E.J. "Networks: An Introduction", Oxford (2010)
 * Reference: Boccaletti et al., "Complex networks: Structure and dynamics",
 *            Physics Reports 424, pp. 175-308 (2006)
 */

#ifndef NETWORK_METRICS_H
#define NETWORK_METRICS_H

#include "graph_core.h"
#include "small_world.h"

/* ---------------------------------------------------------------------------
 * L2: Global clustering coefficient (transitivity)
 *
 * Two definitions exist in the literature:
 *   C^(1) = (3 ? #triangles) / (#connected triples)    [Newman, 2010]
 *   C^(2) = (1/n) ? ?_i C_i                            [Watts-Strogatz]
 *
 * Both compute the tendency of nodes to form triangles,
 * but they weight nodes differently.
 * --------------------------------------------------------------------------- */

/**
 * Compute global clustering coefficient using triangle-counting method.
 * C = 3 ? N_? / N_?
 * where N_? = number of triangles, N_? = number of connected triples (paths of length 2).
 *
 * Algorithm uses node-triangle counting for undirected graphs.
 * Complexity: O(n??k??) using adjacency list.
 */
double global_clustering_triangle_count(const adj_list_t *network);

/**
 * Compute global clustering coefficient as mean of local clustering.
 * C_ws = (1/n) ? ?_i C_i
 *
 * This is the original Watts-Strogatz definition.
 * Complexity: O(n??k??).
 */
double global_clustering_ws_mean(const adj_list_t *network);

/**
 * Count the total number of triangles in an undirected graph.
 * Uses node-iterator method: for each edge (u,v), count common neighbors.
 * Complexity: O(m??k?).
 */
int count_triangles(const adj_list_t *network);

/**
 * Count the total number of connected triples (paths of length 2).
 * A connected triple centered at node v is any pair (u, w) where
 * both u and w are neighbors of v.
 * Count = ?_v C(k_v, 2) = ?_v k_v?(k_v - 1)/2.
 */
int count_connected_triples(const adj_list_t *network);

/* ---------------------------------------------------------------------------
 * L2: Centrality measures
 * --------------------------------------------------------------------------- */

/**
 * Betweenness centrality for all nodes.
 *
 * Betweenness of node v: fraction of all shortest paths that pass through v.
 *   g(v) = ?_{s?v?t} ?_{st}(v) / ?_{st}
 * where ?_{st} = total # shortest paths s?t,
 *       ?_{st}(v) = # of those that pass through v.
 *
 * Uses Brandes' algorithm (2001).
 * Complexity: O(n?m + n??log n) for weighted, O(n?m) for unweighted.
 */
double *betweenness_centrality(const adj_list_t *network);

/**
 * Closeness centrality for all nodes.
 *
 * Closeness of node v: inverse of average distance to all other nodes.
 *   C_c(v) = (n-1) / ?_{u?v} d(v, u)
 *
 * Uses BFS from each node.
 * Complexity: O(n?(n+m)).
 */
double *closeness_centrality(const adj_list_t *network);

/**
 * Eigenvector centrality (Bonacich, 1987).
 *
 * Centrality proportional to sum of neighbors' centralities:
 *   x_i = (1/?) ? ?_j A_{ij} ? x_j
 * i.e., x is the principal eigenvector of the adjacency matrix.
 *
 * Uses power iteration method.
 * Complexity: O(iterations ? n?).
 */
double *eigenvector_centrality(const adj_matrix_t *mat, int max_iter, double tol);

/**
 * PageRank centrality (Brin & Page, 1998).
 *
 * PR(v) = (1-d)/n + d ? ?_{u?v} PR(u)/outdeg(u)
 * with damping factor d (typically 0.85).
 *
 * Complexity: O(iterations ? m).
 */
double *pagerank(const adj_list_t *network, double damping, int max_iter, double tol);

/* ---------------------------------------------------------------------------
 * L2: Degree assortativity
 * --------------------------------------------------------------------------- */

/**
 * Compute degree assortativity coefficient (Newman, 2002).
 *
 * Pearson correlation of degrees at either end of an edge.
 * r ? [-1, 1]:
 *   r > 0: assortative (hubs connect to hubs)
 *   r < 0: disassortative (hubs connect to low-degree nodes)
 *   r ? 0: neutral
 *
 * Formula: r = (?_e k_u?k_v - (?_e ?(k_u+k_v))?/m) /
 *               (?_e ?(k_u?+k_v?) - (?_e ?(k_u+k_v))?/m)
 *
 * Complexity: O(m).
 */
double degree_assortativity(const adj_list_t *network);

/* ---------------------------------------------------------------------------
 * L8: Community detection ? Girvan-Newman edge betweenness
 * --------------------------------------------------------------------------- */

/**
 * Community detection result structure.
 */
typedef struct {
    int     n;                   /**< Number of vertices               */
    int     n_communities;       /**< Number of detected communities   */
    int    *membership;          /**< membership[i] = community ID     */
    int    *community_sizes;     /**< Size of each community           */
    double  modularity;          /**< Modularity Q of the partition    */
} community_result_t;

/**
 * Girvan-Newman divisive community detection algorithm (2002).
 *
 * Iteratively removes edges with highest betweenness centrality,
 * revealing community structure.
 *
 * L8: Advanced topic ? Girvan-Newman algorithm.
 *
 * Complexity: O(m??n) for full hierarchy, or O(k?m?n) for k removals.
 */
community_result_t *girvan_newman_communities(const adj_list_t *network, int target_k);

/** Free community detection result. */
void community_result_free(community_result_t *result);

/**
 * Compute modularity Q of a given partition (Newman & Girvan, 2004).
 *
 * Q = (1/2m) ? ?_{ij} [A_{ij} - k_i?k_j/(2m)] ? ?(c_i, c_j)
 *
 * Measures quality of community assignment.
 * Q > 0.3 indicates significant community structure.
 */
double compute_modularity(const adj_list_t *network, const int *membership, int n_communities);

/* ---------------------------------------------------------------------------
 * L8: Network resilience and robustness
 * --------------------------------------------------------------------------- */

/**
 * Simulate random failure: remove a fraction f of nodes uniformly at random.
 * Returns the size of the largest connected component after removal.
 * Complexity: O(n + m).
 */
int random_failure_resilience(const adj_list_t *network, double f, int seed);

/**
 * Simulate targeted attack: remove the top fraction f of nodes by degree.
 * Returns the size of the largest connected component after removal.
 * Complexity: O(n log n + m).
 */
int targeted_attack_resilience(const adj_list_t *network, double f);

/**
 * Compute the percolation threshold under random removal.
 * Uses binary search to find f_c where giant component disappears.
 */
double percolation_threshold_random(const adj_list_t *network, double tol);

/* ---------------------------------------------------------------------------
 * L8: Spectral graph properties for small-world detection
 * --------------------------------------------------------------------------- */

/**
 * Compute the spectral gap of the normalized Laplacian.
 *
 * L_norm = I - D^{-1/2}?A?D^{-1/2}
 * Spectral gap = ?_2 - ?_1 = ?_2 (since ?_1 = 0).
 *
 * Small spectral gap indicates strong community structure.
 * Large spectral gap indicates good expansion (random-like).
 *
 * Uses power iteration with deflation.
 * Complexity: O(iter ? n?).
 */
double laplacian_spectral_gap(const adj_matrix_t *mat, int max_iter, double tol);

/**
 * Compute the algebraic connectivity (Fiedler eigenvalue).
 * This is ?_2 of the unnormalized Laplacian L = D - A.
 * Higher values indicate better connectivity.
 */
double algebraic_connectivity(const adj_matrix_t *mat, int max_iter, double tol);

/**
 * Compute all eigenvalues of the adjacency matrix (real symmetric).
 * Uses QR algorithm for small matrices (n ? 500).
 * Returns sorted eigenvalues.
 */
double *adjacency_spectrum(const adj_matrix_t *mat);

/* ---------------------------------------------------------------------------
 * L5: Rich-club coefficient
 * --------------------------------------------------------------------------- */

/**
 * Compute the rich-club coefficient ?(k) for nodes with degree > k.
 *
 * ?(k) = 2?E_{>k} / (N_{>k}?(N_{>k} - 1))
 *
 * Measures how densely connected the high-degree nodes are.
 */
double rich_club_coefficient(const adj_list_t *network, int k);

/**
 * Compute normalized rich-club coefficient ?_norm(k) = ?(k) / ?_rand(k).
 * Uses an ensemble of random graphs for normalization.
 */
double rich_club_normalized(const adj_list_t *network, int k, int n_random);

#endif /* NETWORK_METRICS_H */
