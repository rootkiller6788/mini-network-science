/**
 * @file network_metrics.h
 * @brief Network measurement metrics for scale-free networks.
 *
 * Computes structural properties that characterize scale-free networks:
 * clustering coefficient, average path length, diameter, betweenness
 * centrality, connected components, and percolation/robustness analysis.
 *
 * Key properties of BA scale-free networks:
 *   - Clustering   C ~ N^(-0.75)  (vanishes in thermodynamic limit)
 *   - Diameter      d ~ ln N / ln ln N  (ultra-small world for m >= 2)
 *   - Average path  l ~ ln N / ln ln N
 *   - Robust to random failure but fragile to targeted attack
 *
 * Reference:
 *   Albert, R., Jeong, H., & Barabási, A.-L. (2000). "Error and attack
 *   tolerance of complex networks." Nature, 406(6794), 378-382.
 *   Cohen, R., & Havlin, S. (2003). "Scale-free networks are ultrasmall."
 *   Physical Review Letters, 90(5), 058701.
 *
 * Curriculum mapping:
 *   ETH 263-4650 - Advanced Complexity (graph algorithms)
 *   CMU 15-855 - Graduate Complexity (network structure)
 *   Oxford - Advanced Complexity Theory (random graphs)
 */

#ifndef NETWORK_METRICS_H
#define NETWORK_METRICS_H

#include "scale_free.h"

/* ---------------------------------------------------------------------------
 * L1: Definitions — Clustering Metrics
 * -------------------------------------------------------------------------*/

/**
 * @brief Local clustering coefficient C_i for a single node.
 *
 * Definition:
 *   C_i = 2 * E_i / (k_i * (k_i - 1))
 * where E_i is the number of edges among neighbors of node i,
 * and k_i is the degree of node i.
 *
 * For k_i < 2, C_i is defined as 0.
 *
 * Complexity: O(k_i^2) with adjacency-list scanning.
 *
 * @param g  graph
 * @param i  node id
 * @return C_i in [0, 1]
 */
double nm_local_clustering_coefficient(const sf_graph_t *g, int32_t i);

/**
 * @brief Global (average) clustering coefficient.
 *
 * C = (1/N) * sum_i C_i    (Watts & Strogatz definition)
 *
 * Also computes the transitivity-based definition:
 * C_trans = 3 * (# triangles) / (# connected triples)
 *
 * @param g         graph
 * @param c_trans   output: transitivity-based clustering (can be NULL)
 * @return average clustering coefficient
 */
double nm_global_clustering(const sf_graph_t *g, double *c_trans);

/* ---------------------------------------------------------------------------
 * L1: Definitions — Path-Based Metrics
 * -------------------------------------------------------------------------*/

/**
 * @brief Compute the shortest-path distance between two nodes (BFS).
 *
 * @param g  graph
 * @param s  source node
 * @param t  target node
 * @return shortest path length, or -1 if no path exists
 */
int32_t nm_shortest_path(const sf_graph_t *g, int32_t s, int32_t t);

/**
 * @brief Compute all-pairs shortest paths and return the average
 * path length L.
 *
 * Uses BFS from each node (unweighted graph). For large N, uses a
 * random sample of source nodes.
 *
 * @param g             graph
 * @param n_samples     number of random source nodes (0 = all nodes)
 * @param diameter_out  output: graph diameter (longest shortest path, can be NULL)
 * @return average path length L
 */
double nm_average_path_length(const sf_graph_t *g, int32_t n_samples,
                              int32_t *diameter_out);

/**
 * @brief Estimate the network diameter by sampling BFS from high-degree
 * nodes (which are more likely to yield maximal distances).
 *
 * @param g  graph
 * @param n_top_degree  number of top-degree nodes to use as sources
 * @return estimated diameter
 */
int32_t nm_estimate_diameter(const sf_graph_t *g, int32_t n_top_degree);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Centrality Measures
 * -------------------------------------------------------------------------*/

/**
 * @brief Compute betweenness centrality for all nodes using Brandes' algorithm.
 *
 * Betweenness centrality of node v:
 *   C_B(v) = sum_{s!=v!=t} (sigma_{st}(v) / sigma_{st})
 * where sigma_{st} is the number of shortest paths from s to t, and
 * sigma_{st}(v) is the number of those paths passing through v.
 *
 * Reference: Brandes, U. (2001). "A faster algorithm for betweenness
 * centrality." Journal of Mathematical Sociology, 25(2), 163-177.
 *
 * Complexity: O(N * M) for unweighted graphs, O(N * M + N^2 log N) for weighted.
 *
 * @param g   graph
 * @param cb  output array of size g->num_nodes (caller-allocated)
 * @return 0 on success
 */
int32_t nm_betweenness_centrality(const sf_graph_t *g, double *cb);

/**
 * @brief Compute degree centrality (normalized).
 * C_D(v) = k_v / (N - 1)
 *
 * @param g  graph
 * @param cd output array of size g->num_nodes (caller-allocated)
 */
void nm_degree_centrality(const sf_graph_t *g, double *cd);

/**
 * @brief Compute PageRank using power iteration.
 *
 * PageRank vector r satisfies:
 *   r = (1 - damping) / N + damping * A^T * D^(-1) * r
 * where A is the adjacency matrix and D is the degree matrix.
 *
 * Reference: Page, L., Brin, S., Motwani, R., & Winograd, T. (1999).
 *   "The PageRank citation ranking."
 *
 * @param g           graph
 * @param damping      damping factor (typically 0.85)
 * @param tol         convergence tolerance
 * @param max_iters   maximum iterations
 * @param pr          output array of size g->num_nodes
 * @return number of iterations performed
 */
int32_t nm_pagerank(const sf_graph_t *g, double damping, double tol,
                    int32_t max_iters, double *pr);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Component Structure
 * -------------------------------------------------------------------------*/

/**
 * @brief Find connected components using BFS/DFS.
 *
 * Assigns a component_id to each node (stored in sf_node_t.component_id).
 *
 * @param g  graph (node component_id fields are updated in-place)
 * @return number of connected components
 */
int32_t nm_connected_components(sf_graph_t *g);

/**
 * @brief Find the giant (largest) connected component and return its size.
 *
 * @param g  graph
 * @return size of the giant component in number of nodes
 */
int32_t nm_giant_component_size(sf_graph_t *g);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Robustness / Percolation Analysis
 * -------------------------------------------------------------------------*/

/**
 * @brief Simulate random node removal and track giant component size.
 *
 * Removes a fraction f of nodes uniformly at random (in steps of f_step),
 * and records the relative giant component size S(f) = N_gcc(f) / N.
 *
 * For scale-free networks with gamma = 3:
 *   - Random removal: no percolation threshold (f_c → 1 for N → ∞)
 *   - Targeted removal: f_c ≪ 1
 *
 * @param g             original graph
 * @param f_step        removal fraction step (e.g., 0.01)
 * @param S_out         output array of relative giant component sizes
 * @param f_out         output array of removal fractions
 * @param n_steps_out   output: number of steps computed
 * @return 0 on success
 */
int32_t nm_random_removal(const sf_graph_t *g, double f_step,
                          double **S_out, double **f_out, int32_t *n_steps_out);

/**
 * @brief Simulate targeted node removal (highest degree first) and track
 * giant component size.
 *
 * @param g             original graph
 * @param f_step        removal fraction step
 * @param S_out         output array of relative giant component sizes
 * @param f_out         output array of removal fractions
 * @param n_steps_out   output: number of steps computed
 * @return 0 on success
 */
int32_t nm_targeted_removal(const sf_graph_t *g, double f_step,
                            double **S_out, double **f_out, int32_t *n_steps_out);

/**
 * @brief Compute theoretical percolation threshold for a given network.
 *
 * For configuration model with degree distribution P(k):
 *   p_c = <k> / (<k^2> - <k>)
 * If <k^2> diverges (gamma <= 3), then p_c = 0.
 *
 * @param g  graph
 * @return percolation threshold p_c in (0, 1], or 0 if divergence
 */
double nm_percolation_threshold(const sf_graph_t *g);

/**
 * @brief Compute the critical fraction f_c such that the giant component
 * vanishes. Uses interpolation from removal simulation data.
 *
 * @param S         giant component sizes
 * @param f         removal fractions
 * @param n_steps   number of data points
 * @return f_c where S drops below 0.01, or 1.0 if never drops
 */
double nm_critical_fraction(const double *S, const double *f, int32_t n_steps);

/**
 * @brief Compute assortativity coefficient (degree-degree correlation).
 *
 * Assortativity r measures whether high-degree nodes tend to connect
 * to other high-degree nodes (r > 0) or to low-degree nodes (r < 0).
 * BA networks are asymptotically neutral (r → 0).
 *
 * Formula from Newman (2002):
 *   r = (sum_e jk - M^{-1} sum_e (j+k)^2/4) /
 *       (sum_e (j^2 + k^2)/2 - M^{-1} sum_e (j+k)^2/4)
 * where j, k are degrees of endpoints of edge e.
 *
 * Complexity: O(M).
 *
 * @param g  graph
 * @return assortativity coefficient r in [-1, 1]
 */
double nm_assortativity(const sf_graph_t *g);

/**
 * @brief Compute the network's degree-degree correlation matrix.
 *
 * E_{jk} = probability that a randomly chosen edge connects nodes
 * of degrees j and k. Output is a square matrix of size (max_degree+1)^2.
 *
 * @param g     graph
 * @param ddc   output flat array of size (max_degree+1) * (max_degree+1)
 * @param size  output: side length of the matrix
 * @return 0 on success
 */
int32_t nm_degree_degree_correlation(const sf_graph_t *g, double **ddc,
                                     int32_t *size);

#endif /* NETWORK_METRICS_H */
