/**
 * @file network_model.h
 * @brief Network model generation and manipulation API
 *
 * Provides APIs for creating, destroying, and manipulating network
 * graph structures. Supports multiple network models needed for
 * percolation and robustness studies.
 *
 * Models supported:
 * - Erdos-Renyi G(N,p) random graph
 * - Configuration model (arbitrary degree sequence)
 * - Scale-free network (Barabasi-Albert preferential attachment)
 * - Square lattice (for classical percolation)
 * - Random regular graph
 *
 * References:
 * - Erdos & Renyi (1959) "On Random Graphs I"
 * - Molloy & Reed (1995) "A Critical Point for Random Graphs"
 * - Barabasi & Albert (1999) "Emergence of Scaling in Random Networks"
 *
 * Level: L3 (Mathematical Structures) + L5 (Algorithms)
 */

#ifndef NETWORK_MODEL_H
#define NETWORK_MODEL_H

#include "percolation_core.h"

/* ---------------------------------------------------------------------------
 * Network creation and destruction
 * ------------------------------------------------------------------------- */

/**
 * Allocate an empty network graph with n_nodes nodes and no edges.
 * This is a low-level constructor used internally and by subgraph routines.
 */
network_graph_t* network_alloc(int n_nodes);

/**
 * Create an Erdos-Renyi G(N, p) random graph.
 * Each of the N(N-1)/2 possible edges is present with probability p.
 * Complexity: O(N^2) time, O(N + E) space.
 */
network_graph_t* network_create_erdos_renyi(int n_nodes, double p, unsigned int seed);

/**
 * Create a network from a given degree sequence using the configuration
 * model (Molloy-Reed). The degree sequence must be graphical.
 * Complexity: O(N * sum(k_i)) worst case, O(E) typical.
 */
network_graph_t* network_create_configuration_model(const int *degree_seq, int n_nodes, unsigned int seed);

/**
 * Create a Barabasi-Albert scale-free network with preferential attachment.
 * Starts with m0 nodes, adds N-m0 nodes each attaching m edges.
 * Complexity: O(N * m) time, O(N * m) space.
 * Result: degree distribution P(k) ~ k^(-3) for large k.
 */
network_graph_t* network_create_barabasi_albert(int n_nodes, int m0, int m, unsigned int seed);

/**
 * Create a 2D square lattice of size L x L with periodic boundary conditions.
 * Each node connects to its 4 nearest neighbors.
 * Complexity: O(L^2) time and space.
 */
network_graph_t* network_create_square_lattice(int L, unsigned int seed);

/**
 * Create a random regular graph where every node has exactly degree d.
 * Uses the pairing model with re-trials to avoid self-loops and multi-edges.
 * Complexity: O(N * d) expected time.
 */
network_graph_t* network_create_random_regular(int n_nodes, int d, unsigned int seed);

/**
 * Destroy a network graph and free all associated memory.
 */
void network_destroy(network_graph_t *net);

/* ---------------------------------------------------------------------------
 * Network query operations
 * ------------------------------------------------------------------------- */

/**
 * Compute the degree distribution of a network.
 * The caller must free the returned struct with degree_dist_destroy().
 */
degree_distribution_t* network_degree_distribution(const network_graph_t *net);

/**
 * Compute the Molloy-Reed parameter kappa = <k^2>/<k>.
 * If kappa > 2, the network is above the percolation threshold (has giant
 * component) with high probability for random graphs.
 */
double network_molloy_reed_kappa(const network_graph_t *net);

/**
 * Compute the fraction of nodes in the largest connected component.
 * Uses BFS. Complexity: O(N + E).
 */
double network_giant_component_fraction(const network_graph_t *net);

/**
 * Check if the network is connected (single component).
 * Complexity: O(N + E).
 */
bool network_is_connected(const network_graph_t *net);

/**
 * Get the number of connected components in the network.
 * Complexity: O(N + E).
 */
int network_count_components(const network_graph_t *net);

/* ---------------------------------------------------------------------------
 * Network manipulation
 * ------------------------------------------------------------------------- */

/**
 * Remove a fraction f of nodes according to the specified strategy.
 * Returns the number of nodes actually removed.
 * For FAILURE_TARGETED_DEGREE, nodes are sorted by degree descending.
 * For FAILURE_RANDOM, nodes are selected uniformly at random.
 * Complexity: O(N log N) for targeted, O(N) for random.
 */
int network_remove_nodes(network_graph_t *net, double f, failure_strategy_t strategy, unsigned int seed);

/**
 * Remove specified individual nodes by index. Returns number removed.
 * Complexity: O(sum(degree of removed nodes)).
 */
int network_remove_specific_nodes(network_graph_t *net, const int *node_indices, int n_remove);

/**
 * Deep copy a network graph. Returns a newly allocated copy.
 * Complexity: O(N + E).
 */
network_graph_t* network_clone(const network_graph_t *net);

/* ---------------------------------------------------------------------------
 * Degree distribution utilities
 * ------------------------------------------------------------------------- */

/**
 * Destroy a degree distribution and free memory.
 */
void degree_dist_destroy(degree_distribution_t *dd);

/**
 * Compute Poisson degree distribution P(k) = lambda^k e^{-lambda} / k!
 * for theoretical comparison with Erdos-Renyi graphs where lambda = <k>.
 * Caller must free pk with free().
 */
double* degree_dist_poisson(int max_k, double lambda);

/**
 * Compute power-law degree distribution P(k) ~ k^{-gamma} for k >= k_min.
 * Normalized so sum_{k_min}^{max_k} P(k) = 1.
 * Caller must free returned array with free().
 */
double* degree_dist_power_law(int k_min, int max_k, double gamma);

/**
 * Compute exponential degree distribution P(k) ~ e^{-k/kappa}.
 * Caller must free returned array with free().
 */
double* degree_dist_exponential(int max_k, double kappa);

#endif /* NETWORK_MODEL_H */
