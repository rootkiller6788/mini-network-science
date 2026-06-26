/**
 * @file percolation_algorithms.h
 * @brief Core percolation simulation algorithms
 *
 * Implements the fundamental algorithms for simulating percolation
 * processes on networks. Includes the Hoshen-Kopelman cluster
 * labeling algorithm, Newman-Ziff fast percolation algorithm,
 * and Monte Carlo percolation simulation.
 *
 * References:
 * - Hoshen & Kopelman (1976) "Percolation and cluster distribution"
 * - Newman & Ziff (2000) "Efficient Monte Carlo Algorithm for Percolation"
 * - Newman & Ziff (2001) "Fast Monte Carlo Algorithm for Site/Bond Percolation"
 *
 * Level: L5 (Algorithms/Methods)
 */

#ifndef PERCOLATION_ALGORITHMS_H
#define PERCOLATION_ALGORITHMS_H

#include "percolation_core.h"
#include "network_model.h"

/* ---------------------------------------------------------------------------
 * Core percolation simulation
 * ------------------------------------------------------------------------- */

/**
 * Simulate site percolation: occupy each node independently with
 * probability p, then find connected clusters of occupied nodes.
 *
 * Implements the Hoshen-Kopelman algorithm for cluster labeling.
 * Complexity: O(N + E * alpha(N)) where alpha is inverse Ackermann.
 *
 * @param net     Input network graph
 * @param p       Occupation probability (0 <= p <= 1)
 * @param config  Output: filled percolation configuration (caller allocates)
 */
void percolation_simulate_site(
    const network_graph_t *net,
    double p,
    percolation_config_t *config,
    unsigned int seed);

/**
 * Simulate bond percolation: each edge is present independently with
 * probability p, then find connected clusters.
 *
 * Complexity: O(N + E * alpha(N)).
 */
void percolation_simulate_bond(
    const network_graph_t *net,
    double p,
    percolation_config_t *config,
    unsigned int seed);

/**
 * Run the full Newman-Ziff algorithm: add nodes/edges one at a time
 * and update cluster statistics incrementally.
 *
 * This is the fastest known algorithm for computing the entire
 * percolation curve in one pass. It adds nodes (site percolation)
 * in random order and uses union-find to merge clusters.
 *
 * Complexity: O(N + E * alpha(N)) for the entire curve.
 *
 * @param net      Input network
 * @param n_points Number of sampling points along p in [0,1]
 * @param p_values Output: array[n_points] of p values sampled
 * @param S_values Output: array[n_points] of giant component fractions
 * @param seed     RNG seed
 */
void percolation_newman_ziff_curve(
    const network_graph_t *net,
    int n_points,
    double *p_values,
    double *S_values,
    unsigned int seed);

/**
 * Compute cluster statistics from a percolation configuration.
 * Identifies all clusters, their sizes, and the giant component.
 * Uses BFS/DFS from each unvisited occupied node.
 *
 * Complexity: O(N + E).
 */
void percolation_compute_statistics(percolation_config_t *config);

/**
 * Initialize a percolation configuration for a given network.
 * Allocates internal arrays. Call percolation_config_destroy() to free.
 */
void percolation_config_init(percolation_config_t *config,
                              const network_graph_t *net,
                              percolation_type_t type,
                              double p);

/**
 * Free all memory associated with a percolation configuration.
 */
void percolation_config_destroy(percolation_config_t *config);

/* ---------------------------------------------------------------------------
 * Cluster labeling (Hoshen-Kopelman / Union-Find)
 * ------------------------------------------------------------------------- */

/**
 * Union-Find (Disjoint Set Union) data structure for efficient
 * cluster merging during percolation.
 */
typedef struct {
    int    *parent;    /**< Parent array for union-find                   */
    int    *size;      /**< Size of each component (only valid for roots) */
    int     n;         /**< Number of elements                           */
    int     n_sets;    /**< Current number of disjoint sets              */
} union_find_t;

/**
 * Initialize a union-find structure with n isolated elements.
 * Complexity: O(n).
 */
void union_find_init(union_find_t *uf, int n);

/**
 * Find the root representative of element x with path compression.
 * Complexity: O(alpha(n)) amortized.
 */
int union_find_find(union_find_t *uf, int x);

/**
 * Merge the sets containing x and y. Returns the root of the merged set.
 * Uses union by size heuristic.
 * Complexity: O(alpha(n)) amortized.
 */
int union_find_union(union_find_t *uf, int x, int y);

/**
 * Get the size of the component containing element x.
 * Complexity: O(alpha(n)) amortized.
 */
int union_find_component_size(union_find_t *uf, int x);

/**
 * Free the union-find structure.
 */
void union_find_destroy(union_find_t *uf);

/**
 * Cluster all nodes using a BFS approach on the occupied subgraph.
 * Assigns cluster_id[i] for each occupied node.
 * Complexity: O(N + E).
 *
 * @param config    Percolation configuration with node_states set
 * @param adj       Edge list as flat arrays: edges[2*i], edges[2*i+1]
 * @param n_edges   Number of edges in the flat array
 */
void percolation_cluster_bfs(
    percolation_config_t *config,
    const int *edges,
    int n_edges);

/**
 * Cluster using union-find (typically faster than BFS for sparse graphs).
 * Complexity: O(N + E * alpha(N)).
 */
void percolation_cluster_unionfind(
    percolation_config_t *config,
    const int *edges,
    int n_edges);

/* ---------------------------------------------------------------------------
 * Monte Carlo ensemble averaging
 * ------------------------------------------------------------------------- */

/**
 * Run multiple independent percolation simulations and average the results.
 *
 * @param net         Input network
 * @param p           Occupation probability
 * @param n_trials    Number of independent Monte Carlo trials
 * @param mean_S      Output: mean giant component fraction
 * @param std_S       Output: standard deviation of S
 * @param mean_chi    Output: mean susceptibility
 * @param seed        RNG seed (incremented internally per trial)
 */
void percolation_monte_carlo(
    const network_graph_t *net,
    double p,
    int n_trials,
    double *mean_S,
    double *std_S,
    double *mean_chi,
    unsigned int seed);

#endif /* PERCOLATION_ALGORITHMS_H */
