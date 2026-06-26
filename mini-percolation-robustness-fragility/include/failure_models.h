/**
 * @file failure_models.h
 * @brief Failure and attack models for network robustness analysis
 *
 * Implements various failure propagation models used in the study of
 * network fragility, including the Motter-Lai cascading overload model,
 * the threshold model of social contagion, and interdependent network
 * failure propagation.
 *
 * References:
 * - Motter & Lai (2002) "Cascade-based attacks on complex networks"
 * - Buldyrev et al. (2010) "Catastrophic cascade of failures in
 *   interdependent networks"
 * - Watts (2002) "A simple model of global cascades on random networks"
 * - Crucitti et al. (2004) "Model for cascading failures in complex networks"
 *
 * Level: L2 (Core Concepts) + L5 (Algorithms)
 */

#ifndef FAILURE_MODELS_H
#define FAILURE_MODELS_H

#include "percolation_core.h"
#include "network_model.h"

/* ---------------------------------------------------------------------------
 * Motter-Lai cascading overload model
 * ------------------------------------------------------------------------- */

/**
 * Initialize the Motter-Lai load-capacity model on a network.
 *
 * Initial load L_i(0) = node betweenness centrality (number of shortest
 * paths passing through node i).
 * Capacity C_i = (1 + alpha) * L_i(0), where alpha >= 0 is the tolerance.
 *
 * When a node fails, its load is redistributed along shortest paths,
 * potentially overloading other nodes and triggering a cascade.
 *
 * Complexity: O(N * E) for initial load computation (Brandes algorithm).
 */
void failure_motter_lai_init(const network_graph_t *net, double alpha, cascade_state_t *state);

/**
 * Trigger a cascading failure by removing specified seed nodes.
 * The cascade propagates iteratively:
 *   1. Remove seed nodes
 *   2. Recompute shortest-path betweenness loads
 *   3. Any node with L_i > C_i fails
 *   4. Repeat until no new failures
 *
 * Returns the total number of failed nodes (including seeds).
 * Complexity: O(steps * N * E) worst case.
 */
int failure_motter_lai_trigger(
    const network_graph_t *net,
    cascade_state_t *state,
    const int *seed_nodes,
    int n_seeds);

/**
 * Run a single cascade step: recompute loads and identify overloaded nodes.
 * Returns the number of newly failed nodes in this step.
 * Complexity: O(N * E) per step.
 */
int failure_motter_lai_step(network_graph_t *net, cascade_state_t *state);

/**
 * Free memory associated with a cascade state.
 */
void failure_cascade_state_destroy(cascade_state_t *state);

/* ---------------------------------------------------------------------------
 * Threshold failure model (Watts 2002)
 * ------------------------------------------------------------------------- */

/**
 * Simulate the Watts threshold model of cascading failures.
 *
 * Each node i has a threshold phi_i in [0, 1]. A node fails if the
 * fraction of its failed neighbors exceeds phi_i.
 *
 * Typical thresholds: phi_i = 1/k_i for degree-dependent thresholds,
 * or phi_i = phi uniform for all nodes.
 *
 * @param net          Input network
 * @param thresholds   Array[n_nodes] of threshold values
 * @param seed_nodes   Array of initially failed node indices
 * @param n_seeds      Number of seed failures
 * @param failed       Output: array[n_nodes], 1 if node failed, 0 otherwise
 * @return             Total number of failed nodes after cascade
 *
 * Complexity: O(N + E * steps) worst case.
 */
int failure_watts_threshold(
    const network_graph_t *net,
    const double *thresholds,
    const int *seed_nodes,
    int n_seeds,
    int *failed);

/**
 * Generate uniform random thresholds in [0, 1] for all nodes.
 * Caller must free the returned array.
 */
double* failure_generate_uniform_thresholds(int n_nodes, unsigned int seed);

/**
 * Generate degree-normalized thresholds phi_i = phi / k_i.
 * These model situations where high-degree nodes are harder to influence.
 */
double* failure_generate_degree_thresholds(
    const network_graph_t *net,
    double base_phi);

/* ---------------------------------------------------------------------------
 * Interdependent network failure (Buldyrev et al. 2010)
 * ------------------------------------------------------------------------- */

/**
 * Simulate cascading failure between two interdependent networks A and B.
 *
 * Nodes in A depend on nodes in B via dependency links.
 * When a node in A fails, its dependent node in B also fails,
 * which may cause further failures in A, etc.
 *
 * This models infrastructure systems (power grid + communication network).
 *
 * @param netA         Network A
 * @param netB         Network B
 * @param dependency_A_to_B  Array[n_nodesA]: dependency_A_to_B[i] = node in B that i depends on, or -1
 * @param n_deps_A     Length of dependency_A_to_B
 * @param seed_fail_A  Initially failed nodes in A
 * @param n_seeds_A    Number of seed failures in A
 * @param failed_A     Output: which nodes in A failed
 * @param failed_B     Output: which nodes in B failed
 * @return             Total number of failed nodes across both networks
 *
 * Complexity: O(steps * (E_A + E_B)).
 */
int failure_interdependent_networks(
    const network_graph_t *netA,
    const network_graph_t *netB,
    const int *dependency_A_to_B,
    int n_deps_A,
    const int *seed_fail_A,
    int n_seeds_A,
    int *failed_A,
    int *failed_B);

/**
 * Generate random one-to-one dependency links between two networks.
 * Caller must free the returned array.
 */
int* failure_generate_random_dependencies(int n_nodes, unsigned int seed);

/* ---------------------------------------------------------------------------
 * Age-dependent failure model
 * ------------------------------------------------------------------------- */

/**
 * Simulate age-dependent node failure using the Weibull reliability model.
 *
 * Each node i has an age t_i and Weibull parameters (shape k_i, scale lambda_i).
 * Failure probability = 1 - exp(-(t_i/lambda_i)^k_i).
 *
 * Useful for modeling infrastructure degradation over time.
 *
 * @param ages        Array[n_nodes] of node ages
 * @param shapes      Array[n_nodes] of Weibull shape parameters
 * @param scales      Array[n_nodes] of Weibull scale parameters
 * @param n_nodes     Number of nodes
 * @param failed      Output: array[n_nodes], 1 if node failed
 * @param seed        RNG seed
 * @return            Number of failed nodes
 */
int failure_age_dependent(
    const double *ages,
    const double *shapes,
    const double *scales,
    int n_nodes,
    int *failed,
    unsigned int seed);

#endif /* FAILURE_MODELS_H */
