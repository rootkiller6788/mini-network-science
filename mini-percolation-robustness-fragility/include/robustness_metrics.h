/**
 * @file robustness_metrics.h
 * @brief Network robustness and fragility measurement API
 *
 * Defines metrics for quantifying network robustness against
 * random failures and targeted attacks. Implements the framework of:
 * - Schneider et al. (2011) R-index
 * - Albert et al. (2000) error and attack tolerance
 * - Cohen et al. (2000,2001) percolation threshold for Internet
 * - Natural connectivity (Wu et al. 2010)
 *
 * Robustness is measured by analyzing how the giant component
 * fraction S decreases as a function f of removed nodes.
 *
 * References:
 * - Albert, Jeong & Barabasi (2000) Nature 406, 378-382
 * - Cohen et al. (2001) Phys. Rev. Lett. 86, 3682-3685
 * - Schneider et al. (2011) PNAS 108, 3838-3841
 * - Wu et al. (2010) "Natural Connectivity of Complex Networks"
 *
 * Level: L2 (Core Concepts) + L5 (Algorithms)
 */

#ifndef ROBUSTNESS_METRICS_H
#define ROBUSTNESS_METRICS_H

#include "percolation_core.h"
#include "network_model.h"

/* ---------------------------------------------------------------------------
 * Robustness curve computation
 * ------------------------------------------------------------------------- */

/**
 * Compute the full robustness curve S(f) for a given failure strategy.
 *
 * Removes nodes in increments of step_size from f=0 to f=1,
 * computing the giant component fraction at each step.
 *
 * For FAILURE_RANDOM: nodes removed in random order.
 * For FAILURE_TARGETED_DEGREE: nodes sorted by degree descending,
 *   removed in that order (single deterministic run).
 * For FAILURE_CASCADING: after each removal, propagates overload failures.
 *
 * @param net        Input network (will be modified; clone first if needed)
 * @param strategy   Failure strategy to apply
 * @param n_points   Number of sampling points (e.g., 100)
 * @param curve      Output: filled robustness curve
 * @param seed       RNG seed for random strategies
 *
 * Complexity: O(n_points * (N log N + E)) for targeted,
 *             O(n_points * (N + E)) for random.
 */
void robustness_compute_curve(
    const network_graph_t *net,
    failure_strategy_t strategy,
    int n_points,
    robustness_curve_t *curve,
    unsigned int seed);

/**
 * Compute the Schneider R-index: the area under the S(f) curve,
 * normalized to [0, 0.5] where 0.5 is maximum robustness (S stays at 1).
 *
 * R = (1/N) * sum_{Q=1}^{N} S(Q) where Q nodes remain.
 * Equivalent to R = integral_0^1 S(f) df.
 *
 * Larger R means more robust network. R = 0.5 for fully connected
 * graph, R ~ 0 for a star that collapses after hub removal.
 */
double robustness_schneider_R(const robustness_curve_t *curve);

/**
 * Compute the critical removal fraction f_c where the giant component
 * vanishes (S drops below a threshold, default 0.01).
 *
 * For second-order (continuous) transitions: S -> 0 continuously.
 * For first-order (abrupt) transitions: S jumps to 0 at f_c.
 */
double robustness_critical_fraction(const robustness_curve_t *curve, double threshold);

/**
 * Compute the natural connectivity of a network.
 * lambda_bar = ln( (1/N) * sum_i e^{lambda_i} )
 * where lambda_i are the eigenvalues of the adjacency matrix.
 *
 * This metric characterizes the redundancy of alternative paths.
 * Higher values indicate more robust networks.
 *
 * Complexity: O(N^3) for full eigendecomposition.
 */
double robustness_natural_connectivity(const network_graph_t *net);

/* ---------------------------------------------------------------------------
 * Targeted attack ranking
 * ------------------------------------------------------------------------- */

/**
 * Rank nodes by a given centrality measure for targeted attack.
 * Returns an array of node indices sorted from most to least important.
 * Caller must free the returned array.
 *
 * Supported rank types:
 *   "degree"      -- node degree
 *   "betweenness" -- node betweenness centrality (Brandes algorithm)
 *   "closeness"   -- closeness centrality
 *   "eigenvector" -- eigenvector centrality (power iteration)
 *
 * Complexity: O(N log N) for degree,
 *             O(N * E) for betweenness (Brandes, unweighted),
 *             O(N * (N+E)) for closeness.
 */
int* robustness_rank_nodes(const network_graph_t *net, const char *rank_type);

/**
 * Compute node betweenness centrality using Brandes' algorithm.
 * Complexity: O(N * E) for unweighted graphs.
 *
 * The betweenness of node v is:
 *   C_B(v) = sum_{s != v != t} sigma_{st}(v) / sigma_{st}
 * where sigma_{st} is the number of shortest paths between s and t,
 * and sigma_{st}(v) is the number that pass through v.
 *
 * @param net  Input network
 * @param cb   Output: array[n_nodes] of betweenness values.
 *             Caller must allocate (double*)malloc(n_nodes*sizeof(double)).
 */
void robustness_betweenness_centrality(const network_graph_t *net, double *cb);

/* ---------------------------------------------------------------------------
 * Fragility measures
 * ------------------------------------------------------------------------- */

/**
 * Compute the fragility index: the maximum derivative of S with respect
 * to f, i.e., max |dS/df|. A first-order transition has infinite fragility
 * (sharp jump), while a second-order transition has finite fragility.
 *
 * Fragility ~ max_i |S(f_{i+1}) - S(f_i)| / |f_{i+1} - f_i|
 */
double robustness_fragility_index(const robustness_curve_t *curve);

/**
 * Detect whether the percolation transition is first-order (abrupt)
 * or second-order (continuous) by analyzing the maximum gap in S.
 *
 * Returns 1 for first-order, 0 for second-order, -1 if ambiguous.
 */
int robustness_transition_order(const robustness_curve_t *curve, double gap_threshold);

/**
 * Compute the number of nodes that must be removed to reduce the
 * giant component to half its original size. This is the
 * "half-destruction threshold" f_{1/2}.
 */
double robustness_half_destruction_threshold(const robustness_curve_t *curve);

/**
 * Free memory associated with a robustness curve.
 */
void robustness_curve_destroy(robustness_curve_t *curve);

#endif /* ROBUSTNESS_METRICS_H */
