/**
 * @file generating_functions.h
 * @brief Generating function methods for percolation on random networks
 *
 * Implements the generating function formalism of Newman, Strogatz,
 * and Watts (2001) for analyzing percolation processes on random
 * graphs with arbitrary degree distributions.
 *
 * Key results:
 * - Giant component size S = 1 - G0(u) where u = 1 - p + p*G1(u)
 * - Percolation threshold p_c = 1 / G1'(1) = <k> / (<k^2> - <k>)
 * - Mean cluster size <s> = 1 + p*G0'(1)/(1 - p*G1'(1))
 *
 * References:
 * - Newman, Strogatz, Watts (2001) "Random graphs with arbitrary
 *   degree distributions and their applications" PRE 64, 026118
 * - Callaway et al. (2000) "Network Robustness and Fragility:
 *   Percolation on Random Graphs" PRL 85, 5468-5471
 * - Newman (2002) "Spread of epidemic disease on networks" PRE 66, 016128
 *
 * Level: L3 (Mathematical Structures) + L4 (Fundamental Laws)
 */

#ifndef GENERATING_FUNCTIONS_H
#define GENERATING_FUNCTIONS_H

#include "percolation_core.h"
#include "network_model.h"

/* ---------------------------------------------------------------------------
 * Generating function construction
 * ------------------------------------------------------------------------- */

/**
 * Build generating functions G0(x) and G1(x) from a degree distribution.
 *
 * G0(x) = sum_{k=0}^{max_k} p_k * x^k
 * G1(x) = G0'(x) / G0'(1) = sum_{k=1}^{max_k} k*p_k*x^{k-1} / <k>
 *
 * Complexity: O(max_degree).
 */
generating_function_t* generating_function_build(const degree_distribution_t *dd);

/**
 * Evaluate generating function G0 at a given point x.
 * Uses Horner's method for numerical stability.
 * Complexity: O(max_degree).
 */
double generating_function_eval_G0(const generating_function_t *gf, double x);

/**
 * Evaluate generating function G1 at a given point x.
 * Complexity: O(max_degree).
 */
double generating_function_eval_G1(const generating_function_t *gf, double x);

/**
 * Evaluate the derivative G0'(x) at point x.
 * Complexity: O(max_degree).
 */
double generating_function_eval_G0_prime(const generating_function_t *gf, double x);

/**
 * Evaluate the derivative G1'(x) at point x.
 * Complexity: O(max_degree).
 */
double generating_function_eval_G1_prime(const generating_function_t *gf, double x);

/**
 * Destroy a generating function and free memory.
 */
void generating_function_destroy(generating_function_t *gf);

/* ---------------------------------------------------------------------------
 * Percolation theory via generating functions
 * ------------------------------------------------------------------------- */

/**
 * Compute the giant component size S for site percolation with
 * occupation probability p using the generating function formalism.
 *
 * Solve the self-consistent equation:
 *   u = 1 - p + p * G1(u)
 * Then:
 *   S = 1 - G0(u)
 *
 * Uses fixed-point iteration with tolerance tol.
 * Returns S in [0, 1], or 0 if no giant component exists.
 *
 * Complexity: O(iterations * max_degree).
 */
double generating_function_giant_component(
    const generating_function_t *gf,
    double p,
    double tol,
    int max_iterations);

/**
 * Compute the mean cluster size <s> (excluding the giant component)
 * as a function of occupation probability p.
 *
 * <s> = 1 + p * G0'(1) / (1 - p * G1'(1))
 *
 * This diverges as p approaches p_c from below.
 * Returns <s>, or a large value if close to divergence.
 */
double generating_function_mean_cluster_size(
    const generating_function_t *gf,
    double p);

/**
 * Compute the percolation threshold p_c from the generating function.
 *
 * p_c = 1 / G1'(1) = <k> / (<k^2> - <k>)
 *
 * This is equivalent to the Molloy-Reed criterion.
 * Returns p_c, or 2.0 if no percolation is possible.
 */
double generating_function_percolation_threshold(const generating_function_t *gf);

/**
 * Compute the full percolation curve S(p) for p in [0, 1] using
 * the generating function method.
 *
 * @param gf        Generating function for the degree distribution
 * @param n_points  Number of p values to sample
 * @param p_vals    Output: p values (caller allocates n_points doubles)
 * @param S_vals    Output: S values (caller allocates n_points doubles)
 * @param tol       Convergence tolerance for fixed-point iteration
 */
void generating_function_percolation_curve(
    const generating_function_t *gf,
    int n_points,
    double *p_vals,
    double *S_vals,
    double tol);

/* ---------------------------------------------------------------------------
 * Robustness under random failure (site percolation)
 * ------------------------------------------------------------------------- */

/**
 * Compute the critical fraction f_c of nodes that must be randomly
 * removed to destroy the giant component.
 *
 * f_c = 1 - p_c = 1 - 1 / G1'(1)
 *
 * If G1'(1) <= 1, then f_c = 0 (network collapses with any failure).
 * If G1'(1) -> infinity (scale-free with gamma <= 3), f_c -> 1.
 */
double generating_function_critical_removal(const generating_function_t *gf);

/**
 * Compute the robustness curve under targeted attack where a fraction
 * f of highest-degree nodes are removed, using the formalism of
 * Cohen et al. (2001) and Callaway et al. (2000).
 *
 * The effective degree distribution after removing the top fraction f
 * of nodes is truncated and transformed. The new generating function
 * determines whether a giant component survives.
 *
 * @param gf        Original generating function
 * @param n_points  Number of sampling points
 * @param f_vals    Output: removal fraction values
 * @param S_vals    Output: surviving giant component fraction
 *
 * Complexity: O(n_points * max_degree * iterations).
 */
void generating_function_targeted_attack_curve(
    const generating_function_t *gf,
    int n_points,
    double *f_vals,
    double *S_vals);

/* ---------------------------------------------------------------------------
 * Advanced: Generating functions with correlations
 * ------------------------------------------------------------------------- */

/**
 * Build the joint degree-degree distribution e_{jk} (probability that
 * a randomly chosen edge connects nodes of degrees j and k) and compute
 * the assortativity coefficient r.
 *
 * r = (sum_{jk} jk (e_{jk} - q_j q_k)) / (sum_k k^2 q_k - (sum_k k q_k)^2)
 * where q_k = (k+1)*p_{k+1} / <k> is the excess degree distribution.
 *
 * Returns the assortativity coefficient r in [-1, 1].
 * r > 0: assortative (hubs connect to hubs)
 * r < 0: disassortative (hubs connect to low-degree nodes)
 */
double generating_function_assortativity(
    const network_graph_t *net,
    double **e_jk,
    int *max_deg);

#endif /* GENERATING_FUNCTIONS_H */
