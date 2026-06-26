/**
 * @file phase_transition.h
 * @brief Phase transition detection and finite-size scaling analysis
 *
 * Provides methods for detecting and characterizing the percolation
 * phase transition in finite and infinite networks. Includes:
 * - Critical threshold estimation via susceptibility peak
 * - Finite-size scaling analysis for critical exponents
 * - Binder cumulant method for precise p_c location
 * - Order parameter characterization
 *
 * References:
 * - Stauffer & Aharony (1994) "Introduction to Percolation Theory"
 * - Binder (1981) "Finite size scaling analysis of Ising model"
 * - Newman (2010) "Networks: An Introduction", Ch. 16
 * - Radicchi & Castellano (2015) "Beyond the locally tree-like approximation"
 *
 * Level: L4 (Fundamental Laws) + L5 (Algorithms)
 */

#ifndef PHASE_TRANSITION_H
#define PHASE_TRANSITION_H

#include "percolation_core.h"
#include "network_model.h"
#include "percolation_algorithms.h"

/* ---------------------------------------------------------------------------
 * Critical threshold estimation
 * ------------------------------------------------------------------------- */

/**
 * Estimate the percolation threshold p_c using the Molloy-Reed criterion.
 *
 * For a random uncorrelated network with degree distribution P(k):
 *   p_c = 1 / (kappa - 1)  where kappa = <k^2> / <k>
 *
 * If kappa <= 1, no percolation is possible (p_c = infinity, returned as 2.0).
 *
 * This is exact in the infinite size limit for locally tree-like networks.
 */
double phase_molloy_reed_threshold(const degree_distribution_t *dd);

/**
 * Estimate p_c from the peak of the susceptibility chi = <s^2> / <s>.
 *
 * Scans p in [p_min, p_max] with n_steps and finds the p value
 * that maximizes the susceptibility (excluding the giant component
 * from the computation).
 *
 * Complexity: O(n_steps * (N + E)).
 */
double phase_susceptibility_peak_threshold(
    const network_graph_t *net,
    double p_min,
    double p_max,
    int n_steps,
    percolation_type_t perc_type,
    unsigned int seed);

/**
 * Compute the Binder cumulant U4 = 1 - <S^4> / (3 * <S^2>^2)
 * for a range of p values. The crossing point of U4 curves for
 * different system sizes gives the most precise estimate of p_c.
 *
 * Complexity: O(n_trials * n_steps * (N + E)).
 *
 * @param net       Base network
 * @param p_values  Array of p values to evaluate at
 * @param n_ps      Number of p values
 * @param n_trials  Monte Carlo trials per p value
 * @param U4        Output: U4 values for each p
 * @param seed      RNG seed
 */
void phase_binder_cumulant(
    const network_graph_t *net,
    const double *p_values,
    int n_ps,
    int n_trials,
    double *U4,
    unsigned int seed);

/**
 * Estimate p_c and critical exponents using finite-size scaling.
 *
 * For system sizes N1, N2, ..., Nk, computes the effective p_c(N)
 * (defined as the susceptibility peak for that size) and fits:
 *   p_c(N) = p_c(infinity) + A * N^{-1/(nu * d)}
 *
 * where d is the effective dimension (d=6 above the upper critical dimension).
 *
 * @param net_template  Template network (will be cloned at different sizes)
 * @param sizes         Array of system sizes to analyze
 * @param n_sizes       Number of different sizes
 * @param scaling       Output: filled scaling parameters
 *
 * Complexity: O(n_sizes * n_steps * (N + E)).
 */
void phase_finite_size_scaling(
    const network_graph_t *net_template,
    const int *sizes,
    int n_sizes,
    scaling_parameters_t *scaling,
    unsigned int seed);

/* ---------------------------------------------------------------------------
 * Phase classification
 * ------------------------------------------------------------------------- */

/**
 * Determine the phase (subcritical, critical, supercritical) at a
 * given occupation probability p.
 *
 * Criteria:
 * - Subcritical: largest cluster size < sqrt(N), no power-law tail
 * - Critical: power-law cluster size distribution, S ~ 0
 * - Supercritical: single giant component, S > 0.5 typically
 */
phase_type_t phase_classify(const percolation_config_t *config);

/**
 * Check if the cluster size distribution follows a power law
 * n_s ~ s^{-tau} for small s. Uses the Kolmogorov-Smirnov test
 * against a reference power-law distribution.
 *
 * Returns the estimated exponent tau, or -1 if the distribution
 * does not follow a power law.
 */
double phase_power_law_exponent(const cluster_statistics_t *stats);

/**
 * Compute the fractal dimension d_f of the giant component at p = p_c
 * using the box-counting method on the adjacency structure.
 *
 * The giant component mass M scales with linear size L as M ~ L^{d_f}.
 * On random graphs at criticality, d_f = 4 for mean-field percolation.
 *
 * Returns the estimated d_f, or -1 if estimation fails.
 */
double phase_fractal_dimension(const network_graph_t *net, const percolation_config_t *config);

/* ---------------------------------------------------------------------------
 * Explosive percolation (Achlioptas process)
 * ------------------------------------------------------------------------- */

/**
 * Simulate the Achlioptas explosive percolation process.
 *
 * At each step, two random edges are considered (the "product rule"
 * or "sum rule") and the one that minimizes the product (or sum) of
 * the sizes of the components it would connect is added.
 *
 * This produces a strongly discontinuous (first-order) transition
 * in the order parameter, in contrast to the continuous transition
 * of ordinary percolation.
 *
 * @param net      Input network (edge list is used, all edges initially absent)
 * @param rule     "product" or "sum" -- the Achlioptas selection rule
 * @param S_vals   Output: giant component fraction after each edge addition
 * @param n_steps  Number of edge addition steps
 * @param seed     RNG seed
 *
 * Complexity: O(E * alpha(N)) using union-find.
 */
void phase_explosive_percolation(
    network_graph_t *net,
    const char *rule,
    double *S_vals,
    int n_steps,
    unsigned int seed);

#endif /* PHASE_TRANSITION_H */
