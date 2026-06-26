/**
 * @file degree_distribution.h
 * @brief Advanced degree distribution analysis for network science.
 *
 * Provides tools for characterizing and comparing degree distributions
 * beyond basic power-law fitting: moment analysis, distribution comparison
 * (Kolmogorov-Smirnov, Anderson-Darling), entropy measures, and
 * distribution generation for theoretical models.
 *
 * Reference:
 *   Newman, M. E. J. (2018). "Networks" (2nd ed.). Oxford University Press.
 *   Clauset, A., Shalizi, C. R., & Newman, M. E. J. (2009).
 *     "Power-law distributions in empirical data." SIAM Review, 51(4), 661-703.
 *
 * Curriculum mapping:
 *   Stanford CS254 - Computational Complexity (probabilistic analysis)
 *   Berkeley CS278 - Computational Complexity (random structures)
 *   Oxford - Advanced Complexity Theory (statistical methods)
 */

#ifndef DEGREE_DISTRIBUTION_H
#define DEGREE_DISTRIBUTION_H

#include "scale_free.h"

/* ---------------------------------------------------------------------------
 * L3: Mathematical Structures — Distribution Moments
 * -------------------------------------------------------------------------*/

/**
 * @brief Compute the first four moments of the degree distribution.
 *
 * @param g       input graph
 * @param mean    output: <k> (first moment)
 * @param var     output: variance <k^2> - <k>^2
 * @param skew    output: skewness (normalized third central moment)
 * @param kurt    output: excess kurtosis (normalized fourth central moment - 3)
 */
void dd_moments(const sf_graph_t *g, double *mean, double *var,
                double *skew, double *kurt);

/**
 * @brief Compute the heterogeneity parameter kappa = <k^2> / <k>.
 *
 * A key quantity for scale-free networks: if gamma <= 3, then
 * <k^2> diverges in the infinite limit, causing kappa → ∞.
 *
 * @param g  graph
 * @return kappa = <k^2> / <k>
 */
double dd_heterogeneity(const sf_graph_t *g);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Distribution Comparison
 * -------------------------------------------------------------------------*/

/**
 * @brief Two-sample Kolmogorov-Smirnov test comparing degree distributions
 * of two graphs.
 *
 * KS statistic: D = max_k |CDF_1(k) - CDF_2(k)|
 *
 * @param g1       first graph
 * @param g2       second graph
 * @param p_value  output: approximate p-value (can be NULL)
 * @return KS D-statistic in [0, 1]
 */
double dd_ks_test_two_sample(const sf_graph_t *g1, const sf_graph_t *g2,
                             double *p_value);

/**
 * @brief Anderson-Darling test for power-law goodness-of-fit.
 *
 * The AD test gives more weight to the tail of the distribution than
 * the KS test, making it more sensitive to deviations in the power-law
 * regime.
 *
 * A^2 = -N - (1/N) * sum_i ( (2i-1) * [ln F(k_i) + ln(1 - F(k_{N+1-i}))] )
 *
 * @param g    input graph
 * @param fit  power-law fit parameters
 * @return Anderson-Darling A^2 statistic
 */
double dd_anderson_darling(const sf_graph_t *g, const sf_powerlaw_fit_t *fit);

/**
 * @brief Compare two degree distributions using Jensen-Shannon divergence.
 *
 * JSD(P||Q) = (1/2) * KL(P||M) + (1/2) * KL(Q||M)
 * where M = (P + Q) / 2
 *
 * JSD is symmetric and bounded in [0, ln(2)].
 *
 * @param dist1  first degree distribution (pk[] must be normalized)
 * @param dist2  second degree distribution (pk[] must be normalized)
 * @return Jensen-Shannon divergence
 */
double dd_jensen_shannon_divergence(const sf_degree_dist_t *dist1,
                                    const sf_degree_dist_t *dist2);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Entropy Measures
 * -------------------------------------------------------------------------*/

/**
 * @brief Compute the Shannon entropy of the degree distribution.
 *
 * H = -sum_k P(k) * ln(P(k))
 *
 * High entropy → uniform degree distribution (random graph).
 * Low entropy → concentrated degree distribution (scale-free, star).
 *
 * @param dist degree distribution with normalized pk[]
 * @return entropy in nats
 */
double dd_entropy(const sf_degree_dist_t *dist);

/**
 * @brief Compute the Gini coefficient of the degree distribution.
 *
 * Measures inequality: 0 = perfect equality, 1 = maximal inequality.
 * Scale-free networks with gamma < 3 have high Gini coefficients.
 *
 * @param g  graph
 * @return Gini coefficient in [0, 1]
 */
double dd_gini_coefficient(const sf_graph_t *g);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Distribution Generation
 * -------------------------------------------------------------------------*/

/**
 * @brief Generate random samples from a discrete power-law distribution.
 *
 * Uses inverse transform sampling:
 *   k = floor( k_min * (1 - u)^(-1 / (gamma - 1)) + 0.5 )
 * where u ~ Uniform(0, 1).
 *
 * @param k_min    minimum value
 * @param gamma    power-law exponent (must be > 1)
 * @param n        number of samples
 * @param samples  output array (caller-allocated, size n)
 */
void dd_sample_powerlaw(int32_t k_min, double gamma, int32_t n,
                        int32_t *samples);

/**
 * @brief Generate theoretical degree distribution for Poisson (Erdős-Rényi)
 * random graph with mean degree lambda.
 *
 * P(k) = lambda^k * exp(-lambda) / k!
 *
 * This serves as a null model: rejecting the Poisson hypothesis is
 * evidence for a scale-free structure.
 *
 * @param lambda  mean degree
 * @param k_max   maximum degree to compute
 * @param pk      output array size k_max+1
 */
void dd_poisson_pk(double lambda, int32_t k_max, double *pk);

/**
 * @brief Generate theoretical degree distribution for exponential network.
 * P(k) ~ exp(-k / kappa) for k >= k_min.
 *
 * @param kappa   characteristic degree
 * @param k_min   minimum degree
 * @param k_max   maximum degree
 * @param pk      output array size (k_max - k_min + 1)
 */
void dd_exponential_pk(double kappa, int32_t k_min, int32_t k_max,
                       double *pk);

/**
 * @brief Compute the degree-rank function k(r) for a graph.
 *
 * Nodes sorted by decreasing degree: rank r = 1, 2, ..., N.
 * For scale-free networks: k(r) ~ r^(-1/(gamma-1))
 *
 * @param g      graph
 * @param rank   output: degree of r-th highest-degree node
 * @param n_out  output: number of entries (may be < N if degrees go to 0)
 * @return 0 on success
 */
int32_t dd_degree_rank(const sf_graph_t *g, double **rank, int32_t *n_out);

/* ---------------------------------------------------------------------------
 * L8: Advanced Topics — Finite-Size Scaling
 * -------------------------------------------------------------------------*/

/**
 * @brief Finite-size scaling analysis for degree distribution.
 *
 * For scale-free networks, the finite-size cutoff k_max ~ N^(1/(gamma-1)).
 * This function computes the scaling by generating BA networks of varying
 * sizes and tracking k_max.
 *
 * @param m          BA parameter
 * @param n_sizes    number of different N values to test
 * @param sizes      array of N values
 * @param kmax_out   output: k_max for each size
 * @param seed       PRNG seed
 * @return estimated scaling exponent 1/(gamma-1)
 */
double dd_finite_size_scaling(int32_t m, int32_t n_sizes,
                              const int32_t *sizes, double *kmax_out,
                              int32_t seed);

/**
 * @brief Detect the presence of a scale-free regime using the
 * Clauset-Shalizi-Newman framework.
 *
 * Steps:
 *   1. Fit power-law model to tail (estimate gamma and k_min)
 *   2. Compute KS statistic
 *   3. Bootstrap p-value
 *   4. Compare to alternative distributions via likelihood ratio test
 *
 * @param g     input graph
 * @param fit   output: complete fit result
 * @return 0 on success, -1 if scale-free hypothesis rejected
 */
int32_t dd_detect_scale_free(const sf_graph_t *g, sf_powerlaw_fit_t *fit);

#endif /* DEGREE_DISTRIBUTION_H */
