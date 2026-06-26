/**
 * @file degree_distribution.c
 * @brief Advanced degree distribution analysis for network science.
 *
 * Implements moment computation, distribution comparison tests (KS,
 * Anderson-Darling, Jensen-Shannon), entropy measures, theoretical
 * distribution generation, degree-rank function, finite-size scaling,
 * and scale-free detection framework.
 *
 * References:
 *   [CSN09] Clauset, Shalizi, Newman, SIAM Review 51(4), 661 (2009)
 *   [New18] Newman, "Networks" (2nd ed.), Oxford University Press (2018)
 *   [DM05] Dall & Christensen, Phys. Rev. E 66, 016121 (2002)
 *
 * Curriculum mapping:
 *   L3: Math Structures — distribution moments, heterogeneity
 *   L5: Algorithms — statistical tests, entropy, Gini, Jensen-Shannon
 *   L6: Canonical Problems — scale-free detection, goodness-of-fit
 *   L7: Applications — distribution comparison for real networks
 *   L8: Advanced Topics — finite-size scaling, hierarchical analysis
 */

#include "scale_free.h"
#include "degree_distribution.h"
#include "barabasi_albert.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* ========================================================================
 * SECTION 1: Degree Distribution Moments
 *
 * Compute mean, variance, skewness, and excess kurtosis.
 * These characterize the shape of the degree distribution:
 *   - High skewness → heavy tail (scale-free characteristic)
 *   - Diverging kurtosis → gamma <= 3 (2nd moment diverges for N→∞)
 * ======================================================================== */

void dd_moments(const sf_graph_t *g, double *mean, double *var,
                double *skew, double *kurt) {
    if (!g || g->num_nodes == 0) {
        if (mean) *mean = 0.0;
        if (var)  *var  = 0.0;
        if (skew) *skew = 0.0;
        if (kurt) *kurt = 0.0;
        return;
    }

    double N = (double)g->num_nodes;

    /* First moment: <k> */
    double m1 = 0.0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        m1 += (double)g->degree[i];
    }
    m1 /= N;

    if (mean) *mean = m1;

    /* Second moment: <k^2> */
    double m2 = 0.0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        double d = (double)g->degree[i] - m1;
        m2 += d * d;
    }
    m2 /= N;

    double sigma = sqrt(m2);
    if (var) *var = m2;

    if (sigma < 1e-12) {
        if (skew) *skew = 0.0;
        if (kurt) *kurt = 0.0;
        return;
    }

    /* Third central moment */
    double m3 = 0.0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        double d = (double)g->degree[i] - m1;
        m3 += d * d * d;
    }
    m3 /= N;

    /* Fourth central moment */
    double m4 = 0.0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        double d = (double)g->degree[i] - m1;
        m4 += d * d * d * d;
    }
    m4 /= N;

    /* Skewness = m3 / sigma^3 */
    double skew_val = m3 / (sigma * sigma * sigma);
    if (skew) *skew = skew_val;

    /* Excess kurtosis = m4 / sigma^4 - 3 */
    double kurt_val = m4 / (sigma * sigma * sigma * sigma) - 3.0;
    if (kurt) *kurt = kurt_val;
}

/* ========================================================================
 * SECTION 2: Heterogeneity Parameter
 *
 * kappa = <k^2> / <k>
 *
 * This is the key quantity in determining percolation and epidemic
 * spreading thresholds. If gamma <= 3, <k^2> → ∞ as N → ∞,
 * making kappa unbounded (network is "anomalous").
 * ======================================================================== */

double dd_heterogeneity(const sf_graph_t *g) {
    if (!g || g->num_nodes == 0) return 0.0;

    double sum_k = 0.0, sum_k2 = 0.0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        double k = (double)g->degree[i];
        sum_k += k;
        sum_k2 += k * k;
    }

    double mean_k = sum_k / (double)g->num_nodes;
    double mean_k2 = sum_k2 / (double)g->num_nodes;

    if (mean_k < 1e-12) return 0.0;
    return mean_k2 / mean_k;
}

/* ========================================================================
 * SECTION 3: Two-Sample Kolmogorov-Smirnov Test
 *
 * Compares the degree distributions of two networks.
 *
 * D = max_k |CDF_1(k) - CDF_2(k)|
 *
 * Null hypothesis: both samples drawn from the same distribution.
 * ======================================================================== */

double dd_ks_test_two_sample(const sf_graph_t *g1, const sf_graph_t *g2,
                              double *p_value) {
    if (!g1 || !g2) {
        if (p_value) *p_value = 1.0;
        return 1.0;
    }

    /* extract sorted degree vectors */
    int32_t n1 = g1->num_nodes, n2 = g2->num_nodes;
    if (n1 < 2 || n2 < 2) {
        if (p_value) *p_value = 1.0;
        return 1.0;
    }

    int32_t *d1 = (int32_t *)malloc(n1 * sizeof(int32_t));
    int32_t *d2 = (int32_t *)malloc(n2 * sizeof(int32_t));
    if (!d1 || !d2) { free(d1); free(d2); if (p_value) *p_value = 1.0; return 1.0; }

    for (int32_t i = 0; i < n1; i++) d1[i] = g1->degree[i];
    for (int32_t i = 0; i < n2; i++) d2[i] = g2->degree[i];

    /* simple sort */
    for (int32_t i = 1; i < n1; i++) {
        int32_t key = d1[i]; int32_t j = i - 1;
        while (j >= 0 && d1[j] > key) { d1[j+1] = d1[j]; j--; }
        d1[j+1] = key;
    }
    for (int32_t i = 1; i < n2; i++) {
        int32_t key = d2[i]; int32_t j = i - 1;
        while (j >= 0 && d2[j] > key) { d2[j+1] = d2[j]; j--; }
        d2[j+1] = key;
    }

    /* two-pointer merge to compute max CDF difference */
    double D = 0.0;
    int32_t i = 0, j = 0;
    while (i < n1 && j < n2) {
        double cdf1 = (double)(i + 1) / (double)n1;
        double cdf2 = (double)(j + 1) / (double)n2;
        double diff = fabs(cdf1 - cdf2);
        if (diff > D) D = diff;

        if (d1[i] <= d2[j]) {
            i++;
            /* advance j to keep up */
            while (j < n2 && d2[j] <= d1[i - 1]) j++;
        } else {
            j++;
            while (i < n1 && d1[i] <= d2[j - 1]) i++;
        }
    }

    /* remaining differences */
    while (i < n1) {
        double diff = fabs((double)i / (double)n1 - 1.0);
        if (diff > D) D = diff;
        i++;
    }
    while (j < n2) {
        double diff = fabs(1.0 - (double)j / (double)n2);
        if (diff > D) D = diff;
        j++;
    }

    /* approximate p-value: sqrt(n1*n2/(n1+n2)) * D */
    double z = sqrt((double)n1 * (double)n2 / (double)(n1 + n2)) * D;
    /* Kolmogorov approximation */
    double p = 2.0 * exp(-2.0 * z * z);
    if (p > 1.0) p = 1.0;
    if (p_value) *p_value = p;

    free(d1); free(d2);
    return D;
}

/* ========================================================================
 * SECTION 4: Anderson-Darling Test
 *
 * A^2 = -N - (1/N) * sum_i (2i-1) * [ln F(k_i) + ln(1 - F(k_{N+1-i}))]
 *
 * More sensitive to tail deviations than KS test.
 * Critical values: 0.631 (10%), 0.752 (5%), 1.035 (1%) for power-law.
 * ======================================================================== */

double dd_anderson_darling(const sf_graph_t *g, const sf_powerlaw_fit_t *fit) {
    if (!g || !fit || g->num_nodes < 5) return 0.0;

    int32_t N = g->num_nodes;
    int32_t n_tail = 0;

    /* collect and sort tail degrees */
    int32_t *deg = (int32_t *)malloc(N * sizeof(int32_t));
    if (!deg) return 0.0;

    for (int32_t i = 0; i < N; i++) {
        if (g->degree[i] >= fit->xmin) {
            deg[n_tail++] = g->degree[i];
        }
    }

    if (n_tail < 5) { free(deg); return 0.0; }

    /* sort */
    for (int32_t i = 1; i < n_tail; i++) {
        int32_t key = deg[i]; int32_t j = i - 1;
        while (j >= 0 && deg[j] > key) { deg[j+1] = deg[j]; j--; }
        deg[j+1] = key;
    }

    double A2_sum = 0.0;
    for (int32_t i = 0; i < n_tail; i++) {
        /* Theoretical CDF: F(k) = 1 - (k/k_min)^(1-gamma) */
        double F_i = 1.0 - pow((double)deg[i] / fit->xmin,
                                1.0 - fit->exponent);
        if (F_i < 1e-15) F_i = 1e-15;
        if (F_i > 1.0 - 1e-15) F_i = 1.0 - 1e-15;

        double F_rev = 1.0 - pow((double)deg[n_tail - 1 - i] / fit->xmin,
                                  1.0 - fit->exponent);
        if (F_rev < 1e-15) F_rev = 1e-15;
        if (F_rev > 1.0 - 1e-15) F_rev = 1.0 - 1e-15;

        double term = (2.0 * (double)(i + 1) - 1.0)
                      * (log(F_i) + log(1.0 - F_rev));
        A2_sum += term;
    }

    double A2 = -(double)n_tail - A2_sum / (double)n_tail;

    free(deg);
    return A2;
}

/* ========================================================================
 * SECTION 5: Jensen-Shannon Divergence Between Distributions
 *
 * JSD(P||Q) = 0.5 * KL(P||M) + 0.5 * KL(Q||M)
 * where M = 0.5 * (P + Q)
 * and KL(P||Q) = sum_i P(i) * ln(P(i) / Q(i))
 *
 * JSD is symmetric, bounded in [0, ln(2)], and the square root
 * is a metric.
 * ======================================================================== */

double dd_jensen_shannon_divergence(const sf_degree_dist_t *dist1,
                                     const sf_degree_dist_t *dist2) {
    if (!dist1 || !dist2 || !dist1->pk || !dist2->pk) return 0.0;

    /* use the smaller number of bins */
    int32_t n_bins = dist1->num_bins;
    if (dist2->num_bins < n_bins) n_bins = dist2->num_bins;

    double jsd = 0.0;

    for (int32_t b = 0; b < n_bins; b++) {
        double p = dist1->pk[b];
        double q = dist2->pk[b];

        /* normalize to probability mass */
        double pw1 = p * (dist1->bin_edges[b + 1] - dist1->bin_edges[b]);
        double pw2 = q * (dist2->bin_edges[b + 1] - dist2->bin_edges[b]);

        double m = 0.5 * (pw1 + pw2);
        if (m < 1e-15) continue;

        double kl1 = (pw1 > 1e-15) ? pw1 * log(pw1 / m) : 0.0;
        double kl2 = (pw2 > 1e-15) ? pw2 * log(pw2 / m) : 0.0;

        jsd += 0.5 * kl1 + 0.5 * kl2;
    }

    return jsd;
}

/* ========================================================================
 * SECTION 6: Shannon Entropy
 *
 * H = -sum_k P(k) * ln P(k)
 *
 * The entropy is maximized for the Poisson (ER) degree distribution
 * and minimized for highly concentrated distributions (star graph).
 * Scale-free networks have intermediate entropy.
 * ======================================================================== */

double dd_entropy(const sf_degree_dist_t *dist) {
    if (!dist || !dist->pk) return 0.0;

    double H = 0.0;
    for (int32_t b = 0; b < dist->num_bins; b++) {
        double pw = dist->pk[b] * (dist->bin_edges[b + 1] - dist->bin_edges[b]);
        if (pw > 1e-15) {
            H -= pw * log(pw);
        }
    }
    return H;
}

/* ========================================================================
 * SECTION 7: Gini Coefficient
 *
 * G = (sum_i sum_j |k_i - k_j|) / (2 * N^2 * <k>)
 *
 * Measures inequality in the degree distribution.
 * 0 = all nodes have same degree; 1 = one node has all edges.
 *
 * Scale-free networks with small gamma have high Gini (> 0.5).
 * Erdos-Renyi: G ≈ 0.0 (degrees cluster around mean).
 * ======================================================================== */

double dd_gini_coefficient(const sf_graph_t *g) {
    if (!g || g->num_nodes < 2) return 0.0;

    int32_t N = g->num_nodes;

    /* compute mean degree */
    double sum_k = 0.0;
    for (int32_t i = 0; i < N; i++) sum_k += (double)g->degree[i];
    double mean_k = sum_k / (double)N;
    if (mean_k < 1e-12) return 0.0;

    /* sort degrees */
    int32_t *deg = (int32_t *)malloc(N * sizeof(int32_t));
    if (!deg) return 0.0;
    for (int32_t i = 0; i < N; i++) deg[i] = g->degree[i];

    for (int32_t i = 1; i < N; i++) {
        int32_t key = deg[i]; int32_t j = i - 1;
        while (j >= 0 && deg[j] > key) { deg[j+1] = deg[j]; j--; }
        deg[j+1] = key;
    }

    /* Gini = (2 * sum_i i * k_i - (N+1) * sum_i k_i) / (N * sum_i k_i) */
    double sum_rank_k = 0.0;
    for (int32_t i = 0; i < N; i++) {
        sum_rank_k += (double)(i + 1) * (double)deg[i];
    }

    double G = (2.0 * sum_rank_k - (double)(N + 1) * sum_k) /
               ((double)N * sum_k);

    free(deg);

    if (G < 0.0) G = 0.0;
    if (G > 1.0) G = 1.0;
    return G;
}

/* ========================================================================
 * SECTION 8: Generate Discrete Power-Law Samples
 *
 * Inverse transform sampling:
 *   If F(k) = 1 - (k / k_min)^(1-gamma),
 *   then k = k_min * (1 - u)^(-1/(gamma-1))
 *
 * For discrete: k = floor(k_min * (1-u)^(-1/(gamma-1)) + 0.5)
 * ======================================================================== */

void dd_sample_powerlaw(int32_t k_min, double gamma, int32_t n,
                        int32_t *samples) {
    if (!samples || n < 1 || k_min < 1 || gamma <= 1.0) return;

    int32_t seed = 7777777;
    double alpha = -1.0 / (gamma - 1.0);

    for (int32_t i = 0; i < n; i++) {
        seed = seed * 1103515245 + 12345;
        double u = (double)((seed >> 16) & 0x7FFFFFFF) / 2147483647.0;

        /* avoid u = 1 exactly */
        if (u > 0.999999) u = 0.999999;

        double k_cont = ((double)k_min - 0.5) * pow(1.0 - u, alpha) + 0.5;
        int32_t k = (int32_t)k_cont;
        if (k < k_min) k = k_min;
        samples[i] = k;
    }
}

/* ========================================================================
 * SECTION 9: Theoretical Distribution Functions
 * ======================================================================== */

void dd_poisson_pk(double lambda, int32_t k_max, double *pk) {
    if (!pk || k_max < 0) return;

    /* compute P(k) via recursion: P(k) = P(k-1) * lambda / k */
    double p = exp(-lambda);
    pk[0] = p;

    for (int32_t k = 1; k <= k_max; k++) {
        p *= lambda / (double)k;
        pk[k] = p;
    }
}

void dd_exponential_pk(double kappa, int32_t k_min, int32_t k_max,
                        double *pk) {
    if (!pk || k_min > k_max || kappa <= 0.0) return;

    /* unnormalized: compute normalization constant */
    double Z = 0.0;
    for (int32_t k = k_min; k <= k_max; k++) {
        Z += exp(-(double)k / kappa);
    }

    if (Z < 1e-15) {
        for (int32_t k = k_min; k <= k_max; k++) pk[k - k_min] = 0.0;
        return;
    }

    for (int32_t k = k_min; k <= k_max; k++) {
        pk[k - k_min] = exp(-(double)k / kappa) / Z;
    }
}

/* ========================================================================
 * SECTION 10: Degree-Rank Function
 *
 * For scale-free networks: k(r) ~ r^(-1/(gamma-1))
 *   where r is the rank (1 = highest degree).
 *
 * Testing this relationship is a quick diagnostic for scale-free behavior.
 * ======================================================================== */

int32_t dd_degree_rank(const sf_graph_t *g, double **rank, int32_t *n_out) {
    if (!g || !rank || !n_out) return -1;
    int32_t N = g->num_nodes;
    if (N == 0) return -1;

    /* copy and sort descending */
    int32_t *deg = (int32_t *)malloc(N * sizeof(int32_t));
    if (!deg) return -1;
    for (int32_t i = 0; i < N; i++) deg[i] = g->degree[i];

    /* sort descending */
    for (int32_t i = 1; i < N; i++) {
        int32_t key = deg[i]; int32_t j = i - 1;
        while (j >= 0 && deg[j] < key) { deg[j+1] = deg[j]; j--; }
        deg[j+1] = key;
    }

    /* output nonzero entries */
    int32_t nnz = 0;
    for (int32_t i = 0; i < N; i++) {
        if (deg[i] > 0) nnz++;
    }

    double *r = (double *)malloc(nnz * sizeof(double));
    if (!r) { free(deg); return -1; }

    for (int32_t i = 0; i < nnz; i++) {
        r[i] = (double)deg[i];
    }

    free(deg);
    *rank = r;
    *n_out = nnz;
    return 0;
}

/* ========================================================================
 * SECTION 11: Finite-Size Scaling Analysis
 *
 * For finite BA networks, the maximum degree scales as:
 *   k_max ~ N^(1/(gamma-1)) = N^(1/2)  (since gamma = 3)
 *
 * This function verifies the scaling by generating multiple BA networks
 * of increasing size and fitting the relation ln(k_max) vs ln(N).
 * ======================================================================== */

double dd_finite_size_scaling(int32_t m, int32_t n_sizes,
                               const int32_t *sizes, double *kmax_out,
                               int32_t seed) {
    if (!sizes || !kmax_out || n_sizes < 2) return 0.0;

    ba_params_t params;
    params.m0 = m;
    params.m = m;
    params.seed = seed;

    /* collect k_max for each size */
    double sum_ln_N = 0.0, sum_ln_kmax = 0.0, sum_ln_N2 = 0.0, sum_lnN_lnK = 0.0;

    for (int32_t s = 0; s < n_sizes; s++) {
        params.N = sizes[s];
        sf_graph_t *g = ba_generate(&params);
        if (!g) { kmax_out[s] = 0.0; continue; }

        /* find k_max */
        int32_t kmax = 0;
        for (int32_t i = 0; i < g->num_nodes; i++) {
            if (g->degree[i] > kmax) kmax = g->degree[i];
        }
        kmax_out[s] = (double)kmax;

        double lnN = log((double)sizes[s]);
        double lnK = log((double)kmax);

        sum_ln_N += lnN;
        sum_ln_kmax += lnK;
        sum_ln_N2 += lnN * lnN;
        sum_lnN_lnK += lnN * lnK;

        sf_graph_free(g);
        params.seed = seed + s + 1;  /* vary seed */
    }

    /* linear regression: ln(k_max) = intercept + slope * ln(N) */
    double denominator = (double)n_sizes * sum_ln_N2 - sum_ln_N * sum_ln_N;
    if (fabs(denominator) < 1e-12) return 0.0;

    double slope = ((double)n_sizes * sum_lnN_lnK - sum_ln_N * sum_ln_kmax)
                   / denominator;

    /* slope = 1/(gamma-1), so gamma = 1 + 1/slope */
    if (fabs(slope) < 1e-12) return 0.0;

    return slope;  /* return the scaling exponent */
}

/* ========================================================================
 * SECTION 12: Detect Scale-Free Regime (CSN Framework)
 *
 * Full pipeline:
 *   1. Fit power-law model (find optimal k_min via KS minimization)
 *   2. Compute KS statistic
 *   3. Bootstrap p-value
 *   4. Compare against alternative distributions
 *   5. Decide: scale-free if p > 0.10 and power-law favored
 * ======================================================================== */

int32_t dd_detect_scale_free(const sf_graph_t *g, sf_powerlaw_fit_t *fit) {
    if (!g || !fit || g->num_nodes < 50) return -1;

    /* Step 1: Fit power-law */
    int32_t rc = sf_fit_powerlaw(g, fit, 250);  /* 250 bootstrap samples */
    if (rc != 0) return -1;

    /* Step 2: Check p-value */
    if (!fit->passes_test) return -1;

    /* Step 3: Compare against alternatives */
    double p_vuong;
    double R_exp = sf_compare_distributions(g, fit, 0, &p_vuong);
    double R_ln  = sf_compare_distributions(g, fit, 1, &p_vuong);

    /* If power-law is not significantly favored over exponential
     * or log-normal, reject scale-free hypothesis */
    if (R_exp < 0.0 || R_ln < 0.0) return -1;

    /* Step 4: Estimate gamma should be in typical scale-free range */
    if (fit->exponent <= 1.5 || fit->exponent >= 4.5) return -1;

    /* Step 5: Check that k_min captures a reasonable fraction */
    int32_t n_tail = 0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] >= fit->xmin) n_tail++;
    }
    double tail_frac = (double)n_tail / (double)g->num_nodes;
    if (tail_frac < 0.02 || tail_frac > 0.95) return -1;

    return 0;  /* scale-free hypothesis plausible */
}
