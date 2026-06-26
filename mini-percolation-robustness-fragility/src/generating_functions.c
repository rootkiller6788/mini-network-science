/**
 * @file generating_functions.c
 * @brief Generating function methods for percolation on random networks
 *
 * Implements the Newman-Strogatz-Watts generating function formalism
 * for analyzing percolation processes on random graphs with arbitrary
 * degree distributions. This is a cornerstone of modern network theory.
 *
 * Key mathematical results implemented:
 *
 * - Giant component size:
 *   S = 1 - G0(u) where u solves u = 1 - p + p * G1(u)
 *
 * - Mean cluster size (below p_c):
 *   <s> = 1 + p*G0'(1) / (1 - p*G1'(1))
 *
 * - Percolation threshold:
 *   p_c = 1 / G1'(1) = <k> / (<k^2> - <k>)
 *
 * - Critical removal fraction for random failures:
 *   f_c = 1 - p_c = 1 - 1/G1'(1)
 *
 * For scale-free networks with P(k) ~ k^{-gamma}:
 *   - gamma > 4: f_c > 0 (finite threshold)
 *   - 3 < gamma <= 4: f_c > 0 but very small
 *   - gamma <= 3: f_c -> 1 (infinitely robust to random failures)
 *
 * References:
 * - Newman, Strogatz, Watts (2001) PRE 64, 026118
 * - Callaway et al. (2000) PRL 85, 5468-5471
 * - Cohen et al. (2000) PRL 85, 4626-4628
 * - Newman (2002) PRE 66, 016128
 *
 * Level: L4 (Fundamental Laws) + L3 (Mathematical Structures)
 */

#include "generating_functions.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * Generating function construction
 * ========================================================================= */

generating_function_t* generating_function_build(const degree_distribution_t *dd) {
    if (!dd || dd->max_degree < 0) return NULL;

    int len = dd->max_degree + 1;
    generating_function_t *gf = (generating_function_t*)calloc(1, sizeof(generating_function_t));
    if (!gf) return NULL;

    gf->coeff_len = len;
    gf->dist = *dd;  /* shallow copy */
    gf->dist.pk = NULL;     /* We own copies? No, we reference original */
    gf->dist.pk_norm = NULL;

    gf->g0_coeff = (double*)malloc((size_t)len * sizeof(double));
    gf->g1_coeff = (double*)malloc((size_t)len * sizeof(double));
    if (!gf->g0_coeff || !gf->g1_coeff) {
        generating_function_destroy(gf);
        return NULL;
    }

    /* G0 coefficients: g0[k] = p_k */
    for (int k = 0; k < len; k++) {
        gf->g0_coeff[k] = dd->pk_norm[k];
    }

    /* Compute <k> */
    double mean_k = dd->mean_degree;
    if (mean_k <= 0.0) mean_k = 1.0;

    /* G1 coefficients: g1[k] = (k+1) * p_{k+1} / <k>
     * This is the excess degree distribution:
     * q_k = (k+1) * p_{k+1} / <k>
     * G1(x) = sum_{k=0}^{infty} q_k * x^k */
    for (int k = 0; k < len; k++) {
        if (k + 1 < len) {
            gf->g1_coeff[k] = (double)(k + 1) * dd->pk_norm[k + 1] / mean_k;
        } else {
            gf->g1_coeff[k] = 0.0;
        }
    }

    /* Store key values */
    gf->eval_at_1 = 1.0;  /* G0(1) = sum p_k = 1 */
    gf->g0_prime_1 = mean_k;

    /* G1'(1) = <k^2>/<k> - 1 */
    if (dd->molloy_reed > 0.0) {
        gf->g1_prime_1 = dd->molloy_reed - 1.0;
    } else {
        gf->g1_prime_1 = 0.0;
    }

    return gf;
}

void generating_function_destroy(generating_function_t *gf) {
    if (!gf) return;
    free(gf->g0_coeff);
    free(gf->g1_coeff);
    free(gf);
}

/* =========================================================================
 * Generating function evaluation
 * ========================================================================= */

double generating_function_eval_G0(const generating_function_t *gf, double x) {
    if (!gf || !gf->g0_coeff) return 0.0;
    /* Horner's method: a_n*x^n + ... + a_0 = ((...(a_n*x + a_{n-1})*x + ...)*x + a_0) */
    double result = 0.0;
    for (int k = gf->coeff_len - 1; k >= 0; k--) {
        result = result * x + gf->g0_coeff[k];
    }
    return result;
}

double generating_function_eval_G1(const generating_function_t *gf, double x) {
    if (!gf || !gf->g1_coeff) return 0.0;
    double result = 0.0;
    for (int k = gf->coeff_len - 1; k >= 0; k--) {
        result = result * x + gf->g1_coeff[k];
    }
    return result;
}

double generating_function_eval_G0_prime(const generating_function_t *gf, double x) {
    if (!gf || !gf->g0_coeff) return 0.0;
    /* G0'(x) = sum_{k=1}^{infty} k * p_k * x^{k-1} */
    double result = 0.0;
    for (int k = gf->coeff_len - 1; k >= 1; k--) {
        result = result * x + (double)k * gf->g0_coeff[k];
    }
    return result;
}

double generating_function_eval_G1_prime(const generating_function_t *gf, double x) {
    if (!gf || !gf->g1_coeff) return 0.0;
    double result = 0.0;
    for (int k = gf->coeff_len - 1; k >= 1; k--) {
        result = result * x + (double)k * gf->g1_coeff[k];
    }
    return result;
}

/* =========================================================================
 * Percolation theory via generating functions
 * ========================================================================= */

double generating_function_giant_component(
    const generating_function_t *gf,
    double p,
    double tol,
    int max_iterations)
{
    if (!gf || p <= 0.0) return 0.0;
    if (p >= 1.0) return 1.0 - generating_function_eval_G0(gf, 0.0);

    /* Solve self-consistent equation: u = 1 - p + p * G1(u)
     * using fixed-point iteration starting from u0 = 0.
     *
     * At the fixed point u*:
     * - If p <= p_c: u* = 1 (only trivial solution), S = 0
     * - If p > p_c: u* < 1, S = 1 - G0(u*) > 0
     */

    double u = 0.0;  /* initial guess */
    double u_prev;
    int iter;

    for (iter = 0; iter < max_iterations; iter++) {
        u_prev = u;
        u = 1.0 - p + p * generating_function_eval_G1(gf, u);

        if (fabs(u - u_prev) < tol) break;
    }

    /* Check if we converged to the trivial solution u = 1 */
    if (fabs(u - 1.0) < tol) return 0.0;

    double S = 1.0 - generating_function_eval_G0(gf, u);
    return (S > 0.0) ? S : 0.0;
}

double generating_function_mean_cluster_size(
    const generating_function_t *gf,
    double p)
{
    if (!gf) return 0.0;

    /* <s> = 1 + p * G0'(1) / (1 - p * G1'(1))
     *
     * This diverges when p * G1'(1) approaches 1, i.e., at p = p_c.
     */
    double denom = 1.0 - p * gf->g1_prime_1;

    if (denom <= 1e-12) {
        return 1e12;  /* very large, near divergence */
    }

    return 1.0 + p * gf->g0_prime_1 / denom;
}

double generating_function_percolation_threshold(const generating_function_t *gf) {
    if (!gf || gf->g1_prime_1 <= 0.0) return 2.0;
    return 1.0 / gf->g1_prime_1;
}

void generating_function_percolation_curve(
    const generating_function_t *gf,
    int n_points,
    double *p_vals,
    double *S_vals,
    double tol)
{
    if (!gf || !p_vals || !S_vals || n_points <= 1) return;

    double p_c = generating_function_percolation_threshold(gf);
    if (p_c > 1.0) p_c = 1.0;

    for (int i = 0; i < n_points; i++) {
        p_vals[i] = (double)i / (double)(n_points - 1);
        S_vals[i] = generating_function_giant_component(gf, p_vals[i], tol, 500);
    }
}

/* =========================================================================
 * Robustness under random failure
 * ========================================================================= */

double generating_function_critical_removal(const generating_function_t *gf) {
    if (!gf || gf->g1_prime_1 <= 0.0) return 0.0;

    double p_c = 1.0 / gf->g1_prime_1;
    if (p_c > 1.0) p_c = 1.0;

    return 1.0 - p_c;
}

void generating_function_targeted_attack_curve(
    const generating_function_t *gf,
    int n_points,
    double *f_vals,
    double *S_vals)
{
    if (!gf || !f_vals || !S_vals || n_points <= 1) return;

    /* Following Cohen et al. (2001):
     * When top fraction f of nodes by degree are removed, the network
     * transforms. We need to find the new degree distribution and
     * its generating function.
     *
     * The cutoff degree k_cut is found from:
     *   sum_{k=k_cut}^{max_k} P(k) = f
     *
     * Then the new degree distribution P_tilde(k) and new G0, G1
     * are calculated for the remaining nodes.
     */

    int max_k = gf->coeff_len - 1;
    double *pk = gf->g0_coeff;  /* P(k) */

    for (int i = 0; i < n_points; i++) {
        f_vals[i] = (double)i / (double)(n_points - 1);
        double f = f_vals[i];

        if (f <= 0.0) {
            /* No removal: original giant component */
            S_vals[i] = generating_function_giant_component(gf, 1.0, 1e-8, 500);
            continue;
        }
        if (f >= 1.0) {
            S_vals[i] = 0.0;
            continue;
        }

        /* Find cutoff degree: remove highest-degree nodes */
        double cum_sum = 0.0;
        int k_cut = max_k;
        for (int k = max_k; k >= 0; k--) {
            cum_sum += pk[k];
            if (cum_sum >= f) {
                k_cut = k;
                break;
            }
        }

        /* Fraction of nodes remaining */
        double p_rem = 1.0 - cum_sum;
        if (p_rem <= 0.0) { S_vals[i] = 0.0; continue; }

        /* Compute new moments for the truncated distribution */
        double new_k1 = 0.0, new_k2 = 0.0;
        for (int k = 0; k <= k_cut; k++) {
            new_k1 += (double)k * pk[k];
            new_k2 += (double)(k * k) * pk[k];
        }
        new_k1 /= p_rem;
        new_k2 /= p_rem;

        /* New Molloy-Reed parameter */
        double new_kappa = (new_k1 > 0.0) ? new_k2 / new_k1 : 0.0;
        double new_p_c = (new_kappa > 1.0) ? 1.0 / (new_kappa - 1.0) : 2.0;
        double p_eff = 1.0; /* All remaining nodes are occupied */

        if (p_eff <= new_p_c) {
            S_vals[i] = 0.0;
        } else {
            /* Build a temporary generating function using the truncated distribution */
            /* Simplified: use existing gf but adjust G1'(1) */
            /* Temporary hack: create adjusted gf */
            generating_function_t tmp_gf = *gf;
            tmp_gf.g1_prime_1 = new_kappa - 1.0;
            tmp_gf.g0_prime_1 = new_k1;
            /* Rebuild truncated G0 coefficients */
            double *trunc_coeff = (double*)malloc((size_t)(gf->coeff_len) * sizeof(double));
            if (!trunc_coeff) { S_vals[i] = 0.0; continue; }
            for (int k = 0; k <= max_k; k++) {
                trunc_coeff[k] = (k <= k_cut) ? pk[k] / p_rem : 0.0;
            }
            tmp_gf.g0_coeff = trunc_coeff;

            S_vals[i] = generating_function_giant_component(&tmp_gf, 1.0, 1e-8, 500);

            free(trunc_coeff);
            /* Restore original pointer */
            tmp_gf.g0_coeff = gf->g0_coeff;
        }
    }
}

/* =========================================================================
 * Assortativity computation
 * ========================================================================= */

double generating_function_assortativity(
    const network_graph_t *net,
    double **e_jk_out,
    int *max_deg_out)
{
    if (!net || net->n_edges == 0) return 0.0;

    int max_d = 0;
    for (int i = 0; i < net->n_nodes; i++) {
        if (net->degree[i] > max_d) max_d = net->degree[i];
    }
    int D = max_d + 1;  /* dimension */

    /* e_{jk}: joint degree distribution of edge endpoints */
    double *e_jk = (double*)calloc((size_t)(D * D), sizeof(double));
    if (!e_jk) return 0.0;

    /* Sum of degrees (normalization) */
    double total_deg = 0.0;
    for (int i = 0; i < net->n_nodes; i++) {
        total_deg += (double)net->degree[i];
    }

    /* Count edges between degree classes */
    for (int u = 0; u < net->n_nodes; u++) {
        int ku = net->degree[u];
        adjacency_t *adj = &net->adj[u];
        for (int e = 0; e < adj->degree; e++) {
            int v = adj->edges[e].target;
            if (v > u) {  /* count each edge once */
                int kv = net->degree[v];
                if (ku < D && kv < D) {
                    e_jk[ku * D + kv] += 2.0;  /* undirected: counts both (j,k) and (k,j) */
                    e_jk[kv * D + ku] += 2.0;
                }
            }
        }
    }

    /* Normalize e_{jk} */
    double sum_all = 0.0;
    for (int j = 0; j < D; j++) {
        for (int k = 0; k < D; k++) {
            sum_all += e_jk[j * D + k];
        }
    }
    if (sum_all > 0.0) {
        for (int j = 0; j < D; j++) {
            for (int k = 0; k < D; k++) {
                e_jk[j * D + k] /= sum_all;
            }
        }
    }

    /* Compute marginal q_k = sum_j e_{jk} (excess degree distribution) */
    double *q_k = (double*)calloc((size_t)D, sizeof(double));
    if (!q_k) { free(e_jk); return 0.0; }
    for (int k = 0; k < D; k++) {
        for (int j = 0; j < D; j++) {
            q_k[k] += e_jk[j * D + k];
        }
    }

    /* Compute assortativity coefficient r */
    double sum_jk = 0.0, sum_j_plus_k = 0.0, sum_j2 = 0.0;
    for (int j = 0; j < D; j++) {
        for (int k = 0; k < D; k++) {
            sum_jk += (double)(j * k) * e_jk[j * D + k];
        }
        sum_j_plus_k += (double)j * q_k[j];
        sum_j2 += (double)(j * j) * q_k[j];
    }

    double num = sum_jk - sum_j_plus_k * sum_j_plus_k;
    double den = sum_j2 - sum_j_plus_k * sum_j_plus_k;

    double r = (fabs(den) > 1e-12) ? num / den : 0.0;

    if (e_jk_out) *e_jk_out = e_jk; else free(e_jk);
    if (max_deg_out) *max_deg_out = D;
    free(q_k);

    return r;
}
