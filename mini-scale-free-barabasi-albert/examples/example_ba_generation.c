/**
 * @file example_ba_generation.c
 * @brief Example: Generate a Barabási-Albert scale-free network and
 *        characterize its degree distribution.
 *
 * Demonstrates:
 *   - BA network generation (classic method)
 *   - Degree distribution computation and binning
 *   - Power-law fitting via MLE with k_min selection
 *   - Comparison with theoretical BA distribution
 *   - Basic network metrics (clustering, average path length)
 *
 * This is a complete end-to-end analysis pipeline for a scale-free network.
 *
 * Reference: Barabási & Albert, Science 286, 509 (1999)
 */

#include "scale_free.h"
#include "barabasi_albert.h"
#include "network_metrics.h"
#include "degree_distribution.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("══════════════════════════════════════════════\n");
    printf("  Barabási-Albert Scale-Free Network Analysis\n");
    printf("══════════════════════════════════════════════\n\n");

    /* --- Generate the network --- */
    ba_params_t params = {
        .m0   = 5,    /* size of initial complete graph */
        .m    = 3,    /* edges per new node */
        .N    = 1000, /* target number of nodes */
        .seed = 42
    };

    printf("Generating BA network: m0=%d, m=%d, N=%d...\n",
           params.m0, params.m, params.N);
    sf_graph_t *g = ba_generate(&params);

    if (!g) {
        fprintf(stderr, "ERROR: Failed to generate network.\n");
        return 1;
    }
    printf("  Nodes: %d\n", g->num_nodes);
    printf("  Edges: %d\n", g->num_edges);
    printf("  Mean degree <k> = %.3f\n",
           2.0 * (double)g->num_edges / (double)g->num_nodes);

    /* --- Degree distribution --- */
    printf("\n--- Degree Distribution ---\n");
    sf_degree_dist_t dist;
    sf_compute_degree_distribution(g, &dist);

    printf("  Max degree: %d\n", dist.max_degree);
    printf("  Number of bins: %d\n", dist.num_bins);
    printf("  Binning method: %s\n",
           dist.method == 0 ? "linear" : "logarithmic");

    /* Print top of the distribution */
    printf("  P(k) distribution (first 8 bins):\n");
    for (int32_t b = 0; b < 8 && b < dist.num_bins; b++) {
        double center = 0.5 * (dist.bin_edges[b] + dist.bin_edges[b + 1]);
        printf("    k ≈ %6.1f : P(k) = %.6f\n", center, dist.pk[b]);
    }

    /* --- Power-law fitting --- */
    printf("\n--- Power-Law Fitting ---\n");
    sf_powerlaw_fit_t fit;
    int32_t rc = sf_fit_powerlaw(g, &fit, 100);

    if (rc == 0) {
        printf("  Optimal k_min = %.1f\n", fit.xmin);
        printf("  MLE exponent gamma = %.4f\n", fit.exponent);
        printf("  Kolmogorov-Smirnov D = %.4f\n", fit.ks_statistic);
        printf("  Bootstrap p-value = %.4f\n", fit.p_value);
        printf("  Log-likelihood = %.2f\n", fit.log_likelihood);
        printf("  AIC = %.2f\n", fit.aic);
        printf("  Power-law plausible: %s\n",
               fit.passes_test ? "YES ✓" : "NO ✗");

        /* Theoretical BA exponent is gamma = 3 */
        double err = fabs(fit.exponent - 3.0);
        printf("  Deviation from theoretical γ=3: %.4f\n", err);
    } else {
        printf("  Fitting failed.\n");
    }

    /* --- Compare with theoretical BA distribution --- */
    printf("\n--- Comparison with Theoretical BA Distribution ---\n");
    int32_t k_max = 30;
    if (k_max > dist.max_degree) k_max = dist.max_degree;
    double *pk_theory = (double *)malloc((k_max + 1) * sizeof(double));
    ba_theoretical_pk(0, k_max, params.m, pk_theory);

    printf("  %6s  %12s  %12s\n", "k", "P(k) empirical", "P(k) theory");
    for (int32_t k = params.m; k <= k_max && k <= dist.max_degree; k += 2) {
        /* find closest bin */
        double pk_emp = 0.0;
        for (int32_t b = 0; b < dist.num_bins; b++) {
            if (k >= dist.bin_edges[b] && k < dist.bin_edges[b + 1]) {
                pk_emp = dist.pk[b];
                break;
            }
        }
        printf("  %6d  %12.6f  %12.6f\n", k, pk_emp, pk_theory[k]);
    }

    free(pk_theory);

    /* --- Network metrics --- */
    printf("\n--- Network Metrics ---\n");

    double c_trans;
    double C_avg = nm_global_clustering(g, &c_trans);
    printf("  Global clustering (avg): %.6f\n", C_avg);
    printf("  Transitivity clustering: %.6f\n", c_trans);

    int32_t diameter;
    double L = nm_average_path_length(g, 30, &diameter);
    printf("  Average path length (sampled): %.4f\n", L);
    printf("  Estimated diameter: %d\n", diameter);

    /* Theoretical prediction: l ~ ln N / ln ln N */
    double l_theory = log((double)g->num_nodes) /
                      log(log((double)g->num_nodes));
    printf("  Theoretical l ~ ln N / ln ln N: %.4f\n", l_theory);

    /* --- First-mover advantage --- */
    printf("\n--- First-Mover Advantage ---\n");
    printf("  Top 10 nodes by degree:\n");
    /* find top 10 */
    typedef struct { int32_t id; int32_t deg; } node_info_t;
    node_info_t top[10];
    for (int32_t i = 0; i < 10; i++) { top[i].id = -1; top[i].deg = -1; }
    for (int32_t i = 0; i < g->num_nodes; i++) {
        int32_t d = g->degree[i];
        int32_t pos = 10;
        for (int32_t j = 0; j < 10; j++) {
            if (top[j].deg < d) { pos = j; break; }
        }
        if (pos < 10) {
            for (int32_t j = 9; j > pos; j--) top[j] = top[j-1];
            top[pos].id = i;
            top[pos].deg = d;
        }
    }
    printf("  Rank  Node ID  Degree  (Age: lower ID = older)\n");
    for (int32_t i = 0; i < 10 && top[i].id >= 0; i++) {
        printf("  %4d  %7d  %6d\n", i + 1, top[i].id, top[i].deg);
    }

    /* --- Cleanup --- */
    sf_degree_dist_free(&dist);
    sf_graph_free(g);

    printf("\n══════════════════════════════════════════════\n");
    printf("  Analysis complete.\n");
    printf("══════════════════════════════════════════════\n");

    return 0;
}
