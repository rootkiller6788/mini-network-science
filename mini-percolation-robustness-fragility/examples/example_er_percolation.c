/**
 * @file example_er_percolation.c
 * @brief Example: Percolation transition on Erdos-Renyi random graphs
 *
 * Demonstrates:
 * - Generating ER networks at different average degrees
 * - Computing the percolation curve S(p) using Newman-Ziff
 * - Comparing simulation with generating function theory
 * - Printing the percolation threshold
 *
 * This example shows the continuous (second-order) phase transition
 * characteristic of random graph percolation.
 *
 * Reference: Erdos & Renyi (1960) "On the Evolution of Random Graphs"
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "percolation_core.h"
#include "network_model.h"
#include "percolation_algorithms.h"
#include "generating_functions.h"
#include "phase_transition.h"

int main(void) {
    printf("==========================================================\n");
    printf("  Example: Percolation on Erdos-Renyi Random Graphs\n");
    printf("==========================================================\n\n");

    int N = 500;
    double p_edge = 0.02;  /* edge probability -> <k> ~ 10 */
    unsigned int seed = 1234;

    printf("Generating ER network: N=%d, p=%.3f\n", N, p_edge);
    network_graph_t *er = network_create_erdos_renyi(N, p_edge, seed);
    if (!er) { fprintf(stderr, "Failed to create network\n"); return 1; }

    printf("Network: %d nodes, %d edges\n", er->n_nodes, er->n_edges);

    /* Compute degree distribution */
    degree_distribution_t *dd = network_degree_distribution(er);
    if (dd) {
        printf("Degree distribution: <k>=%.3f, <k^2>=%.3f, kappa=%.3f\n",
               dd->mean_degree, dd->mean_degree_sq, dd->molloy_reed);
    }

    /* Molloy-Reed threshold */
    double p_c = phase_molloy_reed_threshold(dd);
    printf("Molloy-Reed percolation threshold p_c = %.4f\n", p_c);

    /* Generating function analysis */
    generating_function_t *gf = generating_function_build(dd);
    if (gf) {
        double p_c_gf = generating_function_percolation_threshold(gf);
        printf("Generating function p_c = %.4f\n", p_c_gf);

        double f_c = generating_function_critical_removal(gf);
        printf("Critical random removal fraction f_c = %.4f (%.0f nodes)\n",
               f_c, f_c * N);

        generating_function_destroy(gf);
    }

    /* Compute percolation curve via Newman-Ziff */
    int n_points = 50;
    double *p_vals = (double*)malloc((size_t)n_points * sizeof(double));
    double *S_vals = (double*)malloc((size_t)n_points * sizeof(double));

    printf("\nComputing percolation curve via Newman-Ziff algorithm...\n");
    percolation_newman_ziff_curve(er, n_points, p_vals, S_vals, seed + 100);

    printf("\nPercolation curve S(p):\n");
    printf("  %8s  %8s\n", "p", "S(p)");
    printf("  --------  --------\n");
    for (int i = 0; i < n_points; i += n_points / 10) {
        printf("  %8.4f  %8.4f\n", p_vals[i], S_vals[i]);
    }

    /* Find p where S crosses 0.5 */
    double p_half = -1.0;
    for (int i = 1; i < n_points; i++) {
        if (S_vals[i-1] < 0.5 && S_vals[i] >= 0.5) {
            double alpha = (0.5 - S_vals[i-1]) / (S_vals[i] - S_vals[i-1]);
            p_half = p_vals[i-1] + alpha * (p_vals[i] - p_vals[i-1]);
            break;
        }
    }
    if (p_half > 0.0) {
        printf("\nMidpoint p(S=0.5) = %.4f\n", p_half);
    }

    /* Susceptibility peak */
    double p_peak = phase_susceptibility_peak_threshold(
        er, 0.01, 0.30, 40, PERC_SITE, seed + 200);
    printf("Susceptibility peak p_c (simulated) = %.4f\n", p_peak);

    free(p_vals);
    free(S_vals);
    degree_dist_destroy(dd);
    network_destroy(er);

    printf("\nDone.\n");
    return 0;
}
