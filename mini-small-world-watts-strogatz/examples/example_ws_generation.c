/**
 * example_ws_generation.c ? Generate and analyze Watts-Strogatz networks
 *
 * Demonstrates: WS model generation at different rewiring probabilities,
 * clustering and path length analysis, small-world transition.
 *
 * L6: Canonical problem ? WS small-world network generation
 */
#include "graph_core.h"
#include "ws_model.h"
#include "small_world.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <math.h>

int main(void) {
    printf("=== Watts-Strogatz Small-World Network Generation ===\n\n");

    int n = 20, k = 4;

    /* Generate networks at different rewiring probabilities */
    double p_values[] = {0.0, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0};
    int n_ps = sizeof(p_values) / sizeof(p_values[0]);

    printf("%8s %10s %12s %12s %12s %8s\n",
           "p", "C(p)", "L(p)", "C(p)/C(0)", "L(p)/L(0)", "sigma");
    printf("%8s %10s %12s %12s %12s %8s\n",
           "--------", "----------", "------------", "------------", "------------", "--------");

    /* Baseline: p=0 ring lattice */
    adj_list_t *ring = ring_lattice_create(n, k);
    double C0 = global_clustering_ws_mean(ring);
    path_length_stats_t *s0 = compute_path_length_stats(ring);
    double L0 = s0 ? s0->characteristic_path : 0.0;
    if (s0) path_length_stats_free(s0);

    for (int ip = 0; ip < n_ps; ip++) {
        double p = p_values[ip];
        adj_list_t *ws = ws_generate_simple(n, k, p, 42);
        if (!ws) continue;

        double C = global_clustering_ws_mean(ws);
        path_length_stats_t *stats = compute_path_length_stats(ws);
        double L = stats ? stats->characteristic_path : 0.0;
        if (stats) path_length_stats_free(stats);

        double c_norm = (C0 > 0.0) ? C / C0 : 0.0;
        double l_norm = (L0 > 0.0) ? L / L0 : 0.0;

        double C_rand = (double)k / (double)n;
        double L_rand = log((double)n) / log((double)k);
        double sigma = (C_rand > 0.0 && L > 0.0 && L_rand > 0.0)
                       ? (C / C_rand) / (L / L_rand) : 0.0;

        printf("%8.3f %10.4f %12.4f %12.4f %12.4f %8.2f\n",
               p, C, L, c_norm, l_norm, sigma);

        adj_list_free(ws);
    }

    adj_list_free(ring);

    /* Print interpretation */
    printf("\nInterpretation:\n");
    printf("  p=0:   Regular ring lattice (high C, high L)\n");
    printf("  p?0.01-0.1: Small-world regime (high C, low L) ? KEY RESULT\n");
    printf("  p=1:   Random graph (low C, low L)\n");
    printf("\nWatts & Strogatz (1998): A tiny amount of randomness\n");
    printf("dramatically reduces path length while preserving clustering.\n");

    return 0;
}
