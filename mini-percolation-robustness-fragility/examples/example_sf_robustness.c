/**
 * @file example_sf_robustness.c
 * @brief Example: Robustness of scale-free networks vs Erdos-Renyi
 *
 * Demonstrates the famous result that scale-free networks are
 * "robust to random failures but fragile to targeted attacks"
 * (Albert, Jeong & Barabasi, Nature 2000).
 *
 * Compares:
 * - Random failure robustness curve S(f) for SF vs ER
 * - Targeted attack robustness curve for SF vs ER
 * - Schneider R-index for both strategies and both network types
 *
 * This is a canonical demonstration of the robustness-fragility
 * tradeoff in complex networks.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "percolation_core.h"
#include "network_model.h"
#include "robustness_metrics.h"

int main(void) {
    printf("==========================================================\n");
    printf("  Scale-Free vs Erdos-Renyi Network Robustness\n");
    printf("  Albert-Jeong-Barabasi (2000) Demonstration\n");
    printf("==========================================================\n\n");

    int N = 300;
    int m0 = 5, m = 3;  /* BA parameters: each new node attaches m edges */

    printf("Creating networks (N=%d)...\n", N);

    /* Create Barabasi-Albert scale-free network */
    network_graph_t *sf = network_create_barabasi_albert(N, m0, m, 42);
    if (!sf) { fprintf(stderr, "SF creation failed\n"); return 1; }
    printf("Scale-Free: %d nodes, %d edges, <k>=%.2f\n",
           sf->n_nodes, sf->n_edges,
           network_molloy_reed_kappa(sf) > 0 ?
           (double)(2 * sf->n_edges) / sf->n_nodes : 0.0);

    /* Create ER network with similar average degree */
    double avg_k_sf = (double)(2 * sf->n_edges) / (double)sf->n_nodes;
    double p_er = avg_k_sf / (double)(N - 1);
    network_graph_t *er = network_create_erdos_renyi(N, p_er, 43);
    if (!er) { fprintf(stderr, "ER creation failed\n"); network_destroy(sf); return 1; }
    printf("Erdos-Renyi: %d nodes, %d edges, <k>=%.2f\n",
           er->n_nodes, er->n_edges, avg_k_sf);

    int n_points = 50;

    printf("\n--- Random Failure Robustness ---\n");

    /* Random failure on SF */
    robustness_curve_t curve_sf_random;
    memset(&curve_sf_random, 0, sizeof(curve_sf_random));
    robustness_compute_curve(sf, FAILURE_RANDOM, n_points, &curve_sf_random, 100);
    printf("SF Random:  R=%.4f, f_c=%.4f\n",
           curve_sf_random.R_index, curve_sf_random.f_c);

    /* Random failure on ER */
    robustness_curve_t curve_er_random;
    memset(&curve_er_random, 0, sizeof(curve_er_random));
    robustness_compute_curve(er, FAILURE_RANDOM, n_points, &curve_er_random, 101);
    printf("ER Random:  R=%.4f, f_c=%.4f\n",
           curve_er_random.R_index, curve_er_random.f_c);

    printf("\n--- Targeted Attack Robustness ---\n");

    /* Targeted degree attack on SF */
    robustness_curve_t curve_sf_targeted;
    memset(&curve_sf_targeted, 0, sizeof(curve_sf_targeted));
    robustness_compute_curve(sf, FAILURE_TARGETED_DEGREE, n_points, &curve_sf_targeted, 200);
    printf("SF Targeted: R=%.4f, f_c=%.4f\n",
           curve_sf_targeted.R_index, curve_sf_targeted.f_c);

    /* Targeted degree attack on ER */
    robustness_curve_t curve_er_targeted;
    memset(&curve_er_targeted, 0, sizeof(curve_er_targeted));
    robustness_compute_curve(er, FAILURE_TARGETED_DEGREE, n_points, &curve_er_targeted, 201);
    printf("ER Targeted: R=%.4f, f_c=%.4f\n",
           curve_er_targeted.R_index, curve_er_targeted.f_c);

    /* Summary comparison */
    printf("\n--- Robustness Summary (R-index, higher = more robust) ---\n");
    printf("  Network  | Random Failure | Targeted Attack | Fragility Gap\n");
    printf("  ---------|---------------|-----------------|---------------\n");
    printf("  SF       |    %.4f     |     %.4f      |   %.4f\n",
           curve_sf_random.R_index, curve_sf_targeted.R_index,
           curve_sf_random.R_index - curve_sf_targeted.R_index);
    printf("  ER       |    %.4f     |     %.4f      |   %.4f\n",
           curve_er_random.R_index, curve_er_targeted.R_index,
           curve_er_random.R_index - curve_er_targeted.R_index);

    printf("\nInterpretation:\n");
    printf("  Scale-free networks show a large gap between random failure\n");
    printf("  and targeted attack robustness, demonstrating the\n");
    printf("  \"robust-yet-fragile\" property (Albert et al., Nature 2000).\n");

    /* Cleanup */
    robustness_curve_destroy(&curve_sf_random);
    robustness_curve_destroy(&curve_er_random);
    robustness_curve_destroy(&curve_sf_targeted);
    robustness_curve_destroy(&curve_er_targeted);
    network_destroy(sf);
    network_destroy(er);

    printf("\nDone.\n");
    return 0;
}
