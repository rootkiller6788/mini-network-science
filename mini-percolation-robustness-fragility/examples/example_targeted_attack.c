/**
 * @file example_targeted_attack.c
 * @brief Example: Targeted attack and cascading failure on infrastructure-like networks
 *
 * Demonstrates the Motter-Lai cascading overload model on a
 * scale-free network, comparing the effects of random failure
 * versus targeted attack. This models how infrastructure systems
 * (power grids, Internet) respond to failures.
 *
 * This example connects percolation theory to real-world
 * infrastructure resilience analysis (L7 Application).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "percolation_core.h"
#include "network_model.h"
#include "robustness_metrics.h"
#include "failure_models.h"

int main(void) {
    printf("==========================================================\n");
    printf("  Targeted Attack & Cascading Failure Analysis\n");
    printf("  Motter-Lai (2002) Overload Model\n");
    printf("==========================================================\n\n");

    int N = 200;
    int m0 = 4, m = 2;

    printf("Creating scale-free network (N=%d, m=%d)...\n", N, m);
    network_graph_t *net = network_create_barabasi_albert(N, m0, m, 1234);
    if (!net) { fprintf(stderr, "Network creation failed\n"); return 1; }
    printf("Network: %d nodes, %d edges\n", net->n_nodes, net->n_edges);

    /* Initial robustness */
    double initial_gc = network_giant_component_fraction(net);
    printf("Initial giant component: %.3f\n", initial_gc);

    /* Compute and display degree statistics */
    degree_distribution_t *dd = network_degree_distribution(net);
    if (dd) {
        printf("Degree stats: <k>=%.2f, <k^2>=%.2f, max_k=%d\n",
               dd->mean_degree, dd->mean_degree_sq, dd->max_degree);
        degree_dist_destroy(dd);
    }

    printf("\n--- Part 1: Ranking Nodes for Attack ---\n");

    /* Rank nodes by degree */
    int *ranked_by_degree = robustness_rank_nodes(net, "degree");
    if (ranked_by_degree) {
        printf("Top 5 nodes by degree:\n");
        for (int i = 0; i < 5 && i < N; i++) {
            int node = ranked_by_degree[i];
            printf("  Rank %d: node %d (degree=%d)\n", i+1, node, net->degree[node]);
        }
        free(ranked_by_degree);
    }

    /* Rank nodes by betweenness */
    int *ranked_by_betweenness = robustness_rank_nodes(net, "betweenness");
    if (ranked_by_betweenness) {
        printf("Top 5 nodes by betweenness:\n");
        for (int i = 0; i < 5 && i < N; i++) {
            int node = ranked_by_betweenness[i];
            printf("  Rank %d: node %d\n", i+1, node);
        }
        free(ranked_by_betweenness);
    }

    printf("\n--- Part 2: Motter-Lai Cascading Overload ---\n");

    cascade_state_t cascade;
    failure_motter_lai_init(net, 0.5, &cascade);  /* alpha = 0.5 tolerance */
    printf("Initialized Motter-Lai model (tolerance alpha=%.2f)\n", cascade.tolerance);

    /* Select top 3 highest-degree nodes as seeds */
    int *top_degree = robustness_rank_nodes(net, "degree");
    int n_seeds = 3;
    int *seeds = (int*)malloc((size_t)n_seeds * sizeof(int));
    if (top_degree && seeds) {
        for (int i = 0; i < n_seeds && i < N; i++) {
            seeds[i] = top_degree[i];
        }

        printf("Triggering cascade by removing top %d degree nodes...\n", n_seeds);
        int failed = failure_motter_lai_trigger(net, &cascade, seeds, n_seeds);
        printf("Cascade result: %d total nodes failed (%d steps)\n",
               failed, cascade.cascade_steps);
        printf("Failed fraction: %.2f%%\n", 100.0 * (double)failed / (double)N);
    }

    free(top_degree);
    free(seeds);
    failure_cascade_state_destroy(&cascade);

    printf("\n--- Part 3: Comparison ---\n");
    printf("The cascading failure model shows how local failures can\n");
    printf("propagate through overload redistribution. Scale-free networks\n");
    printf("are especially vulnerable because hub failures redistribute\n");
    printf("large loads to nodes with limited capacity.\n");

    printf("\n--- Part 4: Age-dependent Failure Model ---\n");
    double *ages = (double*)malloc((size_t)N * sizeof(double));
    double *shapes = (double*)malloc((size_t)N * sizeof(double));
    double *scales = (double*)malloc((size_t)N * sizeof(double));
    int *age_failed = (int*)malloc((size_t)N * sizeof(int));

    if (ages && shapes && scales && age_failed) {
        /* Assign Weibull parameters reflecting infrastructure aging */
        for (int i = 0; i < N; i++) {
            ages[i] = 20.0 + (double)(i % 30);  /* ages 20-50 years */
            /* High-degree nodes: older infrastructure, more failure-prone */
            shapes[i] = 1.5 + 0.5 * (double)net->degree[i] / 10.0;
            scales[i] = 40.0;  /* characteristic life 40 years */
        }

        int age_fails = failure_age_dependent(ages, shapes, scales, N, age_failed, 5555);
        printf("Age-dependent failures: %d nodes (%.1f%%)\n",
               age_fails, 100.0 * (double)age_fails / (double)N);
    }

    free(ages); free(shapes); free(scales); free(age_failed);

    /* Cleanup */
    network_destroy(net);
    printf("\nDone.\n");
    return 0;
}
