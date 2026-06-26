/*
 * demo_temporal_multilayer.c — Interactive Demo
 *
 * Demonstrates temporal multilayer network concepts visually.
 */
#include "../include/temporal_multilayer.h"
#include "../include/temporal_path.h"
#include "../include/multilayer_centrality.h"
#include "../include/multilayer_community.h"
#include "../include/multilayer_diffusion.h"
#include "../include/supra_adjacency.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║   Temporal Multilayer Networks — Visual Demo    ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* Build a small illustrative network */
    int T = 3, L = 2, N = 3;
    TemporalMultilayerNetwork* net = tmn_create(T, L, N);
    tmn_set_layer_name(net, 0, "Social  ");
    tmn_set_layer_name(net, 1, "Professional");

    /* Social layer: friendship network evolving */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 1.0); /* A-B friends */
    tmn_add_intralayer_edge(net, 0, 0, 1, 2, 1.0); /* B-C friends */
    tmn_add_intralayer_edge(net, 1, 0, 0, 2, 1.0); /* A-C become friends */
    tmn_add_intralayer_edge(net, 2, 0, 0, 1, 1.0); /* A-B remain friends */
    tmn_add_intralayer_edge(net, 2, 0, 1, 2, 1.0); /* B-C remain */

    /* Professional layer: collaboration */
    tmn_add_intralayer_edge(net, 0, 1, 0, 1, 0.5); /* A-B colleagues */
    tmn_add_intralayer_edge(net, 1, 1, 1, 2, 0.8); /* B-C project */

    /* Coupling: same person across layers */
    for (int t = 0; t < T; t++)
        for (int i = 0; i < N; i++)
            tmn_add_interlayer_edge(net, t, 0, 1, i, i, 0.3);

    tmn_print_summary(net);
    printf("\n");

    /* Show layer evolution */
    printf("--- Layer Evolution ---\n");
    for (int t = 0; t < T; t++) {
        printf("Time %d:\n", t);
        for (int a = 0; a < L; a++) {
            printf("  Layer %d (%s): ", a, a == 0 ? "Social" : "Professional");
            for (int i = 0; i < N; i++) {
                double deg = tmn_intralayer_degree(net, t, a, i);
                printf("k%d=%.0f ", i, deg);
            }
            printf("\n");
        }

        /* Supra-adjacency eigenvalues (top 3) */
        double ev[3], evec[18];
        sa_top_eigenvalues(net, t, 3, ev, evec, 100, 1e-4);
        printf("  Top eigenvalues: ");
        for (int i = 0; i < 3; i++) printf("%.4f ", ev[i]);
        printf("\n");
    }

    /* Temporal path demo */
    printf("\n--- Temporal Path: A(social,t0) → C(prof,t2) ---\n");
    TemporalPath* path = tp_create(16);
    int found = tp_is_reachable(net, 0, 0, 0, 1, 2, path);
    if (found) {
        tp_print(path);
    } else {
        printf("  Not reachable through time-respecting path.\n");
    }
    tp_destroy(path);

    /* Centrality demo */
    printf("\n--- Multilayer Centrality (t=0) ---\n");
    int LN = L * N;
    double* pr = (double*)malloc((size_t)LN * sizeof(double));
    mc_multilayer_pagerank(net, 0, pr, 0.85, 50, 1e-4);
    printf("  Supra-node PageRank:\n");
    for (int a = 0; a < L; a++) {
        printf("    Layer %d: ", a);
        for (int i = 0; i < N; i++) {
            printf("N%d=%.4f ", i, pr[a * N + i]);
        }
        printf("\n");
    }
    free(pr);

    /* Community demo */
    printf("\n--- Community Detection ---\n");
    MultilayerCommunity* comm = mc_louvain_multilayer(net, 0.5, 1.0, 10);
    if (comm) {
        printf("  Communities: %d, Q=%.4f\n", comm->n_communities, comm->modularity);
        for (int t = 0; t < T; t++) {
            printf("  t=%d: ", t);
            for (int a = 0; a < L; a++) {
                printf("[L%d:", a);
                for (int i = 0; i < N; i++) {
                    printf("C%d", mc_get_community(comm, t, a, i));
                    if (i < N - 1) printf(",");
                }
                printf("] ");
            }
            printf("\n");
        }
        mc_destroy_community(comm);
    }

    /* Activity metrics */
    printf("\n--- Temporal Activity Metrics ---\n");
    for (int a = 0; a < L; a++) {
        printf("  Layer %d: activity=%.3f, burstiness=%.3f\n", a,
               tmn_layer_activity_rate(net, a),
               tp_layer_burstiness(net, a));
    }

    printf("\n  Multiplexity: %.4f\n", sa_global_multiplexity(net, 0));

    tmn_destroy(net);
    printf("\n=== Demo Complete ===\n");
    return 0;
}
