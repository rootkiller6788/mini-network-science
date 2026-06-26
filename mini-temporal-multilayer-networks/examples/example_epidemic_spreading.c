/*
 * example_epidemic_spreading.c — L7 Application:
 *   Epidemic Spreading on Temporal Multilayer Contact Networks
 *
 * Models an infectious disease spreading through a population:
 *   Layer 0: Household contacts (dense, stable)
 *   Layer 1: Workplace contacts (sparse, daytime)
 *   Layer 2: School contacts (dense, weekdays only)
 *   Time: daily snapshots over 30 days
 *
 * Demonstrates:
 *   - Epidemic threshold computation on multilayer
 *   - Diffusion as simplified SIS model
 *   - Super-diffusion: how coupling between contact layers
 *     accelerates disease spread
 *   - Temporal community detection (outbreak clusters)
 *
 * L7 Application: Epidemic modeling (NHS, public health)
 */
#include "../include/temporal_multilayer.h"
#include "../include/temporal_path.h"
#include "../include/multilayer_centrality.h"
#include "../include/multilayer_community.h"
#include "../include/multilayer_diffusion.h"
#include "../include/supra_adjacency.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N_HOUSEHOLDS 4
#define PERSONS_PER_HOUSEHOLD 3
#define N_PERSONS (N_HOUSEHOLDS * PERSONS_PER_HOUSEHOLD)  /* 12 */

int main(void) {
    printf("=== Epidemic Spreading on Temporal Multilayer Network ===\n\n");

    int N = N_PERSONS;
    int L = 3; /* household, workplace, school */
    int T = 10; /* 10 days */

    TemporalMultilayerNetwork* net = tmn_create(T, L, N);
    if (!net) return 1;

    tmn_set_layer_name(net, 0, "Household");
    tmn_set_layer_name(net, 1, "Workplace");
    tmn_set_layer_name(net, 2, "School");

    /* Household layer (0): each household is a clique of 3 */
    for (int t = 0; t < T; t++) {
        for (int h = 0; h < N_HOUSEHOLDS; h++) {
            int base = h * PERSONS_PER_HOUSEHOLD;
            for (int i = base; i < base + PERSONS_PER_HOUSEHOLD; i++) {
                for (int j = i + 1; j < base + PERSONS_PER_HOUSEHOLD; j++) {
                    tmn_add_intralayer_edge(net, t, 0, i, j, 1.0);
                }
            }
        }
    }

    /* Workplace layer (1): random cross-household contacts */
    /* Person 0 from each household works together */
    for (int t = 0; t < T; t++) {
        for (int h1 = 0; h1 < N_HOUSEHOLDS; h1++) {
            for (int h2 = h1 + 1; h2 < N_HOUSEHOLDS; h2++) {
                int p1 = h1 * PERSONS_PER_HOUSEHOLD + 0;
                int p2 = h2 * PERSONS_PER_HOUSEHOLD + 0;
                tmn_add_intralayer_edge(net, t, 1, p1, p2, 0.5);
            }
        }
    }
    /* Person 1 also works with neighbors */
    for (int t = 0; t < T; t++) {
        for (int h = 0; h < N_HOUSEHOLDS - 1; h++) {
            int p1 = h * PERSONS_PER_HOUSEHOLD + 1;
            int p2 = (h + 1) * PERSONS_PER_HOUSEHOLD + 1;
            tmn_add_intralayer_edge(net, t, 1, p1, p2, 0.5);
        }
    }

    /* School layer (2): Person 2 (children) at each household */
    for (int t = 0; t < T; t++) {
        for (int h1 = 0; h1 < N_HOUSEHOLDS; h1++) {
            for (int h2 = h1 + 1; h2 < N_HOUSEHOLDS; h2++) {
                int c1 = h1 * PERSONS_PER_HOUSEHOLD + 2;
                int c2 = h2 * PERSONS_PER_HOUSEHOLD + 2;
                tmn_add_intralayer_edge(net, t, 2, c1, c2, 0.8);
            }
        }
    }

    /* Inter-layer coupling: same person across layers */
    for (int t = 0; t < T; t++) {
        for (int i = 0; i < N; i++) {
            tmn_add_interlayer_edge(net, t, 0, 1, i, i, 0.3);
            tmn_add_interlayer_edge(net, t, 1, 2, i, i, 0.3);
            tmn_add_interlayer_edge(net, t, 0, 2, i, i, 0.3);
        }
    }

    tmn_print_summary(net);
    printf("\n");

    /* ================================================================
     * 1. Epidemic Threshold
     * ================================================================ */
    printf("--- Epidemic Threshold Analysis ---\n");
    for (int t = 0; t < T; t++) {
        double lambda_c = md_epidemic_threshold(net, t);
        printf("  Day %d: λ_c = %.6f\n", t, lambda_c);
    }

    /* Single-layer thresholds for comparison */
    printf("\n  Single-layer thresholds (day 0):\n");
    for (int a = 0; a < L; a++) {
        /* Build a 1-layer temporal network for spectral radius */
        TemporalMultilayerNetwork* single = tmn_create(1, 1, N);
        if (single) {
            tmn_copy_snapshot(single, 0, net, 0);
            double lc_single = md_epidemic_threshold(single, 0);
            printf("    Layer %d: λ_c = %.6f\n", a, lc_single);
            tmn_destroy(single);
        }
    }

    /* ================================================================
     * 2. Simulate Epidemic Spread (SIS-like via diffusion)
     * ================================================================ */
    printf("\n--- SIS Epidemic Simulation (Diffusion Proxy) ---\n");

    int LN = L * N;
    /* Initial infection: person 0 in household 0 */
    double* infected = (double*)calloc((size_t)LN, sizeof(double));
    double* result = (double*)malloc((size_t)LN * sizeof(double));
    infected[0 * N + 0] = 1.0;

    /* Diffuse for 10 days */
    md_temporal_diffusion(net, infected, result, 1.0, 1.0);

    printf("  Infection levels after 10 days:\n");
    for (int i = 0; i < N; i++) {
        double total_inf = 0.0;
        for (int a = 0; a < L; a++) {
            total_inf += result[a * N + i];
        }
        int household = i / PERSONS_PER_HOUSEHOLD;
        char role = (i % PERSONS_PER_HOUSEHOLD == 0) ? 'W' :
                    (i % PERSONS_PER_HOUSEHOLD == 1) ? 'P' : 'C';
        printf("    Person %d (H%d, %c): %.4f\n", i, household, role, total_inf);
    }
    free(infected); free(result);

    /* ================================================================
     * 3. Centrality: superspreaders
     * ================================================================ */
    printf("\n--- Superspreader Identification (Day 0 PageRank) ---\n");
    double* pr = (double*)malloc((size_t)LN * sizeof(double));
    mc_multilayer_pagerank(net, 0, pr, 0.85, 100, 1e-6);

    printf("  Node PageRank (top 5):\n");
    /* Find top 5 */
    typedef struct { int idx; double val; } Ranked;
    Ranked ranked[12];
    for (int i = 0; i < N; i++) {
        double total = 0.0;
        for (int a = 0; a < L; a++) total += pr[a * N + i];
        ranked[i].idx = i;
        ranked[i].val = total;
    }
    /* Sort descending */
    for (int i = 0; i < N - 1; i++)
        for (int j = i + 1; j < N; j++)
            if (ranked[j].val > ranked[i].val) {
                Ranked tmp = ranked[i];
                ranked[i] = ranked[j];
                ranked[j] = tmp;
            }
    for (int i = 0; i < 5 && i < N; i++) {
        printf("    #%d: Person %d (PR=%.6f)\n", i + 1, ranked[i].idx, ranked[i].val);
    }
    free(pr);

    /* ================================================================
     * 4. Outbreak cluster detection
     * ================================================================ */
    printf("\n--- Outbreak Cluster Detection ---\n");
    MultilayerCommunity* clusters = mc_louvain_multilayer(net, 0.5, 1.0, 10);
    if (clusters) {
        printf("  Number of outbreak clusters: %d\n", clusters->n_communities);
        printf("  Modularity: %.6f\n", clusters->modularity);

        /* Map persons to clusters */
        for (int i = 0; i < N; i++) {
            int c0 = mc_get_community(clusters, 0, 0, i);
            int c1 = mc_get_community(clusters, 0, 1, i);
            int c2 = mc_get_community(clusters, 0, 2, i);
            printf("    Person %2d: [H=%d, W=%d, S=%d]\n", i, c0, c1, c2);
        }
        mc_destroy_community(clusters);
    }

    /* ================================================================
     * 5. Super-diffusion: coupling effect on spread
     * ================================================================ */
    printf("\n--- Super-diffusion Analysis ---\n");
    double Dx_star = md_super_diffusion_threshold(net, 0, 100, 0.1);
    printf("  Super-diffusion threshold D_x* ≈ %.4f\n", Dx_star);

    /* Compare: weak coupling vs strong coupling */
    double* inf_weak = (double*)calloc((size_t)LN, sizeof(double));
    double* inf_strong = (double*)calloc((size_t)LN, sizeof(double));
    inf_weak[0 * N + 0] = 1.0;
    inf_strong[0 * N + 0] = 1.0;

    md_diffuse_euler(net, 0, inf_weak, inf_weak, 5.0, 0.01, 0.1);  /* weak D_x */
    md_diffuse_euler(net, 0, inf_strong, inf_strong, 5.0, 0.01, 5.0); /* strong D_x */

    double spread_weak = 0.0, spread_strong = 0.0;
    for (int i = 0; i < LN; i++) {
        spread_weak += inf_weak[i];
        spread_strong += inf_strong[i];
    }
    printf("  Total spread (D_x=0.1):  %.4f\n", spread_weak);
    printf("  Total spread (D_x=5.0):  %.4f\n", spread_strong);
    printf("  Coupling amplification:  %.2fx\n",
           spread_strong / (spread_weak + 1e-15));
    free(inf_weak); free(inf_strong);

    tmn_destroy(net);
    printf("\n=== Epidemic Analysis Complete ===\n");
    return 0;
}
