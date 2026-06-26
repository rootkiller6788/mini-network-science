/*
 * example_brain_connectome.c — L7 Application:
 *   Multilayer Brain Connectome Analysis
 *
 * Models the human brain as a temporal multilayer network:
 *   Layer 0: Structural connectivity (DTI tractography)
 *   Layer 1: Functional connectivity (fMRI correlation)
 *   Layer 2: Effective connectivity (DCM causal)
 *   Time: resting-state time windows
 *   Nodes: 8 brain regions (simplified)
 *
 * Demonstrates:
 *   - Von Neumann entropy as a measure of brain complexity
 *   - Versatility: which brain regions play different roles
 *     in structural vs functional networks
 *   - Structural reducibility: are functional and structural
 *     layers redundant or complementary?
 *   - Layer mixing: how information flows between structural
 *     and functional connectivity patterns
 *
 * L7 Application: Neuroscience (brain connectome, NIH)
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

/* 8 simplified brain regions */
const char* brain_regions[] = {
    "L-PFC",  "R-PFC",   /* Left/Right Prefrontal Cortex */
    "L-M1",   "R-M1",    /* Left/Right Primary Motor */
    "L-V1",   "R-V1",    /* Left/Right Primary Visual */
    "L-HPC",  "R-HPC"    /* Left/Right Hippocampus */
};

int main(void) {
    printf("=== Multilayer Brain Connectome Analysis ===\n\n");

    int N = 8, L = 3, T = 5;
    TemporalMultilayerNetwork* net = tmn_create(T, L, N);
    if (!net) return 1;

    tmn_set_layer_name(net, 0, "Structural (DTI)");
    tmn_set_layer_name(net, 1, "Functional (fMRI)");
    tmn_set_layer_name(net, 2, "Effective (DCM)");

    /* Build synthetic but realistic connectivity patterns */

    /* Structural layer: stable, symmetric, strong intra-hemisphere */
    for (int t = 0; t < T; t++) {
        /* Intra-hemisphere structural connections */
        tmn_add_intralayer_edge(net, t, 0, 0, 2, 0.9); /* L-PFC ↔ L-M1 */
        tmn_add_intralayer_edge(net, t, 0, 0, 4, 0.7); /* L-PFC ↔ L-V1 */
        tmn_add_intralayer_edge(net, t, 0, 2, 6, 0.5); /* L-M1  ↔ L-HPC */
        tmn_add_intralayer_edge(net, t, 0, 4, 6, 0.4); /* L-V1  ↔ L-HPC */

        tmn_add_intralayer_edge(net, t, 0, 1, 3, 0.9); /* R-PFC ↔ R-M1 */
        tmn_add_intralayer_edge(net, t, 0, 1, 5, 0.7); /* R-PFC ↔ R-V1 */
        tmn_add_intralayer_edge(net, t, 0, 3, 7, 0.5); /* R-M1  ↔ R-HPC */
        tmn_add_intralayer_edge(net, t, 0, 5, 7, 0.4); /* R-V1  ↔ R-HPC */

        /* Inter-hemisphere (corpus callosum proxy) */
        tmn_add_intralayer_edge(net, t, 0, 0, 1, 0.6); /* L-PFC ↔ R-PFC */
        tmn_add_intralayer_edge(net, t, 0, 2, 3, 0.5); /* L-M1  ↔ R-M1 */
        tmn_add_intralayer_edge(net, t, 0, 4, 5, 0.5); /* L-V1  ↔ R-V1 */
        tmn_add_intralayer_edge(net, t, 0, 6, 7, 0.3); /* L-HPC ↔ R-HPC */
    }

    /* Functional layer: time-varying correlations */
    /* Resting-state networks fluctuate */
    double fmri_patterns[5][8] = {
        /* t=0: Default Mode Network dominant */
        {0.0, 0.0, 0.0, 0.0, 0.6, 0.6, 0.8, 0.8},
        /* t=1: Motor network active */
        {0.3, 0.3, 0.8, 0.8, 0.1, 0.1, 0.1, 0.1},
        /* t=2: Visual network active */
        {0.1, 0.1, 0.1, 0.1, 0.8, 0.8, 0.2, 0.2},
        /* t=3: Mixed */
        {0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.4, 0.4},
        /* t=4: Default Mode again */
        {0.1, 0.1, 0.1, 0.1, 0.5, 0.5, 0.9, 0.9}
    };

    for (int t = 0; t < T; t++) {
        /* Functional connections based on co-activation patterns */
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                double corr = fmri_patterns[t][i] * fmri_patterns[t][j];
                if (corr > 0.1) {
                    tmn_add_intralayer_edge(net, t, 1, i, j, corr);
                }
            }
        }
    }

    /* Effective connectivity: causal (directed, but we use undirected proxy) */
    for (int t = 0; t < T; t++) {
        /* PFC → motor pathways */
        tmn_add_intralayer_edge(net, t, 2, 0, 2, 0.7);
        tmn_add_intralayer_edge(net, t, 2, 1, 3, 0.7);
        /* PFC → visual */
        tmn_add_intralayer_edge(net, t, 2, 0, 4, 0.5);
        tmn_add_intralayer_edge(net, t, 2, 1, 5, 0.5);
        /* Hippocampus → PFC (memory retrieval) */
        tmn_add_intralayer_edge(net, t, 2, 6, 0, 0.4);
        tmn_add_intralayer_edge(net, t, 2, 7, 1, 0.4);
    }

    /* Inter-layer coupling: structural constrains functional/effective */
    for (int t = 0; t < T; t++) {
        for (int i = 0; i < N; i++) {
            tmn_add_interlayer_edge(net, t, 0, 1, i, i, 0.4);
            tmn_add_interlayer_edge(net, t, 0, 2, i, i, 0.3);
            tmn_add_interlayer_edge(net, t, 1, 2, i, i, 0.2);
        }
    }

    tmn_print_summary(net);
    printf("\n");

    /* ================================================================
     * 1. Von Neumann Entropy: Brain Complexity
     * ================================================================ */
    printf("--- Brain Complexity (Von Neumann Entropy) ---\n");
    for (int t = 0; t < T; t++) {
        double S = sa_von_neumann_entropy(net, t);
        printf("  Time window %d: S_VN = %.6f\n", t, S);
    }

    /* Entropy evolution: higher entropy = more complex brain state */
    printf("  (Higher S_VN → more heterogeneous connectivity pattern)\n");

    /* ================================================================
     * 2. Versatility: Multi-role brain regions
     * ================================================================ */
    printf("\n--- Region Versatility (Layer-specific roles) ---\n");
    double* versatility = (double*)malloc((size_t)N * sizeof(double));
    mc_versatility(net, 0, versatility, 0.85, 100, 1e-6);

    printf("  Versatility scores:\n");
    for (int i = 0; i < N; i++) {
        printf("    %-8s: %.6f %s\n", brain_regions[i], versatility[i],
               versatility[i] > 0.005 ? "(multi-role hub)" : "(specialized)");
    }
    free(versatility);

    /* ================================================================
     * 3. Structural Reducibility: Layer redundancy
     * ================================================================ */
    printf("\n--- Layer Reducibility Analysis ---\n");
    double jsd_01 = sa_layer_js_distance(net, 0, 0, 1);
    double jsd_02 = sa_layer_js_distance(net, 0, 0, 2);
    double jsd_12 = sa_layer_js_distance(net, 0, 1, 2);

    printf("  JSD(Structural, Functional): %.6f\n", jsd_01);
    printf("  JSD(Structural, Effective):  %.6f\n", jsd_02);
    printf("  JSD(Functional, Effective):  %.6f\n", jsd_12);

    if (jsd_01 < 0.3) {
        printf("  → Structural and functional layers are largely redundant\n");
    } else {
        printf("  → Each layer provides distinct information about the brain\n");
    }

    double* reduc = (double*)malloc((size_t)(L * L) * sizeof(double));
    sa_reducibility_matrix(net, 0, reduc);
    printf("  Reducibility matrix:\n");
    printf("            Struct  Func    Eff\n");
    for (int a = 0; a < L; a++) {
        printf("    %-8s", (a == 0) ? "Struct" : (a == 1) ? "Func" : "Eff");
        for (int b = 0; b < L; b++) {
            printf("%.4f  ", reduc[a * L + b]);
        }
        printf("\n");
    }
    free(reduc);

    /* ================================================================
     * 4. Multilayer Centrality
     * ================================================================ */
    printf("\n--- Multilayer Centrality (Time 0) ---\n");
    int LN = L * N;
    double* pr_all = (double*)malloc((size_t)LN * sizeof(double));
    mc_multilayer_pagerank(net, 0, pr_all, 0.85, 100, 1e-6);

    printf("  Region centrality (aggregated over layers):\n");
    for (int i = 0; i < N; i++) {
        printf("    %-8s: struct=%.4f func=%.4f eff=%.4f total=%.4f\n",
               brain_regions[i],
               pr_all[0 * N + i], pr_all[1 * N + i], pr_all[2 * N + i],
               pr_all[0 * N + i] + pr_all[1 * N + i] + pr_all[2 * N + i]);
    }
    free(pr_all);

    /* ================================================================
     * 5. Information flow: Diffusion between layers
     * ================================================================ */
    printf("\n--- Cross-Layer Information Flow ---\n");
    double* coh = (double*)malloc((size_t)(L * L) * sizeof(double));
    md_layer_coherence(net, 0, 1.0, coh);

    printf("  Layer coherence matrix:\n");
    printf("            Struct  Func    Eff\n");
    for (int a = 0; a < L; a++) {
        printf("    %-8s", (a == 0) ? "Struct" : (a == 1) ? "Func" : "Eff");
        for (int b = 0; b < L; b++) {
            printf("%.4f  ", coh[a * L + b]);
        }
        printf("\n");
    }
    free(coh);

    /* ================================================================
     * 6. Community detection: Functional networks
     * ================================================================ */
    printf("\n--- Resting-State Network Detection ---\n");
    MultilayerCommunity* networks = mc_louvain_multilayer(net, 0.3, 1.0, 10);
    if (networks) {
        printf("  Networks found: %d (Modularity: %.4f)\n",
               networks->n_communities, networks->modularity);
        printf("  Network assignments (t=0):\n");
        for (int a = 0; a < L; a++) {
            printf("    Layer %d: ", a);
            for (int i = 0; i < N; i++) {
                printf("%d ", mc_get_community(networks, 0, a, i));
            }
            printf("\n");
        }
        mc_destroy_community(networks);
    }

    tmn_destroy(net);
    printf("\n=== Brain Connectome Analysis Complete ===\n");
    return 0;
}
