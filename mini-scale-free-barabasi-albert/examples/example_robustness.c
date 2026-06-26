/**
 * @file example_robustness.c
 * @brief Example: Compare robustness of scale-free vs Erdős-Rényi networks
 *        under random failure and targeted attack.
 *
 * Demonstrates:
 *   - Scale-free network robustness: tolerant to random failure,
 *     fragile to targeted attack
 *   - Erdős-Rényi random graph as baseline
 *   - Percolation threshold computation
 *   - Giant component tracking during node removal
 *   - Critical fraction estimation
 *
 * This is a canonical problem in network science showing the
 * "Achilles' heel" of scale-free networks: robustness to error,
 * vulnerability to attack.
 *
 * Reference: Albert, Jeong, Barabási, Nature 406, 378 (2000)
 */

#include "scale_free.h"
#include "barabasi_albert.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ---------------------------------------------------------------------------
 * Generate an Erdős-Rényi G(N, p) random graph for comparison.
 * This serves as the "null model" — a network with Poisson degree
 * distribution where no hubs exist.
 * -------------------------------------------------------------------------*/

static sf_graph_t *generate_er_graph(int32_t N, double p, int32_t seed) {
    sf_graph_t *g = sf_graph_alloc(N, false);
    if (!g) return NULL;

    for (int32_t i = 0; i < N; i++) sf_graph_add_node(g);

    /* Simple LCG for reproducibility */
    int32_t rng = seed;
    for (int32_t i = 0; i < N; i++) {
        for (int32_t j = i + 1; j < N; j++) {
            rng = rng * 1103515245 + 12345;
            double u = (double)((rng >> 16) & 0x7FFFFFFF) / 2147483647.0;
            if (u < p) {
                sf_graph_add_edge(g, i, j);
            }
        }
    }
    return g;
}

int main(void) {
    printf("══════════════════════════════════════════════\n");
    printf("  Network Robustness: Scale-Free vs Random\n");
    printf("══════════════════════════════════════════════\n\n");

    int32_t N = 200;
    double mean_degree = 6.0;

    /* --- Generate scale-free network --- */
    printf("Generating scale-free (BA) network, N=%d...\n", N);
    ba_params_t ba_params = {
        .m0 = 4,
        .m  = (int32_t)(mean_degree / 2.0),  /* <k> ≈ 2m = 6 */
        .N  = N,
        .seed = 42
    };

    sf_graph_t *g_sf = ba_generate(&ba_params);
    if (!g_sf) { fprintf(stderr, "BA generation failed.\n"); return 1; }
    printf("  Scale-free: N=%d, E=%d, <k>=%.3f\n",
           g_sf->num_nodes, g_sf->num_edges,
           2.0 * (double)g_sf->num_edges / (double)g_sf->num_nodes);

    /* --- Generate Erdős-Rényi network --- */
    printf("Generating Erdős-Rényi network, N=%d, p=%.4f...\n",
           N, mean_degree / (double)(N - 1));
    sf_graph_t *g_er = generate_er_graph(N, mean_degree / (double)(N - 1), 99);
    if (!g_er) { fprintf(stderr, "ER generation failed.\n"); sf_graph_free(g_sf); return 1; }
    printf("  Erdős-Rényi: N=%d, E=%d, <k>=%.3f\n",
           g_er->num_nodes, g_er->num_edges,
           2.0 * (double)g_er->num_edges / (double)g_er->num_nodes);

    /* --- Percolation thresholds --- */
    printf("\n--- Percolation Thresholds ---\n");
    double pc_sf = nm_percolation_threshold(g_sf);
    double pc_er = nm_percolation_threshold(g_er);
    printf("  Scale-free: p_c = %.6f\n", pc_sf);
    printf("  Erdős-Rényi: p_c = %.6f\n", pc_er);
    printf("  Interpretation: p_c ≈ 0 for SF → always connected\n");
    printf("                  p_c > 0 for ER → disconnected below threshold\n");

    /* --- Robustness: Random Removal --- */
    printf("\n--- Random Node Removal ---\n");

    double *S_sf_rand, *f_sf_rand, *S_er_rand, *f_er_rand;
    int32_t n1, n2;

    nm_random_removal(g_sf, 0.05, &S_sf_rand, &f_sf_rand, &n1);
    nm_random_removal(g_er, 0.05, &S_er_rand, &f_er_rand, &n2);

    printf("  %8s  %12s  %12s\n", "f_removed", "S_SF", "S_ER");
    for (int32_t i = 0; i < n1 && i < n2; i++) {
        printf("  %8.3f  %12.6f  %12.6f\n",
               f_sf_rand[i], S_sf_rand[i],
               (i < n2) ? S_er_rand[i] : 0.0);
    }

    double fc_sf_rand = nm_critical_fraction(S_sf_rand, f_sf_rand, n1);
    double fc_er_rand = nm_critical_fraction(S_er_rand, f_er_rand, n2);
    printf("\n  Critical fraction (random): SF = %.3f, ER = %.3f\n",
           fc_sf_rand, fc_er_rand);
    printf("  → Scale-free network survives to larger f (more robust)\n");

    free(S_sf_rand); free(f_sf_rand);
    free(S_er_rand); free(f_er_rand);

    /* --- Robustness: Targeted Removal (Degree-Based Attack) --- */
    printf("\n--- Targeted Node Removal (Degree-Based Attack) ---\n");

    double *S_sf_targ, *f_sf_targ, *S_er_targ, *f_er_targ;

    nm_targeted_removal(g_sf, 0.05, &S_sf_targ, &f_sf_targ, &n1);
    nm_targeted_removal(g_er, 0.05, &S_er_targ, &f_er_targ, &n2);

    printf("  %8s  %12s  %12s\n", "f_removed", "S_SF", "S_ER");
    for (int32_t i = 0; i < n1 && i < n2; i++) {
        printf("  %8.3f  %12.6f  %12.6f\n",
               f_sf_targ[i], S_sf_targ[i],
               (i < n2) ? S_er_targ[i] : 0.0);
    }

    double fc_sf_targ = nm_critical_fraction(S_sf_targ, f_sf_targ, n1);
    double fc_er_targ = nm_critical_fraction(S_er_targ, f_er_targ, n2);
    printf("\n  Critical fraction (targeted): SF = %.3f, ER = %.3f\n",
           fc_sf_targ, fc_er_targ);
    printf("  → Scale-free network collapses much faster under attack!\n");

    free(S_sf_targ); free(f_sf_targ);
    free(S_er_targ); free(f_er_targ);

    /* --- Summary --- */
    printf("\n--- Summary ---\n");
    printf("  Network Type   |  Random f_c  |  Targeted f_c  |  Resilience\n");
    printf("  ---------------|--------------|----------------|------------\n");
    printf("  Scale-Free     |    %.3f      |     %.3f       |  Fragile to attack\n",
           fc_sf_rand, fc_sf_targ);
    printf("  Erdős-Rényi    |    %.3f      |     %.3f       |  Uniform resilience\n",
           fc_er_rand, fc_er_targ);
    printf("\n  Conclusion: Scale-free networks exhibit the \"robust-yet-fragile\"\n");
    printf("  property — highly resilient to random failures but extremely\n");
    printf("  vulnerable to targeted attacks on hubs.\n");

    /* --- Network structure comparison --- */
    printf("\n--- Degree Structure Comparison ---\n");

    int32_t max_deg_sf = 0, max_deg_er = 0;
    int32_t num_hubs_sf = 0, num_hubs_er = 0;
    double mean_k_sf = 0.0, mean_k_er = 0.0;

    for (int32_t i = 0; i < N; i++) {
        int32_t d_sf = g_sf->degree[i];
        int32_t d_er = g_er->degree[i];
        if (d_sf > max_deg_sf) max_deg_sf = d_sf;
        if (d_er > max_deg_er) max_deg_er = d_er;
        if (d_sf > 3 * (int32_t)mean_degree) num_hubs_sf++;
        if (d_er > 3 * (int32_t)mean_degree) num_hubs_er++;
        mean_k_sf += (double)d_sf;
        mean_k_er += (double)d_er;
    }
    mean_k_sf /= N;
    mean_k_er /= N;

    printf("  Max degree:      SF = %d, ER = %d\n", max_deg_sf, max_deg_er);
    printf("  Nodes with k > 3<k>: SF = %d, ER = %d\n", num_hubs_sf, num_hubs_er);
    printf("  SF hubs make it robust to random failure (rare to hit a hub)\n");
    printf("  SF hubs make it fragile to targeted attack (hubs are critical)\n");

    /* Cleanup */
    sf_graph_free(g_sf);
    sf_graph_free(g_er);

    printf("\n══════════════════════════════════════════════\n");
    printf("  Robustness analysis complete.\n");
    printf("══════════════════════════════════════════════\n");

    return 0;
}
