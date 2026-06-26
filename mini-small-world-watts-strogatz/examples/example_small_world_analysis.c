/**
 * example_small_world_analysis.c ? Full small-world analysis with metrics
 *
 * Demonstrates: comprehensive small-world metrics, centrality measures,
 * community detection, network comparison.
 *
 * L6: Canonical problem ? small-world network classification
 * L7: Application ? social network analysis, brain connectivity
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
    printf("=== Comprehensive Small-World Network Analysis ===\n\n");

    /* Generate a WS small-world network */
    int n = 50, k = 6;
    double p = 0.05;
    printf("Network: WS model n=%d, k=%d, p=%.3f\n", n, k, p);

    adj_list_t *ws = ws_generate_simple(n, k, p, 42);

    /* 1. Small-world metrics */
    printf("\n--- Small-World Metrics ---\n");
    small_world_metrics_t *swm = small_world_analyze(ws);
    if (swm) {
        printf("  Clustering C:           %.4f\n", swm->global_clustering);
        printf("  Path length L:          %.4f\n", swm->avg_path_length);
        printf("  Diameter:               %.0f\n", swm->diameter);
        printf("  Random clustering C_r:  %.4f\n", swm->random_clustering);
        printf("  Random path length L_r: %.4f\n", swm->random_path_length);
        printf("  Lattice clustering C_l: %.4f\n", swm->lattice_clustering);
        printf("  Lattice path length L_l: %.4f\n", swm->lattice_path_length);
        printf("  sigma = (C/C_r)/(L/L_r): %.4f\n", swm->sigma);
        printf("  omega = L_r/L - C/C_l:  %.4f\n", swm->omega);
        printf("  Small-world?            %s\n",
               swm->is_small_world ? "YES" : "NO");
        small_world_metrics_free(swm);
    }

    /* 2. Clustering analysis */
    printf("\n--- Clustering Analysis ---\n");
    double C_ws = global_clustering_ws_mean(ws);
    double C_tri = global_clustering_triangle_count(ws);
    printf("  Global C (WS mean):     %.4f\n", C_ws);
    printf("  Global C (transitivity): %.4f\n", C_tri);
    int triangles = count_triangles(ws);
    int triples = count_connected_triples(ws);
    printf("  Triangles:              %d\n", triangles);
    printf("  Connected triples:      %d\n", triples);

    local_clustering_t *lc = local_clustering_all(ws);
    if (lc) {
        printf("  Mean local C:           %.4f\n", lc->mean_local_cc);
        printf("  Local C range:          [%.4f, %.4f]\n",
               lc->min_local_cc, lc->max_local_cc);
        local_clustering_free(lc);
    }

    /* 3. Path length distribution */
    printf("\n--- Path Length Statistics ---\n");
    path_length_stats_t *pl_stats = compute_path_length_stats(ws);
    if (pl_stats) {
        printf("  Characteristic path L:  %.4f\n", pl_stats->characteristic_path);
        printf("  Diameter D:             %d\n", pl_stats->diameter);
        printf("  Harmonic mean path:     %.4f\n", pl_stats->harmonic_mean_path);
        printf("  Network efficiency:     %.4f\n", pl_stats->efficiency);
        printf("  Reachable pairs:        %d\n", pl_stats->num_pairs);
        printf("  Components:             %d\n", pl_stats->num_components);
        path_length_stats_free(pl_stats);
    }

    /* 4. Centrality measures */
    printf("\n--- Centrality (sample of 5 nodes) ---\n");
    double *closeness = closeness_centrality(ws);
    if (closeness) {
        printf("  Closeness centrality (top 5 by value):\n");
        for (int i = 0; i < 5 && i < n; i++) {
            printf("    Node %d: %.4f\n", i, closeness[i]);
        }
        free(closeness);
    }

    /* 5. Degree analysis */
    printf("\n--- Degree Analysis ---\n");
    degree_seq_t *seq = degree_seq_from_adjlist(ws);
    if (seq) {
        printf("  Min degree:             %d\n", seq->min_deg);
        printf("  Max degree:             %d\n", seq->max_deg);
        printf("  Mean degree:            %.2f\n", seq->mean_deg);
        printf("  Gini coefficient:       %.4f\n", degree_gini_coefficient(seq));
        degree_dist_t *dist = degree_dist_from_seq(seq);
        if (dist) {
            printf("  Degree distribution:\n");
            degree_dist_print(dist);
            degree_dist_free(dist);
        }
        degree_seq_free(seq);
    }

    /* 6. Assortativity */
    printf("\n--- Degree Assortativity ---\n");
    double r = degree_assortativity(ws);
    printf("  Assortativity r:        %.4f\n", r);
    printf("  Type:                   %s\n",
           r > 0.1 ? "Assortative" : (r < -0.1 ? "Disassortative" : "Neutral"));

    /* 7. Resilience */
    printf("\n--- Network Resilience ---\n");
    int lcc_10 = random_failure_resilience(ws, 0.10, 42);
    int lcc_30 = random_failure_resilience(ws, 0.30, 42);
    int lcc_50 = random_failure_resilience(ws, 0.50, 42);
    int lcc_target_10 = targeted_attack_resilience(ws, 0.10);
    int lcc_target_30 = targeted_attack_resilience(ws, 0.30);
    printf("  Random failure 10%%:    LCC=%d/%d (%.0f%%)\n",
           lcc_10, n, 100.0*lcc_10/n);
    printf("  Random failure 30%%:    LCC=%d/%d (%.0f%%)\n",
           lcc_30, n, 100.0*lcc_30/n);
    printf("  Random failure 50%%:    LCC=%d/%d (%.0f%%)\n",
           lcc_50, n, 100.0*lcc_50/n);
    printf("  Targeted attack 10%%:   LCC=%d/%d (%.0f%%)\n",
           lcc_target_10, n, 100.0*lcc_target_10/n);
    printf("  Targeted attack 30%%:   LCC=%d/%d (%.0f%%)\n",
           lcc_target_30, n, 100.0*lcc_target_30/n);

    adj_list_free(ws);

    printf("\n=== Analysis Complete ===\n");
    printf("This demonstrates the key properties of small-world networks:\n");
    printf("  1. High clustering coefficient (C >> C_random)\n");
    printf("  2. Short average path length (L ? L_random ? log n)\n");
    printf("  3. Resilience to random failure (high connectivity)\n");
    printf("  4. Vulnerability to targeted attacks (hub removal)\n");

    return 0;
}
