#include <stdio.h>
#include <stdlib.h>
#include "network_graph.h"
#include "modularity.h"
#include "community_algo.h"
#include "resolution_limit.h"

int main(void) { setvbuf(stdout,NULL,_IONBF,0);
    printf("=== Dolphin Social Network Community Detection ===\n\n");

    /* Load the canonical dolphin network */
    NetworkGraph *g = net_dolphin_network();
    printf("Network: %s\n", g->name);
    printf("Nodes: %d  Edges: %d\n", g->node_count, g->edge_count);
    printf("Density: %.4f  Avg degree: %.2f\n",
           net_density(g), net_avg_degree(g));
    printf("Global clustering: %.4f  Assortativity: %.4f\n",
           net_global_clustering(g), net_assortativity(g));

    /* Ground truth: Two communities based on observed dolphin groups
     * (after a key dolphin temporarily left).
     * Community A: nodes 0..30 roughly, Community B: nodes 31..61 roughly.
     */
    Partition ground_truth;
    for (int i = 0; i < 62; i++)
        ground_truth.assignment[i] = (i < 31) ? 0 : 1;
    ground_truth.community_count = 2;
    ground_truth.community_size[0] = 31;
    ground_truth.community_size[1] = 31;

    double gt_q = mod_compute_q(g, &ground_truth, 1.0);
    printf("\nGround truth modularity Q = %.6f\n", gt_q);

    /* Run and compare all algorithms */
    printf("\n--- Algorithm Comparison ---\n");
    algo_compare_all(g, &ground_truth);

    /* Detailed Louvain analysis */
    printf("--- Detailed Louvain Analysis ---\n");
    Partition *p = algo_louvain(g, 1.0);
    if (!p) { net_free(g); return 1; }

    mod_print_partition(g, p, 1.0);

    /* Community-by-community analysis */
    printf("\n--- Per-Community Metrics ---\n");
    printf("%4s %6s %12s %12s %12s\n",
           "ID", "Size", "Conductance", "Expansion", "Int.Density");

    for (int c = 0; c < p->community_count; c++) {
        Community comm;
        comm.size = 0; comm.id = c;
        for (int u = 0; u < g->node_count; u++)
            if (p->assignment[u] == c && comm.size < NET_MAX_NODES)
                comm.members[comm.size++] = u;

        double cond = res_conductance(g, &comm);
        double expn = res_expansion(g, &comm);
        double dens = res_internal_density(g, &comm);

        printf("%4d %6d %12.4f %12.4f %12.4f\n",
               c, comm.size, cond, expn, dens);
    }

    /* Resolution limit analysis */
    printf("\n--- Resolution Limit Analysis ---\n");
    double threshold = mod_resolution_threshold(g, 1.0);
    printf("Minimum detectable community size: %.1f internal edges\n", threshold);

    int32_t risk_pairs[NET_MAX_COMMUNITIES * 2];
    int n_risk = res_find_risk_pairs(g, p, risk_pairs, NET_MAX_COMMUNITIES);
    printf("Community pairs at merge risk: %d\n", n_risk);

    /* Temporal similarity (comparing Louvain vs CNM as if time snapshots) */
    printf("\n--- Cross-Algorithm Comparison ---\n");
    Partition *p_cnm = algo_cnm_fast_greedy(g, 1.0);
    if (p_cnm) {
        double nmi = mod_nmi(p, p_cnm, g->node_count);
        double ari = mod_adjusted_rand_index(p, p_cnm, g->node_count);
        double vi = algo_variation_of_information(p, p_cnm, g->node_count);
        double fm = algo_fowlkes_mallows(p, p_cnm, g->node_count);
        printf("Louvain vs CNM: NMI=%.4f ARI=%.4f VI=%.4f FM=%.4f\n",
               nmi, ari, vi, fm);
        part_free(p_cnm);
    }

    /* Coverage and performance */
    printf("\n--- Overall Quality ---\n");
    printf("Coverage: %.4f\n", mod_coverage(g, p));
    printf("Performance: %.4f\n", mod_performance(g, p));
    printf("Normalized Q: %.4f\n", mod_normalized_q(g, p, 1.0));

    /* Z-score significance */
    double z = mod_significance_z(g, p, 10);
    printf("Z-score: %.4f (%s significant)\n", z,
           z > 2.0 ? "highly" : z > 1.0 ? "moderately" : "not");

    /* Cleanup */
    part_free(p);
    net_free(g);

    printf("\n=== Dolphin Network Analysis Complete ===\n");
    return 0;
}
