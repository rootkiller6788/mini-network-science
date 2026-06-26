#include <stdio.h>
#include <stdlib.h>
#include "network_graph.h"
#include "modularity.h"
#include "community_algo.h"
#include "resolution_limit.h"

int main(void) { setvbuf(stdout,NULL,_IONBF,0);
    printf("=== Zachary Karate Club Community Detection ===\n\n");

    /* Load the canonical network */
    NetworkGraph *g = net_karate_club();
    printf("Network: %s\n", g->name);
    printf("Nodes: %d  Edges: %d  Density: %.4f\n",
           g->node_count, g->edge_count, net_density(g));
    printf("Average degree: %.2f  Global clustering: %.4f\n",
           net_avg_degree(g), net_global_clustering(g));

    /* Ground truth: Two factions (Mr. Hi = nodes 0..16, John A = nodes 17..33) */
    Partition ground_truth;
    for (int i = 0; i < 34; i++) {
        ground_truth.assignment[i] = (i <= 16) ? 0 : 1;
    }
    ground_truth.community_count = 2;
    ground_truth.community_size[0] = 17;
    ground_truth.community_size[1] = 17;

    printf("\n--- Ground Truth Modularity ---\n");
    double gt_q = mod_compute_q(g, &ground_truth, 1.0);
    printf("Q(ground truth) = %.6f\n", gt_q);

    /* Run algorithms */
    printf("\n--- Louvain Algorithm ---\n");
    Partition *p_lv = algo_louvain(g, 1.0);
    mod_print_partition(g, p_lv, 1.0);
    double nmi_lv = mod_nmi(&ground_truth, p_lv, 34);
    printf("NMI vs ground truth: %.4f\n", nmi_lv);

    printf("\n--- CNM Fast Greedy ---\n");
    Partition *p_cnm = algo_cnm_fast_greedy(g, 1.0);
    printf("Communities: %d  Q = %.6f\n", p_cnm->community_count, p_cnm->modularity);
    printf("NMI vs ground truth: %.4f\n", mod_nmi(&ground_truth, p_cnm, 34));

    printf("\n--- Spectral Modularity ---\n");
    Partition *p_sp = algo_spectral_modularity(g, 1.0, 5);
    printf("Communities: %d  Q = %.6f\n", p_sp->community_count, p_sp->modularity);
    printf("NMI vs ground truth: %.4f\n", mod_nmi(&ground_truth, p_sp, 34));

    printf("\n--- Leiden Algorithm ---\n");
    Partition *p_ld = algo_leiden(g, 1.0);
    printf("Communities: %d  Q = %.6f\n", p_ld->community_count, p_ld->modularity);

    /* Resolution limit analysis */
    printf("\n--- Resolution Analysis ---\n");
    double threshold = mod_resolution_threshold(g, 1.0);
    printf("Resolution limit threshold: %.1f internal edges\n", threshold);

    /* Compare all algorithms */
    algo_compare_all(g, &ground_truth);

    /* Community quality metrics for Louvain result */
    printf("--- Community Quality (Louvain) ---\n");
    for (int c = 0; c < p_lv->community_count; c++) {
        Community comm;
        comm.size = 0; comm.id = c;
        for (int u = 0; u < g->node_count; u++)
            if (p_lv->assignment[u] == c && comm.size < NET_MAX_NODES)
                comm.members[comm.size++] = u;
        double cond = res_conductance(g, &comm);
        double dens = res_internal_density(g, &comm);
        printf("  Community %d: size=%d, conductance=%.4f, density=%.4f\n",
               c, comm.size, cond, dens);
    }

    /* Cleanup */
    part_free(p_lv);
    part_free(p_cnm);
    part_free(p_sp);
    part_free(p_ld);
    net_free(g);

    printf("\n=== Karate Club Analysis Complete ===\n");
    return 0;
}
