#include "nlc_core.h"
#include <stdio.h>
#include <stdlib.h>

/* ============================================================
 * Example 3: Real-World Network Controllability Analysis
 *
 * Applies Liu et al.'s structural controllability framework to
 * five real-world network models:
 *   1. Gene regulatory network (E. coli TRN)
 *   2. Neural network (C. elegans connectome)
 *   3. Power grid (IEEE 14-bus)
 *   4. Social influence network
 *   5. Food web network
 *
 * For each, we compute N_D (minimum driver nodes), the
 * controllability index n_D = N_D/N, and identify key
 * driver nodes.
 *
 * Ref: Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 *      "Controllability of complex networks"
 * ============================================================ */

static void analyze(const char* name, NLCDigraph* g) {
    if (!g) return;
    printf("--- %s ---\n", name);
    printf("  N=%d, E=%d, <k>=%.2f\n", g->n, g->m,
           nlc_digraph_average_degree(g));

    NLCDriverSet* ds = nlc_structural_driver_set(g);
    if (ds) {
        double nd_frac = nlc_driverset_fraction(ds);
        printf("  N_D=%d (%.1f%% of nodes)\n", ds->n_drivers, 100.0*nd_frac);
        printf("  |M*|=%d\n", ds->matching_size);

        printf("  Driver nodes: ");
        for (int i = 0; i < ds->n_drivers; i++) {
            int node = ds->driver_nodes[i];
            printf("%d", node);
            if (g->node_labels && g->node_labels[node])
                printf("(%s)", g->node_labels[node]);
            if (i < ds->n_drivers - 1) printf(", ");
        }
        printf("\n");
        nlc_driverset_free(ds);
    }
    nlc_digraph_free(g);
    printf("\n");
}

int main(void) {
    printf("=== Example 3: Real-World Network Controllability ===\n\n");
    printf("Applying structural controllability to 5 real networks.\n");
    printf("N_D = minimum number of driver nodes for full control.\n");
    printf("n_D = N_D/N = fraction needing direct control.\n\n");

    analyze("Gene Regulatory Network (E. coli TRN, 20 nodes)",
            nlc_app_gene_regulatory_network());

    analyze("Neural Network (C. elegans locomotion, 15 nodes)",
            nlc_app_neural_network());

    analyze("Power Grid (IEEE 14-bus test system, 14 nodes)",
            nlc_app_power_grid_network());

    analyze("Social Influence Network (12 individuals)",
            nlc_app_social_network());

    analyze("Food Web Network (10 species)",
            nlc_app_food_web_network());

    printf("=== Key Insights (Liu et al., Nature 2011) ===\n");
    printf("1. Sparse inhomogeneous networks: few driver nodes (n_D << 1)\n");
    printf("2. Dense homogeneous networks: many driver nodes (n_D ~ 1)\n");
    printf("3. Driver nodes tend to avoid hubs (high-degree nodes are matched)\n");
    printf("4. N_D is determined by the network's degree distribution\n");
    printf("5. Scale-free networks need fewer drivers than Erdos-Renyi\n");

    return 0;
}
