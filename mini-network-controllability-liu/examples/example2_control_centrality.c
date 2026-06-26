#include "nlc_core.h"
#include <stdio.h>
#include <stdlib.h>

/* ============================================================
 * Example 2: Control Centrality Ranking
 *
 * Demonstrates control centrality C_c(i) computation and ranking.
 * For each node i, C_c(i) = fraction of network states controllable
 * when node i is the sole driver.
 *
 * We build a hierarchical network where the root node has the
 * highest controllability, then rank all nodes by C_c.
 * ============================================================ */

int main(void) {
    printf("=== Example 2: Control Centrality ===\n\n");

    /* Build a hierarchical tree-like network:
     *        0
     *       / \
     *      1   2
     *     / \   \
     *    3   4   5
     *           / \
     *          6   7
     *
     * Node 0 should have highest C_c (can reach all 7 others).
     * Leaf nodes (3,4,6,7) have lowest C_c.
     */
    NLCDigraph* g = nlc_digraph_create(8);
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 0, 2, 1.0);
    nlc_digraph_add_edge(g, 1, 3, 1.0);
    nlc_digraph_add_edge(g, 1, 4, 1.0);
    nlc_digraph_add_edge(g, 2, 5, 1.0);
    nlc_digraph_add_edge(g, 5, 6, 1.0);
    nlc_digraph_add_edge(g, 5, 7, 1.0);

    nlc_digraph_set_label(g, 0, "Root");
    nlc_digraph_set_label(g, 3, "Leaf1");
    nlc_digraph_set_label(g, 4, "Leaf2");
    nlc_digraph_set_label(g, 6, "Leaf3");
    nlc_digraph_set_label(g, 7, "Leaf4");

    printf("Network: 8-node hierarchical tree\n");

    /* Compute control centrality */
    NLCControlCentrality* cc = nlc_centrality_create(g->n);
    nlc_centrality_compute(cc, g);

    /* Rank by centrality */
    int* ranking = (int*)malloc((size_t)g->n * sizeof(int));
    int top_node = nlc_centrality_rank(cc, g->n, ranking);

    printf("\nControl Centrality Ranking:\n");
    printf("%-8s %-12s %-20s %s\n", "Rank", "Node", "C_c", "Dim");
    printf("-----------------------------------------------\n");
    for (int i = 0; i < g->n; i++) {
        printf("%-8d %-12d %-20.4f %d\n",
               i+1, cc[i].node_id, cc[i].control_centrality,
               cc[i].controllable_dim);
    }

    printf("\nTop control node: %d (C_c=%.4f, controls %d/%d states)\n",
           top_node, cc[0].control_centrality, cc[0].controllable_dim, g->n);

    /* Also show matching-based centrality */
    printf("\nMatching contribution (1.0=always matched, 0.0=always driver):\n");
    for (int i = 0; i < g->n; i++) {
        double mc = nlc_centrality_matching_contribution(g, i);
        printf("  Node %d: %.1f\n", i, mc);
    }

    free(ranking);
    nlc_centrality_free(cc);
    nlc_digraph_free(g);
    return 0;
}
