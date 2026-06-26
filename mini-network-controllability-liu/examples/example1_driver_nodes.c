#include "nlc_core.h"
#include <stdio.h>
#include <stdlib.h>

/* ============================================================
 * Example 1: Minimum Driver Node Identification
 *
 * Demonstrates Liu et al.'s minimum input theorem on several
 * small network topologies. For each network, we compute the
 * bipartite representation, find the maximum matching, and
 * identify the minimum set of driver nodes.
 *
 * N_D = max{1, N - |M*|}
 *
 * Networks tested:
 *   - Directed chain (1 driver)
 *   - Directed cycle (1 driver, any node)
 *   - Star network (N-1 drivers, hub is controlled)
 *   - Random Erdos-Renyi graph
 * ============================================================ */

int main(void) {
    nlc_seed_rand(12345);
    printf("=== Example 1: Driver Node Identification ===\n\n");

    /* 1. Directed chain: 0->1->2->3->4 */
    printf("--- Directed Chain (5 nodes) ---\n");
    NLCDigraph* chain = nlc_digraph_create(5);
    for (int i = 0; i < 4; i++)
        nlc_digraph_add_edge(chain, i, i+1, 1.0);
    nlc_digraph_print(chain);

    NLCDriverSet* ds_chain = nlc_structural_driver_set(chain);
    nlc_driverset_print(ds_chain);
    printf("Interpretation: Node 4 (leaf) is unmatched, needs external input.\n\n");

    /* 2. Directed cycle: 0->1->2->3->0 */
    printf("--- Directed Cycle (4 nodes) ---\n");
    NLCDigraph* cycle = nlc_digraph_create(4);
    for (int i = 0; i < 4; i++)
        nlc_digraph_add_edge(cycle, i, (i+1)%4, 1.0);

    NLCDriverSet* ds_cycle = nlc_structural_driver_set(cycle);
    nlc_driverset_print(ds_cycle);
    printf("Interpretation: Cycle has perfect matching (|M*|=4). N_D=1, any node can drive.\n\n");

    /* 3. Star network: center (0) -> leaves (1,2,3,4) */
    printf("--- Star Network (5 nodes) ---\n");
    NLCDigraph* star = nlc_digraph_create(5);
    for (int i = 1; i < 5; i++)
        nlc_digraph_add_edge(star, 0, i, 1.0);

    NLCDriverSet* ds_star = nlc_structural_driver_set(star);
    nlc_driverset_print(ds_star);
    printf("Interpretation: Hub (node 0) matches all leaves. Leaves are drivers.\n");
    printf("  N_D = %d: most nodes need external control in a star.\n\n", ds_star->n_drivers);

    /* 4. Random graph */
    printf("--- Erdos-Renyi G(10, 0.2) ---\n");
    NLCDigraph* er = nlc_digraph_erdos_renyi(10, 0.2);
    int nd = nlc_structural_min_drivers(er);
    printf("  N=%d, E=%d, N_D=%d (%.1f%%)\n",
           er->n, er->m, nd, 100.0*(double)nd/(double)er->n);

    /* Summary */
    printf("=== Summary ===\n");
    printf("Chain (N=5):    N_D=%d\n", ds_chain->n_drivers);
    printf("Cycle (N=4):    N_D=%d\n", ds_cycle->n_drivers);
    printf("Star  (N=5):    N_D=%d\n", ds_star->n_drivers);
    printf("ER    (N=10):   N_D=%d\n", nd);

    nlc_driverset_free(ds_chain);
    nlc_driverset_free(ds_cycle);
    nlc_driverset_free(ds_star);
    nlc_digraph_free(chain);
    nlc_digraph_free(cycle);
    nlc_digraph_free(star);
    nlc_digraph_free(er);
    return 0;
}
