#include "nlc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Performance benchmarks for matching and controllability algorithms */

static double now_ms(void) {
    return (double)clock() / (double)(CLOCKS_PER_SEC) * 1000.0;
}

int main(void) {
    nlc_seed_rand(42);
    printf("=== Benchmarks: mini-network-controllability-liu ===\n\n");

    int sizes[] = {50, 100, 200};
    for (int si = 0; si < 3; si++) {
        int N = sizes[si];
        printf("--- N=%d, ER p=0.1 ---\n", N);

        NLCDigraph* g = nlc_digraph_erdos_renyi(N, 0.1);
        if (!g) continue;
        printf("  Created graph: n=%d, m=%d\n", g->n, g->m);

        /* Bipartite construction */
        double t0 = now_ms();
        NLCBipartite* bg = nlc_bipartite_from_digraph(g);
        double t1 = now_ms();
        printf("  Bipartite construction: %.1f ms\n", t1 - t0);

        /* Greedy matching */
        NLCMatching* mg = nlc_matching_create(bg->n_left, bg->n_right);
        double tg0 = now_ms();
        nlc_matching_maximum_greedy(bg, mg);
        double tg1 = now_ms();
        printf("  Greedy matching: |M|=%d, %.1f ms\n", mg->size, tg1 - tg0);
        nlc_matching_free(mg);

        /* DFS matching */
        NLCMatching* md = nlc_matching_create(bg->n_left, bg->n_right);
        double td0 = now_ms();
        nlc_matching_maximum_dfs(bg, md);
        double td1 = now_ms();
        printf("  DFS matching: |M|=%d, %.1f ms\n", md->size, td1 - td0);
        nlc_matching_free(md);

        /* Hopcroft-Karp */
        NLCMatching* mh = nlc_matching_create(bg->n_left, bg->n_right);
        double th0 = now_ms();
        nlc_matching_maximum_hopcroft_karp(bg, mh);
        double th1 = now_ms();
        printf("  Hopcroft-Karp: |M|=%d, %.1f ms\n", mh->size, th1 - th0);
        nlc_matching_free(mh);

        /* Driver node count */
        double td0_2 = now_ms();
        int nd = nlc_driverset_count_minimum(g);
        double td1_2 = now_ms();
        printf("  Driver count N_D=%d, %.1f ms\n", nd, td1_2 - td0_2);

        /* Structural analysis */
        double ts0 = now_ms();
        NLCControllabilityResult* cr = nlc_structural_analyze(g);
        double ts1 = now_ms();
        if (cr) {
            printf("  Structural analysis: %.1f ms (N_D=%d)\n", ts1 - ts0, cr->n_driver_nodes);
            nlc_ctrl_result_free(cr);
        }

        nlc_bipartite_free(bg);
        nlc_digraph_free(g);
        printf("\n");
    }

    printf("=== Done ===\n");
    return 0;
}
