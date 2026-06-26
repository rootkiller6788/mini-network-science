/**
 * bench_ws.c ? Performance benchmarks for WS small-world model
 *
 * Benchmarks: WS generation, clustering computation, path length,
 * betweenness centrality for increasing network sizes.
 */
#include "graph_core.h"
#include "ws_model.h"
#include "small_world.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

static double get_time_ms(clock_t start, clock_t end) {
    return 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Watts-Strogatz Model Benchmarks ===\n\n");

    int sizes[] = {50, 100, 200};
    int k = 6;

    printf("%8s %12s %12s %12s %12s %12s\n",
           "n", "WS gen(ms)", "C(ms)", "L(ms)", "BC(ms)", "m_edges");
    printf("%8s %12s %12s %12s %12s %12s\n",
           "--------", "------------", "------------",
           "------------", "------------", "------------");

    for (int si = 0; si < 3; si++) {
        int n = sizes[si];
        int m_expected = n * k / 2; (void)m_expected;

        /* Benchmark WS generation */
        clock_t t0 = clock();
        adj_list_t *ws = ws_generate_simple(n, k, 0.05, 42);
        clock_t t1 = clock();
        double t_gen = get_time_ms(t0, t1);

        /* Benchmark clustering */
        clock_t t2 = clock();
        double c = global_clustering_ws_mean(ws);
        clock_t t3 = clock();
        double t_c = get_time_ms(t2, t3);

        /* Benchmark path length */
        clock_t t4 = clock();
        path_length_stats_t *stats = compute_path_length_stats(ws);
        clock_t t5 = clock();
        double t_l = get_time_ms(t4, t5);
        double L = stats ? stats->characteristic_path : 0.0;
        if (stats) path_length_stats_free(stats);

        /* Benchmark betweenness centrality (Brandes, O(n*m)) */
        clock_t t6 = clock();
        double *bc = betweenness_centrality(ws);
        clock_t t7 = clock();
        double t_bc = get_time_ms(t6, t7);
        free(bc);

        printf("%8d %12.3f %12.3f %12.3f %12.3f %12d\n",
               n, t_gen, t_c, t_l, t_bc, ws ? ws->m : 0);

        /* Print metrics */
        printf("         C=%.4f L=%.2f\n", c, L);

        adj_list_free(ws);
    }

    printf("\nComplexity summary:\n");
    printf("  WS generation:     O(n*k)\n");
    printf("  Clustering:        O(n*<k>^2)\n");
    printf("  Path length (BFS): O(n*(n+m))\n");
    printf("  Betweenness:       O(n*m) unweighted\n");

    return 0;
}
