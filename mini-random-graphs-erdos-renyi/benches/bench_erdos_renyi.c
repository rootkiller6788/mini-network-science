/**
 * @file bench_erdos_renyi.c
 * @brief Performance benchmarks for Erdos-Renyi random graph operations.
 *
 * Benchmarks key operations: G(n,p) generation, component decomposition,
 * shortest paths, triangle counting, and spectral analysis.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"
#include "random_graph_metrics.h"

static double time_diff_sec(clock_t start, clock_t end) {
    return (double)(end - start) / CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Erdos-Renyi Random Graph Benchmarks ===\n\n");

    int sizes[] = {50, 100, 200, 400};
    int n_sizes = sizeof(sizes) / sizeof(sizes[0]);

    printf("%6s  %12s  %12s  %12s  %12s\n",
           "n", "gen_time(s)", "comp_time(s)", "path_time(s)", "tri_time(s)");
    printf("%6s  %12s  %12s  %12s  %12s\n",
           "-----", "---------", "---------", "---------", "---------");

    for (int si = 0; si < n_sizes; si++) {
        int n = sizes[si];
        double p = 2.0 * log((double)n) / n;  /* Connected regime */

        /* Generation benchmark */
        clock_t t0 = clock();
        erdos_renyi_graph_t *g = er_alloc(n, 42);
        er_generate_gnp(g, p);
        clock_t t1 = clock();
        double gen_time = time_diff_sec(t0, t1);

        /* Component benchmark */
        t0 = clock();
        component_info_t *ci = er_component_info(g, NULL);
        t1 = clock();
        double comp_time = time_diff_sec(t0, t1);
        comp_info_free(ci);

        /* Path length benchmark */
        t0 = clock();
        path_length_t *pl = er_path_lengths(g, NULL);
        t1 = clock();
        double path_time = time_diff_sec(t0, t1);
        pathlen_free(pl);

        /* Triangle counting benchmark */
        t0 = clock();
        long long tri = er_count_triangles(g, n > 100 ? 1 : 0);
        (void)tri;
        t1 = clock();
        double tri_time = time_diff_sec(t0, t1);

        printf("%6d  %12.6f  %12.6f  %12.6f  %12.6f\n",
               n, gen_time, comp_time, path_time, tri_time);

        er_free(g);
    }

    printf("\n=== Phase Transition Benchmark (n=500) ===\n");
    int n = 500;
    printf("%8s  %8s  %12s\n", "c=n*p", "edges", "comp_time");
    for (int ci = 1; ci <= 10; ci++) {
        double c = ci * 0.5;
        double p = c / n;

        clock_t t0 = clock();
        erdos_renyi_graph_t *g = er_alloc(n, (uint64_t)ci);
        er_generate_gnp(g, p);
        component_info_t *comp = er_component_info(g, NULL);
        clock_t t1 = clock();

        printf("%8.1f  %8d  %12.6f\n",
               c, g->m, time_diff_sec(t0, t1));

        comp_info_free(comp);
        er_free(g);
    }

    printf("\nBenchmarks complete.\n");
    return 0;
}
