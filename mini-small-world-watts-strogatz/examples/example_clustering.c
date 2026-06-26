/**
 * example_clustering.c ? Clustering coefficient analysis of WS networks
 *
 * Demonstrates: local vs global clustering, clustering distribution,
 * comparison with theoretical formulas.
 *
 * L6: Canonical problem ? clustering coefficient computation
 */
#include "graph_core.h"
#include "ws_model.h"
#include "small_world.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Clustering Coefficient Analysis ===\n\n");

    int n = 100, k = 6;

    /* Theoretical ring lattice clustering */
    double c_theory = ring_lattice_theoretical_clustering(n, k);
    printf("Theoretical ring lattice C(0) = 3(k-2)/(4(k-1))\n");
    printf("  For n=%d, k=%d: C(0) = 3*%d/(4*%d) = %.4f\n\n",
           n, k, k-2, k-1, c_theory);

    /* Compute actual ring lattice clustering */
    adj_list_t *ring = ring_lattice_create(n, k);
    double c_actual_ws = global_clustering_ws_mean(ring);
    double c_actual_tri = global_clustering_triangle_count(ring);
    printf("Actual ring lattice clustering:\n");
    printf("  WS mean-of-local:  %.6f\n", c_actual_ws);
    printf("  Triangle-counting: %.6f\n", c_actual_tri);
    printf("  Match theory:      %s\n\n",
           fabs(c_actual_ws - c_theory) < 0.001 ? "YES" : "NO");

    /* Analyze clustering across WS transition */
    printf("Clustering across small-world transition (p=0 to p=1):\n");
    printf("%8s %12s %12s %12s %12s\n",
           "p", "C_ws(p)", "C_newman(p)", "C(p)/C(0)", "sigma");
    printf("%8s %12s %12s %12s %12s\n",
           "--------", "------------", "------------", "------------", "------------");

    double p_vals[] = {0.0, 0.001, 0.01, 0.05, 0.1, 0.3, 0.5, 0.8, 1.0};
    for (int i = 0; i < 9; i++) {
        double p = p_vals[i];
        adj_list_t *ws = ws_generate_simple(n, k, p, 100 + i);
        if (!ws) continue;
        double c_ws = global_clustering_ws_mean(ws);
        double c_tri = global_clustering_triangle_count(ws);
        double c_norm = (c_actual_ws > 0.0) ? c_ws / c_actual_ws : 0.0;
        double C_rand = (double)k / n;
        double L_rand = log((double)n) / log((double)k);
        path_length_stats_t *st = compute_path_length_stats(ws);
        double L = st ? st->characteristic_path : 0.0;
        if (st) path_length_stats_free(st);
        double sigma = (C_rand > 0.0 && L > 0.0) ? (c_ws / C_rand) / (L / L_rand) : 0.0;
        printf("%8.4f %12.6f %12.6f %12.4f %12.2f\n",
               p, c_ws, c_tri, c_norm, sigma);
        adj_list_free(ws);
    }

    adj_list_free(ring);
    printf("\nKey insight: C(p) remains high even at p=0.1 where L(p) has already dropped significantly.\n");
    return 0;
}
