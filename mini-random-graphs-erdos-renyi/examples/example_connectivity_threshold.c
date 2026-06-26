/**
 * @file example_connectivity_threshold.c
 * @brief Demonstrates the connectivity threshold in Erdos-Renyi random graphs.
 *
 * This example explores the sharp connectivity transition at p = log(n)/n.
 * It shows how P(connected) jumps from ~0 to ~1 as the parameter c varies
 * across the threshold, following the double-exponential law:
 *
 *   P(connected) → exp(-exp(-c))  as n → ∞
 *
 * where p = (log n + c) / n.
 *
 * Knowledge point (L6): The connectivity threshold is a canonical
 * sharp threshold phenomenon. This example demonstrates the transition
 * empirically and compares with the theoretical formula.
 *
 * Usage: ./build/example_connectivity_threshold
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"
#include "erdos_renyi_theorems.h"

int main(void) {
    int n = 300;
    int n_trials = 30;

    printf("=== Connectivity Threshold in G(%d, p) ===\n", n);
    printf("\n");
    printf("Threshold: p_c = log(n)/n = log(%d)/%d = %.6f\n", n, n, log((double)n) / n);
    printf("\n");
    printf("Formula: p = (log n + c) / n\n");
    printf("         P(connected) → exp(-exp(-c))\n");
    printf("\n");

    printf("%8s  %12s  %12s  %12s  %12s  %12s\n",
           "c", "p", "P_conn(emp)", "P_conn(th)", "E[isol]", "act_isol");
    printf("%8s  %12s  %12s  %12s  %12s  %12s\n",
           "------", "------", "--------", "--------", "--------", "--------");

    /* Scan from c=-3 to c=5 */
    for (int c_idx = -30; c_idx <= 50; c_idx++) {
        double c = c_idx / 10.0;  /* c = -3.0, -2.9, ..., 5.0 */
        double p = (log((double)n) + c) / n;
        if (p < 0.0) p = 0.0;
        if (p >= 1.0) continue;

        int n_connected = 0;
        double total_isolated = 0.0;

        for (int trial = 0; trial < n_trials; trial++) {
            erdos_renyi_graph_t *g = er_alloc(n, (uint64_t)(10000 + c_idx * 100 + trial));
            er_generate_gnp(g, p);

            if (er_is_connected(g)) n_connected++;

            er_compute_degrees(g);
            int n_isol;
            int *isol = er_find_isolated_vertices(g, &n_isol);
            total_isolated += n_isol;
            free(isol);

            er_free(g);
        }

        double p_conn_emp = (double)n_connected / n_trials;
        double p_conn_th = er_connectivity_probability(n, p);
        double e_isol = er_expected_isolated(n, p);
        double avg_isol = total_isolated / n_trials;

        printf("%8.1f  %12.8f  %12.6f  %12.6f  %12.4f  %12.4f\n",
               c, p, p_conn_emp, p_conn_th, e_isol, avg_isol);
    }

    printf("\n=== Interpretation ===\n");
    printf("For c << 0:  Graph is almost surely disconnected.\n");
    printf(" At c ~ 0:   P(connected) ≈ e^{-1} ≈ 0.368 (transition point).\n");
    printf("For c >> 0:  Graph is almost surely connected.\n");
    printf("\nThe sharpness of this threshold demonstrates the\n");
    printf("Erdos-Renyi connectivity theorem (1959): connectivity\n");
    printf("undergoes a phase transition governed by extreme value\n");
    printf("statistics of vertex degrees.\n");
    printf("\nThe last isolated vertex disappears at approximately\n");
    printf("p = (log n + log log n) / n, marking the effective\n");
    printf("connectivity point for finite n.\n");

    return 0;
}
