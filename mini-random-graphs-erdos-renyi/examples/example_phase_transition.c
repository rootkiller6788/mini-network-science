/**
 * @file example_phase_transition.c
 * @brief Demonstrates the phase transition in Erdos-Renyi random graphs.
 *
 * This example generates G(n,p) graphs for various p values and shows
 * the emergence of the giant component at p = 1/n (the critical point).
 *
 * Knowledge point (L6): Phase transition — the most dramatic phenomenon
 * in random graph theory. As the edge probability increases past 1/n,
 * the graph transitions from a collection of small, isolated components
 * to a single giant component containing a positive fraction of vertices.
 *
 * Usage: ./build/example_phase_transition
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"
#include "erdos_renyi_theorems.h"

int main(void) {
    int n = 200;
    printf("=== Phase Transition in G(%d, p) ===\n", n);
    printf("\n");
    printf("Exploring the emergence of the giant component as p increases.\n");
    printf("Critical point: p_c = 1/n = 1/%d = %.5f\n", n, 1.0 / n);
    printf("\n");

    printf("%8s  %10s  %8s  %8s  %8s  %s\n",
           "c=n*p", "p", "edges", "max_comp", "comp_frac", "phase");
    printf("%8s  %10s  %8s  %8s  %8s  %s\n",
           "------", "------", "------", "------", "------", "-----");

    /* Scan p from c=0.2 to c=10 */
    double c_values[] = {0.2, 0.5, 0.8, 0.95, 1.0, 1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0};
    int n_c = sizeof(c_values) / sizeof(c_values[0]);

    for (int idx = 0; idx < n_c; idx++) {
        double c = c_values[idx];
        double p = c / n;

        erdos_renyi_graph_t *g = er_alloc(n, (uint64_t)(1000 + idx));
        er_generate_gnp(g, p);

        component_info_t *ci = er_component_info(g, NULL);
        er_phase_t phase = er_phase_identify(n, p);

        const char *phase_str;
        switch (phase) {
            case PHASE_SUBCRITICAL:   phase_str = "SUB"; break;
            case PHASE_CRITICAL:      phase_str = "CRIT"; break;
            case PHASE_SUPERCRITICAL: phase_str = "SUPER"; break;
            case PHASE_CONNECTED:     phase_str = "CONN"; break;
            case PHASE_DENSE:         phase_str = "DENSE"; break;
            default:                  phase_str = "???"; break;
        }

        printf("%8.2f  %10.6f  %8d  %8d  %8.4f  %s\n",
               c, p, g->m,
               ci ? ci->largest_size : 0,
               ci ? ci->largest_frac : 0.0,
               phase_str);

        if (ci) comp_info_free(ci);
        er_free(g);
    }

    printf("\n");
    printf("=== Analysis ===\n");
    printf("For c < 1: all components are small (O(log n)).\n");
    printf("At c = 1: the largest component grows to Theta(n^{2/3}).\n");
    printf("For c > 1: a unique giant component of size y(c)*n emerges,\n");
    printf("           where y(c) solves 1-y = exp(-c*y).\n");

    printf("\nTheoretical giant component fractions:\n");
    for (double c = 1.0; c <= 10.0; c += 0.5) {
        double y = er_giant_component_theory(c);
        printf("  c = %5.1f  ->  y(c) = %.4f  (component size ~ %.0f)\n",
               c, y, y * n);
    }

    return 0;
}
