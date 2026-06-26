/**
 * @file example_giant_component.c
 * @brief Demonstrates the giant component emergence in Erdos-Renyi graphs.
 *
 * This example compares the theoretically predicted giant component fraction
 * with the empirically observed largest component across multiple random
 * graph realizations, illustrating the law of large numbers at work.
 *
 * Knowledge point (L6): The giant component is one of the canonical problems
 * in random graph theory. This example shows the agreement between theory
 * (branching process approximation) and simulation.
 *
 * Usage: ./build/example_giant_component
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"
#include "erdos_renyi_theorems.h"

int main(void) {
    int n = 500;
    int n_trials = 20;

    printf("=== Giant Component: Theory vs Simulation ===\n");
    printf("Graph: G(%d, p) with %d trials per p-value\n\n", n, n_trials);

    printf("%8s  %12s  %12s  %12s\n",
           "c=n*p", "y_theory(c)", "y_empirical", "std_error");
    printf("%8s  %12s  %12s  %12s\n",
           "------", "---------", "---------", "--------");

    double c_values[] = {0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0};
    int n_c = sizeof(c_values) / sizeof(c_values[0]);

    for (int ci = 0; ci < n_c; ci++) {
        double c = c_values[ci];
        double p = c / n;
        double y_theory = er_giant_component_theory(c);

        double sum_y = 0.0;
        double sum_y2 = 0.0;

        for (int trial = 0; trial < n_trials; trial++) {
            erdos_renyi_graph_t *g = er_alloc(n, (uint64_t)(1000 + ci * 100 + trial));
            er_generate_gnp(g, p);

            component_info_t *comp = er_component_info(g, NULL);
            double y_emp = comp ? comp->largest_frac : 0.0;
            sum_y += y_emp;
            sum_y2 += y_emp * y_emp;

            comp_info_free(comp);
            er_free(g);
        }

        double y_avg = sum_y / n_trials;
        double y_var = (sum_y2 / n_trials) - (y_avg * y_avg);
        double y_std = sqrt((y_var > 0.0) ? y_var : 0.0) / sqrt((double)n_trials);

        printf("%8.2f  %12.6f  %12.6f  %12.6f\n",
               c, y_theory, y_avg, y_std);

        /* Verify: theory and simulation agree for c > 1 */
        if (c > 1.5) {
            /* With 20 trials, average should be within a few std errors */
            if (fabs(y_avg - y_theory) > 3.0 * y_std + 0.02) {
                printf("    WARNING: large deviation (%.4f vs %.4f)\n",
                       y_avg, y_theory);
            }
        }
    }

    printf("\n=== Interpretation ===\n");
    printf("For c <= 1:  No giant component (y=0).\n");
    printf("For c > 1:   Giant component emerges, y(c) grows with c.\n");
    printf("For c >= 5:  Giant component contains >99%% of vertices.\n");
    printf("\nThe agreement between theory (branching process)\n");
    printf("and simulation validates the Galton-Watson approximation\n");
    printf("for component sizes in sparse random graphs.\n");

    return 0;
}
