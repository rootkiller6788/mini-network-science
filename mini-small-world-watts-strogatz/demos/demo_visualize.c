/**
 * demo_visualize.c ? Visualize small-world phase transition
 *
 * Demonstrates: reproduces Watts-Strogatz Figure 2 showing C(p)/C(0)
 * and L(p)/L(0) vs rewiring probability p.
 *
 * L4: Fundamental Law ? Watts-Strogatz phase transition
 */
#include "graph_core.h"
#include "ws_model.h"
#include "small_world.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <math.h>

int main(void) {
    int n = 100, k = 6, num_points = 30;

    printf("=== Watts-Strogatz Phase Transition ===\n");
    printf("Reproducing Figure 2 from Watts & Strogatz (Nature 393, 1998)\n");
    printf("n=%d, k=%d\n\n", n, k);

    /* Scan the phase transition */
    ws_phase_transition_t *pt = ws_phase_transition_scan(
        n, k, 0.0001, 1.0, num_points, 42);

    if (!pt) { printf("Phase transition scan failed.\n"); return 1; }

    printf("%12s %12s %12s %12s %12s %12s\n",
           "p", "C(p)", "L(p)", "C(p)/C(0)", "L(p)/L(0)", "sigma");
    printf("%12s %12s %12s %12s %12s %12s\n",
           "------------", "------------", "------------",
           "------------", "------------", "------------");

    for (int i = 0; i < pt->num_points; i++) {
        printf("%12.6f %12.6f %12.4f %12.6f %12.6f %12.2f\n",
               pt->p_values[i], pt->c_values[i], pt->l_values[i],
               pt->c_normalized[i], pt->l_normalized[i],
               pt->sigma_values[i]);
    }

    printf("\n--- Key Observations ---\n");
    printf("Critical rewiring probability p_c ? %.6f (where sigma > 1)\n",
           pt->p_threshold);

    /* Find the p where L(p)/L(0) drops to half */
    double p_half_l = -1.0;
    for (int i = 0; i < pt->num_points; i++) {
        if (pt->l_normalized[i] < 0.5 && p_half_l < 0) {
            p_half_l = pt->p_values[i];
        }
    }
    printf("p where L(p) drops to L(0)/2: %.6f\n", p_half_l);

    /* Find the p where C(p)/C(0) drops to 0.9 */
    double p_09_c = -1.0;
    for (int i = 0; i < pt->num_points; i++) {
        if (pt->c_normalized[i] < 0.9 && p_09_c < 0) {
            p_09_c = pt->p_values[i];
        }
    }
    printf("p where C(p) drops to 0.9*C(0): %.6f\n", p_09_c);

    printf("\nInterpretation:\n");
    printf("  The small-world regime exists for p ? (%.4f, %.4f)\n",
           pt->p_threshold, p_09_c);
    printf("  where L has dropped significantly but C remains high.\n");

    ws_phase_transition_free(pt);
    return 0;
}
