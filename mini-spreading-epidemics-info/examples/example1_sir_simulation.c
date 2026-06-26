#include "seir_core.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("=== Example 1: SIR Epidemic Simulation ===\n\n");

    EpidemicParams p = seir_params_influenza_like();
    ReproductionNumber r0 = seir_compute_r0(&p);
    printf("R0 = %.3f, Herd Immunity = %.1f%%\n", r0.r0_value, r0.herd_immunity_threshold * 100);

    EpidemicState st = seir_state_create(10000, 9999, 0, 1, 0, 0);
    EpidemicTrajectory* traj = seir_trajectory_create(1000);

    seir_ode_rk4_sir(&st, &p, 0.1, 1000, traj);

    printf("\nEpidemic trajectory (every 100th step):\n");
    printf("%-8s %-10s %-10s %-10s\n", "Time", "S", "I", "R");
    for (int i = 0; i < traj->n_points; i += 100) {
        printf("%-8.1f %-10.0f %-10.0f %-10.0f\n",
               traj->time_points[i], traj->S_traj[i], traj->I_traj[i], traj->R_traj[i]);
    }

    printf("\n--- Epidemic Metrics ---\n");
    printf("Peak infected: %.0f at t=%.1f\n", seir_trajectory_peak_infected(traj), seir_trajectory_peak_time(traj));
    printf("Attack rate: %.1f%%\n", seir_trajectory_attack_rate(traj) * 100);
    printf("Final size (theory): %.1f%%\n", seir_final_size_implicit(r0.r0_value, 0.5, 1e-6) * 100);

    seir_trajectory_free(traj);
    return 0;
}
