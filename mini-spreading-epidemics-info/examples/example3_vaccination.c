#include "seir_core.h"
#include "seir_control.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("=== Example 3: Vaccination & Control Strategies ===\n\n");

    EpidemicParams p = seir_params_measles_like();
    ReproductionNumber r0 = seir_compute_r0(&p);
    printf("Measles-like disease: R0 = %.1f\n", r0.r0_value);
    printf("Herd immunity threshold: %.1f%%\n\n", r0.herd_immunity_threshold * 100);

    printf("--- Vaccination strategies comparison ---\n");
    VaccinationStrategy strategies[] = {VACC_RANDOM, VACC_TARGETED_DEGREE, VACC_ACQUAINTANCE, VACC_PAGERANK};
    const char* names[] = {"Random", "Targeted (degree)", "Acquaintance", "PageRank"};

    for (int i = 0; i < 4; i++) {
        VaccinationCampaign* vc = seir_vaccination_create(strategies[i], 0.9, 0.95);
        double eff_cov = seir_vaccination_effective_coverage(vc);
        double reff = r0.r0_value * (1.0 - eff_cov);
        printf("  %-20s: eff. coverage=%.1f%%, R_eff=%.2f %s\n",
               names[i], eff_cov * 100, reff, reff < 1.0 ? "(eliminated!)" : "");
        seir_vaccination_free(vc);
    }

    printf("\n--- Optimal Control Solution ---\n");
    OptimalControl* oc = seir_optimal_control_create(50, 0.2, 10.0, 1.0);
    seir_optimal_control_solve_sir(oc, &p, 9990.0, 10.0);
    double total_cost = seir_optimal_control_total_cost(oc);
    printf("Total cost (infection + control): %.2f\n", total_cost);

    printf("\n--- Social Distancing Impact ---\n");
    SocialDistancing* sd = seir_distancing_create(0.3);
    double beta_eff = seir_distancing_effective_beta(sd, p.beta);
    double r0_eff = beta_eff / p.gamma;
    printf("30%% contact reduction: beta=%.3f -> %.3f, R0=%.1f -> %.2f\n",
           p.beta, beta_eff, r0.r0_value, r0_eff);
    seir_distancing_free(sd);

    seir_optimal_control_free(oc);
    return 0;
}
