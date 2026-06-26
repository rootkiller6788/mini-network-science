#include "seir_core.h"
#include "seir_network_models.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("=== Example 2: Epidemic Threshold on Networks ===\n\n");

    EpidemicParams p = seir_params_default();
    double lambda = p.beta / p.gamma;
    printf("Spreading rate lambda = beta/gamma = %.3f\n\n", lambda);

    printf("--- Erdos-Renyi network ---\n");
    for (double avg_k = 2.0; avg_k <= 10.0; avg_k += 2.0) {
        EpidemicThreshold th = seir_threshold_erdos_renyi(&p, avg_k);
        printf("  <k>=%.1f: lambda_c=%.4f, epidemic %s\n",
               avg_k, th.lambda_c, th.above_threshold ? "POSSIBLE" : "NOT possible");
    }

    printf("\n--- Scale-free network (varying gamma) ---\n");
    for (double gamma_exp = 2.0; gamma_exp <= 3.5; gamma_exp += 0.5) {
        EpidemicThreshold th = seir_threshold_scale_free(&p, gamma_exp, 2.0, 100.0);
        printf("  gamma=%.1f: lambda_c=%.6f, <k>=%.2f, <k^2>=%.2f\n",
               gamma_exp, th.lambda_c, th.avg_degree, th.second_moment);
        if (th.lambda_c < 1e-6) printf("    -> VANISHING threshold (epidemic always possible!)\n");
    }

    printf("\n--- Configuration model threshold ---\n");
    double lambda_c = seir_threshold_configuration_model(&p, 5.0, 5.0*5.0 + 5.0);
    printf("For <k>=5, <k^2>=30: lambda_c = %.4f\n", lambda_c);
    printf("Epidemic condition: lambda=%.3f %s lambda_c=%.4f\n",
           lambda, (lambda > lambda_c ? ">" : "<="), lambda_c);

    return 0;
}
