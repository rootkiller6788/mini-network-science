#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "network_graph.h"
#include "modularity.h"
#include "community_algo.h"
#include "resolution_limit.h"

int main(void) { setvbuf(stdout,NULL,_IONBF,0);
    printf("=== LFR Benchmark Community Detection ===\n\n");

    /* Generate LFR benchmark with known ground truth */
    /* n=500, tau1=2.5, tau2=1.5, mu=0.3, avg_degree=12, max_degree=50,
       min_comm=20, max_comm=100 */
    int n = 200;
    double tau1 = 2.5, tau2 = 1.5, mu = 0.3;
    double avg_deg = 12.0;
    int max_deg = 50, min_comm = 15, max_comm = 50;

    printf("Generating LFR benchmark: n=%d, tau1=%.2f, tau2=%.2f, mu=%.2f\n",
           n, tau1, tau2, mu);
    printf("  avg_degree=%.1f, max_degree=%d, comm_sizes=[%d,%d]\n",
           avg_deg, max_deg, min_comm, max_comm);

    NetworkGraph *g = net_lfr_benchmark(n, tau1, tau2, mu, avg_deg,
                                         max_deg, min_comm, max_comm);
    if (!g) {
        printf("Failed to generate LFR benchmark\n");
        return 1;
    }

    printf("Generated: nodes=%d, edges=%d\n", g->node_count, g->edge_count);
    printf("Average degree: %.2f (target: %.1f)\n", net_avg_degree(g), avg_deg);
    printf("Density: %.4f\n", net_density(g));
    printf("Clustering: %.4f\n", net_global_clustering(g));

    /* Run Louvain at multiple resolutions */
    printf("\n--- Multi-Resolution Louvain ---\n");
    printf("%-8s %6s %12s %12s\n", "gamma", "comms", "Q", "Q_norm");
    double gammas[] = {0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0};
    int ng = sizeof(gammas) / sizeof(gammas[0]);

    for (int i = 0; i < ng; i++) {
        Partition *p = algo_louvain(g, gammas[i]);
        if (p) {
            double q_norm = mod_normalized_q(g, p, gammas[i]);
            printf("%-8.2f %6d %12.6f %12.6f\n",
                   gammas[i], p->community_count, p->modularity, q_norm);
            part_free(p);
        }
    }

    /* Resolution sweep */
    printf("\n--- Resolution Sweep ---\n");
    int n_steps = 30;
    int *sizes = (int *)calloc(n_steps, sizeof(int));
    double *qvals = (double *)calloc(n_steps, sizeof(double));
    double *gamma_arr = algo_resolution_sweep(g, 0.3, 5.0, n_steps, sizes, qvals);

    if (gamma_arr) {
        printf("%-8s %6s %12s\n", "gamma", "comms", "Q");
        for (int i = 0; i < n_steps; i += 5) {
            printf("%-8.2f %6d %12.6f\n", gamma_arr[i], sizes[i], qvals[i]);
        }
        free(gamma_arr);
    }

    /* Community quality assessment */
    printf("\n--- Community Quality (Louvain, gamma=1.0) ---\n");
    Partition *p = algo_louvain(g, 1.0);
    if (p) {
        printf("Total communities: %d\n", p->community_count);
        double total_cond = 0.0, total_dens = 0.0;
        int good_comms = 0;

        for (int c = 0; c < p->community_count; c++) {
            Community comm;
            comm.size = 0; comm.id = c;
            for (int u = 0; u < g->node_count; u++)
                if (p->assignment[u] == c && comm.size < NET_MAX_NODES)
                    comm.members[comm.size++] = u;
            double cond = res_conductance(g, &comm);
            double dens = res_internal_density(g, &comm);
            total_cond += cond;
            total_dens += dens;
            if (cond < 0.3) good_comms++;
        }

        double avg_cond = total_cond / p->community_count;
        double avg_dens = total_dens / p->community_count;
        printf("Average conductance: %.4f\n", avg_cond);
        printf("Average internal density: %.4f\n", avg_dens);
        printf("Communities with conductance < 0.3: %d/%d\n",
               good_comms, p->community_count);

        /* Partition entropy and surprise */
        double H = res_partition_entropy(p, g->node_count);
        double S = res_surprise(g, p);
        printf("Partition entropy: %.4f\n", H);
        printf("Surprise metric: %.4f\n", S);

        part_free(p);
    }

    /* Consensus clustering */
    printf("\n--- Consensus Clustering (5 runs) ---\n");
    Partition *pc = algo_consensus_clustering(g, 1.0, 5);
    if (pc) {
        printf("Consensus communities: %d, Q = %.6f\n",
               pc->community_count, pc->modularity);
        part_free(pc);
    }

    free(sizes); free(qvals);
    net_free(g);
    printf("\n=== LFR Benchmark Analysis Complete ===\n");
    return 0;
}
