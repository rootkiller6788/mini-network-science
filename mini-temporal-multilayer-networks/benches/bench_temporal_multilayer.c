/*
 * bench_temporal_multilayer.c — Performance Benchmarks
 *
 * Benchmarks for core operations on scaled networks.
 */
#include "../include/temporal_multilayer.h"
#include "../include/temporal_path.h"
#include "../include/multilayer_centrality.h"
#include "../include/multilayer_community.h"
#include "../include/multilayer_diffusion.h"
#include "../include/supra_adjacency.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double bench_time(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Temporal Multilayer Networks — Benchmarks ===\n\n");

    int T = 10, L = 3, N = 30;
    printf("Network: T=%d, L=%d, N=%d (supra-nodes=%d)\n", T, L, N, T * L * N);

    double t0, t1;

    /* Creation benchmark */
    t0 = bench_time();
    TemporalMultilayerNetwork* net = tmn_create(T, L, N);
    t1 = bench_time();
    printf("  Create network:         %.4f s\n", t1 - t0);

    /* Edge insertion */
    t0 = bench_time();
    for (int t = 0; t < T; t++)
        for (int a = 0; a < L; a++)
            for (int i = 0; i < N; i += 3)
                for (int j = i + 1; j < N && j < i + 5; j++)
                    tmn_add_intralayer_edge(net, t, a, i, j, 1.0);
    t1 = bench_time();
    printf("  Edge insertion:         %.4f s\n", t1 - t0);

    /* Supra-adjacency build */
    int LN = L * N;
    double* S = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    t0 = bench_time();
    sa_build_supra_adjacency(net, 0, S);
    t1 = bench_time();
    printf("  Build supra-adjacency:  %.4f s\n", t1 - t0);

    /* PageRank */
    double* pr = (double*)malloc((size_t)LN * sizeof(double));
    t0 = bench_time();
    mc_multilayer_pagerank(net, 0, pr, 0.85, 50, 1e-4);
    t1 = bench_time();
    printf("  Multilayer PageRank:    %.4f s\n", t1 - t0);

    /* Betweenness */
    double* bet = (double*)malloc((size_t)LN * sizeof(double));
    t0 = bench_time();
    mc_multilayer_betweenness(net, 0, bet, 10);
    t1 = bench_time();
    printf("  Betweenness (sampled):  %.4f s\n", t1 - t0);

    /* Modularity + Louvain */
    t0 = bench_time();
    MultilayerCommunity* comm = mc_louvain_multilayer(net, 0.5, 1.0, 5);
    t1 = bench_time();
    printf("  Louvain (5 passes):     %.4f s\n", t1 - t0);
    if (comm) printf("    → %d communities, Q=%.6f\n", comm->n_communities, comm->modularity);
    mc_destroy_community(comm);

    /* Diffusion RK4 */
    double* x0 = (double*)calloc((size_t)LN, sizeof(double));
    double* x_out = (double*)malloc((size_t)LN * sizeof(double));
    x0[0] = 1.0;
    t0 = bench_time();
    md_diffuse_rk4(net, 0, x0, x_out, 5.0, 0.01, 1.0);
    t1 = bench_time();
    printf("  Diffusion RK4:          %.4f s\n", t1 - t0);

    /* VN Entropy */
    t0 = bench_time();
    double vne = sa_von_neumann_entropy(net, 0);
    t1 = bench_time();
    printf("  Von Neumann entropy:    %.4f s (S=%.4f)\n", t1 - t0, vne);

    free(S); free(pr); free(bet); free(x0); free(x_out);
    tmn_destroy(net);

    printf("\n=== Benchmarks Complete ===\n");
    return 0;
}
