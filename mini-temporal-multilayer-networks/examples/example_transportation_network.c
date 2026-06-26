/*
 * example_transportation_network.c — L7 Application:
 *   Temporal Multilayer Transportation Network Analysis
 *
 * Models a multimodal transportation network:
 *   Layer 0: Airline flights (airports = nodes)
 *   Layer 1: Rail connections (stations = nodes)
 *   Time: seasonal schedules (4 seasons)
 *
 * Demonstrates:
 *   - Building a realistic temporal multilayer network
 *   - Computing multilayer centrality to identify hub airports
 *   - Finding temporal paths (multimodal journeys)
 *   - Community detection (transportation corridors)
 *
 * L7 Application: Transportation (Boeing, air traffic patterns)
 */
#include "../include/temporal_multilayer.h"
#include "../include/temporal_path.h"
#include "../include/multilayer_centrality.h"
#include "../include/multilayer_community.h"
#include "../include/supra_adjacency.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Multimodal Transportation Network Analysis ===\n\n");

    /* 3 airports/stations (nodes), 2 layers (air, rail), 4 seasons */
    int N = 6, L = 2, T = 4;
    TemporalMultilayerNetwork* net = tmn_create(T, L, N);
    if (!net) return 1;

    tmn_set_layer_name(net, 0, "Airline");
    tmn_set_layer_name(net, 1, "Rail");

    /* Node labels: airports */
    const char* city_names[] = {
        "New York", "London", "Tokyo",
        "Dubai", "Singapore", "Sydney"
    };

    /* Seasonally varying flight connections */
    /* Summer (t=0): dense network */
    tmn_add_intralayer_edge(net, 0, 0, 0, 1, 10.0); /* NY-LHR many flights */
    tmn_add_intralayer_edge(net, 0, 0, 0, 3, 3.0);  /* NY-DXB */
    tmn_add_intralayer_edge(net, 0, 0, 1, 3, 5.0);  /* LHR-DXB */
    tmn_add_intralayer_edge(net, 0, 0, 1, 5, 2.0);  /* LHR-SYD */
    tmn_add_intralayer_edge(net, 0, 0, 2, 4, 4.0);  /* TKY-SIN */
    tmn_add_intralayer_edge(net, 0, 0, 4, 5, 3.0);  /* SIN-SYD */
    tmn_add_intralayer_edge(net, 0, 0, 2, 5, 2.0);  /* TKY-SYD */

    /* Fall (t=1): reduced transatlantic */
    tmn_add_intralayer_edge(net, 1, 0, 0, 1, 5.0);  /* NY-LHR reduced */
    tmn_add_intralayer_edge(net, 1, 0, 0, 3, 3.0);
    tmn_add_intralayer_edge(net, 1, 0, 1, 3, 5.0);
    tmn_add_intralayer_edge(net, 1, 0, 2, 4, 4.0);
    tmn_add_intralayer_edge(net, 1, 0, 4, 5, 3.0);

    /* Winter (t=2): minimal, some routes closed */
    tmn_add_intralayer_edge(net, 2, 0, 0, 1, 2.0);
    tmn_add_intralayer_edge(net, 2, 0, 1, 3, 5.0);
    tmn_add_intralayer_edge(net, 2, 0, 2, 4, 4.0);
    tmn_add_intralayer_edge(net, 2, 0, 4, 5, 3.0);

    /* Spring (t=3): recovery */
    tmn_add_intralayer_edge(net, 3, 0, 0, 1, 8.0);
    tmn_add_intralayer_edge(net, 3, 0, 0, 3, 3.0);
    tmn_add_intralayer_edge(net, 3, 0, 1, 3, 5.0);
    tmn_add_intralayer_edge(net, 3, 0, 2, 4, 4.0);
    tmn_add_intralayer_edge(net, 3, 0, 4, 5, 4.0);
    tmn_add_intralayer_edge(net, 3, 0, 2, 5, 2.0);

    /* Rail network (layer 1): more stable across seasons */
    for (int t = 0; t < T; t++) {
        tmn_add_intralayer_edge(net, t, 1, 0, 3, 1.0); /* NY-DXB (imaginary) */
        tmn_add_intralayer_edge(net, t, 1, 1, 3, 2.0); /* LHR-DXB */
        tmn_add_intralayer_edge(net, t, 1, 2, 4, 3.0); /* TKY-SIN */
        tmn_add_intralayer_edge(net, t, 1, 4, 5, 2.0); /* SIN-SYD */
    }

    /* Inter-layer coupling: airport=station for same city */
    for (int t = 0; t < T; t++) {
        for (int i = 0; i < N; i++) {
            tmn_add_interlayer_edge(net, t, 0, 1, i, i, 0.8);
        }
    }

    tmn_print_summary(net);
    printf("\n");

    /* ================================================================
     * 1. Find temporal journey from NY to SYD (multimodal)
     * ================================================================ */
    printf("--- Temporal Journey: NY → SYD ---\n");
    TemporalPath* journey = tp_create(32);
    int found = tp_earliest_arrival(net, 0, 0, 0, 0, 5, journey);
    if (found == 0) {
        printf("Journey found!\n");
        tp_print(journey);
        printf("Total weight: %.2f\n", journey->total_weight);
    } else {
        printf("No journey found (this is expected for sparse winter schedule).\n");
    }
    tp_destroy(journey);

    /* Try with rail */
    printf("\n--- Multimodal Journey: NY(Air) → SYD (via Rail) ---\n");
    TemporalPath* mjourney = tp_create(32);
    int mfound = tp_earliest_arrival(net, 0, 1, 0, 0, 5, mjourney);
    if (mfound == 0) {
        printf("Multimodal journey found!\n");
        tp_print(mjourney);
    }
    tp_destroy(mjourney);

    /* ================================================================
     * 2. Centrality: identify hub airports
     * ================================================================ */
    printf("\n--- Airport Centrality (Summer snapshot) ---\n");
    int LN = L * N;
    double* pagerank = (double*)malloc((size_t)LN * sizeof(double));
    mc_multilayer_pagerank(net, 0, pagerank, 0.85, 100, 1e-6);

    printf("Multilayer PageRank (by airport):\n");
    for (int i = 0; i < N; i++) {
        double total_pr = pagerank[0 * N + i] + pagerank[1 * N + i];
        printf("  %-12s: %.6f (air=%.4f, rail=%.4f)\n",
               city_names[i], total_pr,
               pagerank[0 * N + i], pagerank[1 * N + i]);
    }
    free(pagerank);

    /* ================================================================
     * 3. Network dynamics across seasons
     * ================================================================ */
    printf("\n--- Seasonal Network Dynamics ---\n");
    for (int t = 0; t < T; t++) {
        int n_edges = tmn_snapshot_edge_count(net, t);
        double edge_pers = (t > 0) ? tmn_edge_persistence(net, t - 1, 0) : 0.0;
        double burst = tp_layer_burstiness(net, 0);
        printf("  Season %d: %d edges, persistence=%.2f, burstiness=%.3f\n",
               t, n_edges, edge_pers, burst);
    }

    /* ================================================================
     * 4. Community detection: transportation corridors
     * ================================================================ */
    printf("\n--- Transportation Corridor Detection ---\n");
    MultilayerCommunity* corridors = mc_louvain_multilayer(net, 0.5, 1.0, 10);
    if (corridors) {
        printf("  Communities found: %d\n", corridors->n_communities);
        printf("  Modularity: %.6f\n", corridors->modularity);

        printf("  Corridor assignments (Summer, Airline):\n");
        for (int i = 0; i < N; i++) {
            int c = mc_get_community(corridors, 0, 0, i);
            printf("    %-12s → Corridor %d\n", city_names[i], c);
        }
        mc_destroy_community(corridors);
    }

    /* ================================================================
     * 5. Layer comparison
     * ================================================================ */
    printf("\n--- Air vs Rail Layer Comparison ---\n");
    double overlap_summer = tmn_layer_edge_overlap(net, 0, 0, 1);
    double overlap_winter = tmn_layer_edge_overlap(net, 2, 0, 1);
    double deg_corr = sa_layer_degree_correlation(net, 0, 0, 1);
    double multi_idx = sa_global_multiplexity(net, 0);

    printf("  Edge overlap (summer): %.4f\n", overlap_summer);
    printf("  Edge overlap (winter): %.4f\n", overlap_winter);
    printf("  Degree correlation:    %.4f\n", deg_corr);
    printf("  Global multiplexity:   %.4f\n", multi_idx);

    tmn_destroy(net);
    printf("\n=== Analysis Complete ===\n");
    return 0;
}
