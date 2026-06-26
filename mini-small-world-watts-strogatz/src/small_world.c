/**
 * small_world.c - Small-world network analysis implementation
 *
 * Computes small-world metrics sigma/omega, path-length statistics,
 * theoretical ring-lattice properties, and network comparisons.
 *
 * Knowledge coverage:
 *   L2: Small-world coefficient computation
 *   L4: Watts-Strogatz theoretical results, ring lattice formulas
 *   L5: All-pairs path-length computation, clustering analysis
 *
 * Reference: Watts & Strogatz, Nature 393, pp. 440-442 (1998)
 * Reference: Humphries & Gurney, PLoS ONE 3(4): e0002051 (2008)
 * Reference: Telesford et al., Brain Connectivity 1(5), pp. 367-375 (2011)
 */

#include "small_world.h"
#include "ws_model.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* =========================================================================
 * L4: Theoretical ring lattice clustering coefficient
 *
 * Theorem (Watts-Strogatz 1998, Eq. 2):
 * For a ring lattice C(n, k), each node v is connected to k/2 nodes on
 * each side. Among the k neighbors, (3k/4 - 1/2) edges exist between them.
 *
 *   C(0) = 3(k - 2) / 4(k - 1)
 *
 * Derivation: For node with degree k, its k neighbors form a subgraph of
 * the ring. In the ring, neighbors at distance d from each other are
 * connected if d <= k/2. Counting overlapping segments yields the formula.
 *
 * Complexity: O(1).
 * ========================================================================= */

double ring_lattice_theoretical_clustering(int n, int k) {
    (void)n; /* The formula is independent of n for n >> k */
    if (k < 2) return 0.0;
    return 3.0 * (double)(k - 2) / (4.0 * (double)(k - 1));
}

/* =========================================================================
 * L4: Theoretical ring lattice average path length
 *
 * For ring lattice with n nodes and degree k, the distance between
 * nodes i and j is ceil(|i-j| / (k/2)) in terms of ring steps.
 *
 * Exact sum (for even k):
 *   L(0) = (1/(n-1)) * sum_{d=1}^{ceil(n/2)} d * n_d / n
 * where n_d is the number of pairs at distance d.
 *
 * For large n: L(0) ? n / (2k) (approximation).
 * For exact calculation, we enumerate all pairs.
 *
 * Complexity: O(n).
 * ========================================================================= */

double ring_lattice_theoretical_path_length(int n, int k) {
    if (n < 2 || k < 2) return 0.0;

    int half_k = k / 2;
    double total_dist = 0.0;
    /* For ring, distance between 0 and d is ceil(d / half_k) */
    /* Due to symmetry, compute from node 0 to all others */
    for (int d = 1; d <= n / 2; d++) {
        int dist = (d + half_k - 1) / half_k; /* ceiling division */
        int count = 2; /* d and n-d (mirror), except when n is even and d = n/2 */
        if (n % 2 == 0 && d == n / 2) count = 1;
        total_dist += (double)(dist * count);
    }

    return total_dist / (double)(n - 1);
}

/* =========================================================================
 * L2: Equivalent random graph generation (ER G(n,m))
 * ========================================================================= */

adj_list_t *generate_equivalent_er_graph(int n, int m) {
    return random_graph_generate(n, m, 12345);
}

/* =========================================================================
 * L2: Equivalent ring lattice generation
 * ========================================================================= */

adj_list_t *generate_equivalent_ring_lattice(int n, int m) {
    /* Compute k such that n*k/2 = m */
    int k = 2 * m / n;
    if (k % 2 != 0) k--; /* ensure even */
    if (k < 2) k = 2;
    if (k >= n) k = n - 1;
    if (k % 2 != 0) k--;
    return ring_lattice_create(n, k);
}

/* =========================================================================
 * L4/L5: Small-world coefficient sigma (Humphries & Gurney, 2008)
 *
 * sigma = (C / C_rand) / (L / L_rand)
 *
 * C_rand and L_rand are estimated from an ensemble of ER random graphs
 * with same n and average degree.
 *
 * sigma > 1 indicates a small-world network.
 * Typical values for real small-world networks: 2 < sigma < 100.
 * ========================================================================= */

double small_world_sigma(const adj_list_t *network, int n_ensemble) {
    if (!network || n_ensemble < 1) return 0.0;

    double C = global_clustering_ws_mean(network);

    path_length_stats_t *stats = compute_path_length_stats(network);
    double L = stats ? stats->characteristic_path : 0.0;
    if (stats) path_length_stats_free(stats);

    /* Estimate C_rand and L_rand */
    double C_rand_est = (double)network->m * 2.0 /
                        (double)(network->n * (network->n - 1));
    double avg_k = (double)(2 * network->m) / network->n;
    double L_rand_est = log((double)network->n) / log(avg_k);

    /* Use ensemble average for more robust estimate */
    double C_rand_avg = 0.0, L_rand_avg = 0.0;
    int valid = 0;
    for (int i = 0; i < n_ensemble; i++) {
        adj_list_t *rand_net = random_graph_generate(network->n, network->m, 2000 + i);
        if (!rand_net) continue;
        double Cr = global_clustering_ws_mean(rand_net);
        path_length_stats_t *rstats = compute_path_length_stats(rand_net);
        double Lr = rstats ? rstats->characteristic_path : 0.0;
        if (rstats) path_length_stats_free(rstats);
        if (Cr > 0.0 && Lr > 0.0) {
            C_rand_avg += Cr;
            L_rand_avg += Lr;
            valid++;
        }
        adj_list_free(rand_net);
    }

    if (valid > 0) {
        C_rand_avg /= valid;
        L_rand_avg /= valid;
    } else {
        C_rand_avg = C_rand_est;
        L_rand_avg = L_rand_est;
    }

    if (C_rand_avg <= 0.0 || L_rand_avg <= 0.0 || L <= 0.0) return 0.0;

    return (C / C_rand_avg) / (L / L_rand_avg);
}

/* =========================================================================
 * L4: Small-world measure omega (Telesford et al., 2011)
 *
 * omega = L_rand / L - C / C_latt
 *
 * omega ? 0: small-world network
 * omega > 0: more random-like
 * omega < 0: more lattice-like
 *
 * This measure compares the network to BOTH its random and lattice
 * equivalents, providing a more balanced assessment than sigma alone.
 * ========================================================================= */

double small_world_omega(const adj_list_t *network) {
    if (!network) return 0.0;

    double C = global_clustering_ws_mean(network);
    path_length_stats_t *stats = compute_path_length_stats(network);
    double L = stats ? stats->characteristic_path : 0.0;
    if (stats) path_length_stats_free(stats);

    int m = network->m;
    int n = network->n;
    double avg_k = (double)(2 * m) / n;
    double L_rand_est = log((double)n) / log(avg_k);

    int k = (int)(avg_k);
    if (k % 2 != 0) k--;
    if (k < 2) k = 2;
    double C_latt = ring_lattice_theoretical_clustering(n, k);

    if (L <= 0.0 || C_latt <= 0.0) return 0.0;

    return (L_rand_est / L) - (C / C_latt);
}

/* =========================================================================
 * L2: Small-world classification
 * ========================================================================= */

const char *small_world_classify(double sigma, double omega,
                                  double clustering, double path_length) {
    if (sigma > SMALL_WORLD_SIGMA_THRESHOLD &&
        omega > SMALL_WORLD_OMEGA_THRESHOLD_NEG &&
        omega < SMALL_WORLD_OMEGA_THRESHOLD_POS) {
        return "Small-world";
    }
    if (sigma <= SMALL_WORLD_SIGMA_THRESHOLD && omega > 0.5) {
        return "Random";
    }
    if (sigma <= SMALL_WORLD_SIGMA_THRESHOLD && omega < -0.5) {
        return "Regular/Lattice";
    }
    if (clustering > 0.3 && path_length < log((double)100) / log(4.0)) {
        return "Hybrid";
    }
    if (clustering < 0.1 && path_length < 5.0) {
        return "Random-like";
    }
    return "Undetermined";
}

/* =========================================================================
 * L5: Comprehensive small-world metrics analysis
 * ========================================================================= */

small_world_metrics_t *small_world_analyze(const adj_list_t *network) {
    if (!network) return NULL;

    small_world_metrics_t *swm = (small_world_metrics_t *)malloc(
        sizeof(small_world_metrics_t));
    if (!swm) return NULL;

    swm->n = network->n;
    swm->m = network->m;

    /* Compute C and L for the target network */
    swm->global_clustering = global_clustering_ws_mean(network);
    path_length_stats_t *stats = compute_path_length_stats(network);
    swm->avg_path_length = stats ? stats->characteristic_path : 0.0;
    swm->diameter = stats ? stats->diameter : -1;
    if (stats) path_length_stats_free(stats);

    /* Generate equivalent random graph for comparison */
    adj_list_t *rand_net = generate_equivalent_er_graph(network->n, network->m);
    if (rand_net) {
        swm->random_clustering = global_clustering_ws_mean(rand_net);
        path_length_stats_t *rstats = compute_path_length_stats(rand_net);
        swm->random_path_length = rstats ? rstats->characteristic_path : 0.0;
        if (rstats) path_length_stats_free(rstats);
        adj_list_free(rand_net);
    } else {
        double avg_k = (double)(2 * network->m) / network->n;
        swm->random_clustering = avg_k / network->n;
        swm->random_path_length = log((double)network->n) / log(avg_k);
    }

    /* Generate equivalent ring lattice */
    adj_list_t *latt_net = generate_equivalent_ring_lattice(network->n, network->m);
    if (latt_net) {
        swm->lattice_clustering = global_clustering_ws_mean(latt_net);
        path_length_stats_t *lstats = compute_path_length_stats(latt_net);
        swm->lattice_path_length = lstats ? lstats->characteristic_path : 0.0;
        if (lstats) path_length_stats_free(lstats);
        adj_list_free(latt_net);
    } else {
        int k = 2 * network->m / network->n;
        if (k % 2 != 0) k--;
        if (k < 2) k = 2;
        swm->lattice_clustering = ring_lattice_theoretical_clustering(network->n, k);
        swm->lattice_path_length = ring_lattice_theoretical_path_length(network->n, k);
    }

    /* Compute sigma */
    if (swm->random_clustering > 0.0 && swm->random_path_length > 0.0 &&
        swm->avg_path_length > 0.0) {
        swm->sigma = (swm->global_clustering / swm->random_clustering) /
                     (swm->avg_path_length / swm->random_path_length);
    } else {
        swm->sigma = 0.0;
    }

    /* Compute omega */
    if (swm->avg_path_length > 0.0 && swm->lattice_clustering > 0.0) {
        swm->omega = (swm->random_path_length / swm->avg_path_length) -
                     (swm->global_clustering / swm->lattice_clustering);
    } else {
        swm->omega = 0.0;
    }

    /* Classify */
    swm->is_small_world = (swm->sigma > SMALL_WORLD_SIGMA_THRESHOLD) ? 1 : 0;

    return swm;
}

void small_world_metrics_free(small_world_metrics_t *swm) {
    free(swm);
}

/* =========================================================================
 * L5: All-pairs shortest path statistics via BFS
 * ========================================================================= */

path_length_stats_t *compute_path_length_stats(const adj_list_t *network) {
    if (!network || network->n == 0) return NULL;

    path_length_stats_t *stats = (path_length_stats_t *)malloc(
        sizeof(path_length_stats_t));
    if (!stats) return NULL;

    int n = network->n;
    stats->n = n;
    stats->characteristic_path = 0.0;
    stats->diameter = 0;
    stats->harmonic_mean_path = 0.0;
    stats->efficiency = 0.0;
    stats->num_pairs = 0;

    double sum_dist = 0.0;
    double sum_inv_dist = 0.0;
    long long pair_count = 0;
    int max_dist = 0;

    /* Count connected components */
    int *comp_id = (int *)malloc((size_t)n * sizeof(int));
    if (!comp_id) { free(stats); return NULL; }
    for (int i = 0; i < n; i++) comp_id[i] = -1;
    int comp_counter = 0;

    for (int src = 0; src < n; src++) {
        bfs_result_t *bfs = bfs_run_adjlist(network, src);
        if (!bfs) continue;

        /* Assign component ID during first BFS from this component */
        if (comp_id[src] < 0) {
            comp_counter++;
            for (int j = 0; j < n; j++) {
                if (bfs->dist[j] >= 0) comp_id[j] = comp_counter;
            }
        }

        for (int j = src + 1; j < n; j++) {
            if (bfs->dist[j] > 0) {
                sum_dist += bfs->dist[j];
                sum_inv_dist += 1.0 / (double)bfs->dist[j];
                pair_count++;
                if (bfs->dist[j] > max_dist) {
                    max_dist = bfs->dist[j];
                }
            }
        }
        bfs_result_free(bfs);
    }

    stats->num_components = comp_counter;
    stats->diameter = (pair_count > 0) ? max_dist : -1;

    if (pair_count > 0) {
        stats->characteristic_path = sum_dist / (double)pair_count;
        stats->harmonic_mean_path = (double)pair_count / sum_inv_dist;
        stats->efficiency = sum_inv_dist / (double)(n * (n - 1));
        stats->num_pairs = (int)pair_count;
    }

    free(comp_id);
    return stats;
}

void path_length_stats_free(path_length_stats_t *stats) {
    free(stats);
}

/* =========================================================================
 * L5: Network diameter via BFS
 * ========================================================================= */

int network_diameter_bfs(const adj_list_t *network) {
    if (!network) return -1;
    path_length_stats_t *stats = compute_path_length_stats(network);
    if (!stats) return -1;
    int d = stats->diameter;
    path_length_stats_free(stats);
    return d;
}

/* =========================================================================
 * L5: Network efficiency (Latora & Marchiori, 2001)
 * ========================================================================= */

double network_efficiency(const adj_list_t *network) {
    if (!network) return 0.0;
    path_length_stats_t *stats = compute_path_length_stats(network);
    if (!stats) return 0.0;
    double e = stats->efficiency;
    path_length_stats_free(stats);
    return e;
}

/* =========================================================================
 * L2: Network comparison
 * ========================================================================= */

network_comparison_t *compare_networks(const adj_list_t *net1,
                                        const adj_list_t *net2) {
    if (!net1 || !net2) return NULL;

    network_comparison_t *cmp = (network_comparison_t *)malloc(
        sizeof(network_comparison_t));
    if (!cmp) return NULL;

    double C1 = global_clustering_ws_mean(net1);
    double C2 = global_clustering_ws_mean(net2);
    path_length_stats_t *s1 = compute_path_length_stats(net1);
    path_length_stats_t *s2 = compute_path_length_stats(net2);
    double L1 = s1 ? s1->characteristic_path : 0.0;
    double L2 = s2 ? s2->characteristic_path : 0.0;
    if (s1) path_length_stats_free(s1);
    if (s2) path_length_stats_free(s2);

    cmp->cc_ratio = (C2 > 0.0) ? C1 / C2 : 0.0;
    cmp->pl_ratio = (L2 > 0.0) ? L1 / L2 : 0.0;
    cmp->sigma = (cmp->cc_ratio > 0.0 && cmp->pl_ratio > 0.0)
                 ? cmp->cc_ratio / cmp->pl_ratio : 0.0;

    if (cmp->sigma > SMALL_WORLD_SIGMA_THRESHOLD) {
        snprintf(cmp->classification, sizeof(cmp->classification),
                 "Net1 is more small-world than Net2 (sigma=%.2f)", cmp->sigma);
    } else if (cmp->sigma < 1.0 / SMALL_WORLD_SIGMA_THRESHOLD) {
        snprintf(cmp->classification, sizeof(cmp->classification),
                 "Net2 is more small-world than Net1 (sigma=%.2f)", cmp->sigma);
    } else {
        snprintf(cmp->classification, sizeof(cmp->classification),
                 "Networks have similar small-world properties (sigma=%.2f)", cmp->sigma);
    }

    return cmp;
}

void comparison_free(network_comparison_t *cmp) {
    free(cmp);
}
