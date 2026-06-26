/**
 * small_world.h - Small-world network core types and analysis API
 *
 * Defines the central abstractions for small-world network theory:
 *   - Small-world coefficient (sigma)
 *   - Network diameter and characteristic path length
 *   - Global and local clustering coefficients
 *   - Small-worldness classification
 *
 * Knowledge coverage: L1 Definitions, L2 Core Concepts, L4 Fundamental Laws
 *
 * Reference: Watts & Strogatz, "Collective dynamics of small-world
 *            networks", Nature 393, pp. 440-442 (1998)
 * Reference: Humphries & Gurney, "Network small-world-ness: A quantitative
 *            method for determining canonical network equivalence",
 *            PLoS ONE 3(4): e0002051 (2008)
 */

#ifndef SMALL_WORLD_H
#define SMALL_WORLD_H

#include "graph_core.h"

/* Threshold for small-worldness classification */
#define SMALL_WORLD_SIGMA_THRESHOLD 1.0
#define SMALL_WORLD_OMEGA_THRESHOLD_NEG  (-0.5)
#define SMALL_WORLD_OMEGA_THRESHOLD_POS  0.5

/**
 * Small-world metrics bundle.
 * Computed for a given network relative to equivalent random graph.
 *
 * L1: sigma > 1 indicates small-world network (Humphries & Gurney, 2008)
 * L1: omega ? [-1, 1] with omega ? 0 for small-world (Telesford et al., 2011)
 */
typedef struct {
    int      n;                   /**< Number of vertices               */
    int      m;                   /**< Number of edges                  */
    double   avg_path_length;     /**< Characteristic path length L     */
    double   global_clustering;   /**< Global clustering coefficient C  */
    double   diameter;            /**< Network diameter                 */
    double   random_path_length;  /**< L_rand for equivalent ER graph   */
    double   random_clustering;   /**< C_rand for equivalent ER graph   */
    double   lattice_path_length; /**< L_latt for equivalent ring lattice */
    double   lattice_clustering;  /**< C_latt for equivalent ring lattice */
    double   sigma;               /**< Small-world coefficient ? = (C/C_rand)/(L/L_rand) */
    double   omega;               /**< Small-world measure ? = L_rand/L - C/C_latt        */
    int      is_small_world;      /**< 1 if network qualifies as small-world              */
} small_world_metrics_t;

/**
 * Local clustering information for all vertices.
 */
typedef struct {
    int      n;                   /**< Number of vertices               */
    double  *local_cc;            /**< local_cc[i] = C_i for vertex i   */
    double   mean_local_cc;       /**< Mean of local clustering         */
    double   min_local_cc;        /**< Minimum local clustering         */
    double   max_local_cc;        /**< Maximum local clustering         */
    double   variance_local_cc;   /**< Variance of local clustering     */
} local_clustering_t;

/**
 * Path length statistics for a network.
 */
typedef struct {
    int      n;                   /**< Number of vertices               */
    double   characteristic_path; /**< L = average shortest path length  */
    int      diameter;            /**< D = max shortest path length      */
    double   harmonic_mean_path;  /**< Harmonic mean (handles ? paths)   */
    double   efficiency;          /**< Global efficiency = 1/L_harmonic  */
    int      num_pairs;           /**< Number of reachable pairs         */
    int      num_components;      /**< Number of connected components    */
} path_length_stats_t;

/**
 * Comparison result between two networks.
 */
typedef struct {
    double   cc_ratio;            /**< C_target / C_reference           */
    double   pl_ratio;            /**< L_target / L_reference           */
    double   sigma;               /**< Small-world coefficient          */
    char     classification[64];  /**< Human-readable classification    */
} network_comparison_t;

/* ---------------------------------------------------------------------------
 * L2: Core small-world operations
 * --------------------------------------------------------------------------- */

/**
 * Compute comprehensive small-world metrics for a network.
 *
 * Generates equivalent ER random graph and ring lattice for comparison.
 * ER graph: same n, same m (same average degree ?k?).
 * Ring lattice: same n, same m (each node connected to k/2 on each side).
 *
 * Complexity: O(n? + n?m) for path lengths, O(n?d?) for clustering.
 *
 * Theorem (Watts-Strogatz 1998): For WS model with small p > 0,
 * C(p) ? C(0) (high clustering preserved) while L(p) ? L_random (small).
 */
small_world_metrics_t *small_world_analyze(const adj_list_t *network);

/** Free small-world metrics structure. */
void small_world_metrics_free(small_world_metrics_t *swm);

/**
 * Compute the small-world coefficient sigma (Humphries & Gurney, 2008).
 * ? = (C / C_rand) / (L / L_rand)
 * ? > 1 ? small-world network.
 * Uses an ensemble of ER random graphs for robust C_rand.
 * Complexity: O(n_ensemble ? (n? + n?m)).
 */
double small_world_sigma(const adj_list_t *network, int n_ensemble);

/**
 * Compute the omega small-world measure (Telesford et al., 2011).
 * ? = L_rand / L - C / C_latt
 * ? ? [-1, 1]; ? ? 0 ? small-world; ? > 0 ? more random; ? < 0 ? more lattice.
 * Complexity: O(n? + n?m).
 */
double small_world_omega(const adj_list_t *network);

/**
 * Classify a network based on its small-world properties.
 * Returns a classification string: "Small-world", "Random", "Regular/Lattice",
 * "Scale-free-like", or "Hybrid".
 */
const char *small_world_classify(double sigma, double omega,
                                  double clustering, double path_length);

/* ---------------------------------------------------------------------------
 * L2: Local clustering coefficient analysis
 *
 * For vertex v with degree k_v and e_v edges among its neighbors:
 *   C_v = 2?e_v / (k_v?(k_v - 1))   for k_v ? 2
 *   C_v = 0                          for k_v < 2
 * --------------------------------------------------------------------------- */

/**
 * Compute local clustering coefficient for a single vertex.
 * Complexity: O(k_v?).
 *
 * Knowledge point: L1 - Watts-Strogatz local clustering definition.
 */
double local_clustering_coefficient_vertex(const adj_list_t *network, int v);

/**
 * Compute local clustering coefficients for all vertices.
 * Complexity: O(n??k??).
 */
local_clustering_t *local_clustering_all(const adj_list_t *network);

/** Free local clustering structure. */
void local_clustering_free(local_clustering_t *lc);

/**
 * Compute the distribution of local clustering coefficients.
 * Returns histogram with nbins bins in [0, 1].
 */
double *clustering_distribution(const local_clustering_t *lc, int nbins);

/* ---------------------------------------------------------------------------
 * L2: Characteristic path length and diameter
 * --------------------------------------------------------------------------- */

/**
 * Compute all-pairs shortest path statistics.
 * Uses BFS from each node (unweighted graphs).
 * Complexity: O(n?(n+m)).
 *
 * Formula: L = (1 / (n?(n-1))) ? ?_{i?j} d(i,j)
 * where d(i,j) is shortest path length, and unreachable pairs are excluded
 * from the average (infinite distance contributes to harmonic mean only).
 */
path_length_stats_t *compute_path_length_stats(const adj_list_t *network);

/** Free path length statistics. */
void path_length_stats_free(path_length_stats_t *stats);

/**
 * Compute network diameter using BFS from each node.
 * Complexity: O(n?(n+m)).
 * Returns -1 for disconnected networks.
 */
int network_diameter_bfs(const adj_list_t *network);

/**
 * Compute network efficiency (Latora & Marchiori, 2001).
 * E = (1/(n?(n-1))) ? ?_{i?j} 1/d(i,j)
 * Handles disconnected networks naturally (1/? = 0).
 * Complexity: O(n?(n+m)).
 */
double network_efficiency(const adj_list_t *network);

/* ---------------------------------------------------------------------------
 * L4: Theoretical results ? ring lattice properties
 * --------------------------------------------------------------------------- */

/**
 * Compute the theoretical global clustering coefficient of a ring lattice
 * C(n, k) where each node connects to k/2 neighbors on each side.
 *
 * Theorem (Watts-Strogatz 1998):
 *   C(0) = 3?(k-2) / (4?(k-1))
 *
 * This is the analytical formula used as baseline for small-world comparison.
 */
double ring_lattice_theoretical_clustering(int n, int k);

/**
 * Compute the theoretical average path length of a ring lattice.
 *
 * For large n, L(0) ? n / (2?k), but we compute the exact sum:
 *   L(0) = (1/n) ? ?_{i=0}^{n-1} (1/(n-1)) ? ?_{j?i} min(|i-j| mod n, ...)
 *
 * Complexity: O(n?).
 */
double ring_lattice_theoretical_path_length(int n, int k);

/* ---------------------------------------------------------------------------
 * L2: Network comparison and benchmarking
 * --------------------------------------------------------------------------- */

/**
 * Generate an equivalent Erdos-Renyi random graph with same n and m.
 * Edge selection is uniformly random without replacement.
 * Complexity: O(m).
 */
adj_list_t *generate_equivalent_er_graph(int n, int m);

/**
 * Generate an equivalent ring lattice with same n and m.
 * Each node connects to k/2 nearest neighbors on each side,
 * where k ? 2m/n (rounded to even integer).
 * Complexity: O(n?k).
 */
adj_list_t *generate_equivalent_ring_lattice(int n, int m);

/**
 * Compare two networks and produce a comparison report.
 */
network_comparison_t *compare_networks(const adj_list_t *net1,
                                        const adj_list_t *net2);
void comparison_free(network_comparison_t *cmp);

#endif /* SMALL_WORLD_H */
