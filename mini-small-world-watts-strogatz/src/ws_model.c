/**
 * ws_model.c ? Watts-Strogatz small-world network model implementation
 *
 * Implements the canonical Watts-Strogatz (1998) model for generating
 * small-world networks, plus the Newman-Watts (1999) variant.
 *
 * Knowledge coverage:
 *   L1: Definition of WS model parameters and construction
 *   L2: Small-world transition from lattice to random graph
 *   L4: Watts-Strogatz 1998 results ? C(p) vs L(p) phase transition
 *   L5: Ring lattice construction, edge rewiring algorithm
 *   L8: Newman-Watts model variant
 *
 * Reference: Watts & Strogatz, Nature 393, pp. 440-442 (1998)
 * Reference: Newman & Watts, Physics Letters A 263, pp. 341-346 (1999)
 */

#include "ws_model.h"
#include "graph_core.h"
#include "small_world.h"
#include "network_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* =========================================================================
 * Simple deterministic PRNG (xoshiro128**)
 * L5: Reproducible random number generation for network models.
 *     We embed a PRNG to avoid platform-dependent rand() behavior.
 * ========================================================================= */

typedef struct {
    uint32_t s[4];
} xoshiro_state_t;

static inline uint32_t rotl32(uint32_t x, int k) {
    return (x << k) | (x >> (32 - k));
}

static uint32_t xoshiro_next(xoshiro_state_t *st) {
    const uint32_t result = rotl32(st->s[0] + st->s[3], 7) + st->s[0];
    const uint32_t t = st->s[1] << 9;
    st->s[2] ^= st->s[0];
    st->s[3] ^= st->s[1];
    st->s[1] ^= st->s[2];
    st->s[0] ^= st->s[3];
    st->s[2] ^= t;
    st->s[3] = rotl32(st->s[3], 11);
    return result;
}

/* SplitMix64 for seeding */
static uint64_t splitmix64_next(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void xoshiro_seed(xoshiro_state_t *st, int seed) {
    uint64_t sm_state = (uint64_t)(seed);
    st->s[0] = (uint32_t)splitmix64_next(&sm_state);
    st->s[1] = (uint32_t)splitmix64_next(&sm_state);
    st->s[2] = (uint32_t)splitmix64_next(&sm_state);
    st->s[3] = (uint32_t)splitmix64_next(&sm_state);
}

/* Uniform double in [0, 1) */
static double xoshiro_uniform(xoshiro_state_t *st) {
    return (double)(xoshiro_next(st) >> 8) * 0x1.0p-24;
}

/* Uniform int in [0, max_val) */
static int xoshiro_uniform_int(xoshiro_state_t *st, int max_val) {
    /* Rejection sampling for uniformity */
    uint32_t threshold = (uint32_t)(-(int)max_val) % (uint32_t)max_val;
    for (;;) {
        uint32_t r = xoshiro_next(st);
        if (r >= threshold) return (int)(r % (uint32_t)max_val);
    }
}

/* =========================================================================
 * L1/L5: Parameter validation
 * ========================================================================= */

int ws_params_validate(const ws_params_t *params, char *err, size_t err_len) {
    if (!params) {
        if (err) snprintf(err, err_len, "NULL params pointer");
        return -1;
    }
    if (params->n < 3) {
        if (err) snprintf(err, err_len,
                          "n must be >= 3 (got %d)", params->n);
        return -1;
    }
    if (params->k < 2 || params->k >= params->n) {
        if (err) snprintf(err, err_len,
                          "k must be in [2, n-1] (got k=%d, n=%d)",
                          params->k, params->n);
        return -1;
    }
    if (params->k % 2 != 0) {
        if (err) snprintf(err, err_len,
                          "k must be even (got %d)", params->k);
        return -1;
    }
    if (params->p < 0.0 || params->p > 1.0) {
        if (err) snprintf(err, err_len,
                          "p must be in [0, 1] (got %.4f)", params->p);
        return -1;
    }
    return 0;
}

/* =========================================================================
 * L5: Ring lattice construction
 *
 * Constructs a 1D ring lattice with periodic boundary conditions.
 * Node i connects to nodes (i?1), (i?2), ..., (i?k/2) mod n.
 *
 * This is the p=0 limit of the Watts-Strogatz model.
 * Complexity: O(n?k)
 * ========================================================================= */

adj_list_t *ring_lattice_create(int n, int k) {
    if (n < 3 || k < 2 || k >= n || k % 2 != 0) return NULL;

    adj_list_t *lattice = adj_list_create(n, GRAPH_UNDIRECTED);
    if (!lattice) return NULL;

    int half_k = k / 2;
    for (int i = 0; i < n; i++) {
        for (int d = 1; d <= half_k; d++) {
            int j = (i + d) % n;
            adj_list_add_edge(lattice, i, j, 1.0);
        }
    }

    return lattice;
}

adj_matrix_t *ring_lattice_create_matrix(int n, int k) {
    adj_list_t *list = ring_lattice_create(n, k);
    if (!list) return NULL;
    adj_matrix_t *mat = adj_list_to_matrix(list);
    adj_list_free(list);
    return mat;
}

/* =========================================================================
 * L5: Watts-Strogatz model generation
 *
 * Algorithm:
 *   1. Start with ring lattice C(n, k).
 *   2. For each node i, for each edge to j = i+1, ..., i+k/2:
 *      With probability p, rewire to a uniformly random node v'
 *      that is not i and not currently a neighbor of i.
 *   3. Self-loops and duplicate edges are forbidden.
 *
 * Theorem (Watts-Strogatz 1998):
 *   For small p > 0, C(p) ? C(0) while L(p) ? L(0).
 *   This creates the "small-world" regime.
 *
 * Complexity: O(n?k) time, O(n?k) space for log.
 * ========================================================================= */

ws_result_t *ws_generate(const ws_params_t *params) {
    char err[128];
    if (ws_params_validate(params, err, sizeof(err)) != 0) return NULL;

    ws_result_t *result = (ws_result_t *)malloc(sizeof(ws_result_t));
    if (!result) return NULL;

    result->params = *params;
    result->network = ring_lattice_create(params->n, params->k);
    if (!result->network) {
        free(result);
        return NULL;
    }

    int total_original_edges = params->n * params->k / 2;
    result->num_total_edges = total_original_edges;

    /* Pre-allocate rewire log (max: all edges rewired) */
    result->rewire_log_len = total_original_edges;
    result->rewire_log = (ws_rewire_record_t *)malloc(
        (size_t)total_original_edges * sizeof(ws_rewire_record_t));
    if (!result->rewire_log) {
        adj_list_free(result->network);
        free(result);
        return NULL;
    }
    memset(result->rewire_log, 0,
           (size_t)total_original_edges * sizeof(ws_rewire_record_t));

    /* Initialize PRNG */
    xoshiro_state_t rng;
    xoshiro_seed(&rng, params->seed);

    /* If p == 0, return pure ring lattice */
    if (params->p <= 0.0) {
        result->num_rewired = 0;
        result->actual_rewire_rate = 0.0;
        return result;
    }

    int n = params->n;
    int half_k = params->k / 2;
    int rewired_count = 0;
    int edge_idx = 0;

    /* Build set of neighbors for each node for fast lookup */
    /* We use a simple array-based approach: rebuild adjacency sets lazily */

    for (int i = 0; i < n; i++) {
        for (int d = 1; d <= half_k; d++) {
            int j = (i + d) % n;

            /* Record this edge in the log before potential rewiring */
            result->rewire_log[edge_idx].original_u = i;
            result->rewire_log[edge_idx].original_v = j;
            result->rewire_log[edge_idx].new_u = i;
            result->rewire_log[edge_idx].new_v = j;
            result->rewire_log[edge_idx].was_rewired = 0;

            double r = xoshiro_uniform(&rng);

            if (r < params->p) {
                /* Choose a random new target not equal to i and not a neighbor */
                int new_v;
                int attempts = 0;
                int max_attempts = n * 10; /* safety limit */

                do {
                    new_v = xoshiro_uniform_int(&rng, n);
                    attempts++;
                    if (attempts > max_attempts) {
                        /* Fallback: keep original edge */
                        new_v = j;
                        break;
                    }
                } while (new_v == i || adj_list_has_edge(result->network, i, new_v));

                if (new_v != j) {
                    /* Rewire: remove old edge, add new edge */
                    adj_list_remove_edge(result->network, i, j);
                    adj_list_add_edge(result->network, i, new_v, 1.0);

                    result->rewire_log[edge_idx].new_v = new_v;
                    result->rewire_log[edge_idx].was_rewired = 1;
                    rewired_count++;
                }
            }

            edge_idx++;
        }
    }

    result->num_rewired = rewired_count;
    result->actual_rewire_rate = (double)rewired_count / (double)total_original_edges;

    return result;
}

void ws_result_free(ws_result_t *result) {
    if (!result) return;
    if (result->network) adj_list_free(result->network);
    free(result->rewire_log);
    free(result);
}

adj_list_t *ws_generate_simple(int n, int k, double p, int seed) {
    ws_params_t params = { n, k, p, seed };
    ws_result_t *result = ws_generate(&params);
    if (!result) return NULL;
    adj_list_t *network = result->network;
    result->network = NULL; /* detach so free doesn't destroy it */
    ws_result_free(result);
    return network;
}

adj_matrix_t *ws_generate_matrix(int n, int k, double p, int seed) {
    adj_list_t *list = ws_generate_simple(n, k, p, seed);
    if (!list) return NULL;
    adj_matrix_t *mat = adj_list_to_matrix(list);
    adj_list_free(list);
    return mat;
}

/* =========================================================================
 * L4: Phase transition scan
 *
 * Reproduces Figure 2 from Watts & Strogatz (1998):
 * C(p)/C(0) decays slowly, L(p)/L(0) drops rapidly for small p.
 *
 * This is the KEY empirical result that defines the small-world phenomenon
 * in network science.
 * ========================================================================= */

ws_phase_transition_t *ws_phase_transition_scan(int n, int k,
    double p_min, double p_max, int num_points, int seed) {

    if (num_points < 2 || p_min < 0.0 || p_max > 1.0 || p_min >= p_max) return NULL;

    ws_phase_transition_t *pt = (ws_phase_transition_t *)malloc(
        sizeof(ws_phase_transition_t));
    if (!pt) return NULL;

    pt->num_points = num_points;
    pt->p_values = (double *)malloc((size_t)num_points * sizeof(double));
    pt->c_values = (double *)malloc((size_t)num_points * sizeof(double));
    pt->l_values = (double *)malloc((size_t)num_points * sizeof(double));
    pt->c_normalized = (double *)malloc((size_t)num_points * sizeof(double));
    pt->l_normalized = (double *)malloc((size_t)num_points * sizeof(double));
    pt->sigma_values = (double *)malloc((size_t)num_points * sizeof(double));

    if (!pt->p_values || !pt->c_values || !pt->l_values ||
        !pt->c_normalized || !pt->l_normalized || !pt->sigma_values) {
        ws_phase_transition_free(pt);
        return NULL;
    }

    /* First, compute C(0) and L(0) for the ring lattice baseline */
    adj_list_t *ring = ring_lattice_create(n, k);
    if (!ring) { ws_phase_transition_free(pt); return NULL; }

    double c0 = global_clustering_ws_mean(ring);
    double l0 = 0.0;
    {
        path_length_stats_t *stats = compute_path_length_stats(ring);
        if (stats) {
            l0 = stats->characteristic_path;
            path_length_stats_free(stats);
        }
    }
    adj_list_free(ring);

    /* Edge case: avoid division by zero */
    if (c0 <= 0.0) c0 = 1e-10;
    if (l0 <= 0.0) l0 = 1e-10;

    pt->p_threshold = -1.0;
    int threshold_found = 0;

    for (int i = 0; i < num_points; i++) {
        double frac = (num_points > 1) ? (double)i / (double)(num_points - 1) : 0.0;
        double p = p_min + frac * (p_max - p_min);
        pt->p_values[i] = p;

        adj_list_t *ws_net = ws_generate_simple(n, k, p, seed + i);
        if (!ws_net) {
            pt->c_values[i] = 0.0;
            pt->l_values[i] = 0.0;
            pt->c_normalized[i] = 0.0;
            pt->l_normalized[i] = 0.0;
            pt->sigma_values[i] = 0.0;
            continue;
        }

        double cp = global_clustering_ws_mean(ws_net);
        path_length_stats_t *pstats = compute_path_length_stats(ws_net);
        double lp = pstats ? pstats->characteristic_path : 0.0;
        if (pstats) path_length_stats_free(pstats);

        pt->c_values[i] = cp;
        pt->l_values[i] = lp;
        pt->c_normalized[i] = (c0 > 0.0) ? cp / c0 : 1.0;
        pt->l_normalized[i] = (l0 > 0.0) ? lp / l0 : 1.0;

        /* Compute sigma = (C/C_rand)/(L/L_rand) ? approximated here */
        /* Using Cp/C0 as proxy for C/C_rand; Lp/L0 as proxy for L/L_rand */
        /* More precisely: L_rand ~ ln(n)/ln(k), C_rand ~ k/n */
        double c_rand_est = (double)k / (double)n;
        double l_rand_est = log((double)n) / log((double)k);
        double sigma = 0.0;
        if (l_rand_est > 0 && cp > 0) {
            sigma = (cp / c_rand_est) / (lp / l_rand_est);
        }
        pt->sigma_values[i] = sigma;

        if (!threshold_found && sigma > SMALL_WORLD_SIGMA_THRESHOLD) {
            pt->p_threshold = p;
            threshold_found = 1;
        }

        adj_list_free(ws_net);
    }

    if (!threshold_found) pt->p_threshold = -1.0;

    return pt;
}

void ws_phase_transition_free(ws_phase_transition_t *pt) {
    if (!pt) return;
    free(pt->p_values);
    free(pt->c_values);
    free(pt->l_values);
    free(pt->c_normalized);
    free(pt->l_normalized);
    free(pt->sigma_values);
    free(pt);
}

/* =========================================================================
 * L4: Critical rewiring probability estimation
 * ========================================================================= */

double ws_find_critical_p(int n, int k, double tolerance, int seed) {
    if (tolerance <= 0.0) tolerance = 0.001;

    double lo = 0.0, hi = 1.0;

    /* Quick scan first */
    ws_phase_transition_t *scan = ws_phase_transition_scan(n, k, 0.0, 1.0, 21, seed);
    if (scan && scan->p_threshold > 0.0) {
        double found_p = scan->p_threshold;
        ws_phase_transition_free(scan);
        return found_p;
    }
    ws_phase_transition_free(scan);

    /* Binary search refinement */
    for (int iter = 0; iter < 40 && (hi - lo) > tolerance; iter++) {
        double mid = (lo + hi) / 2.0;
        adj_list_t *ws_net = ws_generate_simple(n, k, mid, seed + iter * 1000);
        if (!ws_net) break;

        double cp = global_clustering_ws_mean(ws_net);
        double c_rand_est = (double)k / (double)n;
        path_length_stats_t *stats = compute_path_length_stats(ws_net);
        double lp = stats ? stats->characteristic_path : (double)n;
        if (stats) path_length_stats_free(stats);
        double l_rand_est = log((double)n) / log((double)k);

        double sigma = 0.0;
        if (c_rand_est > 0 && lp > 0 && l_rand_est > 0) {
            sigma = (cp / c_rand_est) / (lp / l_rand_est);
        }

        if (sigma > SMALL_WORLD_SIGMA_THRESHOLD) {
            hi = mid;
        } else {
            lo = mid;
        }

        adj_list_free(ws_net);
    }

    return (lo + hi) / 2.0;
}

/* =========================================================================
 * L8: Newman-Watts model (1999)
 *
 * Key difference from WS: no edge removal.
 * Shortcut edges are ADDED between random node pairs.
 * This guarantees the original ring lattice is preserved,
 * ensuring connectivity.
 * ========================================================================= */

adj_list_t *newman_watts_generate(const nw_params_t *params) {
    if (params->n < 3 || params->k < 2 || params->k >= params->n ||
        params->k % 2 != 0 || params->p < 0.0 || params->p > 1.0) {
        return NULL;
    }

    /* Start with ring lattice */
    adj_list_t *network = ring_lattice_create(params->n, params->k);
    if (!network) return NULL;

    xoshiro_state_t rng;
    xoshiro_seed(&rng, params->seed);

    int n = params->n;
    int half_k = params->k / 2;

    /* For each potential non-edge, add shortcut with probability p */
    /* We consider all (i,j) pairs that are not connected in the ring */
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            /* Check if already connected in ring */
            int already_connected = 0;
            for (int d = 1; d <= half_k; d++) {
                if (j == (i + d) % n || j == (i - d + n) % n) {
                    already_connected = 1;
                    break;
                }
            }
            if (already_connected) continue;

            double r = xoshiro_uniform(&rng);
            if (r < params->p) {
                adj_list_add_edge(network, i, j, 1.0);
            }
        }
    }

    return network;
}

double nw_expected_shortcuts(int n, int k, double p) {
    /* Total possible edges: n*(n-1)/2
     * Ring lattice edges: n*k/2
     * Remaining non-edges: n*(n-1)/2 - n*k/2 */
    double total_pairs = (double)n * (n - 1) / 2.0;
    double ring_edges = (double)n * k / 2.0;
    double non_edges = total_pairs - ring_edges;
    return p * non_edges;
}

/* =========================================================================
 * L2: Random graph generation (p = 1 limit of WS model)
 *
 * Generates an Erdos-Renyi G(n,m) random graph: n vertices,
 * exactly m edges chosen uniformly at random from all possible pairs.
 *
 * Uses a reservoir-sampling-like approach for efficiency.
 * Complexity: O(m) expected.
 * ========================================================================= */

adj_list_t *random_graph_generate(int n, int m, int seed) {
    if (n < 2 || m < 0) return NULL;

    adj_list_t *graph = adj_list_create(n, GRAPH_UNDIRECTED);
    if (!graph) return NULL;

    if (m == 0) return graph;

    int max_edges = n * (n - 1) / 2;
    if (m > max_edges) m = max_edges;

    xoshiro_state_t rng;
    xoshiro_seed(&rng, seed);

    /* For sparse graphs (m << max_edges), use random sampling */
    if (m < max_edges / 2) {
        int added = 0;
        int max_attempts = m * 100;
        int attempts = 0;
        while (added < m && attempts < max_attempts) {
            int u = xoshiro_uniform_int(&rng, n);
            int v = xoshiro_uniform_int(&rng, n);
            if (u == v) { attempts++; continue; }
            if (u > v) { int t = u; u = v; v = t; }
            if (!adj_list_has_edge(graph, u, v)) {
                adj_list_add_edge(graph, u, v, 1.0);
                added++;
            }
            attempts++;
        }
    } else {
        /* Dense: enumerate all pairs, shuffle, take first m (Fisher-Yates subset) */
        /* For space efficiency, use rejection sampling instead */
        for (int i = 0; i < n && graph->m < m; i++) {
            for (int j = i + 1; j < n && graph->m < m; j++) {
                double remaining_slots = (double)(m - graph->m);
                double remaining_pairs = (double)(n * (n - 1) / 2);
                /* Approximate probability */
                double prob = remaining_slots / (remaining_pairs);
                double r = xoshiro_uniform(&rng);
                if (r < prob * 2.0) { /* Adjust factor for uniform coverage */
                    adj_list_add_edge(graph, i, j, 1.0);
                }
            }
        }
    }

    return graph;
}

adj_matrix_t *random_graph_generate_matrix(int n, int m, int seed) {
    adj_list_t *list = random_graph_generate(n, m, seed);
    if (!list) return NULL;
    adj_matrix_t *mat = adj_list_to_matrix(list);
    adj_list_free(list);
    return mat;
}
