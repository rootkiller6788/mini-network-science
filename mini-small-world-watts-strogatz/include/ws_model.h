/**
 * ws_model.h - Watts-Strogatz small-world network model
 *
 * Implements the canonical Watts-Strogatz (1998) model for generating
 * networks that interpolate between regular ring lattices and random graphs.
 *
 * Knowledge coverage: L1 Definitions, L2 Core Concepts, L5 Algorithms
 *
 * Reference: Watts, D.J. & Strogatz, S.H. "Collective dynamics of
 *            'small-world' networks", Nature 393, pp. 440-442 (1998)
 * Reference: Newman, M.E.J. & Watts, D.J. "Renormalization group analysis
 *            of the small-world network model", Physics Letters A 263,
 *            pp. 341-346 (1999)
 */

#ifndef WS_MODEL_H
#define WS_MODEL_H

#include "graph_core.h"

/**
 * Configuration parameters for the Watts-Strogatz model.
 *
 * L1: Definition ? WS model constructs a ring of n nodes, each connected to
 *     k/2 nearest neighbors on each side (ring lattice), then rewires each
 *     edge with probability p to a uniformly random destination.
 */
typedef struct {
    int    n;               /**< Number of vertices                     */
    int    k;               /**< Mean degree (must be even, 2 ? k < n)  */
    double p;               /**< Rewiring probability p ? [0, 1]        */
    int    seed;            /**< Random seed for reproducibility        */
} ws_params_t;

/**
 * Represents a single edge rewiring event in the WS model.
 */
typedef struct {
    int    original_u;      /**< Original source vertex                 */
    int    original_v;      /**< Original target vertex                 */
    int    new_u;           /**< New source (same as original_u in WS)  */
    int    new_v;           /**< New target after rewiring              */
    int    was_rewired;     /**< 1 if edge was rewired, 0 otherwise     */
} ws_rewire_record_t;

/**
 * Complete record of a WS model generation run.
 */
typedef struct {
    ws_params_t params;                  /**< Model parameters           */
    adj_list_t *network;                 /**< Generated network          */
    int         num_rewired;             /**< Number of edges rewired    */
    int         num_total_edges;         /**< Total edges in network     */
    double      actual_rewire_rate;      /**< Actual rewiring fraction   */
    ws_rewire_record_t *rewire_log;     /**< Rewiring event log         */
    int         rewire_log_len;          /**< Length of rewire log       */
} ws_result_t;

/**
 * Phase transition scan: metrics as a function of rewiring probability.
 *
 * L4: The key result of Watts-Strogatz ? C(p)/C(0) decays slowly
 * while L(p)/L(0) drops rapidly even for tiny p.
 */
typedef struct {
    int      num_points;                 /**< Number of p values scanned */
    double  *p_values;                   /**< Rewiring probabilities     */
    double  *c_values;                   /**< C(p) for each p            */
    double  *l_values;                   /**< L(p) for each p            */
    double  *c_normalized;               /**< C(p)/C(0)                  */
    double  *l_normalized;               /**< L(p)/L(0)                  */
    double  *sigma_values;               /**< Small-world coefficient    */
    double   p_threshold;                /**< Estimated p where ? > 1   */
} ws_phase_transition_t;

/**
 * Newman-Watts model variant (1999).
 *
 * Instead of rewiring, NEW edges are ADDED with probability p.
 * Total edges: n?k/2 + (random additions).
 *
 * L8: Advanced topic ? alternative small-world construction.
 */
typedef struct {
    int    n;               /**< Number of vertices                     */
    int    k;               /**< Mean base degree (must be even)        */
    double p;               /**< Edge addition probability p ? [0, 1]   */
    int    seed;            /**< Random seed                            */
} nw_params_t;

/* ---------------------------------------------------------------------------
 * L5: Watts-Strogatz model generation
 * --------------------------------------------------------------------------- */

/**
 * Validate WS model parameters.
 * Returns 0 if valid, -1 with error message in err (if non-NULL).
 *
 * Constraints: n ? k+1, k ? 2 and even, 0 ? p ? 1.
 */
int ws_params_validate(const ws_params_t *params, char *err, size_t err_len);

/**
 * Generate a Watts-Strogatz small-world network.
 *
 * Algorithm (L5):
 *   1. Construct ring lattice: n nodes, each connected to k/2 nearest
 *      neighbors clockwise.
 *   2. For each edge (i, j) where j > i (to avoid double counting):
 *      With probability p, rewire to a random node v' ? {i, neighbors(i)}.
 *   3. Record all rewiring events.
 *
 * Complexity: O(n?k) for construction, O(n?k) for rewiring.
 *
 * Special cases:
 *   p = 0: perfect ring lattice (regular)
 *   p = 1: completely random graph (Erdos-Renyi-like)
 *   0 < p ? 1: small-world regime (high C, low L)
 */
ws_result_t *ws_generate(const ws_params_t *params);

/** Free a WS generation result. */
void ws_result_free(ws_result_t *result);

/**
 * Generate a Watts-Strogatz network returning only the adjacency list.
 * Convenience wrapper for ws_generate.
 */
adj_list_t *ws_generate_simple(int n, int k, double p, int seed);

/**
 * Generate a WS network and also return its adjacency matrix.
 */
adj_matrix_t *ws_generate_matrix(int n, int k, double p, int seed);

/* ---------------------------------------------------------------------------
 * L5: Ring lattice construction
 * --------------------------------------------------------------------------- */

/**
 * Construct a pure ring lattice (p = 0 limit of WS model).
 * Each node i connects to k/2 nearest neighbors clockwise.
 * Total edges: n?k/2.
 * Complexity: O(n?k).
 */
adj_list_t *ring_lattice_create(int n, int k);

/**
 * Construct a ring lattice with wrap-around (periodic boundary).
 * Node i connects to nodes (i?1) mod n, (i?2) mod n, ..., (i?k/2) mod n.
 */
adj_matrix_t *ring_lattice_create_matrix(int n, int k);

/* ---------------------------------------------------------------------------
 * L4: Phase transition analysis
 * --------------------------------------------------------------------------- */

/**
 * Scan the WS model across a range of rewiring probabilities.
 *
 * For each p in [p_min, p_max] with num_points steps, generates a WS network
 * and computes C(p)/C(0) and L(p)/L(0).
 *
 * This directly reproduces Figure 2 of Watts & Strogatz (1998).
 *
 * Complexity: O(num_points ? n ? (n+k)).
 */
ws_phase_transition_t *ws_phase_transition_scan(int n, int k,
    double p_min, double p_max, int num_points, int seed);

/** Free a phase transition scan. */
void ws_phase_transition_free(ws_phase_transition_t *pt);

/**
 * Estimate the critical rewiring probability p_c where the network
 * enters the small-world regime (? > 1).
 *
 * Uses binary search over p ? [0, 1] with given tolerance.
 */
double ws_find_critical_p(int n, int k, double tolerance, int seed);

/* ---------------------------------------------------------------------------
 * L8: Newman-Watts model
 * --------------------------------------------------------------------------- */

/**
 * Generate a Newman-Watts (1999) small-world network.
 *
 * Differences from WS:
 *   - No edges are removed/rewired
 *   - Shortcut edges are ADDED between randomly chosen pairs with prob. p
 *   - Preserves the original ring lattice as a subgraph
 *   - Guarantees connectivity (original ring lattice spans all nodes)
 *
 * Complexity: O(n?k + n?k?p??k?) ? O(n?k).
 */
adj_list_t *newman_watts_generate(const nw_params_t *params);

/**
 * Compute the expected number of shortcut edges in the NW model.
 * E[shortcuts] = p ? n ? k / 2.
 */
double nw_expected_shortcuts(int n, int k, double p);

/* ---------------------------------------------------------------------------
 * L2: Model variant comparison
 * --------------------------------------------------------------------------- */

/**
 * Generate a completely random graph (p = 1 limit of WS).
 * Randomly selects exactly m = n?k/2 edges from the n?(n-1)/2 possible pairs.
 * Complexity: O(m).
 */
adj_list_t *random_graph_generate(int n, int m, int seed);

/**
 * Generate a random graph with exact edge count using the Erdos-Renyi G(n,m) model.
 * Same as random_graph_generate but returns a matrix representation.
 */
adj_matrix_t *random_graph_generate_matrix(int n, int m, int seed);

#endif /* WS_MODEL_H */
