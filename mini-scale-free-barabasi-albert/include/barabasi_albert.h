/**
 * @file barabasi_albert.h
 * @brief Barabási-Albert (BA) scale-free network model.
 *
 * Implements the canonical preferential attachment growth model that
 * generates networks with power-law degree distributions P(k) ~ k^(-3).
 *
 * The BA model works as follows:
 *   1. Start with a small complete graph of m0 nodes.
 *   2. At each time step, add a new node with m edges.
 *   3. Each new edge connects to existing node i with probability
 *      Pi = ki / sum_j(kj), where ki is the degree of node i.
 *
 * Key theoretical results (proved by Barabási & Albert, 1999;
 * rigorously by Bollobás et al., 2001):
 *   - Degree distribution: P(k) ~ 2 m^2 k^(-3)   (gamma = 3)
 *   - Average path length: l ~ ln N / ln ln N     (ultra-small world)
 *   - Clustering coefficient decays as N^(-0.75)
 *   - Degree exponent gamma = 3 independent of m
 *
 * Reference:
 *   Barabási, A.-L., & Albert, R. (1999). "Emergence of scaling in
 *   random networks." Science, 286(5439), 509-512.
 *   Bollobás, B., Riordan, O., Spencer, J., & Tusnády, G. (2001).
 *   "The degree sequence of a scale-free random graph process."
 *   Random Structures & Algorithms, 18(3), 279-290.
 *
 * Curriculum mapping:
 *   MIT 6.841 - Advanced Complexity Theory (random graph models)
 *   Stanford CS254 - Computational Complexity (probabilistic methods)
 *   Cambridge Part III - Advanced Complexity (network models)
 */

#ifndef BARABASI_ALBERT_H
#define BARABASI_ALBERT_H

#include "scale_free.h"

/* ---------------------------------------------------------------------------
 * L1: Definitions — BA Model Parameters
 * -------------------------------------------------------------------------*/

/**
 * @brief Parameters for the Barabási-Albert model.
 */
typedef struct {
    int32_t m0;         /**< size of initial complete graph (typically m0 >= m) */
    int32_t m;          /**< number of edges added per new node (m <= m0) */
    int32_t N;          /**< target number of nodes */
    int32_t seed;       /**< PRNG seed (0 = use time(NULL)) */
} ba_params_t;

/**
 * @brief Extended BA model variants.
 */
typedef enum {
    BA_CLASSIC = 0,        /**< classic linear preferential attachment */
    BA_NONLINEAR,          /**< nonlinear attachment Pi ~ ki^alpha */
    BA_FITNESS,            /**< Bianconi-Barabási fitness model */
    BA_AGING,              /**< attachment probability decays with node age */
    BA_INITIAL_ATTRACTIVE  /**< Pi ~ ki + A (initial attractiveness) */
} ba_variant_t;

/**
 * @brief Parameters for nonlinear / extended BA models.
 */
typedef struct {
    ba_variant_t variant;
    double alpha;      /**< nonlinear exponent (1.0 = classic BA) */
    double A;           /**< initial attractiveness constant */
    double aging_rate;  /**< exponential aging decay parameter */
    double *fitness;    /**< node fitness values (size N) for fitness model */
} ba_extended_params_t;

/* ---------------------------------------------------------------------------
 * L3: Mathematical Structures — Preferential Attachment State
 * -------------------------------------------------------------------------*/

/**
 * @brief Internal state of the BA growing process.
 *
 * Maintains the cumulative degree sum for O(1) sampling via the
 * cumulative-sampling / "roulette wheel" method.
 */
typedef struct {
    int32_t *cumulative;   /**< cumulative degree sum array for O(log N) sampling */
    int32_t  cum_size;     /**< size of cumulative array */
    int32_t  total_degree; /**< sum of all degrees = 2*|E| */
    int32_t  next_node;    /**< next node id to be assigned */
    int32_t *degree;       /**< degree of each node (direct for fast lookup) */
    int32_t *edges_u;      /**< edge list: source nodes */
    int32_t *edges_v;      /**< edge list: target nodes */
    int32_t  num_edges;    /**< current number of edges stored */
    int32_t  edge_capacity; /**< allocated capacity */
} ba_state_t;

/* ---------------------------------------------------------------------------
 * L5: Algorithms — BA Model Generation
 * -------------------------------------------------------------------------*/

/**
 * @brief Generate a Barabási-Albert scale-free network.
 *
 * Algorithm:
 *   1. Create initial complete graph K_{m0}
 *   2. For t = m0+1 to N:
 *      a. Add node t
 *      b. For each of m edges:
 *         - Select target v with probability proportional to degree(v)
 *           using cumulative sampling: pick r in [0, total_degree),
 *           binary search cumulative[].
 *         - Add edge (t, v), avoiding duplicate edges
 *   3. Return the resulting graph
 *
 * Time complexity: O(N * m * log(N)) with cumulative sampling
 * Space complexity: O(N + N*m)
 *
 * The cumulative sampling array needs rebuilding after each edge addition,
 * leading to O(N*m*log(N)). Alternative O(N*m) implementation using
 * alias method is available via ba_generate_alias().
 *
 * @param params  BA model parameters
 * @return generated graph (caller must sf_graph_free)
 */
sf_graph_t *ba_generate(const ba_params_t *params);

/**
 * @brief Generate a BA network using the linear-ball method (faster).
 *
 * Uses the "redirection" or "copying" method: when attaching a new node,
 * instead of computing probabilities directly, randomly select an edge
 * endpoint. This yields O(N*m) time with O(N*m) space.
 *
 * References:
 *   Kleinberg, J., et al. (1999). "The web as a graph."
 *
 * @param params  BA model parameters
 * @return generated graph
 */
sf_graph_t *ba_generate_linear(const ba_params_t *params);

/**
 * @brief Generate an extended BA network (nonlinear, fitness, or aging variant).
 *
 * Nonlinear preferential attachment: Pi ∝ ki^alpha
 *   - alpha < 1: sub-linear, stretched exponential degree distribution
 *   - alpha = 1: classic BA, P(k) ~ k^(-3)
 *   - alpha > 1: super-linear, "winner-takes-all" (gelation)
 *
 * Fitness model (Bianconi-Barabási, 2001):
 *   - Each node i has fitness eta_i drawn from distribution rho(eta)
 *   - Pi ∝ eta_i * ki
 *   - Degree exponent becomes tunable: gamma = f(rho)
 *
 * Aging model:
 *   - Pi ∝ ki * (t - ti)^(-aging_rate)
 *   - Older nodes lose attractiveness over time
 *
 * Reference:
 *   Bianconi, G., & Barabási, A.-L. (2001). "Competition and multiscaling
 *   in evolving networks." Europhysics Letters, 54(4), 436.
 *
 * @param base_params standard BA parameters
 * @param ext_params  extended model parameters
 * @return generated graph
 */
sf_graph_t *ba_generate_extended(const ba_params_t *base_params,
                                 const ba_extended_params_t *ext_params);

/**
 * @brief Compute the theoretical degree distribution for a BA network.
 *
 * For the classic BA model:
 *   P(k) = 2 * m * (m + 1) / (k * (k + 1) * (k + 2))
 *   ~ 2 * m^2 * k^(-3)  for large k
 *
 * @param k_min  minimum degree
 * @param k_max  maximum degree
 * @param m      BA parameter m
 * @param pk     output array of size (k_max - k_min + 1)
 */
void ba_theoretical_pk(int32_t k_min, int32_t k_max, int32_t m, double *pk);

/**
 * @brief Compute the theoretical cumulative degree distribution.
 * P_cum(k) = sum_{i=k}^{inf} P(i) ≈ 2*m*(m+1)/(k*(k+1))
 *
 * @param k_min  minimum degree
 * @param k_max  maximum degree
 * @param m      BA parameter m
 * @param pcum   output array of size (k_max - k_min + 1)
 */
void ba_theoretical_cumulative(int32_t k_min, int32_t k_max, int32_t m,
                               double *pcum);

#endif /* BARABASI_ALBERT_H */
