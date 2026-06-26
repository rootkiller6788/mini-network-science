/**
 * @file scale_free.h
 * @brief Core data structures for scale-free networks.
 *
 * Defines the foundational types for representing networks, nodes, edges,
 * and degree distributions. A scale-free network is one whose degree
 * distribution follows a power law: P(k) ~ k^(-gamma), typically with
 * 2 < gamma < 3.
 *
 * Reference: Barabási, A.-L., & Albert, R. (1999). "Emergence of scaling
 * in random networks." Science, 286(5439), 509-512.
 *
 * Curriculum mapping:
 *   MIT 6.845 - Quantum Complexity (graph theoretic foundations)
 *   Princeton COS 522 - Computational Complexity (network models)
 *   Cambridge Part II - Complexity Theory (random graph models)
 */

#ifndef SCALE_FREE_H
#define SCALE_FREE_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

/* ---------------------------------------------------------------------------
 * L1: Core Definitions — Data Types
 * -------------------------------------------------------------------------*/

/** Maximum number of nodes supported by the default adjacency representation. */
#define SF_MAX_NODES  (1 << 20)   /* 1,048,576 */

/** Maximum degree for a single node (practical bound for sparse graphs). */
#define SF_MAX_DEGREE (1 << 16)   /* 65,536 */

/**
 * @brief A single directed / undirected edge in the network.
 *
 * For undirected graphs, convention: u <= v.
 */
typedef struct {
    int32_t u;          /**< source node id (0-based) */
    int32_t v;          /**< target node id (0-based) */
    double  weight;     /**< edge weight (1.0 for unweighted graphs) */
} sf_edge_t;

/**
 * @brief A node in the scale-free network.
 */
typedef struct {
    int32_t  id;                /**< unique node identifier */
    int32_t  degree;            /**< current degree */
    int32_t  in_degree;         /**< in-degree (for directed graphs) */
    int32_t  out_degree;        /**< out-degree (for directed graphs) */
    int32_t *neighbors;         /**< dynamic array of neighbor ids */
    int32_t  capacity;          /**< allocated capacity of neighbors[] */
    double   clustering_coeff;  /**< local clustering coefficient (cached) */
    double   betweenness;       /**< betweenness centrality (cached) */
    double   pagerank;          /**< PageRank score */
    int32_t  component_id;      /**< connected component label */
} sf_node_t;

/**
 * @brief A graph representation using edge lists and adjacency for queries.
 *
 * During construction, edges are stored as (source, target) pairs.
 * The adjacency list is rebuilt on demand (lazy CSR construction).
 * Suitable for graphs with up to SF_MAX_NODES nodes.
 */
typedef struct {
    int32_t   num_nodes;        /**< number of nodes */
    int32_t   num_edges;        /**< number of edges (undirected, counted once) */
    int32_t   capacity_nodes;   /**< allocated node count */
    int32_t   capacity_edges;   /**< allocated buffer size */
    int32_t  *offset;           /**< offset[i] = start index of node i's neighbors */
    int32_t  *adjacency;        /**< packed adjacency list (lazily rebuilt) */
    int32_t  *degree;           /**< degree[i] = number of neighbors of node i */
    int32_t  *edge_u;           /**< edge source buffer (raw edge list) */
    int32_t  *edge_v;           /**< edge target buffer (raw edge list) */
    double   *weight;           /**< weight[j] = weight of adjacency[j] */
    bool      directed;         /**< true if directed graph */
    int32_t   next_edge_slot;   /**< next free slot in edge arrays */
    bool      csr_valid;        /**< true if adjacency[] is a valid CSR */
} sf_graph_t;

/**
 * @brief Binned degree distribution histogram.
 *
 * Provides log-binned and linear-binned representations of P(k).
 */
typedef struct {
    int32_t   num_bins;         /**< number of bins */
    int32_t   num_nodes;        /**< total nodes in the distribution */
    int32_t   max_degree;       /**< maximum observed degree */
    double   *bin_edges;        /**< bin boundaries (lower edges), size num_bins+1 */
    double   *pk;               /**< P(k) = probability mass per bin */
    double   *pk_cumulative;    /**< cumulative P(K >= k) */
    double   *log_k;            /**< log10(bin_center) for linear regression */
    double   *log_pk;           /**< log10(pk) for linear regression */
    int32_t   method;           /**< 0=linear binning, 1=log-binning */
} sf_degree_dist_t;

/**
 * @brief Result of power-law fitting.
 */
typedef struct {
    double  exponent;           /**< estimated power-law exponent gamma */
    double  xmin;               /**< lower cutoff k_min */
    int32_t xmin_idx;           /**< bin index of k_min */
    double  ks_statistic;       /**< Kolmogorov-Smirnov D statistic */
    double  p_value;            /**< p-value from KS test */
    double  log_likelihood;     /**< log-likelihood of the fit */
    double  aic;                /**< Akaike Information Criterion */
    bool    passes_test;        /**< true if p_value > 0.10 (cannot reject power-law) */
} sf_powerlaw_fit_t;

/**
 * @brief Network robustness metrics.
 */
typedef struct {
    double  critical_fraction_random;       /**< f_c for random removal */
    double  critical_fraction_targeted;     /**< f_c for targeted (degree-based) removal */
    double  giant_component_size_init;      /**< initial giant component size */
    double  area_under_curve_random;        /**< AUC for random removal curve */
    double  area_under_curve_targeted;      /**< AUC for targeted removal curve */
    double  percolation_threshold;          /**< theoretical p_c = <k>/(<k^2>-<k>) */
    int32_t num_simulations;               /**< number of removal simulations performed */
} sf_robustness_t;

/* ---------------------------------------------------------------------------
 * L2: Core Concepts — Graph Manipulation Primitives
 * -------------------------------------------------------------------------*/

/**
 * @brief Allocate and initialize an empty graph.
 * @param num_nodes initial number of nodes (0 for empty)
 * @param directed  true for directed graph
 * @return heap-allocated graph (caller must sf_graph_free)
 */
sf_graph_t *sf_graph_alloc(int32_t num_nodes, bool directed);

/**
 * @brief Free all memory associated with a graph.
 */
void sf_graph_free(sf_graph_t *g);

/**
 * @brief Add a node to the graph (grows adjacency structures).
 * @return id of newly added node
 */
int32_t sf_graph_add_node(sf_graph_t *g);

/**
 * @brief Add an undirected edge (u, v) to the graph.
 * Automatically updates both endpoints' adjacency lists and degree counts.
 * If the edge already exists, it is not duplicated.
 * @return 0 on success, -1 on error (capacity exceeded)
 */
int32_t sf_graph_add_edge(sf_graph_t *g, int32_t u, int32_t v);

/**
 * @brief Check if edge (u, v) exists.
 * @return true if edge found
 */
bool sf_graph_has_edge(const sf_graph_t *g, int32_t u, int32_t v);

/**
 * @brief Get degree of node i.
 */
int32_t sf_graph_degree(const sf_graph_t *g, int32_t i);

/**
 * @brief Create a copy of the graph.
 */
sf_graph_t *sf_graph_clone(const sf_graph_t *g);

/**
 * @brief Build the CSR (Compressed Sparse Row) adjacency representation.
 *
 * Must be called after all edge additions and before any function that
 * iterates over node neighbors via offset[]/adjacency[] arrays.
 * After this call, adjacency[u][offset[u]..offset[u+1]) lists u's neighbors.
 */
void sf_graph_build_adjacency(sf_graph_t *g);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Degree Distribution
 * -------------------------------------------------------------------------*/

/**
 * @brief Compute the degree distribution P(k) from a graph.
 *
 * Uses logarithmic binning for k >= 8 to reduce noise in the tail.
 * Complexity: O(N + E).
 *
 * @param g    input graph
 * @param dist pre-allocated sf_degree_dist_t (will be filled)
 * @return 0 on success
 */
int32_t sf_compute_degree_distribution(const sf_graph_t *g, sf_degree_dist_t *dist);

/**
 * @brief Free memory held by a degree distribution.
 */
void sf_degree_dist_free(sf_degree_dist_t *dist);

/**
 * @brief Compute the complementary cumulative distribution function (CCDF).
 * P(K >= k) — often more robust for power-law visualization than PDF.
 * @param dist distribution with pk[] already computed
 * @return 0 on success
 */
int32_t sf_compute_ccdf(sf_degree_dist_t *dist);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Power-Law Fitting
 * -------------------------------------------------------------------------*/

/**
 * @brief Estimate power-law exponent gamma via Maximum Likelihood Estimation.
 *
 * Uses the method of Clauset, Shalizi, and Newman (2009) for discrete
 * power-law distributions.
 *
 * MLE formula (continuous approximation):
 *   gamma = 1 + n * [ sum_i ln(k_i / (k_min - 0.5)) ]^(-1)
 *
 * Reference: Clauset, A., Shalizi, C. R., & Newman, M. E. J. (2009).
 *   "Power-law distributions in empirical data." SIAM Review, 51(4), 661-703.
 *
 * Complexity: O(E) (one pass over all degrees).
 *
 * @param g       input graph
 * @param k_min   lower cutoff for fitting
 * @return estimated gamma
 */
double sf_estimate_exponent_mle(const sf_graph_t *g, int32_t k_min);

/**
 * @brief Choose optimal k_min by minimizing KS statistic via grid search.
 *
 * Tests candidate k_min values and picks the one that minimizes the
 * Kolmogorov-Smirnov distance between the empirical CDF and the fitted
 * power-law CDF.
 *
 * @param g    input graph
 * @param fit  output: filled with optimal fit parameters
 * @param n_bootstrap number of bootstrap samples for p-value (0 = skip)
 * @return 0 on success
 */
int32_t sf_fit_powerlaw(const sf_graph_t *g, sf_powerlaw_fit_t *fit,
                        int32_t n_bootstrap);

/**
 * @brief Perform KS goodness-of-fit test between empirical data and
 * the fitted power-law distribution using parametric bootstrap.
 *
 * @param g          input graph
 * @param fit        previously fitted parameters
 * @param n_samples  number of synthetic datasets to generate (typical: 1000-2500)
 * @return p-value in (0, 1]; > 0.10 suggests plausibility of power-law
 */
double sf_powerlaw_bootstrap_pvalue(const sf_graph_t *g,
                                    const sf_powerlaw_fit_t *fit,
                                    int32_t n_samples);

/**
 * @brief Compute log-likelihood ratio between power-law and alternative
 * distributions (exponential, log-normal, stretched exponential).
 *
 * Positive R means power-law is favored; negative means alternative.
 * Uses Vuong's test for statistical significance.
 *
 * @param g     input graph
 * @param fit   power-law fit parameters
 * @param alternative 0=exponential, 1=log-normal, 2=stretched-exp, 3=power-law-with-cutoff
 * @param p_value output: two-sided p-value from Vuong's test
 * @return normalized log-likelihood ratio R
 */
double sf_compare_distributions(const sf_graph_t *g, const sf_powerlaw_fit_t *fit,
                                int32_t alternative, double *p_value);

#endif /* SCALE_FREE_H */
