/**
 * @file percolation_core.h
 * @brief Core percolation theory data structures and types
 *
 * Defines the fundamental abstractions for percolation processes on
 * networks: site percolation, bond percolation, percolation states,
 * and the central percolation configuration object.
 *
 * References:
 * - Stauffer & Aharony (1994) "Introduction to Percolation Theory"
 * - Newman (2010) "Networks: An Introduction" (2nd ed), Ch. 16
 * - Molloy & Reed (1995) "A Critical Point for Random Graphs"
 * - Cohen et al. (2000) "Resilience of the Internet to Random Breakdowns"
 * - Callaway et al. (2000) "Network Robustness and Fragility"
 *
 * Level: L1 (Definitions) + L3 (Mathematical Structures)
 */

#ifndef PERCOLATION_CORE_H
#define PERCOLATION_CORE_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

/* ========================================================================
 * L1: Core Definitions -- Percolation Types, States, and Metrics
 * ======================================================================== */

/** Type of percolation process */
typedef enum {
    PERC_SITE,           /**< Site percolation: nodes occupied/vacant      */
    PERC_BOND,           /**< Bond percolation: edges present/absent       */
    PERC_EXPLOSIVE,      /**< Explosive percolation (Achlioptas process)   */
    PERC_BOOTSTRAP,      /**< Bootstrap (k-core) percolation               */
    PERC_INTERDEPENDENT  /**< Interdependent network percolation           */
} percolation_type_t;

/** Occupation state of a node in site percolation */
typedef enum {
    NODE_OCCUPIED = 1,   /**< Node is occupied (functional)                */
    NODE_VACANT   = 0,   /**< Node is vacant (failed/removed)              */
    NODE_REMOVED  = -1   /**< Node explicitly removed by targeted attack   */
} node_state_t;

/** Edge state in bond percolation */
typedef enum {
    EDGE_PRESENT = 1,    /**< Edge exists and is traversable               */
    EDGE_ABSENT  = 0,    /**< Edge does not exist / removed                */
    EDGE_FAILED  = -1    /**< Edge failed due to cascading overload        */
} edge_state_t;

/** Percolation phase classification based on giant component behavior */
typedef enum {
    PHASE_SUBCRITICAL,   /**< Below p_c: only finite clusters             */
    PHASE_CRITICAL,      /**< At p_c: power-law cluster size distribution */
    PHASE_SUPERCRITICAL, /**< Above p_c: giant component exists            */
    PHASE_UNKNOWN        /**< Not yet determined                           */
} phase_type_t;

/** Attack / failure strategy for robustness analysis */
typedef enum {
    FAILURE_RANDOM,            /**< Uniform random node removal             */
    FAILURE_TARGETED_DEGREE,   /**< Highest-degree nodes removed first      */
    FAILURE_TARGETED_BETWEENNESS, /**< Highest-betweenness removed first   */
    FAILURE_CASCADING,         /**< Cascade triggered by initial failure    */
    FAILURE_LOCALIZED,         /**< Spatially localized failure region      */
    FAILURE_AGE_DEPENDENT      /**< Age-dependent failure (reliability)     */
} failure_strategy_t;

/** Robustness measure type */
typedef enum {
    ROBUST_THRESHOLD_FC,     /**< Critical removal fraction f_c            */
    ROBUST_GIANT_FRACTION,   /**< S = N_giant / N vs removal fraction      */
    ROBUST_SECOND_MOMENT,    /**< Second moment of cluster size dist       */
    ROBUST_SUSCEPTIBILITY,   /**< Susceptibility (fluctuation measure)      */
    ROBUST_ROBUSTNESS_R,     /**< Schneider R-index (area under S curve)   */
    ROBUST_NATURAL_CONN      /**< Natural connectivity (Wu et al. 2010)    */
} robustness_metric_t;

/* ========================================================================
 * L3: Mathematical Structures
 * ======================================================================== */

/** Cluster statistics for a given occupation probability p */
typedef struct {
    int      num_clusters;       /**< Number of distinct clusters          */
    int      largest_size;       /**< Size of the largest cluster          */
    int      second_largest;     /**< Size of the second largest cluster   */
    double   mean_cluster_size;  /**< <s> excluding giant component        */
    double   susceptibility;     /**< chi = sum_s s^2 n_s, excl. giant     */
    double   giant_fraction;     /**< S = N_giant / N                      */
    double   order_parameter;    /**< P_infty(p) prob a random node in GC  */
    int     *cluster_size_dist;  /**< Cluster size histogram n_s           */
    int      dist_length;        /**< Length of histogram array            */
} cluster_statistics_t;

/** Percolation configuration -- fully describes one simulation state */
typedef struct {
    percolation_type_t  type;          /**< Site or bond percolation       */
    int                 n_nodes;       /**< Number of nodes in network     */
    int                 n_edges;       /**< Number of edges                */
    double              probability;   /**< Occupation probability p       */
    node_state_t       *node_states;   /**< Array[n_nodes] node states     */
    edge_state_t       *edge_states;   /**< Array[n_edges] edge states     */
    int                *cluster_id;    /**< Array[n_nodes] cluster labels   */
    phase_type_t        phase;         /**< Current phase classification   */
    cluster_statistics_t stats;        /**< Computed cluster statistics    */
} percolation_config_t;

/** Finite-size scaling parameters for critical phenomena */
typedef struct {
    double   nu;             /**< Correlation length exponent nu          */
    double   beta;           /**< Order parameter exponent beta            */
    double   gamma;          /**< Susceptibility exponent gamma            */
    double   tau;            /**< Cluster size distribution exponent tau  */
    double   sigma;          /**< Cluster cutoff exponent sigma            */
    double   df;             /**< Fractal dimension d_f                    */
    double   pc_infinite;    /**< Infinite-system critical threshold p_c   */
    double   pc_finite_N;    /**< Finite-size effective threshold p_c(N)   */
    int      system_size;    /**< Lattice size for scaling analysis       */
    double   scaling_window; /**< Window epsilon around p_c               */
} scaling_parameters_t;

/** Degree distribution for generating function analysis (Newman 2001) */
typedef struct {
    int      max_degree;       /**< Maximum degree in the network          */
    int     *pk;               /**< pk[k] = count of nodes with degree k  */
    double  *pk_norm;          /**< pk_norm[k] = P(k) normalized          */
    double   mean_degree;      /**< <k> = sum_k k * p_k                   */
    double   mean_degree_sq;   /**< <k^2> = sum_k k^2 * p_k               */
    double   molloy_reed;      /**< kappa = <k^2>/<k>, branching factor   */
    int      total_nodes;      /**< Total number of nodes N               */
} degree_distribution_t;

/** Generating functions G0(x) and G1(x) for component size analysis */
typedef struct {
    degree_distribution_t dist;  /**< Underlying degree distribution       */
    double  *g0_coeff;           /**< Coefficients of G0: g0[k] = p_k     */
    double  *g1_coeff;           /**< Coefficients of G1 = G0'/G0'(1)     */
    int      coeff_len;          /**< Length of coefficient arrays         */
    double   eval_at_1;          /**< G0(1) = 1 (normalization check)      */
    double   g0_prime_1;         /**< G0'(1) = <k>                         */
    double   g1_prime_1;         /**< G1'(1) = <k^2>/<k> - 1              */
} generating_function_t;

/** Percolation threshold estimates from multiple methods */
typedef struct {
    double   molloy_reed_pc;     /**< p_c = 1/(kappa-1) Molloy-Reed       */
    double   generating_fn_pc;   /**< p_c from generating function root    */
    double   simulated_pc;       /**< p_c from Monte Carlo simulation      */
    double   largest_gap_pc;     /**< p_c from largest susceptibility gap  */
    double   finite_size_pc;     /**< p_c from finite-size scaling         */
    double   confidence_95[2];   /**< 95% confidence interval [low, high]  */
    int      converged;          /**< Whether estimates agree within tol   */
} percolation_threshold_t;

/* ========================================================================
 * L1: Graph representation structures
 * ======================================================================== */

/** Edge in an adjacency list representation */
typedef struct {
    int   target;    /**< Target node index                              */
    int   edge_id;   /**< Unique edge identifier                         */
    double weight;   /**< Edge weight (for weighted networks)            */
} edge_t;

/** Adjacency list entry for a single node */
typedef struct {
    int      degree;      /**< Number of neighbors                        */
    int      capacity;    /**< Allocated capacity for edges array         */
    edge_t  *edges;       /**< Array of edges (neighbors)                 */
} adjacency_t;

/** Network graph structure (adjacency list representation) */
typedef struct {
    int          n_nodes;      /**< Number of nodes                       */
    int          n_edges;      /**< Total number of undirected edges      */
    adjacency_t *adj;          /**< Array[n_nodes] of adjacency lists     */
    int         *degree;       /**< Array[n_nodes] node degree (cached)   */
    double      *betweenness;  /**< Array[n_nodes] node betweenness       */
} network_graph_t;

/* ========================================================================
 * L2: Cascading failure structures (Motter-Lai model)
 * ======================================================================== */

/** Load-capacity model for cascading failure (Motter & Lai 2002) */
typedef struct {
    double   *initial_load;   /**< Array[n_nodes] initial load L_i0       */
    double   *capacity;       /**< Array[n_nodes] capacity C_i            */
    double   *current_load;   /**< Array[n_nodes] current load L_i        */
    double    tolerance;      /**< Capacity tolerance parameter alpha     */
    int       failed_count;   /**< Number of failed nodes in cascade      */
    int      *failed_nodes;   /**< Array of failed node indices           */
    int       cascade_steps;  /**< Number of cascade propagation steps    */
} cascade_state_t;

/* ========================================================================
 * L2: Robustness curve data
 * ======================================================================== */

/** Point on a robustness curve S(f) */
typedef struct {
    double   f;               /**< Fraction of nodes removed              */
    double   S;               /**< Giant component fraction at this f     */
    double   susceptibility;  /**< Susceptibility at this f               */
    int      num_clusters;    /**< Number of clusters at this f           */
} robustness_point_t;

/** Full robustness curve: S(f) for f in [0, 1] */
typedef struct {
    robustness_point_t *points;  /**< Array of points along the curve      */
    int                 n_points;/**< Number of sampled points              */
    double              R_index; /**< Schneider R robustness index         */
    double              f_c;     /**< Critical removal fraction            */
    failure_strategy_t  strategy;/**< Failure strategy used                */
} robustness_curve_t;

#endif /* PERCOLATION_CORE_H */
