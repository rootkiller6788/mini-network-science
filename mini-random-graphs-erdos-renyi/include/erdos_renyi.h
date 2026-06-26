/**
 * @file erdos_renyi.h
 * @brief Erd?s?R?nyi Random Graph Model ? Core Data Structures and Generation
 *
 * Reference: Erd?s & R?nyi, "On Random Graphs I" (1959), Publ. Math. Debrecen
 * Reference: Erd?s & R?nyi, "On the Evolution of Random Graphs" (1960)
 * Reference: Bollob?s, "Random Graphs" (1985, 2001), Cambridge University Press
 *
 * Curriculum Mapping:
 *  - MIT 6.207/14.15: Networks ? random graph models
 *  - Stanford CS224W: Machine Learning with Graphs ? Erd?s?R?nyi model
 *  - Cambridge Part III: Random Graphs (Bollob?s tradition)
 *  - Oxford: Networks course ? random graph theory fundamentals
 *  - ETH 363-0541: Complex Networks ? ER model as null model
 *
 * Knowledge Coverage:
 *  L1 Definitions: G(n,p) model, G(n,M) model, random graph ensemble
 *  L2 Core Concepts: edge independence, expected degree, connectivity, phase transition
 *  L3 Mathematical Structures: adjacency matrix, degree sequence, component decomposition
 */

#ifndef ERDOS_RENYI_H
#define ERDOS_RENYI_H

#include <stdint.h>
#include <stdbool.h>

/*
 * ==========================================================================
 * L1: Core Data Structure Definitions
 * ==========================================================================
 */

/**
 * Adjacency matrix representation of an undirected graph.
 *
 * Each possible edge {i,j} is present with probability p in G(n,p).
 * For G(n,M), exactly M edges are chosen uniformly from all N = n(n-1)/2
 * possible edges.
 *
 * Theorem (Erd?s?R?nyi 1959): The probability space ? of all 2^N possible
 * graphs on n labeled vertices, where each edge exists independently with
 * probability p, constitutes the G(n,p) model.
 */
typedef struct {
    int     n;              /* Number of vertices (labeled 0..n-1) */
    int     m;              /* Number of edges actually present */
    double  p;              /* Edge probability for G(n,p); -1.0 for G(n,M) */
    int     target_m;       /* Target edge count for G(n,M); -1 for G(n,p) */
    int8_t **adj;           /* Adjacency matrix: adj[i][j]==1 if edge {i,j} exists */
    int     *degree;        /* Degree array: degree[i] = ?_j adj[i][j] */
    bool    degree_computed;/* Whether degree array is up-to-date */
    uint64_t seed;          /* Random seed used for generation */
} erdos_renyi_graph_t;

/**
 * Component information for a graph.
 *
 * In random graph theory, the component structure undergoes a dramatic
 * phase transition at p ? 1/n. Below threshold, all components are
 * O(log n); above threshold, a unique giant component of size ?(n) emerges.
 *
 * Theorem (Erd?s?R?nyi 1960): If p = c/n with c < 1, a.a.s. the largest
 * component has size O(log n). If c > 1, a.a.s. there exists a unique
 * giant component containing ?(n) vertices.
 */
typedef struct {
    int     n_components;       /* Total number of connected components */
    int     *comp_id;           /* Component ID for each vertex (length n) */
    int     *comp_size;         /* Size of each component (length n_components) */
    double  largest_frac;       /* Fraction of vertices in largest component */
    int     largest_size;       /* Size of largest component */
    bool    is_connected;       /* True iff n_components == 1 */
    bool    giant_exists;       /* True iff largest_frac exceeds threshold */
} component_info_t;

/**
 * Degree distribution of a random graph.
 *
 * For G(n,p), the degree of each vertex follows Binomial(n-1, p).
 * As n?? with np = ? constant, the distribution converges to
 * Poisson(?):
 *   P(degree(v) = k) ? e^{-?} ?^k / k!   as n ? ?.
 *
 * This Poisson convergence is a signature of ER random graphs.
 */
typedef struct {
    int     n;                  /* Number of vertices */
    int     max_degree;         /* Maximum observed degree */
    int     min_degree;         /* Minimum observed degree */
    double  mean_degree;        /* Average degree = 2m/n */
    double  variance;           /* Variance of degree distribution */
    int     *histogram;         /* hist[k] = #vertices with degree k */
    double  *pmf;               /* pmf[k] = hist[k] / n */
    double  expected_mean;      /* (n-1)*p */
    double  expected_var;       /* (n-1)*p*(1-p) */
} degree_dist_t;

/**
 * Clustering coefficient ? measures triad closure tendency.
 *
 * Local clustering:  C_i = 2?T_i / (k_i?(k_i-1))
 * Global clustering: C   = 3?#triangles / #connected_triples
 * Average clustering: ?C? = (1/n) ?_i C_i
 *
 * For G(n,p): E[C_i] = p (edges are independent).
 * Real networks have much higher clustering than ER predicts ?
 * this is a core motivation for small-world and scale-free models.
 */
typedef struct {
    double  global;             /* Transitivity: 3?#triangles / #triples */
    double  avg_local;          /* Average local clustering coefficient */
    double  *local;             /* Local clustering per vertex (length n) */
    double  theoretical;        /* Expected value ? p for pure G(n,p) */
    int     ntri;               /* Number of triangles */
    int     ntriples;           /* Number of connected triples */
} clustering_coeff_t;

/**
 * Path length statistics.
 *
 * In a connected ER graph with average degree ?k? = np >> log n,
 * diameter ? log n / log?k? ? the celebrated small-world property.
 */
typedef struct {
    int     n;                  /* Number of vertices */
    double  avg_path;           /* Average shortest path length */
    int     diameter;           /* Maximum shortest path length */
    double  *eccentricity;      /* Eccentricity per vertex (length n) */
    int     n_reachable;        /* Number of reachable directed pairs */
    int     n_total_pairs;      /* Total pairs = n?(n-1) */
    bool    all_pairs;          /* Whether all-pairs computation was done */
} path_length_t;

/**
 * Phase transition regime for Erd?s?R?nyi model.
 *
 * The ER model exhibits five distinct regimes as p increases from 0 to 1:
 */
typedef enum {
    PHASE_SUBCRITICAL,          /* p = c/n, c < 1: all components O(log n) */
    PHASE_CRITICAL,             /* p ? 1/n: largest component ~ n^{2/3} */
    PHASE_SUPERCRITICAL,        /* p = c/n, c > 1: unique giant component ?(n) */
    PHASE_CONNECTED,            /* p > log n / n: graph becomes connected */
    PHASE_DENSE,                /* p = ?(1): nearly complete graph */
} er_phase_t;

/**
 * Phase transition analysis containing all diagnostic quantities.
 *
 * Theorem (Erd?s?R?nyi 1959): Let p = (log n + c)/n. Then
 *   lim_{n??} P(G(n,p) is connected) = e^{-e^{-c}}.
 * This "double-exponential" form is a hallmark of extreme value theory
 * applied to random graphs.
 */
typedef struct {
    er_phase_t  phase;              /* Current phase regime */
    double      lambda;             /* ? = n?p (mean degree scaling) */
    double      giant_frac;         /* Fraction of vertices in giant component */
    double      conn_prob_est;      /* Estimated P(connected) via threshold formula */
    double      isolated_expected;  /* E[#isolated vertices] = n?(1-p)^{n-1} */
    int         n_isolated;         /* Actual number of isolated vertices */
    bool        has_isolated;       /* Whether any isolated vertex exists */
    double      expected_edges;     /* E[m] = p?n?(n-1)/2 */
} phase_analysis_t;

/*
 * ==========================================================================
 * L2: Core Generation Functions
 * ==========================================================================
 */

/**
 * Allocate a new ER graph with n vertices and all edges absent.
 * Complexity: O(n^2) for adjacency matrix allocation.
 */
erdos_renyi_graph_t *er_alloc(int n, uint64_t seed);

/**
 * Free all memory associated with an ER graph.
 */
void er_free(erdos_renyi_graph_t *g);

/**
 * Generate G(n, p): each of N = n(n-1)/2 possible edges is included
 * independently with probability p.
 *
 * The resulting graph has expected edges E[m] = p?N and expected
 * degree E[k] = p?(n-1) for each vertex.
 * Complexity: O(n^2).
 */
void er_generate_gnp(erdos_renyi_graph_t *g, double p);

/**
 * Generate G(n, M): choose exactly M distinct edges uniformly at random
 * from the N = n(n-1)/2 possible edges.
 *
 * Uses Fisher-Yates shuffle to sample M edge indices without replacement.
 * Complexity: O(n^2) (enumeration of all possible edges).
 */
void er_generate_gnm(erdos_renyi_graph_t *g, int M);

/**
 * Compute vertex degrees from the adjacency matrix.
 * Idempotent ? returns immediately if already computed.
 * Complexity: O(n^2).
 */
void er_compute_degrees(erdos_renyi_graph_t *g);

/**
 * Count edges by iterating over the adjacency matrix.
 * Complexity: O(n^2).
 */
int er_count_edges(const erdos_renyi_graph_t *g);

/**
 * Extract edge list (u[k], v[k]) with u[k] < v[k].
 * Caller must free both returned arrays.
 * Complexity: O(n^2).
 */
void er_get_edgelist(const erdos_renyi_graph_t *g, int **u, int **v, int *nedges);

/**
 * Build adjacency lists from the adjacency matrix.
 * For each vertex i, neighbors[i] contains its adjacent vertices.
 * Caller must free each neighbors[i] and the neighbors array.
 * Complexity: O(n^2).
 */
void er_adjlist_build(const erdos_renyi_graph_t *g, int ***neighbors, int **degs);

/**
 * Deep clone a graph.
 * Complexity: O(n^2).
 */
erdos_renyi_graph_t *er_clone(const erdos_renyi_graph_t *src);

/**
 * Compute the complement graph G? where edge {i,j} is present
 * iff it is absent in G.
 * Complexity: O(n^2).
 */
erdos_renyi_graph_t *er_complement(const erdos_renyi_graph_t *g);

/**
 * Print a compact summary of the graph.
 */
void er_print_summary(const erdos_renyi_graph_t *g);

#endif /* ERDOS_RENYI_H */
