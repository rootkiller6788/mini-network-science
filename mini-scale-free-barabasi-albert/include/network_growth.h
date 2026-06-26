/**
 * @file network_growth.h
 * @brief Network growth mechanisms and evolution processes.
 *
 * Extends the basic Barabási-Albert model with more realistic growth
 * mechanisms: internal edge addition, edge rewiring, node deletion,
 * community-aware attachment, and temporal analysis of evolving networks.
 *
 * Reference:
 *   Albert, R., & Barabási, A.-L. (2002). "Statistical mechanics of
 *   complex networks." Reviews of Modern Physics, 74(1), 47-97.
 *   Dorogovtsev, S. N., & Mendes, J. F. F. (2003). "Evolution of
 *   Networks: From Biological Nets to the Internet and WWW."
 *   Oxford University Press.
 *
 * Curriculum mapping:
 *   CMU 15-855 - Graduate Complexity (evolving structures)
 *   Princeton COS 551 - Advanced Complexity (network dynamics)
 *   Cambridge Part III - Advanced Complexity (random processes)
 */

#ifndef NETWORK_GROWTH_H
#define NETWORK_GROWTH_H

#include "scale_free.h"
#include "barabasi_albert.h"

/* ---------------------------------------------------------------------------
 * L2: Core Concepts — Growth Mechanisms
 * -------------------------------------------------------------------------*/

/**
 * @brief Growth event types for evolving network models.
 */
typedef enum {
    NG_ADD_NODE,            /**< add new node with m edges */
    NG_ADD_EDGE_INTERNAL,   /**< add edge between existing nodes */
    NG_REWIRE_EDGE,         /**< remove and re-add an edge */
    NG_DELETE_NODE,         /**< remove a node and its edges */
    NG_DELETE_EDGE          /**< remove a single edge */
} ng_event_type_t;

/**
 * @brief A single growth event in the network evolution trace.
 */
typedef struct {
    ng_event_type_t type;
    int32_t t;              /**< time step */
    int32_t u, v;           /**< affected nodes */
    double  prob;           /**< probability that this event occurs at each step */
} ng_event_t;

/**
 * @brief Extended growth model specification.
 */
typedef struct {
    int32_t   N;            /**< target number of nodes */
    int32_t   m;            /**< base number of edges per new node */
    int32_t   m0;           /**< initial graph size */
    double    p_add_node;   /**< probability of node addition per step */
    double    p_add_edge;   /**< probability of internal edge addition per step */
    double    p_rewire;     /**< probability of edge rewiring per step */
    double    p_del_node;   /**< probability of node deletion per step */
    double    p_del_edge;   /**< probability of edge deletion per step */
    int32_t   seed;         /**< PRNG seed */
} ng_growth_params_t;

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Growth Models
 * -------------------------------------------------------------------------*/

/**
 * @brief Generate an evolving network with mixed growth mechanisms.
 *
 * At each time step, one of five possible events occurs (probabilistically):
 *   - Node addition with preferential attachment (probability p_add_node)
 *   - Internal edge addition (probability p_add_edge)
 *   - Edge rewiring (probability p_rewire)
 *   - Node deletion (probability p_del_node)
 *   - Edge deletion (probability p_del_edge)
 *
 * The probabilities must sum to 1.0.
 *
 * This model generalizes the BA model: the pure BA model corresponds to
 * p_add_node = 1, all others = 0.
 *
 * Complexity: O(N * m * log N).
 *
 * @param params  growth model parameters
 * @param trace   if non-NULL, array of events that occurred (size: allocated by caller)
 * @param n_trace output: number of events recorded
 * @return generated graph
 */
sf_graph_t *ng_generate_mixed(const ng_growth_params_t *params,
                              ng_event_t *trace, int32_t *n_trace);

/**
 * @brief Simulate network evolution with node fitness.
 *
 * Uses the Bianconi-Barabási fitness model: each node has an intrinsic
 * fitness eta drawn from a specified distribution, and the attachment
 * probability is Pi ∝ eta_i * ki.
 *
 * @param params         growth parameters
 * @param fitness_dist   0=uniform, 1=exponential, 2=power-law
 * @param fitness_param  distribution parameter
 * @return generated graph
 */
sf_graph_t *ng_generate_fitness(const ng_growth_params_t *params,
                                int32_t fitness_dist, double fitness_param);

/* ---------------------------------------------------------------------------
 * L5: Algorithms — Temporal Network Analysis
 * -------------------------------------------------------------------------*/

/**
 * @brief Compute node age distribution at the end of network growth.
 *
 * Node age = (final time) - (birth time).
 * For BA model, older nodes tend to have higher degree (first-mover advantage).
 *
 * @param g             graph
 * @param birth_times   array of birth times for each node (input from ng_generate_mixed)
 * @param final_time    final time step
 * @param ages_out      output: age of each node (size g->num_nodes)
 * @return 0 on success
 */
int32_t ng_node_ages(const sf_graph_t *g, const int32_t *birth_times,
                     int32_t final_time, int32_t *ages_out);

/**
 * @brief Compute the degree-age correlation (Spearman rank correlation).
 *
 * Measures the first-mover advantage: how correlated is a node's degree
 * with its age. For BA: rho ~ 0.5-0.7 (significant first-mover advantage).
 *
 * @param g      graph
 * @param ages   node ages (from ng_node_ages)
 * @return Spearman rank correlation coefficient in [-1, 1]
 */
double ng_degree_age_correlation(const sf_graph_t *g, const int32_t *ages);

/**
 * @brief Compute temporal evolution of the degree distribution.
 *
 * Snapshots the degree distribution at regular time intervals during
 * the growth process.
 *
 * @param params           growth parameters
 * @param n_snapshots      number of snapshots to record
 * @param snapshots        output: degree distributions at each snapshot
 * @param snapshot_times   output: time step of each snapshot
 * @return 0 on success
 */
int32_t ng_degree_evolution(const ng_growth_params_t *params,
                            int32_t n_snapshots,
                            sf_degree_dist_t **snapshots,
                            int32_t *snapshot_times);

/* ---------------------------------------------------------------------------
 * L7: Applications — Real-World Network Models
 * -------------------------------------------------------------------------*/

/**
 * @brief Generate a citation network model based on preferential attachment
 * with aging and fitness (mimics Price's model of citation networks).
 *
 * Price's model (1976) predates BA and applies to directed citation networks:
 *   - New papers cite m existing papers
 *   - Citation probability ∝ k_i + 1 (initial attractiveness)
 *   - Produces power-law with gamma = 2 + 1/m
 *
 * Reference:
 *   Price, D. J. de S. (1976). "A general theory of bibliometric and
 *   other cumulative advantage processes." JASIS, 27(5), 292-306.
 *
 * @param N    number of papers
 * @param m    references per paper
 * @param seed PRNG seed
 * @return directed citation graph
 */
sf_graph_t *ng_citation_network(int32_t N, int32_t m, int32_t seed);

/**
 * @brief Generate a protein-protein interaction (PPI) network model.
 *
 * Uses the duplication-divergence model:
 *   1. Duplicate a randomly chosen node with all its edges
 *   2. Each duplicated edge is retained with probability p_retain
 *   3. Add m new edges via preferential attachment
 *
 * Reference:
 *   Vázquez, A., et al. (2003). "Modeling of protein interaction networks."
 *   ComplexUs, 1(1), 38-44.
 *
 * @param N         target number of nodes
 * @param p_retain  probability of retaining duplicated edges
 * @param m_new     new random edges per duplication
 * @param seed      PRNG seed
 * @return generated PPI network
 */
sf_graph_t *ng_ppi_network(int32_t N, double p_retain, int32_t m_new,
                           int32_t seed);

/**
 * @brief Generate an Internet AS-level topology model.
 *
 * Combines preferential attachment with geographic constraints and
 * multi-homing (nodes connecting to multiple providers).
 *
 * Reference:
 *   Yook, S. H., Jeong, H., & Barabási, A.-L. (2002). "Modeling the
 *   Internet's large-scale topology." PNAS, 99(21), 13382-13386.
 *
 * @param N     number of AS nodes
 * @param m     edges per new node
 * @param seed  PRNG seed
 * @return generated Internet-like graph
 */
sf_graph_t *ng_internet_topology(int32_t N, int32_t m, int32_t seed);

/**
 * @brief Generate a social collaboration network model.
 *
 * Uses triadic closure: new edges are preferentially formed to close
 * triangles (friends of friends), mimicking social network evolution.
 *
 * Reference:
 *   Kossinets, G., & Watts, D. J. (2006). "Empirical analysis of an
 *   evolving social network." Science, 311(5757), 88-90.
 *
 * @param N              number of individuals
 * @param m              initial edges per node
 * @param p_triadic      probability of triadic closure vs random attachment
 * @param seed           PRNG seed
 * @return generated social network
 */
sf_graph_t *ng_social_network(int32_t N, int32_t m, double p_triadic,
                              int32_t seed);

/* ---------------------------------------------------------------------------
 * L8: Advanced Topics — Community Structure
 * -------------------------------------------------------------------------*/

/**
 * @brief Detect community structure using the Girvan-Newman algorithm.
 *
 * Iteratively removes edges with highest betweenness centrality to
 * split the network into communities. The modularity Q is computed at
 * each step to determine the optimal partition.
 *
 * Reference:
 *   Girvan, M., & Newman, M. E. J. (2002). "Community structure in
 *   social and biological networks." PNAS, 99(12), 7821-7826.
 *
 * @param g               graph
 * @param communities     output: community label for each node (size g->num_nodes)
 * @param n_communities   output: number of communities detected
 * @param modularity      output: modularity Q of the best partition
 * @return 0 on success
 */
int32_t ng_girvan_newman(const sf_graph_t *g, int32_t *communities,
                         int32_t *n_communities, double *modularity);

/**
 * @brief Compute Newman's modularity Q for a given community partition.
 *
 * Q = (1/2M) * sum_ij [ (A_ij - k_i * k_j / (2M)) * delta(c_i, c_j) ]
 *
 * where A_ij is the adjacency matrix, k_i is the degree of node i,
 * M is the number of edges, and c_i is the community of node i.
 *
 * @param g            graph
 * @param communities  community labels (size g->num_nodes)
 * @param n_communities number of communities
 * @return modularity Q in [-0.5, 1]
 */
double ng_modularity(const sf_graph_t *g, const int32_t *communities,
                     int32_t n_communities);

#endif /* NETWORK_GROWTH_H */
