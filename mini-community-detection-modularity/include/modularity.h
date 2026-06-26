#ifndef MODULARITY_H
#define MODULARITY_H

/**
 * @file modularity.h
 * @brief Newman-Girvan modularity measure and related computations.
 *
 * Implements the core modularity function Q and its variants.
 *
 * Knowledge coverage:
 *   L1: Modularity Q, modularity matrix B, Delta-Q
 *   L2: Resolution limit, optimal modularity, community quality
 *   L3: Q = (1/2m) Sum_ij [A_ij - k_i k_j / (2m)] delta(c_i, c_j)
 *   L4: Newman modularity theorem, resolution limit bound
 *
 * References:
 *   - Newman & Girvan (2004). PRE, 69, 026113.
 *   - Newman (2006). PNAS, 103(23), 8577-8582.
 *   - Fortunato & Barthelemy (2007). PNAS, 104(1), 36-41.
 */

#include "network_graph.h"

/* ---------------------------------------------------------------------------
 * L1: Modularity Q -- the fundamental quality function
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute Newman-Girvan modularity Q for a partition.
 *
 * Q = (1/2m) Sum_ij [A_ij - k_i k_j / (2m)] delta(c_i, c_j)
 *
 * @param g The network graph
 * @param gamma Resolution parameter (default 1.0, higher means smaller communities)
 * @return Q. Q > 0.3 indicates significant community structure.
 * @complexity O(m) using sparse representation
 *
 * Theorem (Newman 2006): The leading eigenvector of the modularity matrix B
 * maximizes the linear approximation of Q for a bisection.
 */
double mod_compute_q(const NetworkGraph *g, const Partition *p, double gamma);

/**
 * @brief Compute modularity Q from a flat assignment array.
 * @complexity O(m)
 */
double mod_compute_q_from_assign(const NetworkGraph *g, const int32_t *assign,
                                  int32_t ncomm, double gamma);

/**
 * @brief Compute the contribution of a single community to Q.
 * @complexity O(size of community)
 */
double mod_community_contribution(const NetworkGraph *g, const Community *c,
                                   double gamma);

/* ---------------------------------------------------------------------------
 * L3: Modularity matrix B
 * --------------------------------------------------------------------------- */

/**
 * @brief Build the modularity matrix B_ij = A_ij - gamma * k_i k_j / (2m).
 *
 * The modularity matrix B has zero row/column sums.
 * Its leading eigenvector gives the optimal bisection (Newman 2006).
 *
 * @param gamma Resolution parameter
 * @return Dense matrix B of size n x n
 * @complexity O(n^2)
 */
DenseMatrix *mod_build_modularity_matrix(const NetworkGraph *g, double gamma);

/**
 * @brief Build the generalized modularity matrix for multi-resolution analysis.
 */
DenseMatrix *mod_build_generalized_b(const NetworkGraph *g, double gamma);

/* ---------------------------------------------------------------------------
 * L2: Delta-Q computation (for agglomerative / moving algorithms)
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute Delta-Q for moving node u from community c_src to c_dst.
 *
 * This is the core operation of the Louvain algorithm.
 *
 * @param internal_edges Array of internal edge weights per community (x2 for undirected)
 * @param total_degree Array of total degree per community
 * @param assign Current node-to-community assignment
 * @param node Node index to evaluate move for
 * @param target_comm Destination community
 * @param gamma Resolution parameter
 * @return Delta-Q value (positive = beneficial move)
 * @complexity O(deg(node))
 */
double mod_delta_q_move(const NetworkGraph *g,
                         const double *internal_edges,
                         const double *total_degree,
                         const int32_t *assign,
                         int32_t node, int32_t target_comm, double gamma);

/**
 * @brief Compute Delta-Q for merging two communities c1 and c2.
 * Used by Clauset-Newman-Moore (CNM) algorithm.
 * @complexity O(min(|c1|, |c2|) * avg_degree)
 */
double mod_delta_q_merge(const NetworkGraph *g, const Community *c1,
                          const Community *c2, double gamma);

/* ---------------------------------------------------------------------------
 * L3: Expected edge weight (null model)
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute the expected edge weight P_ij = k_i k_j / (2m)
 * (Chung-Lu / configuration model null).
 */
double mod_null_model(const NetworkGraph *g, int32_t i, int32_t j);

/* ---------------------------------------------------------------------------
 * L4: Resolution limit analysis
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute the resolution limit threshold.
 * Theorem (Fortunato & Barthelemy 2007): Modularity cannot detect communities
 * smaller than sqrt(m/2) edges (for gamma=1).
 */
bool mod_is_resolvable(const NetworkGraph *g, const Community *c, double gamma);

/**
 * @brief Compute the minimum detectable community size at resolution gamma.
 */
double mod_resolution_threshold(const NetworkGraph *g, double gamma);

/* ---------------------------------------------------------------------------
 * L2: Modularity derivative and optimization utilities
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute the gradient of Q with respect to node reassignments.
 * @complexity O(m * avg_community_count)
 */
void mod_q_gradient(const NetworkGraph *g, const int32_t *assign,
                    int32_t ncomm, double *delta_q, double gamma);

/**
 * @brief Find the community that maximizes Delta-Q for a given node.
 * @return Best community id, or -1 if no positive Delta-Q exists.
 */
int32_t mod_best_move(const NetworkGraph *g, const double *internal_edges,
                       const double *total_degree, const int32_t *assign,
                       int32_t node, double gamma, double *best_delta_q);

/* ---------------------------------------------------------------------------
 * L6: Evaluate partition quality
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute the significance of modularity Q using a z-score.
 * @param n_random Number of random networks for null distribution
 * @return z-score; |z| > 2 suggests significant community structure
 */
double mod_significance_z(const NetworkGraph *g, const Partition *p,
                           int32_t n_random);

/**
 * @brief Compute the fraction of edges within communities (coverage).
 */
double mod_coverage(const NetworkGraph *g, const Partition *p);

/**
 * @brief Compute the performance metric: (TP + TN) / (n choose 2).
 */
double mod_performance(const NetworkGraph *g, const Partition *p);

/* ---------------------------------------------------------------------------
 * L7: Application utilities
 * --------------------------------------------------------------------------- */

/**
 * @brief Normalize modularity by the maximum possible Q.
 */
double mod_normalized_q(const NetworkGraph *g, const Partition *p, double gamma);

/**
 * @brief Print a detailed modularity breakdown to stdout.
 */
void mod_print_partition(const NetworkGraph *g, const Partition *p, double gamma);

/**
 * @brief Compare two partitions using Normalized Mutual Information (NMI).
 * Reference: Danon et al. (2005). JSTAT, P09008.
 * @return NMI in [0, 1]
 */
double mod_nmi(const Partition *p1, const Partition *p2, int32_t n);

/**
 * @brief Compare two partitions using Adjusted Rand Index (ARI).
 * Reference: Hubert & Arabie (1985). J. Classification, 2, 193-218.
 * @return ARI in [-1, 1]
 */
double mod_adjusted_rand_index(const Partition *p1, const Partition *p2, int32_t n);

/* ---------------------------------------------------------------------------
 * Partition utilities
 * --------------------------------------------------------------------------- */

Partition *part_create(int32_t n);
void       part_free(Partition *p);
Partition *part_copy(const Partition *p);
void       part_init_singletons(Partition *p, int32_t n);
int32_t    part_relabel(Partition *p, int32_t n);

#endif /* MODULARITY_H */
