#ifndef COMMUNITY_ALGO_H
#define COMMUNITY_ALGO_H

/**
 * @file community_algo.h
 * @brief Community detection algorithms based on modularity optimization.
 *
 * Knowledge coverage:
 *   L5: Girvan-Newman, Louvain, CNM, spectral bisection, Kernighan-Lin
 *   L6: Karate club, dolphin network, football network
 *   L8: Leiden algorithm, multi-resolution community detection
 *
 * References:
 *   - Girvan & Newman (2002). PNAS, 99(12), 7821-7826.
 *   - Blondel et al. (2008). JSTAT, P10008. (Louvain)
 *   - Clauset, Newman, Moore (2004). PRE, 70, 066111. (CNM)
 *   - Newman (2006). PNAS, 103(23), 8577-8582. (Spectral)
 *   - Traag, Waltman, van Eck (2019). Scientific Reports, 9, 5233. (Leiden)
 */

#include "network_graph.h"
#include "modularity.h"

/* =========================================================================
 * L5: Community Detection Algorithms
 * ========================================================================= */

/* ---------------------------------------------------------------------------
 * Algorithm 1: Girvan-Newman Edge Betweenness (2002)
 *
 * Strategy: iteratively remove the edge with highest betweenness centrality,
 *           splitting the network into communities.
 *
 * Complexity: O(m^2 n) time, O(n^2) space (worst case)
 * Suitable for: networks up to ~1000 nodes
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute edge betweenness centrality for all edges via Brandes algorithm.
 *
 * Betweenness of an edge e is the fraction of shortest paths between all
 * pairs of nodes that pass through e.
 *
 * @param betweenness Output array, indexed by edge position in graph
 * @complexity O(n m) for unweighted, O(n m + n^2 log n) for weighted
 */
void algo_edge_betweenness(const NetworkGraph *g, double *betweenness);

/**
 * @brief Run Girvan-Newman community detection.
 *
 * Iteratively removes the edge with highest betweenness, recomputes
 * betweenness, and records the partition with highest modularity Q.
 *
 * @param max_splits Maximum number of edge removals (use 0 for full)
 * @return Best partition found (caller frees with part_free)
 * @complexity O(m^2 n)
 */
Partition *algo_girvan_newman(const NetworkGraph *g, int32_t max_splits);

/* ---------------------------------------------------------------------------
 * Algorithm 2: Louvain / Blondel et al. (2008)
 *
 * Strategy: two-phase iterative algorithm.
 *   Phase 1: Move each node to the neighboring community that maximizes Delta-Q.
 *   Phase 2: Aggregate communities into super-nodes, repeat.
 *
 * Complexity: O(m) per pass, typically O(n log n) total
 * Suitable for: networks up to 10^8 nodes (state of the art)
 * --------------------------------------------------------------------------- */

/**
 * @brief Run one pass of the Louvain move phase.
 *
 * Moves each node to the community that maximizes Delta-Q.
 * Repeats until no improvement or max_iter reached.
 *
 * @param assign Input/output community assignment (modified in place)
 * @param max_iter Maximum iterations per pass (typically 100)
 * @return Number of nodes moved in the last iteration (0 = converged)
 * @complexity O(m) per iteration
 */
int32_t algo_louvain_move_phase(const NetworkGraph *g, int32_t *assign,
                                 int32_t *ncomm, double gamma, int32_t max_iter);

/**
 * @brief Run the full Louvain algorithm.
 *
 * Alternates move phase and aggregation phase until convergence.
 *
 * @return Best partition (caller frees with part_free)
 * @complexity O(n log n) expected
 */
Partition *algo_louvain(const NetworkGraph *g, double gamma);

/**
 * @brief Aggregate the network into super-nodes based on a partition.
 *
 * Creates a new weighted graph where each community becomes a node,
 * with edge weights = sum of inter-community edges.
 *
 * @return Aggregated graph (caller frees with net_free)
 */
NetworkGraph *algo_aggregate_graph(const NetworkGraph *g, const int32_t *assign,
                                    int32_t ncomm);

/* ---------------------------------------------------------------------------
 * Algorithm 3: Clauset-Newman-Moore (CNM) Fast Greedy (2004)
 *
 * Strategy: agglomerative hierarchical clustering.
 *   Start with each node in its own community.
 *   Repeatedly merge the pair of communities that gives the largest Delta-Q.
 *   Uses a max-heap for O(m d log n) time.
 *
 * Complexity: O(m d log n) where d = dendrogram depth
 * Suitable for: networks up to 10^5 nodes
 * --------------------------------------------------------------------------- */

/**
 * @brief Run CNM fast greedy community detection.
 * @return Best partition (caller frees with part_free)
 */
Partition *algo_cnm_fast_greedy(const NetworkGraph *g, double gamma);

/**
 * @brief Build the full dendrogram via greedy agglomerative clustering.
 * @return Dendrogram representing the merge history
 */
Dendrogram *algo_greedy_dendrogram(const NetworkGraph *g, double gamma);

/* ---------------------------------------------------------------------------
 * Algorithm 4: Spectral Bisection (Newman 2006)
 *
 * Strategy: compute the leading eigenvector of the modularity matrix B.
 *   Partition nodes by the sign of the eigenvector components.
 *   Recursively subdivide each community.
 *
 * Complexity: O(n^2) per bisection (power iteration)
 * Suitable for: networks up to 5000 nodes
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute the leading eigenpair of the modularity matrix using
 * power iteration with deflation.
 *
 * @param tol Convergence tolerance
 * @param max_iter Maximum iterations
 * @return Leading EigenPair
 */
EigenPair *algo_leading_eigenpair(const NetworkGraph *g, double gamma,
                                   double tol, int32_t max_iter);

/**
 * @brief Perform one spectral bisection of a community.
 *
 * @param comm_mask Boolean mask: true = node in community being split
 * @return true if the bisection improves Q, false otherwise
 */
bool algo_spectral_bisect(const NetworkGraph *g, Partition *p,
                           const bool *comm_mask, double gamma);

/**
 * @brief Run recursive spectral community detection.
 * @return Best partition
 * @complexity O(k n^2) for k communities
 */
Partition *algo_spectral_modularity(const NetworkGraph *g, double gamma,
                                      int32_t max_depth);

/* ---------------------------------------------------------------------------
 * Algorithm 5: Kernighan-Lin Node Swapping Refinement (1970)
 *
 * Strategy: local optimization by swapping node pairs between communities
 *           to maximize Delta-Q. Used as a refinement step.
 *
 * Complexity: O(n^2) per run
 * --------------------------------------------------------------------------- */

/**
 * @brief Perform one pass of Kemighan-Lin refinement on an existing partition.
 *
 * Examines all node pairs (u,v) in different communities and swaps
 * those that most improve Q. Repeats until no improvement.
 *
 * @param p Partition to refine (modified in place)
 * @param max_swaps Maximum number of swaps per pass
 * @return Total Delta-Q improvement achieved
 * @complexity O(n^2 * max_swaps)
 */
double algo_kernighan_lin_refine(const NetworkGraph *g, Partition *p,
                                  int32_t max_swaps);

/* ---------------------------------------------------------------------------
 * L8: Leiden Algorithm (Traag, Waltman, van Eck 2019)
 *
 * Improves on Louvain by guaranteeing well-connected communities.
 * Adds a refinement phase after the move phase to split poorly-connected
 * communities before aggregation.
 * --------------------------------------------------------------------------- */

/**
 * @brief Run the Leiden community detection algorithm.
 *
 * Three phases per iteration:
 *   1. Local moving (like Louvain)
 *   2. Refinement: split communities to ensure connectivity
 *   3. Aggregation: build super-node graph
 *
 * @return Best partition
 * @complexity O(m) per iteration, typically O(n log n) total
 */
Partition *algo_leiden(const NetworkGraph *g, double gamma);

/* ---------------------------------------------------------------------------
 * Multi-resolution analysis (L8)
 * --------------------------------------------------------------------------- */

/**
 * @brief Explore the community structure across a range of resolution parameters.
 *
 * Sweeps gamma from gamma_min to gamma_max, running community detection
 * at each step, and records the number of communities found.
 *
 * @param n_steps Number of resolution values to try
 * @param sizes Output array of community counts per step
 * @param qvals Output array of modularity values per step
 * @return Array of resolution values used
 */
double *algo_resolution_sweep(const NetworkGraph *g, double gamma_min,
                               double gamma_max, int32_t n_steps,
                               int32_t *sizes, double *qvals);

/**
 * @brief Compute the stability of each community across resolution levels.
 *
 * A community is "stable" if it persists across multiple gamma values.
 *
 * @param gamma_vals Array of resolution values
 * @param partitions Array of partitions (one per gamma value)
 * @param n_levels Number of resolution levels
 * @return Community stability scores (0 = transient, 1 = persistent)
 */
double *algo_community_stability(const NetworkGraph *g,
                                  const double *gamma_vals,
                                  Partition **partitions,
                                  int32_t n_levels);

/* ---------------------------------------------------------------------------
 * Consensus clustering (L8)
 * --------------------------------------------------------------------------- */

/**
 * @brief Generate a consensus partition by running community detection
 * multiple times with different random seeds and selecting the most
 * frequent assignment for each node pair.
 *
 * @param n_runs Number of independent runs
 * @return Consensus partition
 */
Partition *algo_consensus_clustering(const NetworkGraph *g, double gamma,
                                      int32_t n_runs);

/* ---------------------------------------------------------------------------
 * Overlapping community detection (L8)
 * --------------------------------------------------------------------------- */

/**
 * @brief Detect overlapping communities using the Clique Percolation Method (CPM).
 *
 * Finds k-clique communities: maximal unions of k-cliques that can be
 * reached from each other through a series of adjacent k-cliques
 * (sharing k-1 nodes).
 *
 * @param k Clique size (typically 3-6)
 * @return Number of overlapping communities found
 * @complexity O(n^k) worst case, much faster on real networks
 */
int32_t algo_clique_percolation(const NetworkGraph *g, int32_t k,
                                 Community *communities, int32_t max_comms);

/* ---------------------------------------------------------------------------
 * Algorithm comparison utilities
 * --------------------------------------------------------------------------- */

/**
 * @brief Compute the Variation of Information (VI) distance between two partitions.
 * Reference: Meila (2007). J. Multivariate Analysis, 98(5), 873-895.
 * @return VI >= 0; lower = more similar
 */
double algo_variation_of_information(const Partition *p1, const Partition *p2,
                                      int32_t n);

/**
 * @brief Compute the Fowlkes-Mallows index between two partitions.
 * @return FM in [0, 1]; 1 = identical
 */
double algo_fowlkes_mallows(const Partition *p1, const Partition *p2, int32_t n);

/**
 * @brief Run all algorithms on a given graph and compare results.
 *
 * Prints a summary table comparing Q, NMI (vs ground truth), and runtime.
 *
 * @param ground_truth Ground truth partition (or NULL)
 */
void algo_compare_all(const NetworkGraph *g, const Partition *ground_truth);

#endif /* COMMUNITY_ALGO_H */
