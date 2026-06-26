#ifndef RESOLUTION_LIMIT_H
#define RESOLUTION_LIMIT_H

/**
 * @file resolution_limit.h
 * @brief Resolution limit analysis and multi-resolution community detection.
 *
 * Knowledge coverage:
 *   L2: Resolution limit, community size constraints
 *   L4: Fortunato-Barthelemy theorem on resolution limit
 *   L7: Applications to multi-scale networks
 *   L8: Multi-resolution methods, significance analysis
 *   L9: Current research directions in community detection
 *
 * References:
 *   - Fortunato & Barthelemy (2007). PNAS, 104(1), 36-41.
 *   - Arenas, Fernandez, Gomez (2008). NJP, 10, 053039.
 *   - Reichardt & Bornholdt (2006). PRE, 74, 016110.
 *   - Traag, Van Dooren, Nesterov (2011). PRE, 84, 016114.
 */

#include "network_graph.h"
#include "modularity.h"

/* =========================================================================
 * L4: Resolution Limit Theorem (Fortunato & Barthelemy 2007)
 * ========================================================================= */

/**
 * @brief Compute the Fortunato-Barthelemy resolution limit bound.
 *
 * Theorem: For gamma = 1, modularity optimization cannot resolve
 * communities with fewer than sqrt(m/2) internal edges.
 *
 * More precisely, two communities a and b will be merged if
 *   sqrt(2m) * (k_a k_b / (2m)) > l_ab
 *
 * where l_ab is the number of edges between a and b.
 *
 * @return The minimum number of edges a community must have to be detectable
 */
double res_fortunato_bound(const NetworkGraph *g);

/**
 * @brief Test whether a pair of communities would be incorrectly merged
 * due to the resolution limit.
 *
 * @return true if the communities would be merged despite being distinct
 */
bool res_would_merge(const NetworkGraph *g, const Community *a,
                      const Community *b);

/**
 * @brief Identify all community pairs that are at risk of being merged
 * due to the resolution limit.
 *
 * @param risk_pairs Output: pairs of community indices at risk (size risk_count*2)
 * @param max_pairs Maximum number of pairs to store
 * @return Number of at-risk pairs found
 */
int32_t res_find_risk_pairs(const NetworkGraph *g, const Partition *p,
                             int32_t *risk_pairs, int32_t max_pairs);

/* =========================================================================
 * L4: Generalized Resolution Parameter
 * ========================================================================= */

/**
 * @brief Compute the effective resolution for a given gamma.
 *
 * gamma > 1 favors smaller communities (higher resolution)
 * gamma < 1 favors larger communities (lower resolution)
 *
 * The resolution parameter modifies the null model:
 *   Q(gamma) = (1/2m) Sum_ij [A_ij - gamma * k_i k_j/(2m)] delta(c_i,c_j)
 *
 * @return Equivalent minimum community size at this gamma
 */
double res_effective_threshold(const NetworkGraph *g, double gamma);

/**
 * @brief Find the optimal gamma that maximizes the number of "stable" communities.
 *
 * A community is stable if it persists across a small neighborhood of gamma.
 *
 * @param stable_counts Output: number of stable communities at each gamma
 * @param n_trials Number of gamma values to try (logarithmically spaced)
 * @return The gamma value that maximizes stability
 */
double res_optimal_gamma(const NetworkGraph *g, double gamma_min,
                          double gamma_max, int32_t n_trials,
                          int32_t *stable_counts);

/* =========================================================================
 * L7: Multi-Resolution Community Structure (Arenas et al. 2008)
 * ========================================================================= */

/**
 * @brief Perform multi-resolution analysis by adding self-loops.
 *
 * Arenas-Fernandez-Gomez method: add a self-loop of weight r to every node,
 * where gamma = 1/(1+r). This avoids reweighting the null model.
 *
 * @param r Self-loop weight
 * @return Network with self-loops added
 */
NetworkGraph *res_add_self_loops(const NetworkGraph *g, double r);

/**
 * @brief Compute the community structure at a specific self-loop resolution.
 *
 * @param r Self-loop weight (r=0 = standard modularity)
 * @return Partition at this resolution
 */
Partition *res_detect_at_resolution(const NetworkGraph *g, double r);

/**
 * @brief Build a multiscale community tree by detecting communities
 * at progressively finer resolutions.
 *
 * For each gamma, starting communities from the previous (coarser) level
 * are subdivided. This produces a hierarchical decomposition.
 *
 * @return Dendrogram representing the multiscale structure
 */
Dendrogram *res_multiscale_tree(const NetworkGraph *g,
                                 double gamma_min, double gamma_max,
                                 int32_t n_levels);

/* =========================================================================
 * L2: Community Quality Metrics
 * ========================================================================= */

/**
 * @brief Compute the conductance of a community.
 *
 * Conductance = (edges leaving community) / min(vol(c), 2m - vol(c))
 *
 * where vol(c) = sum of degrees inside community.
 * Low conductance = good community (tight internally, sparse boundary).
 *
 * @return Conductance in [0, 1]; < 0.1 is considered good
 */
double res_conductance(const NetworkGraph *g, const Community *c);

/**
 * @brief Compute the expansion of a community.
 *
 * Expansion = (edges leaving community) / |c|
 *
 * @return Expansion >= 0
 */
double res_expansion(const NetworkGraph *g, const Community *c);

/**
 * @brief Compute the internal density of a community.
 *
 * Internal density = 2 * e_cc / (|c| * (|c|-1))
 *
 * @return Density in [0, 1]; > 0.5 suggests a strong community
 */
double res_internal_density(const NetworkGraph *g, const Community *c);

/**
 * @brief Compute the separability of a community.
 *
 * Separability = (internal edges per node) / (external edges per node)
 *
 * @return Ratio >= 0; > 2 means strongly separable
 */
double res_separability(const NetworkGraph *g, const Community *c);

/**
 * @brief Compute the triangle participation ratio (fraction of possible
 * triangles that exist) for a community.
 *
 * @return TPR in [0, 1]; high TPR = cohesive community
 */
double res_triangle_participation(const NetworkGraph *g, const Community *c);

/* =========================================================================
 * L7: Statistical Validation
 * ========================================================================= */

/**
 * @brief Compute a community-level significance score using the
 * configuration model as null.
 *
 * Score = (e_cc - <e_cc>) / sigma_e_cc
 *
 * where <e_cc> = expected internal edges under degree-preserving randomization.
 *
 * @param n_randoms Number of random graphs to generate
 * @return Z-score; > 2 indicates significant community
 */
double res_community_significance(const NetworkGraph *g, const Community *c,
                                   int32_t n_randoms);

/**
 * @brief Filter a partition, keeping only statistically significant communities.
 *
 * Communities with z < z_threshold are dissolved (nodes reassigned as singletons).
 *
 * @param z_threshold Typically 1.96 (95% confidence) or 2.58 (99%)
 * @return Number of communities retained
 */
int32_t res_filter_significant(const NetworkGraph *g, Partition *p,
                                double z_threshold, int32_t n_randoms);

/**
 * @brief Compute the empirical CDF of community sizes in a partition.
 *
 * @param sizes Output: sorted community sizes
 * @param cdf Output: cumulative probabilities
 * @param max_size Max number of points
 * @return Number of points written
 */
int32_t res_community_size_distribution(const Partition *p,
                                         int32_t *sizes, double *cdf,
                                         int32_t max_size);

/* =========================================================================
 * L9: Research Frontiers - Surprise and Significance
 * ========================================================================= */

/**
 * @brief Compute the Surprise metric for a partition.
 *
 * Surprise measures how unlikely the observed density of intra-community
 * edges is under a hypergeometric null model.
 *
 * Lower Surprise (more negative) = better partition.
 *
 * Reference: Aldecoa & Marin (2011). PLoS ONE, 6(9), e24188.
 *
 * @return Surprise value (log-probability)
 */
double res_surprise(const NetworkGraph *g, const Partition *p);

/**
 * @brief Compute the Significance metric for a partition.
 *
 * Significance measures the probability that a dense subgraph of the
 * observed size appears in a random graph.
 *
 * Reference: Traag, Krings, Van Dooren (2013). Scientific Reports, 3, 2930.
 *
 * @return Significance (log-probability, more negative = more significant)
 */
double res_significance_metric(const NetworkGraph *g, const Partition *p);

/**
 * @brief Estimate the optimal number of communities using the
 * Gap Statistic method adapted for networks.
 *
 * Compares the modularity curve to its expectation under a null model.
 *
 * @param max_k Maximum number of communities to consider
 * @param n_ref Number of reference null networks
 * @return Estimated optimal number of communities
 */
int32_t res_gap_statistic(const NetworkGraph *g, int32_t max_k, int32_t n_ref);

/**
 * @brief Compute the Entropy of a partition.
 *
 * H = - Sum_c (|c|/n) * log(|c|/n)
 *
 * Higher entropy = more balanced community sizes.
 *
 * @return Entropy in [0, log(k)]
 */
double res_partition_entropy(const Partition *p, int32_t n);

/* =========================================================================
 * L7: Dynamic Community Detection Support
 * ========================================================================= */

/**
 * @brief Compute the Jaccard similarity between two time-consecutive partitions.
 *
 * For each community, finds the best-matching community in the other snapshot.
 *
 * @return Average Jaccard similarity of best matches in [0, 1]
 */
double res_temporal_similarity(const Partition *p_t, const Partition *p_t1,
                                int32_t n);

/**
 * @brief Track community evolution: identify birth, death, merge, split,
 * and continuation events between two time steps.
 *
 * @param events Output: event type per community in p_t
 *        (0=death, 1=continuation, 2=merge, 3=split)
 * @return Number of events tracked
 */
int32_t res_track_events(const Partition *p_t, const Partition *p_t1,
                          int32_t n, int32_t *events);

/**
 * @brief Detect "core" nodes that stay in the same community across time.
 *
 * @param core_score Output: per-node core-ness score
 * @param n_snapshots Number of time snapshots
 * @param n_nodes Number of nodes
 */
void res_core_periphery_scores(const Partition **snapshots,
                                int32_t n_snapshots, int32_t n_nodes,
                                double *core_score);

#endif /* RESOLUTION_LIMIT_H */
